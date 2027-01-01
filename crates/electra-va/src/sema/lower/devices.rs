use super::*;

impl Lowerer<'_> {
    pub(super) fn lower_limit(&mut self, args: &[Expr], span: Span) -> Result<AffineVal> {
        if self.in_analog_function {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                "`$limit` is not allowed inside a pure `analog function`",
            ));
        }
        if args.len() < 2 {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                "`$limit` expects at least 2 arguments: `$limit(V(p, n), \"pnjlim\", ...)`",
            ));
        }
        // First argument must be a potential access `V(p, n)` or `V(br)`.
        let ExprKind::Call {
            callee,
            args: v_args,
        } = &args[0].kind
        else {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                args[0].span,
                "`$limit` first argument must be a branch potential access such as `V(a, c)`",
            ));
        };
        if self.disciplines.potential_kind(callee).is_none() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                args[0].span,
                format!("`$limit` first argument `{callee}` is not a potential accessor"),
            ));
        }
        let target = parse_branch_access_args(callee, v_args, args[0].span)?;
        let (pos, neg, _) = self.resolve_branch_nodes(&target, args[0].span)?;

        let kind_str = match &args[1].kind {
            ExprKind::Str(s) | ExprKind::Ident(s) => s.as_str(),
            _ => {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    args[1].span,
                    "`$limit` second argument must be a limiter name (`\"pnjlim\"`, `\"fetlim\"`, or `\"limvds\"`)",
                ));
            }
        };
        let kind = match kind_str {
            "pnjlim" => LimitKind::PnjLim,
            "fetlim" => LimitKind::FetLim,
            "limvds" => LimitKind::LimVds,
            other => {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    args[1].span,
                    format!("unsupported `$limit` algorithm `{other}`"),
                ));
            }
        };

        let mut arg1_init = None;
        let mut arg2_init = None;
        let arg1_fallback = match kind {
            LimitKind::PnjLim => 0.025_851_99,
            LimitKind::FetLim => 0.5,
            LimitKind::LimVds => 0.0,
        };
        let arg2_fallback = match kind {
            LimitKind::PnjLim => 0.65,
            LimitKind::FetLim | LimitKind::LimVds => 0.0,
        };

        if let Some(a1) = args.get(2) {
            let av = self.lower_expr(a1)?;
            self.reject_ddt_or_noise(&av, a1.span, "`$limit`")?;
            let rv = self.ensure_real(av.val, a1.span)?;
            if self.val_bias(rv) == BiasClass::Init {
                arg1_init = Some(rv);
            }
        }
        if let Some(a2) = args.get(3) {
            let av = self.lower_expr(a2)?;
            self.reject_ddt_or_noise(&av, a2.span, "`$limit`")?;
            let rv = self.ensure_real(av.val, a2.span)?;
            if self.val_bias(rv) == BiasClass::Init {
                arg2_init = Some(rv);
            }
        }

        self.limit_hooks.push(VaLimitHook {
            kind,
            pos,
            neg,
            arg1_init,
            arg2_init,
            arg1_fallback,
            arg2_fallback,
            span,
        });
        if kind == LimitKind::PnjLim {
            self.add_junction([pos.0 as usize, neg.0 as usize]);
        }

        let dep = (pos != neg).then_some([pos.0 as usize, neg.0 as usize]);
        let v = self.emit_val(
            ValueType::Real,
            BiasClass::Bias,
            Op::NodeDiff { pos, neg },
            span,
            dep,
        );
        Ok(AffineVal::pure(v))
    }

    pub(super) fn resolve_branch_nodes(
        &self,
        target: &BranchAccess,
        span: Span,
    ) -> Result<(NodeId, NodeId, crate::ir::DisciplineKind)> {
        if target.neg.is_none()
            && let Some(&br_idx) = self.named_branch_map.get(&target.pos)
        {
            let br = &self.branches[br_idx];
            return Ok((br.pos, br.neg, br.discipline));
        }
        let pos_sym = resolve_net(&target.pos, &self.net_map, span)?;
        let neg_sym = match &target.neg {
            Some(n) => resolve_net(n, &self.net_map, span)?,
            None => NetSymbol::Ground,
        };
        let disc = branch_discipline(pos_sym, neg_sym, span)?;
        Ok((self.sym_to_node(pos_sym), self.sym_to_node(neg_sym), disc))
    }

    pub(super) fn resolve_flow_branch(
        &self,
        target: &BranchAccess,
        span: Span,
    ) -> Result<(BranchId, bool)> {
        if target.neg.is_none()
            && let Some(&br_idx) = self.named_branch_map.get(&target.pos)
        {
            let br = &self.branches[br_idx];
            if br.flow_node.is_some() {
                return Ok((br.id, false));
            }
        }
        let pos_sym = resolve_net(&target.pos, &self.net_map, span)?;
        let neg_sym = match &target.neg {
            Some(n) => resolve_net(n, &self.net_map, span)?,
            None => NetSymbol::Ground,
        };
        if let Some(&br_idx) = self.unnamed_flow_map.get(&(pos_sym, neg_sym)) {
            return Ok((BranchId(br_idx as u32), false));
        }
        if let Some(&br_idx) = self.unnamed_flow_map.get(&(neg_sym, pos_sym)) {
            return Ok((BranchId(br_idx as u32), true));
        }
        Err(Diagnostic::new(
            DiagnosticKind::Semantic,
            span,
            "internal error: flow branch was not synthesized during pre-scan",
        ))
    }

    fn sym_to_node(&self, sym: NetSymbol) -> NodeId {
        match sym {
            NetSymbol::Node(id, _) => id,
            NetSymbol::Ground => self.ground_node.expect("ground node allocated"),
        }
    }

    fn current_ddt_vars(&self) -> HashSet<String> {
        let mut vars = HashSet::new();
        for scope in &self.scopes[self.fn_scope_base..] {
            for (name, slot) in scope {
                if slot.has_ddt {
                    vars.insert(name.clone());
                }
            }
        }
        vars
    }

    pub(super) fn expr_may_have_ddt(&self, expr: &Expr) -> bool {
        let ddt_vars = self.current_ddt_vars();
        expr_references_ddt(expr, &ddt_vars)
    }

    pub(super) fn collect_ddt_vars(&self, stmts: &[&Stmt]) -> HashSet<String> {
        let mut ddt_vars = self.current_ddt_vars();
        loop {
            let before = ddt_vars.len();
            for s in stmts {
                propagate_ddt_vars_stmt(s, &mut ddt_vars);
            }
            if ddt_vars.len() == before {
                break;
            }
        }
        ddt_vars
    }
}
