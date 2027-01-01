use super::*;

impl Lowerer<'_> {
    pub(super) fn lookup_var(&self, name: &str) -> Option<(usize, VarSlot)> {
        for (idx, scope) in self
            .scopes
            .iter()
            .enumerate()
            .skip(self.fn_scope_base)
            .rev()
        {
            if let Some(slot) = scope.get(name) {
                return Some((idx, slot.clone()));
            }
        }
        None
    }

    pub(super) fn lookup_var_mut(&mut self, name: &str) -> Option<&mut VarSlot> {
        let base = self.fn_scope_base;
        for scope in self.scopes[base..].iter_mut().rev() {
            if let Some(slot) = scope.get_mut(name) {
                return Some(slot);
            }
        }
        None
    }

    pub(super) fn declare_vars(&mut self, vdecl: &VarDecl) -> Result<()> {
        let ty = match vdecl.ty {
            VarType::Real => ValueType::Real,
            VarType::Integer => ValueType::Int,
        };
        for item in &vdecl.decls {
            let local = self.alloc_local(&item.name, ty);
            let mut slot = VarSlot {
                ty,
                slot: local,
                q_slot: None,
                has_ddt: false,
                bias: BiasClass::Init,
                const_init_val: None,
                written_in_eval: false,
                read_in_eval: false,
                static_const_zero: self.cf_depth == 0 && ty == ValueType::Real,
            };
            if let Some(init_expr) = &item.init {
                let av = self.lower_expr(init_expr)?;
                if !av.noise.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        init_expr.span,
                        "noise operators cannot be stored in variable initializers",
                    ));
                }
                let val = match ty {
                    ValueType::Real => self.ensure_real(av.val, init_expr.span)?,
                    ValueType::Int => {
                        if av.ddt.is_some() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Semantic,
                                init_expr.span,
                                "cannot assign `ddt(...)` expression to integer variable",
                            ));
                        }
                        self.ensure_int(av.val, init_expr.span)?
                    }
                    ValueType::Bool => unreachable!(),
                };
                let v_bias = self.val_bias(val);
                let v_is_bias_dep = self.val_is_bias_dep(val);
                let to_init = self.cf_depth == 0 && v_bias == BiasClass::Init && av.ddt.is_none();
                self.emit_effect(to_init, Op::StoreLocal { local, value: val }, item.span);
                slot.static_const_zero = ty == ValueType::Real && self.is_const_zero(val);
                if let Some(q) = av.ddt {
                    let ql = self.alloc_local(format!("{}$ddt", item.name), ValueType::Real);
                    self.emit_effect(
                        false,
                        Op::StoreLocal {
                            local: ql,
                            value: q,
                        },
                        item.span,
                    );
                    slot.q_slot = Some(ql);
                    slot.has_ddt = true;
                    slot.bias = BiasClass::Bias;
                    slot.written_in_eval = true;
                } else if to_init {
                    slot.const_init_val = Some(val);
                    slot.bias = BiasClass::Init;
                } else {
                    slot.bias = if self.cf_bias_depth > 0 || v_is_bias_dep {
                        BiasClass::Bias
                    } else {
                        BiasClass::Init
                    };
                    slot.written_in_eval = true;
                }
            }
            self.scopes
                .last_mut()
                .expect("at least one lexical scope")
                .insert(item.name.clone(), slot);
        }
        Ok(())
    }

    pub(super) fn lower_stmt(&mut self, stmt: &Stmt) -> Result<()> {
        match stmt {
            Stmt::Empty { .. } => Ok(()),
            Stmt::Block { vars, stmts, .. } => {
                if !vars.is_empty() {
                    self.scopes.push(HashMap::new());
                    for vd in vars {
                        self.declare_vars(vd)?;
                    }
                    for s in stmts {
                        self.lower_stmt(s)?;
                    }
                    self.scopes.pop();
                } else {
                    for s in stmts {
                        self.lower_stmt(s)?;
                    }
                }
                Ok(())
            }
            Stmt::Assign {
                target,
                op,
                value,
                span,
            } => self.lower_assign(target, *op, value, *span),
            Stmt::Contribute {
                nature,
                target,
                value,
                span,
            } => {
                if self.in_analog_function {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        *span,
                        "branch contribution `<+` is not allowed inside a pure `analog function`",
                    ));
                }
                self.lower_contribute(nature, target, value, *span)
            }
            Stmt::If {
                cond,
                then_branch,
                else_branch,
                span,
            } => self.lower_if(cond, then_branch, else_branch.as_deref(), *span),
            Stmt::While { cond, body, span } => self.lower_while(cond, body, *span),
            Stmt::For {
                init,
                cond,
                step,
                body,
                span,
            } => self.lower_for(init.as_deref(), cond.as_ref(), step.as_deref(), body, *span),
            Stmt::Case {
                expr,
                arms,
                default,
                span,
            } => self.lower_case(expr, arms, default.as_deref(), *span),
            Stmt::ExprStmt { expr, .. } => {
                if let ExprKind::SysCall { name, .. } = &expr.kind
                    && matches!(
                        name.as_str(),
                        "bound_step"
                            | "strobe"
                            | "display"
                            | "write"
                            | "warning"
                            | "debug"
                            | "discontinuity"
                            | "finish"
                    )
                {
                    return Ok(());
                }
                let _ = self.lower_expr(expr)?;
                Ok(())
            }
        }
    }

    fn lower_assign(&mut self, target: &str, op: AssignOp, value: &Expr, span: Span) -> Result<()> {
        let Some((scope_idx, var_before)) = self.lookup_var(target) else {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("assignment to undeclared variable `{target}`"),
            ));
        };

        let rhs = self.lower_expr(value)?;
        if !rhs.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                "noise operators cannot be assigned to scalar variables",
            ));
        }

        let combined = match op {
            AssignOp::Assign => rhs,
            AssignOp::AddAssign
            | AssignOp::SubAssign
            | AssignOp::MulAssign
            | AssignOp::DivAssign => {
                let lhs = self.read_var_affine(scope_idx, target, &var_before, span);
                let bop = match op {
                    AssignOp::AddAssign => BinaryOp::Add,
                    AssignOp::SubAssign => BinaryOp::Sub,
                    AssignOp::MulAssign => BinaryOp::Mul,
                    AssignOp::DivAssign => BinaryOp::Div,
                    AssignOp::Assign => unreachable!(),
                };
                self.combine_binary_affine(bop, lhs, rhs, span)?
            }
        };

        let val = match var_before.ty {
            ValueType::Real => self.ensure_real(combined.val, span)?,
            ValueType::Int => {
                if combined.ddt.is_some() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        format!("cannot assign `ddt(...)` to integer variable `{target}`"),
                    ));
                }
                self.ensure_int(combined.val, span)?
            }
            ValueType::Bool => self.ensure_bool(combined.val, span)?,
        };

        let val_bias = self.val_bias(val);
        let to_init = self.cf_depth == 0
            && !var_before.written_in_eval
            && !var_before.read_in_eval
            && val_bias == BiasClass::Init
            && combined.ddt.is_none()
            && var_before.q_slot.is_none();

        self.emit_effect(
            to_init,
            Op::StoreLocal {
                local: var_before.slot,
                value: val,
            },
            span,
        );

        let mut new_q_slot = var_before.q_slot;
        let has_ddt = if let Some(qv) = combined.ddt {
            let ql = match new_q_slot {
                Some(ql) => ql,
                None => {
                    let ql = self.alloc_local(format!("{target}$ddt"), ValueType::Real);
                    new_q_slot = Some(ql);
                    ql
                }
            };
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: ql,
                    value: qv,
                },
                span,
            );
            true
        } else {
            if let Some(ql) = new_q_slot {
                let z = self.const_real(0.0, span);
                self.emit_effect(
                    false,
                    Op::StoreLocal {
                        local: ql,
                        value: z,
                    },
                    span,
                );
            }
            false
        };

        let val_is_bias = self.val_is_bias_dep(val);
        let val_is_zero = var_before.ty == ValueType::Real && self.is_const_zero(val);
        let var_mut = self.scopes[scope_idx]
            .get_mut(target)
            .expect("variable exists in scope");
        var_mut.q_slot = new_q_slot;
        var_mut.has_ddt = has_ddt;
        var_mut.static_const_zero = val_is_zero;
        if to_init {
            var_mut.bias = BiasClass::Init;
            var_mut.const_init_val = Some(val);
        } else {
            var_mut.bias = if self.cf_bias_depth > 0 || val_is_bias || has_ddt {
                BiasClass::Bias
            } else {
                BiasClass::Init
            };
            var_mut.const_init_val = None;
            var_mut.written_in_eval = true;
        }
        Ok(())
    }

    fn lower_contribute(
        &mut self,
        nature: &str,
        target: &BranchAccess,
        value: &Expr,
        span: Span,
    ) -> Result<()> {
        let is_potential = self.disciplines.potential_kind(nature).is_some();
        let is_flow = self.disciplines.flow_kind(nature).is_some();
        if !is_potential && !is_flow {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("unknown contribution accessor `{nature}`"),
            ));
        }

        let av = self.lower_expr(value)?;
        let static_val = self.ensure_real(av.val, span)?;

        if is_flow {
            let (pos, neg, _disc) = self.resolve_branch_nodes(target, span)?;
            if !self.is_const_zero(static_val) {
                self.add_path([pos.0 as usize, neg.0 as usize]);
                self.emit_effect(
                    false,
                    Op::ContributeCurrent {
                        pos,
                        neg,
                        value: static_val,
                    },
                    span,
                );
            }
            if let Some(qv) = av.ddt {
                self.has_reactive = true;
                self.emit_effect(
                    false,
                    Op::ContributeCharge {
                        pos,
                        neg,
                        value: qv,
                    },
                    span,
                );
            }
            for n in av.noise {
                self.emit_noise_term(n, [pos, neg], None);
            }
        } else {
            // Potential (voltage) contribution on a flow branch `br`.
            let (br_id, flipped) = self.resolve_flow_branch(target, span)?;
            let sign_val = |this: &mut Self, v: ValueId| -> ValueId {
                if flipped {
                    let dep = this.single_branch_dep[v.0 as usize];
                    this.emit_val(
                        ValueType::Real,
                        this.val_bias(v),
                        Op::UnaryReal(UnaryRealOp::Neg, v),
                        span,
                        dep,
                    )
                } else {
                    v
                }
            };
            let s_val = sign_val(self, static_val);
            if !self.is_const_zero(s_val) {
                self.emit_effect(
                    false,
                    Op::ContributeVoltage {
                        branch: br_id,
                        value: s_val,
                    },
                    span,
                );
            }
            if let Some(qv) = av.ddt {
                self.has_reactive = true;
                let q_signed = sign_val(self, qv);
                self.emit_effect(
                    false,
                    Op::ContributeFlux {
                        branch: br_id,
                        value: q_signed,
                    },
                    span,
                );
            }
            let br = &self.branches[br_id.0 as usize];
            let f_node = br.flow_node.expect("flow branch has flow node");
            let g_node = self.ground_node.expect("flow branch has ground node");
            for n in av.noise {
                self.emit_noise_term(n, [f_node, g_node], Some(br_id));
            }
        }
        Ok(())
    }

    fn emit_noise_term(
        &mut self,
        n: PendingNoise,
        terminals: [NodeId; 2],
        flow_branch: Option<BranchId>,
    ) {
        let id = NoiseId(self.noise_decls.len() as u32);
        let kind = match n.kind {
            PendingNoiseKind::White { .. } => VaNoiseKind::White,
            PendingNoiseKind::Flicker { .. } => VaNoiseKind::Flicker,
        };
        self.noise_decls.push(VaNoiseDecl {
            id,
            kind,
            label: n.label,
            terminals,
            flow_branch,
        });
        match n.kind {
            PendingNoiseKind::White { psd } => {
                self.emit_effect(false, Op::EmitWhiteNoise { noise: id, psd }, n.span);
            }
            PendingNoiseKind::Flicker { psd_1hz, exp } => {
                self.emit_effect(
                    false,
                    Op::EmitFlickerNoise {
                        noise: id,
                        psd_1hz,
                        exp,
                    },
                    n.span,
                );
            }
        }
    }

    pub(super) fn is_const_zero(&self, v: ValueId) -> bool {
        let meta = self.val_meta(v);
        if meta.bias == BiasClass::Init {
            self.init_insts
                .iter()
                .find(|i| i.dst == Some(v))
                .is_some_and(|i| matches!(i.op, Op::ConstReal(x) if x == 0.0))
        } else {
            self.eval_insts
                .iter()
                .find(|i| i.dst == Some(v))
                .is_some_and(|i| matches!(i.op, Op::ConstReal(x) if x == 0.0))
        }
    }
}
