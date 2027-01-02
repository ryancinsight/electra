use super::*;

impl Lowerer<'_> {
    pub(super) fn lower_call(
        &mut self,
        callee: &str,
        args: &[Expr],
        span: Span,
    ) -> Result<AffineVal> {
        // 1. Potential accessors: `V(a, b)`, `V(br)`, `Temp(dt)`.
        if self.disciplines.potential_kind(callee).is_some() {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!(
                        "potential access `{callee}(...)` is not allowed inside a pure `analog function`"
                    ),
                ));
            }
            let target = parse_branch_access_args(callee, args, span)?;
            let (pos, neg, _disc) = self.resolve_branch_nodes(&target, span)?;
            let dep = (pos != neg).then_some([pos.0 as usize, neg.0 as usize]);
            let v = self.emit_val(
                ValueType::Real,
                BiasClass::Bias,
                Op::NodeDiff { pos, neg },
                span,
                dep,
            );
            return Ok(AffineVal::pure(v));
        }

        // 2. Flow accessors: `I(br)`, `I(a, b)`, `Pwr(dt)`.
        if self.disciplines.flow_kind(callee).is_some() {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!(
                        "flow access `{callee}(...)` is not allowed inside a pure `analog function`"
                    ),
                ));
            }
            let target = parse_branch_access_args(callee, args, span)?;
            let (br_id, flipped) = self.resolve_flow_branch(&target, span)?;
            let raw = self.emit_val(
                ValueType::Real,
                BiasClass::Bias,
                Op::BranchFlow(br_id),
                span,
                None,
            );
            let v = if flipped {
                self.emit_val(
                    ValueType::Real,
                    BiasClass::Bias,
                    Op::UnaryReal(UnaryRealOp::Neg, raw),
                    span,
                    None,
                )
            } else {
                raw
            };
            return Ok(AffineVal::pure(v));
        }

        // 3. Time-derivative operator `ddt(expr)`.
        if callee == "ddt" {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "`ddt(...)` is not allowed inside a pure `analog function`",
                ));
            }
            if args.len() != 1 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`ddt` expects 1 argument, got {}", args.len()),
                ));
            }
            let inner = self.lower_expr(&args[0])?;
            if inner.ddt.is_some() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "illegal nested `ddt(ddt(...))`: second-order time derivatives are not supported",
                ));
            }
            if !inner.noise.is_empty() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "noise operator cannot appear inside `ddt(...)`",
                ));
            }
            let q = self.ensure_real(inner.val, args[0].span)?;
            let zero = self.const_real(0.0, span);
            return Ok(AffineVal {
                val: zero,
                ddt: Some(q),
                noise: Vec::new(),
            });
        }

        // 4. Noise operators `white_noise(psd [, "label"])` and `flicker_noise(psd, exp [, "label"])`.
        if callee == "white_noise" {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "`white_noise` is not allowed inside a pure `analog function`",
                ));
            }
            if args.is_empty() || args.len() > 2 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`white_noise` expects 1 or 2 arguments, got {}", args.len()),
                ));
            }
            let psd_av = self.lower_expr(&args[0])?;
            self.reject_ddt_or_noise(&psd_av, args[0].span, "`white_noise`")?;
            let psd = self.ensure_real(psd_av.val, args[0].span)?;
            let label = if let Some(lbl_expr) = args.get(1) {
                match &lbl_expr.kind {
                    ExprKind::Str(s) => s.clone(),
                    _ => {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            lbl_expr.span,
                            "`white_noise` second argument must be a string label",
                        ));
                    }
                }
            } else {
                format!("white_{}", self.noise_decls.len())
            };
            let zero = self.const_real(0.0, span);
            return Ok(AffineVal {
                val: zero,
                ddt: None,
                noise: vec![PendingNoise {
                    kind: PendingNoiseKind::White { psd },
                    label,
                    span,
                }],
            });
        }
        if callee == "flicker_noise" {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "`flicker_noise` is not allowed inside a pure `analog function`",
                ));
            }
            if args.len() < 2 || args.len() > 3 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!(
                        "`flicker_noise` expects 2 or 3 arguments, got {}",
                        args.len()
                    ),
                ));
            }
            let psd_av = self.lower_expr(&args[0])?;
            self.reject_ddt_or_noise(&psd_av, args[0].span, "`flicker_noise`")?;
            let psd_1hz = self.ensure_real(psd_av.val, args[0].span)?;
            let exp_av = self.lower_expr(&args[1])?;
            self.reject_ddt_or_noise(&exp_av, args[1].span, "`flicker_noise`")?;
            let exp = self.ensure_real(exp_av.val, args[1].span)?;
            let label = if let Some(lbl_expr) = args.get(2) {
                match &lbl_expr.kind {
                    ExprKind::Str(s) => s.clone(),
                    _ => {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            lbl_expr.span,
                            "`flicker_noise` third argument must be a string label",
                        ));
                    }
                }
            } else {
                format!("flicker_{}", self.noise_decls.len())
            };
            let zero = self.const_real(0.0, span);
            return Ok(AffineVal {
                val: zero,
                ddt: None,
                noise: vec![PendingNoise {
                    kind: PendingNoiseKind::Flicker { psd_1hz, exp },
                    label,
                    span,
                }],
            });
        }

        // 5. `analysis(...)` -> `Op::Analysis(mask)` over the current analysis kind.
        //    Unknown names are rejected.
        if callee == "analysis" {
            if args.is_empty() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "`analysis` expects at least 1 string argument, got 0".to_owned(),
                ));
            }
            let mut mask = 0u8;
            for arg in args {
                let ExprKind::Str(kind) = &arg.kind else {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        arg.span,
                        "`analysis(...)` argument must be a string literal",
                    ));
                };
                let Some(bit) = crate::analysis::analysis_flag::of_name(kind) else {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        arg.span,
                        format!(
                            "unknown `analysis(...)` name '{kind}'; expected nodeset, static, ic, dc, tran, ac, or noise"
                        ),
                    ));
                };
                mask |= bit;
            }
            let v = self.emit_val(
                ValueType::Bool,
                BiasClass::Bias,
                Op::Analysis(mask),
                span,
                None,
            );
            return Ok(AffineVal::pure(v));
        }

        // 6. User-defined pure `analog function` inlining.
        if let Some(&fn_decl) = self.functions.get(callee) {
            return self.inline_analog_function(fn_decl, args, span);
        }

        // 7. Standard IEEE 1364-2005 math functions.
        if let Some(uop) = unary_math_op(callee) {
            if args.len() != 1 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`{callee}` expects 1 argument, got {}", args.len()),
                ));
            }
            let av = self.lower_expr(&args[0])?;
            self.reject_ddt_or_noise(&av, span, callee)?;
            if uop == UnaryRealOp::Abs && self.val_type(av.val) == ValueType::Int {
                let v = self.emit_val(
                    ValueType::Int,
                    self.val_bias(av.val),
                    Op::UnaryInt(UnaryIntOp::Abs, av.val),
                    span,
                    None,
                );
                return Ok(AffineVal::pure(v));
            }
            let rv = self.ensure_real(av.val, args[0].span)?;
            if matches!(
                uop,
                UnaryRealOp::Exp | UnaryRealOp::Expm1 | UnaryRealOp::Limexp
            ) && let Some(pair) = self.single_branch_dep[rv.0 as usize]
            {
                self.exp_branches.insert(pair);
            }
            let v = self.emit_val(
                ValueType::Real,
                self.val_bias(rv),
                Op::UnaryReal(uop, rv),
                span,
                None,
            );
            return Ok(AffineVal::pure(v));
        }

        if let Some(bop) = binary_math_op(callee) {
            if args.len() != 2 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`{callee}` expects 2 arguments, got {}", args.len()),
                ));
            }
            let la = self.lower_expr(&args[0])?;
            let ra = self.lower_expr(&args[1])?;
            self.reject_ddt_or_noise(&la, span, callee)?;
            self.reject_ddt_or_noise(&ra, span, callee)?;
            if matches!(bop, BinaryRealOp::Min | BinaryRealOp::Max)
                && self.val_type(la.val) == ValueType::Int
                && self.val_type(ra.val) == ValueType::Int
            {
                let iop = if bop == BinaryRealOp::Min {
                    BinaryIntOp::Min
                } else {
                    BinaryIntOp::Max
                };
                let bias = self.combine_bias(la.val, ra.val);
                let v = self.emit_val(
                    ValueType::Int,
                    bias,
                    Op::BinaryInt(iop, la.val, ra.val),
                    span,
                    None,
                );
                return Ok(AffineVal::pure(v));
            }
            let lr = self.ensure_real(la.val, args[0].span)?;
            let rr = self.ensure_real(ra.val, args[1].span)?;
            let bias = self.combine_bias(lr, rr);
            let v = self.emit_val(
                ValueType::Real,
                bias,
                Op::BinaryReal(bop, lr, rr),
                span,
                None,
            );
            return Ok(AffineVal::pure(v));
        }

        Err(Diagnostic::new(
            DiagnosticKind::Semantic,
            span,
            format!("unknown function `{callee}`"),
        ))
    }
}
