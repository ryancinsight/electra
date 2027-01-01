use super::*;

impl Lowerer<'_> {
    pub(super) fn read_var_affine(
        &mut self,
        scope_idx: usize,
        name: &str,
        var: &VarSlot,
        span: Span,
    ) -> AffineVal {
        let s_val = if var.static_const_zero && var.ty == ValueType::Real {
            self.const_real(0.0, span)
        } else if let Some(cid) = var.const_init_val {
            cid
        } else {
            let placement = if var.written_in_eval {
                BiasClass::Bias
            } else {
                var.bias
            };
            let loaded = self.emit_val_with_dep(
                var.ty,
                placement,
                var.bias == BiasClass::Bias,
                Op::LoadLocal(var.slot),
                span,
                None,
            );
            if self.val_bias(loaded) == BiasClass::Bias
                && let Some(slot_mut) = self.scopes[scope_idx].get_mut(name)
            {
                slot_mut.read_in_eval = true;
            }
            loaded
        };
        let ddt = if var.has_ddt {
            var.q_slot.map(|ql| {
                self.emit_val(
                    ValueType::Real,
                    BiasClass::Bias,
                    Op::LoadLocal(ql),
                    span,
                    None,
                )
            })
        } else {
            None
        };
        AffineVal {
            val: s_val,
            ddt,
            noise: Vec::new(),
        }
    }

    pub(super) fn lower_expr(&mut self, expr: &Expr) -> Result<AffineVal> {
        match &expr.kind {
            ExprKind::Real(v) => Ok(AffineVal::pure(self.const_real(*v, expr.span))),
            ExprKind::Int(v) => Ok(AffineVal::pure(self.const_int(*v, expr.span))),
            ExprKind::Inf => Ok(AffineVal::pure(self.const_real(f64::INFINITY, expr.span))),
            ExprKind::Str(_) => Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                expr.span,
                "string literal cannot be used in numeric expression",
            )),
            ExprKind::Ident(name) => {
                if let Some((scope_idx, var)) = self.lookup_var(name) {
                    return Ok(self.read_var_affine(scope_idx, name, &var, expr.span));
                }
                if let Some(&pid) = self.param_map.get(name) {
                    let p = &self.params[pid.0 as usize];
                    let v = match p.ty {
                        ParamType::Real => self.emit_val(
                            ValueType::Real,
                            BiasClass::Init,
                            Op::ParamReal(pid),
                            expr.span,
                            None,
                        ),
                        ParamType::Integer => self.emit_val(
                            ValueType::Int,
                            BiasClass::Init,
                            Op::ParamInt(pid),
                            expr.span,
                            None,
                        ),
                        ParamType::String => {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Semantic,
                                expr.span,
                                format!(
                                    "string parameter `{name}` cannot be used as numeric value"
                                ),
                            ));
                        }
                    };
                    return Ok(AffineVal::pure(v));
                }
                Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    expr.span,
                    format!("undeclared identifier `{name}`"),
                ))
            }
            ExprKind::Unary { op, expr: inner } => {
                let av = self.lower_expr(inner)?;
                match op {
                    UnaryOp::Pos => Ok(av),
                    UnaryOp::Neg => {
                        let neg_s = match self.val_type(av.val) {
                            ValueType::Int => self.emit_val(
                                ValueType::Int,
                                self.val_bias(av.val),
                                Op::UnaryInt(UnaryIntOp::Neg, av.val),
                                expr.span,
                                None,
                            ),
                            _ => {
                                let r = self.ensure_real(av.val, expr.span)?;
                                // Only the structural zero of an affine term has no observable sign.
                                if (av.ddt.is_some() || !av.noise.is_empty())
                                    && self.is_const_zero(r)
                                {
                                    r
                                } else {
                                    let dep = self.single_branch_dep[r.0 as usize];
                                    self.emit_val(
                                        ValueType::Real,
                                        self.val_bias(r),
                                        Op::UnaryReal(UnaryRealOp::Neg, r),
                                        expr.span,
                                        dep,
                                    )
                                }
                            }
                        };
                        let neg_q = av.ddt.map(|q| {
                            self.emit_val(
                                ValueType::Real,
                                self.val_bias(q),
                                Op::UnaryReal(UnaryRealOp::Neg, q),
                                expr.span,
                                None,
                            )
                        });
                        // Negating a noise signal leaves its power spectral density `(-1)^2 * PSD` unchanged.
                        Ok(AffineVal {
                            val: neg_s,
                            ddt: neg_q,
                            noise: av.noise,
                        })
                    }
                    UnaryOp::Not => {
                        if av.ddt.is_some() || !av.noise.is_empty() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Semantic,
                                expr.span,
                                "logical `!` cannot be applied to `ddt(...)` or noise expressions",
                            ));
                        }
                        let b = self.ensure_bool(av.val, expr.span)?;
                        let res = self.emit_val(
                            ValueType::Bool,
                            self.val_bias(b),
                            Op::BoolNot(b),
                            expr.span,
                            None,
                        );
                        Ok(AffineVal::pure(res))
                    }
                    UnaryOp::BitNot => {
                        if av.ddt.is_some() || !av.noise.is_empty() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Semantic,
                                expr.span,
                                "bitwise `~` cannot be applied to `ddt(...)` or noise expressions",
                            ));
                        }
                        let iv = self.ensure_int(av.val, expr.span)?;
                        let res = self.emit_val(
                            ValueType::Int,
                            self.val_bias(iv),
                            Op::UnaryInt(UnaryIntOp::BitNot, iv),
                            expr.span,
                            None,
                        );
                        Ok(AffineVal::pure(res))
                    }
                }
            }
            ExprKind::Binary {
                op: BinaryOp::And,
                lhs,
                rhs,
            } => self.lower_short_circuit(true, lhs, rhs, expr.span),
            ExprKind::Binary {
                op: BinaryOp::Or,
                lhs,
                rhs,
            } => self.lower_short_circuit(false, lhs, rhs, expr.span),
            ExprKind::Binary { op, lhs, rhs } => {
                let la = self.lower_expr(lhs)?;
                let ra = self.lower_expr(rhs)?;
                self.combine_binary_affine(*op, la, ra, expr.span)
            }
            ExprKind::Ternary {
                cond,
                then_expr,
                else_expr,
            } => self.lower_ternary(cond, then_expr, else_expr, expr.span),
            ExprKind::Call { callee, args } => self.lower_call(callee, args, expr.span),
            ExprKind::SysCall { name, args } => self.lower_syscall(name, args, expr.span),
        }
    }
}
