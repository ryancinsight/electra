use super::*;

impl Lowerer<'_> {
    pub(super) fn lower_short_circuit(
        &mut self,
        is_and: bool,
        lhs: &Expr,
        rhs: &Expr,
        span: Span,
    ) -> Result<AffineVal> {
        let la = self.lower_expr(lhs)?;
        if la.ddt.is_some() || !la.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                lhs.span,
                "logical operator cannot take `ddt(...)` or noise operand",
            ));
        }
        let lb = self.ensure_bool(la.val, lhs.span)?;
        let tmp = self.alloc_local("$sc", ValueType::Bool);
        let cond_is_bias = self.val_is_bias_dep(lb);

        self.cf_depth += 1;
        if cond_is_bias {
            self.cf_bias_depth += 1;
        }
        let jf = self.emit_effect(
            false,
            Op::IfFalseJump {
                cond: lb,
                target: 0,
            },
            span,
        );
        let rhs_is_bias;
        if is_and {
            // lhs is true -> evaluate rhs.
            let ra = self.lower_expr(rhs)?;
            if ra.ddt.is_some() || !ra.noise.is_empty() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    rhs.span,
                    "logical operator cannot take `ddt(...)` or noise operand",
                ));
            }
            let rb = self.ensure_bool(ra.val, rhs.span)?;
            rhs_is_bias = self.val_is_bias_dep(rb);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: tmp,
                    value: rb,
                },
                rhs.span,
            );
            let je = self.emit_effect(false, Op::Jump { target: 0 }, span);
            let else_pc = self.eval_insts.len() as u32;
            self.patch_jump(jf, else_pc);
            let f_val = self.const_bool(false, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: tmp,
                    value: f_val,
                },
                span,
            );
            let end_pc = self.eval_insts.len() as u32;
            self.patch_jump(je, end_pc);
        } else {
            // lhs is true -> short-circuit true.
            let t_val = self.const_bool(true, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: tmp,
                    value: t_val,
                },
                span,
            );
            let je = self.emit_effect(false, Op::Jump { target: 0 }, span);
            let else_pc = self.eval_insts.len() as u32;
            self.patch_jump(jf, else_pc);
            let ra = self.lower_expr(rhs)?;
            if ra.ddt.is_some() || !ra.noise.is_empty() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    rhs.span,
                    "logical operator cannot take `ddt(...)` or noise operand",
                ));
            }
            let rb = self.ensure_bool(ra.val, rhs.span)?;
            rhs_is_bias = self.val_is_bias_dep(rb);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: tmp,
                    value: rb,
                },
                rhs.span,
            );
            let end_pc = self.eval_insts.len() as u32;
            self.patch_jump(je, end_pc);
        }
        if cond_is_bias {
            self.cf_bias_depth -= 1;
        }
        self.cf_depth -= 1;

        let res = self.emit_val_with_dep(
            ValueType::Bool,
            BiasClass::Bias,
            cond_is_bias || rhs_is_bias,
            Op::LoadLocal(tmp),
            span,
            None,
        );
        Ok(AffineVal::pure(res))
    }

    pub(super) fn lower_ternary(
        &mut self,
        cond: &Expr,
        then_expr: &Expr,
        else_expr: &Expr,
        span: Span,
    ) -> Result<AffineVal> {
        let ca = self.lower_expr(cond)?;
        if ca.ddt.is_some() || !ca.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                cond.span,
                "ternary condition cannot contain `ddt(...)` or noise operators",
            ));
        }
        let cb = self.ensure_bool(ca.val, cond.span)?;
        let cond_is_bias = self.val_is_bias_dep(cb);

        let tmp = self.alloc_local("$tern", ValueType::Real);
        let q_tmp_needed = self.expr_may_have_ddt(then_expr) || self.expr_may_have_ddt(else_expr);
        let q_tmp = q_tmp_needed.then(|| self.alloc_local("$tern$ddt", ValueType::Real));

        self.cf_depth += 1;
        if cond_is_bias {
            self.cf_bias_depth += 1;
        }
        let jf = self.emit_effect(
            false,
            Op::IfFalseJump {
                cond: cb,
                target: 0,
            },
            span,
        );
        let ta = self.lower_expr(then_expr)?;
        if !ta.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                then_expr.span,
                "noise operators are not supported inside ternary expressions",
            ));
        }
        let tv = self.ensure_real(ta.val, then_expr.span)?;
        self.emit_effect(
            false,
            Op::StoreLocal {
                local: tmp,
                value: tv,
            },
            then_expr.span,
        );
        if let Some(qt) = q_tmp {
            let qv = ta
                .ddt
                .unwrap_or_else(|| self.const_real(0.0, then_expr.span));
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: qt,
                    value: qv,
                },
                then_expr.span,
            );
        }
        let je = self.emit_effect(false, Op::Jump { target: 0 }, span);
        let else_pc = self.eval_insts.len() as u32;
        self.patch_jump(jf, else_pc);

        let ea = self.lower_expr(else_expr)?;
        if !ea.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                else_expr.span,
                "noise operators are not supported inside ternary expressions",
            ));
        }
        let ev = self.ensure_real(ea.val, else_expr.span)?;
        self.emit_effect(
            false,
            Op::StoreLocal {
                local: tmp,
                value: ev,
            },
            else_expr.span,
        );
        if let Some(qt) = q_tmp {
            let qv = ea
                .ddt
                .unwrap_or_else(|| self.const_real(0.0, else_expr.span));
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: qt,
                    value: qv,
                },
                else_expr.span,
            );
        }
        let end_pc = self.eval_insts.len() as u32;
        self.patch_jump(je, end_pc);

        if cond_is_bias {
            self.cf_bias_depth -= 1;
        }
        self.cf_depth -= 1;

        let res_bias_dep = cond_is_bias || self.val_is_bias_dep(tv) || self.val_is_bias_dep(ev);
        let res = if self.is_const_zero(tv) && self.is_const_zero(ev) {
            self.const_real(0.0, span)
        } else {
            self.emit_val_with_dep(
                ValueType::Real,
                BiasClass::Bias,
                res_bias_dep,
                Op::LoadLocal(tmp),
                span,
                None,
            )
        };
        let ddt = q_tmp.map(|qt| {
            self.emit_val(
                ValueType::Real,
                BiasClass::Bias,
                Op::LoadLocal(qt),
                span,
                None,
            )
        });
        Ok(AffineVal {
            val: res,
            ddt,
            noise: Vec::new(),
        })
    }
}
