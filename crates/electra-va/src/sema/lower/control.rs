use super::*;

impl Lowerer<'_> {
    pub(super) fn lower_if(
        &mut self,
        cond: &Expr,
        then_branch: &Stmt,
        else_branch: Option<&Stmt>,
        span: Span,
    ) -> Result<()> {
        let cond_av = self.lower_expr(cond)?;
        if cond_av.ddt.is_some() || !cond_av.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                cond.span,
                "condition of `if` statement cannot contain `ddt(...)` or noise operators",
            ));
        }
        let cond_bool = self.ensure_bool(cond_av.val, cond.span)?;
        let cond_is_bias = self.val_is_bias_dep(cond_bool);

        // Pre-clear const_init_val and mark written_in_eval for variables assigned inside arms.
        let mut mutated = HashSet::new();
        collect_assigned_vars(then_branch, &mut mutated);
        let mut ddt_stmts: Vec<&Stmt> = vec![then_branch];
        if let Some(eb) = else_branch {
            collect_assigned_vars(eb, &mut mutated);
            ddt_stmts.push(eb);
        }
        let ddt_vars = self.collect_ddt_vars(&ddt_stmts);
        let mut need_q_slots = Vec::new();
        for name in &mutated {
            if let Some(slot) = self.lookup_var_mut(name) {
                slot.const_init_val = None;
                slot.written_in_eval = true;
                if slot.ty == ValueType::Real && ddt_vars.contains(name) && slot.q_slot.is_none() {
                    need_q_slots.push(name.clone());
                }
            }
        }
        for vname in need_q_slots {
            let ql = self.alloc_local(format!("{vname}$ddt"), ValueType::Real);
            let z = self.const_real(0.0, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: ql,
                    value: z,
                },
                span,
            );
            if let Some(slot) = self.lookup_var_mut(&vname) {
                slot.q_slot = Some(ql);
            }
        }

        let j_false = self.emit_effect(
            false,
            Op::IfFalseJump {
                cond: cond_bool,
                target: 0,
            },
            span,
        );

        let saved_scopes = self.snapshot_var_states();
        self.cf_depth += 1;
        if cond_is_bias {
            self.cf_bias_depth += 1;
        }
        self.lower_stmt(then_branch)?;
        let then_states = self.snapshot_var_states();

        if let Some(eb) = else_branch {
            let j_end = self.emit_effect(false, Op::Jump { target: 0 }, span);
            let else_start = self.eval_insts.len() as u32;
            self.patch_jump(j_false, else_start);

            self.restore_var_states_preserving_q_slots(&saved_scopes);
            self.lower_stmt(eb)?;
            let else_states = self.snapshot_var_states();

            let after_else = self.eval_insts.len() as u32;
            self.patch_jump(j_end, after_else);
            self.merge_var_states(&then_states, &else_states);
        } else {
            let after_then = self.eval_insts.len() as u32;
            self.patch_jump(j_false, after_then);
            self.merge_var_states(&then_states, &saved_scopes);
        }

        if cond_is_bias {
            self.cf_bias_depth -= 1;
        }
        self.cf_depth -= 1;
        Ok(())
    }

    pub(super) fn lower_while(&mut self, cond: &Expr, body: &Stmt, span: Span) -> Result<()> {
        let mut mutated = HashSet::new();
        collect_assigned_vars(body, &mut mutated);
        let ddt_vars = self.collect_ddt_vars(&[body]);
        let mut need_q_slots = Vec::new();
        for name in &mutated {
            if let Some(slot) = self.lookup_var_mut(name) {
                slot.const_init_val = None;
                slot.written_in_eval = true;
                slot.bias = BiasClass::Bias;
                slot.static_const_zero = false;
                if slot.ty == ValueType::Real && ddt_vars.contains(name) {
                    if slot.q_slot.is_none() {
                        need_q_slots.push(name.clone());
                    }
                    slot.has_ddt = true;
                }
            }
        }
        for vname in need_q_slots {
            let ql = self.alloc_local(format!("{vname}$ddt"), ValueType::Real);
            let z = self.const_real(0.0, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: ql,
                    value: z,
                },
                span,
            );
            if let Some(slot) = self.lookup_var_mut(&vname) {
                slot.q_slot = Some(ql);
                slot.has_ddt = true;
            }
        }

        let saved_entry = self.snapshot_var_states();

        let begin_idx = self.emit_effect(
            false,
            Op::LoopBegin {
                max_iters: DEFAULT_MAX_LOOP_ITERS,
            },
            span,
        );
        self.cf_depth += 1;
        self.cf_bias_depth += 1;

        let cond_av = self.lower_expr(cond)?;
        if cond_av.ddt.is_some() || !cond_av.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                cond.span,
                "condition of `while` loop cannot contain `ddt(...)` or noise operators",
            ));
        }
        let cond_bool = self.ensure_bool(cond_av.val, cond.span)?;
        let not_cond = self.emit_val(
            ValueType::Bool,
            BiasClass::Bias,
            Op::BoolNot(cond_bool),
            cond.span,
            None,
        );
        let brk_idx = self.emit_effect(
            false,
            Op::LoopBreakIf {
                cond: not_cond,
                exit_target: 0,
            },
            cond.span,
        );

        self.lower_stmt(body)?;
        let post_body = self.snapshot_var_states();
        self.emit_effect(
            false,
            Op::LoopEnd {
                begin_target: (begin_idx + 1) as u32,
            },
            span,
        );
        let exit_target = self.eval_insts.len() as u32;
        self.patch_jump(brk_idx, exit_target);
        self.merge_var_states(&post_body, &saved_entry);

        self.cf_bias_depth -= 1;
        self.cf_depth -= 1;
        Ok(())
    }

    pub(super) fn lower_for(
        &mut self,
        init: Option<&Stmt>,
        cond: Option<&Expr>,
        step: Option<&Stmt>,
        body: &Stmt,
        span: Span,
    ) -> Result<()> {
        if let Some(i) = init {
            self.lower_stmt(i)?;
        }

        let mut mutated = HashSet::new();
        collect_assigned_vars(body, &mut mutated);
        let mut ddt_stmts: Vec<&Stmt> = vec![body];
        if let Some(s) = step {
            collect_assigned_vars(s, &mut mutated);
            ddt_stmts.push(s);
        }
        let ddt_vars = self.collect_ddt_vars(&ddt_stmts);
        let mut need_q_slots = Vec::new();
        for name in &mutated {
            if let Some(slot) = self.lookup_var_mut(name) {
                slot.const_init_val = None;
                slot.written_in_eval = true;
                slot.bias = BiasClass::Bias;
                slot.static_const_zero = false;
                if slot.ty == ValueType::Real && ddt_vars.contains(name) {
                    if slot.q_slot.is_none() {
                        need_q_slots.push(name.clone());
                    }
                    slot.has_ddt = true;
                }
            }
        }
        for vname in need_q_slots {
            let ql = self.alloc_local(format!("{vname}$ddt"), ValueType::Real);
            let z = self.const_real(0.0, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: ql,
                    value: z,
                },
                span,
            );
            if let Some(slot) = self.lookup_var_mut(&vname) {
                slot.q_slot = Some(ql);
                slot.has_ddt = true;
            }
        }

        let saved_entry = self.snapshot_var_states();

        let begin_idx = self.emit_effect(
            false,
            Op::LoopBegin {
                max_iters: DEFAULT_MAX_LOOP_ITERS,
            },
            span,
        );
        self.cf_depth += 1;
        self.cf_bias_depth += 1;

        let brk_idx = if let Some(c) = cond {
            let cond_av = self.lower_expr(c)?;
            if cond_av.ddt.is_some() || !cond_av.noise.is_empty() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    c.span,
                    "condition of `for` loop cannot contain `ddt(...)` or noise operators",
                ));
            }
            let cond_bool = self.ensure_bool(cond_av.val, c.span)?;
            let not_cond = self.emit_val(
                ValueType::Bool,
                BiasClass::Bias,
                Op::BoolNot(cond_bool),
                c.span,
                None,
            );
            Some(self.emit_effect(
                false,
                Op::LoopBreakIf {
                    cond: not_cond,
                    exit_target: 0,
                },
                c.span,
            ))
        } else {
            None
        };

        self.lower_stmt(body)?;
        if let Some(s) = step {
            self.lower_stmt(s)?;
        }
        let post_body = self.snapshot_var_states();
        self.emit_effect(
            false,
            Op::LoopEnd {
                begin_target: (begin_idx + 1) as u32,
            },
            span,
        );
        if let Some(bi) = brk_idx {
            let exit_target = self.eval_insts.len() as u32;
            self.patch_jump(bi, exit_target);
        }
        self.merge_var_states(&post_body, &saved_entry);

        self.cf_bias_depth -= 1;
        self.cf_depth -= 1;
        Ok(())
    }
}
