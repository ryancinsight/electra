use super::*;

impl Lowerer<'_> {
    pub(super) fn lower_case(
        &mut self,
        scrutinee: &Expr,
        arms: &[(Vec<Expr>, Stmt)],
        default: Option<&Stmt>,
        span: Span,
    ) -> Result<()> {
        let scrut_av = self.lower_expr(scrutinee)?;
        if scrut_av.ddt.is_some() || !scrut_av.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                scrutinee.span,
                "`case` scrutinee cannot contain `ddt(...)` or noise operators",
            ));
        }
        let scrut_val = scrut_av.val;
        let scrut_is_bias = self.val_is_bias_dep(scrut_val);

        let mut mutated = HashSet::new();
        let mut ddt_stmts: Vec<&Stmt> =
            Vec::with_capacity(arms.len() + usize::from(default.is_some()));
        for (_, body) in arms {
            collect_assigned_vars(body, &mut mutated);
            ddt_stmts.push(body);
        }
        if let Some(d) = default {
            collect_assigned_vars(d, &mut mutated);
            ddt_stmts.push(d);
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

        let mut end_jumps = Vec::new();
        let saved_entry = self.snapshot_var_states();
        let mut arm_states = Vec::new();

        self.cf_depth += 1;
        if scrut_is_bias {
            self.cf_bias_depth += 1;
        }

        for (pats, body) in arms {
            self.restore_var_states_preserving_q_slots(&saved_entry);
            let mut matched: Option<ValueId> = None;
            for pat in pats {
                let pat_av = self.lower_expr(pat)?;
                if pat_av.ddt.is_some() || !pat_av.noise.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        pat.span,
                        "`case` pattern cannot contain `ddt(...)` or noise operators",
                    ));
                }
                let eq = self.emit_cmp(CmpOp::Eq, scrut_val, pat_av.val, pat.span)?;
                matched = Some(match matched {
                    None => eq,
                    Some(prev) => {
                        // Logical OR of pattern matches (pure, no side effects).
                        let tmp = self.alloc_local("$case_or", ValueType::Bool);
                        let t_val = self.const_bool(true, pat.span);
                        let jf = self.emit_effect(
                            false,
                            Op::IfFalseJump {
                                cond: prev,
                                target: 0,
                            },
                            pat.span,
                        );
                        self.emit_effect(
                            false,
                            Op::StoreLocal {
                                local: tmp,
                                value: t_val,
                            },
                            pat.span,
                        );
                        let je = self.emit_effect(false, Op::Jump { target: 0 }, pat.span);
                        let else_pc = self.eval_insts.len() as u32;
                        self.patch_jump(jf, else_pc);
                        self.emit_effect(
                            false,
                            Op::StoreLocal {
                                local: tmp,
                                value: eq,
                            },
                            pat.span,
                        );
                        let end_pc = self.eval_insts.len() as u32;
                        self.patch_jump(je, end_pc);
                        let or_bias_dep = self.val_is_bias_dep(prev) || self.val_is_bias_dep(eq);
                        self.emit_val_with_dep(
                            ValueType::Bool,
                            BiasClass::Bias,
                            or_bias_dep,
                            Op::LoadLocal(tmp),
                            pat.span,
                            None,
                        )
                    }
                });
            }
            let cond = matched.unwrap_or_else(|| self.const_bool(false, span));
            let j_next = self.emit_effect(false, Op::IfFalseJump { cond, target: 0 }, span);
            self.lower_stmt(body)?;
            arm_states.push(self.snapshot_var_states());
            let j_end = self.emit_effect(false, Op::Jump { target: 0 }, span);
            end_jumps.push(j_end);
            let next_pc = self.eval_insts.len() as u32;
            self.patch_jump(j_next, next_pc);
        }

        self.restore_var_states_preserving_q_slots(&saved_entry);
        if let Some(d) = default {
            self.lower_stmt(d)?;
        }
        arm_states.push(self.snapshot_var_states());

        let end_pc = self.eval_insts.len() as u32;
        for je in end_jumps {
            self.patch_jump(je, end_pc);
        }

        if let Some((first, rest)) = arm_states.split_first() {
            let mut merged = first.clone();
            for st in rest {
                for (si, map) in st.iter().enumerate() {
                    if let Some(target_map) = merged.get_mut(si) {
                        for (k, v) in map {
                            if let Some(tv) = target_map.get_mut(k) {
                                tv.has_ddt |= v.has_ddt;
                                if v.bias == BiasClass::Bias {
                                    tv.bias = BiasClass::Bias;
                                }
                                tv.written_in_eval |= v.written_in_eval;
                                tv.read_in_eval |= v.read_in_eval;
                                tv.static_const_zero &= v.static_const_zero;
                                tv.const_init_val = None;
                            }
                        }
                    }
                }
            }
            self.restore_var_states_preserving_q_slots(&merged);
        }

        if scrut_is_bias {
            self.cf_bias_depth -= 1;
        }
        self.cf_depth -= 1;
        Ok(())
    }

    pub(super) fn patch_jump(&mut self, inst_idx: usize, target: u32) {
        match &mut self.eval_insts[inst_idx].op {
            Op::IfFalseJump { target: t, .. }
            | Op::Jump { target: t }
            | Op::LoopBreakIf { exit_target: t, .. } => *t = target,
            _ => unreachable!("attempted to patch non-jump instruction"),
        }
    }

    pub(super) fn snapshot_var_states(&self) -> Vec<HashMap<String, VarSlot>> {
        self.scopes.clone()
    }

    pub(super) fn restore_var_states_preserving_q_slots(
        &mut self,
        snap: &[HashMap<String, VarSlot>],
    ) {
        for (scope, snap_scope) in self.scopes.iter_mut().zip(snap.iter()) {
            for (k, snap_v) in snap_scope {
                if let Some(cur) = scope.get_mut(k) {
                    let preserved_q = cur.q_slot.or(snap_v.q_slot);
                    let preserved_eval = cur.written_in_eval || snap_v.written_in_eval;
                    let preserved_read = cur.read_in_eval || snap_v.read_in_eval;
                    *cur = snap_v.clone();
                    cur.q_slot = preserved_q;
                    cur.written_in_eval = preserved_eval;
                    cur.read_in_eval = preserved_read;
                }
            }
        }
    }

    pub(super) fn merge_var_states(
        &mut self,
        a: &[HashMap<String, VarSlot>],
        b: &[HashMap<String, VarSlot>],
    ) {
        for ((scope, sa), sb) in self.scopes.iter_mut().zip(a.iter()).zip(b.iter()) {
            for (k, cur) in scope.iter_mut() {
                if let (Some(va), Some(vb)) = (sa.get(k), sb.get(k)) {
                    cur.has_ddt = va.has_ddt || vb.has_ddt;
                    cur.q_slot = cur.q_slot.or(va.q_slot).or(vb.q_slot);
                    cur.bias = if va.bias == BiasClass::Bias || vb.bias == BiasClass::Bias {
                        BiasClass::Bias
                    } else {
                        BiasClass::Init
                    };
                    cur.written_in_eval =
                        cur.written_in_eval || va.written_in_eval || vb.written_in_eval;
                    cur.read_in_eval = cur.read_in_eval || va.read_in_eval || vb.read_in_eval;
                    cur.static_const_zero = va.static_const_zero && vb.static_const_zero;
                    if va.const_init_val != vb.const_init_val {
                        cur.const_init_val = None;
                    }
                }
            }
        }
    }
}
