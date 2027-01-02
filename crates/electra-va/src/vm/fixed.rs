use super::*;

impl VaInstance {
    pub(super) fn eval_fixed<const K: usize>(
        &self,
        volts: &[f64],
        out: &mut VaEvalResult,
        work: &mut workspace::Registers<Dual<K>>,
    ) -> Option<()> {
        let ir = &self.ir;
        let m = ir.total_nodes();
        debug_assert!(m <= K);

        let mut node_v = [Dual::<K>::ZERO; K];
        for i in 0..m {
            node_v[i] = Dual::<K>::var(volts[i], i);
        }
        let mut node_i = [Dual::<K>::ZERO; K];
        let mut node_q = [Dual::<K>::ZERO; K];

        // Stamp flow-branch incidence (`I_br = u_f / r_ref` between [pos, neg], and `-V(pos, neg) / r_ref`
        // into [flow, gnd]) once per flow branch.
        if let Some(gnd) = ir.ground_node() {
            let g = gnd.0 as usize;
            for br in &ir.branches {
                if let Some(f_id) = br.flow_node {
                    let f = f_id.0 as usize;
                    let p = br.pos.0 as usize;
                    let n = br.neg.0 as usize;
                    let inv_r = self.branch_r_ref[br.id.0 as usize].recip();
                    let i_br = (node_v[f] - node_v[g]).scale(inv_r);
                    node_i[p] = node_i[p] + i_br;
                    node_i[n] = node_i[n] - i_br;
                    let neg_v_scaled = (node_v[n] - node_v[p]).scale(inv_r);
                    node_i[f] = node_i[f] + neg_v_scaled;
                    node_i[g] = node_i[g] - neg_v_scaled;
                }
            }
        }

        work.prepare(
            ir.eval_bank_counts,
            &self.init_local_reals,
            &self.init_local_ints,
            &self.init_local_bools,
            Dual::<K>::constant,
        )?;
        let workspace::Registers {
            eval_reals,
            eval_ints,
            eval_bools,
            local_reals,
            local_ints,
            local_bools,
            loop_stack,
        } = work;

        let read_r = |id: ValueId, eval_reals: &[Dual<K>]| -> Dual<K> {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => Dual::<K>::constant(self.init_reals[meta.bank_index as usize]),
                BiasClass::Bias => eval_reals[meta.bank_index as usize],
            }
        };
        let read_i = |id: ValueId, eval_ints: &[i64]| -> i64 {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => self.init_ints[meta.bank_index as usize],
                BiasClass::Bias => eval_ints[meta.bank_index as usize],
            }
        };
        let read_b = |id: ValueId, eval_bools: &[bool]| -> bool {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => self.init_bools[meta.bank_index as usize],
                BiasClass::Bias => eval_bools[meta.bank_index as usize],
            }
        };

        let insts = &ir.eval_insts;
        let mut pc = 0usize;
        while pc < insts.len() {
            let inst = &insts[pc];
            pc += 1;
            match inst.op {
                Op::ConstReal(v) => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(v);
                }
                Op::ConstInt(v) => {
                    let dst = inst.dst?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] = v;
                }
                Op::ConstBool(v) => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] = v;
                }
                Op::ParamReal(pid) => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(self.param_reals[pid.0 as usize]);
                }
                Op::ParamInt(pid) => {
                    let dst = inst.dst?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] =
                        self.param_ints[pid.0 as usize];
                }
                Op::ParamGiven(pid) => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] =
                        self.param_given[pid.0 as usize];
                }
                Op::Temperature => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(self.temperature_k);
                }
                Op::Vt => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(K_B * self.temperature_k / Q_E);
                }
                Op::VtAt(t) => {
                    let dst = inst.dst?;
                    let tv = read_r(t, eval_reals);
                    let res = tv.scale(K_B / Q_E).checked()?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = res;
                }
                Op::Mfactor => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(self.mfactor);
                }
                Op::Abstime => return None,
                Op::IsNoiseEval => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] = false;
                }
                Op::Analysis(mask) => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] =
                        crate::analysis::current_analysis().matches(mask);
                }
                Op::NodeDiff { pos, neg } => {
                    let dst = inst.dst?;
                    let diff = (node_v[pos.0 as usize] - node_v[neg.0 as usize]).checked()?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = diff;
                }
                Op::BranchFlow(br_id) => {
                    let dst = inst.dst?;
                    let br = &ir.branches[br_id.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[br_id.0 as usize].recip();
                    let flow = (node_v[f] - node_v[g]).scale(inv_r).checked()?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = flow;
                }
                Op::LoadLocal(lid) => {
                    let dst = inst.dst?;
                    let lm = &ir.locals[lid.0 as usize];
                    let dm = ir.values[dst.0 as usize];
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            eval_reals[dm.bank_index as usize] =
                                local_reals[lm.bank_index as usize];
                        }
                        crate::ir::ValueType::Int => {
                            eval_ints[dm.bank_index as usize] = local_ints[lm.bank_index as usize];
                        }
                        crate::ir::ValueType::Bool => {
                            eval_bools[dm.bank_index as usize] =
                                local_bools[lm.bank_index as usize];
                        }
                    }
                }
                Op::StoreLocal { local, value } => {
                    let lm = &ir.locals[local.0 as usize];
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            local_reals[lm.bank_index as usize] = read_r(value, eval_reals);
                        }
                        crate::ir::ValueType::Int => {
                            local_ints[lm.bank_index as usize] = read_i(value, eval_ints);
                        }
                        crate::ir::ValueType::Bool => {
                            local_bools[lm.bank_index as usize] = read_b(value, eval_bools);
                        }
                    }
                }
                Op::IntToReal(v) => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(read_i(v, eval_ints) as f64);
                }
                Op::RealToInt(v) => {
                    let dst = inst.dst?;
                    let r = read_r(v, eval_reals).v;
                    if !r.is_finite() {
                        return None;
                    }
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] = r as i64;
                }
                Op::ToBool(v) => {
                    let dst = inst.dst?;
                    let vm = ir.values[v.0 as usize];
                    let b = match vm.ty {
                        crate::ir::ValueType::Real => read_r(v, eval_reals).v != 0.0,
                        crate::ir::ValueType::Int => read_i(v, eval_ints) != 0,
                        crate::ir::ValueType::Bool => read_b(v, eval_bools),
                    };
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] = b;
                }
                Op::BoolToInt(v) => {
                    let dst = inst.dst?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] =
                        i64::from(read_b(v, eval_bools));
                }
                Op::BoolToReal(v) => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(f64::from(u8::from(read_b(v, eval_bools))));
                }
                Op::UnaryReal(uop, a) => {
                    let dst = inst.dst?;
                    let x = read_r(a, eval_reals);
                    let res = eval_unary_dual(uop, x)?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = res;
                }
                Op::BinaryReal(bop, a, b) => {
                    let dst = inst.dst?;
                    let x = read_r(a, eval_reals);
                    let y = read_r(b, eval_reals);
                    let res = eval_binary_dual(bop, x, y)?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = res;
                }
                Op::UnaryInt(uop, a) => {
                    let dst = inst.dst?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] =
                        unary_integer(uop, read_i(a, eval_ints));
                }
                Op::BinaryInt(bop, a, b) => {
                    let dst = inst.dst?;
                    let res = binary_integer(bop, read_i(a, eval_ints), read_i(b, eval_ints))?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] = res;
                }
                Op::CmpReal(cop, a, b) => {
                    let dst = inst.dst?;
                    let x = read_r(a, eval_reals).v;
                    let y = read_r(b, eval_reals).v;
                    if x.is_nan() || y.is_nan() {
                        return None;
                    }
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] =
                        compare_real(cop, x, y);
                }
                Op::CmpInt(cop, a, b) => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] =
                        compare_integer(cop, read_i(a, eval_ints), read_i(b, eval_ints));
                }
                Op::BoolNot(a) => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] =
                        !read_b(a, eval_bools);
                }
                Op::IfFalseJump { cond, target } => {
                    if !read_b(cond, eval_bools) {
                        pc = target as usize;
                    }
                }
                Op::Jump { target } => {
                    pc = target as usize;
                }
                Op::LoopBegin { max_iters } => {
                    loop_stack.push(max_iters);
                }
                Op::LoopBreakIf { cond, exit_target } => {
                    if read_b(cond, eval_bools) {
                        loop_stack.pop()?;
                        pc = exit_target as usize;
                    }
                }
                Op::LoopEnd { begin_target } => {
                    let rem = loop_stack.last_mut()?;
                    if *rem == 0 {
                        return None;
                    }
                    *rem -= 1;
                    pc = begin_target as usize;
                }
                Op::ContributeCurrent { pos, neg, value } => {
                    let val = read_r(value, eval_reals);
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    node_i[p] = (node_i[p] + val).checked()?;
                    node_i[n] = (node_i[n] - val).checked()?;
                }
                Op::ContributeCharge { pos, neg, value } => {
                    let val = read_r(value, eval_reals);
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    node_q[p] = (node_q[p] + val).checked()?;
                    node_q[n] = (node_q[n] - val).checked()?;
                }
                Op::ContributeVoltage { branch, value } => {
                    let br = &ir.branches[branch.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[branch.0 as usize].recip();
                    let val = read_r(value, eval_reals).scale(inv_r);
                    node_i[f] = (node_i[f] + val).checked()?;
                    node_i[g] = (node_i[g] - val).checked()?;
                }
                Op::ContributeFlux { branch, value } => {
                    let br = &ir.branches[branch.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[branch.0 as usize].recip();
                    let val = read_r(value, eval_reals).scale(inv_r);
                    node_q[f] = (node_q[f] + val).checked()?;
                    node_q[g] = (node_q[g] - val).checked()?;
                }
                Op::ScaleNoise { .. } | Op::EmitWhiteNoise { .. } | Op::EmitFlickerNoise { .. } => {
                }
            }
        }

        for r in 0..m {
            let ci = node_i[r].checked()?;
            let cq = node_q[r].checked()?;
            out.currents[r] = ci.v;
            out.charges[r] = cq.v;
            let row = r * m;
            for c in 0..m {
                out.conductance[row + c] = ci.d[c];
                out.capacitance[row + c] = cq.d[c];
            }
        }
        Some(())
    }
}
