use super::*;

impl VaInstance {
    /// Flat-slab forward-mode AD fallback for modules with `M > 16` nodes.
    pub(super) fn eval_dynamic(
        &self,
        volts: &[f64],
        out: &mut VaEvalResult,
        work: &mut workspace::Slab,
    ) -> Option<()> {
        let ir = &self.ir;
        let m = ir.total_nodes();

        let VaEvalResult {
            currents: node_i_v,
            charges: node_q_v,
            conductance: node_i_d,
            capacitance: node_q_d,
        } = out;
        if let Some(gnd) = ir.ground_node() {
            let g = gnd.0 as usize;
            for br in &ir.branches {
                if let Some(f_id) = br.flow_node {
                    let f = f_id.0 as usize;
                    let p = br.pos.0 as usize;
                    let n = br.neg.0 as usize;
                    let inv_r = self.branch_r_ref[br.id.0 as usize].recip();
                    let i_br = (volts[f] - volts[g]) * inv_r;
                    node_i_v[p] += i_br;
                    node_i_v[n] -= i_br;
                    node_i_d[p * m + f] += inv_r;
                    node_i_d[p * m + g] -= inv_r;
                    node_i_d[n * m + f] -= inv_r;
                    node_i_d[n * m + g] += inv_r;

                    let neg_v = (volts[n] - volts[p]) * inv_r;
                    node_i_v[f] += neg_v;
                    node_i_v[g] -= neg_v;
                    node_i_d[f * m + n] += inv_r;
                    node_i_d[f * m + p] -= inv_r;
                    node_i_d[g * m + n] -= inv_r;
                    node_i_d[g * m + p] += inv_r;
                }
            }
        }

        work.prepare(self, m)?;
        let workspace::Slab {
            registers,
            eval_rd,
            loc_rd,
            scratch_a,
            scratch_b,
            scratch_out,
        } = work;
        let workspace::Registers {
            eval_reals: eval_rv,
            eval_ints,
            eval_bools,
            local_reals: loc_rv,
            local_ints: loc_ints,
            local_bools: loc_bools,
            loop_stack,
        } = registers;

        let read_r = |id: ValueId, eval_rv: &[f64], eval_rd: &[f64], dst_d: &mut [f64]| -> f64 {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => {
                    dst_d.fill(0.0);
                    self.init_reals[meta.bank_index as usize]
                }
                BiasClass::Bias => {
                    let idx = meta.bank_index as usize;
                    dst_d.copy_from_slice(&eval_rd[idx * m..(idx + 1) * m]);
                    eval_rv[idx]
                }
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
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = v;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::ConstInt(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] = v;
                }
                Op::ConstBool(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] = v;
                }
                Op::ParamReal(pid) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = self.param_reals[pid.0 as usize];
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::ParamInt(pid) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] = self.param_ints[pid.0 as usize];
                }
                Op::ParamGiven(pid) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] = self.param_given[pid.0 as usize];
                }
                Op::Temperature => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = self.temperature_k;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::Vt => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = K_B * self.temperature_k / Q_E;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::VtAt(t) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let tv = read_r(t, eval_rv, eval_rd, scratch_a);
                    let scale = K_B / Q_E;
                    let v = tv * scale;
                    if !v.is_finite() {
                        return None;
                    }
                    eval_rv[idx] = v;
                    for c in 0..m {
                        let d = scratch_a[c] * scale;
                        if !d.is_finite() {
                            return None;
                        }
                        eval_rd[idx * m + c] = d;
                    }
                }
                Op::Mfactor => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = self.mfactor;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::Abstime => return None,
                Op::IsNoiseEval => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] = false;
                }
                Op::Analysis(mask) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] = crate::analysis::current_analysis().matches(mask);
                }
                Op::NodeDiff { pos, neg } => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    let v = volts[p] - volts[n];
                    if !v.is_finite() {
                        return None;
                    }
                    eval_rv[idx] = v;
                    let sl = &mut eval_rd[idx * m..(idx + 1) * m];
                    sl.fill(0.0);
                    sl[p] += 1.0;
                    sl[n] -= 1.0;
                }
                Op::BranchFlow(br_id) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let br = &ir.branches[br_id.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[br_id.0 as usize].recip();
                    let v = (volts[f] - volts[g]) * inv_r;
                    if !v.is_finite() {
                        return None;
                    }
                    eval_rv[idx] = v;
                    let sl = &mut eval_rd[idx * m..(idx + 1) * m];
                    sl.fill(0.0);
                    sl[f] += inv_r;
                    sl[g] -= inv_r;
                }
                Op::LoadLocal(lid) => {
                    let lm = &ir.locals[lid.0 as usize];
                    let dm = ir.values[inst.dst?.0 as usize];
                    let di = dm.bank_index as usize;
                    let li = lm.bank_index as usize;
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            eval_rv[di] = loc_rv[li];
                            eval_rd[di * m..(di + 1) * m]
                                .copy_from_slice(&loc_rd[li * m..(li + 1) * m]);
                        }
                        crate::ir::ValueType::Int => eval_ints[di] = loc_ints[li],
                        crate::ir::ValueType::Bool => eval_bools[di] = loc_bools[li],
                    }
                }
                Op::StoreLocal { local, value } => {
                    let lm = &ir.locals[local.0 as usize];
                    let li = lm.bank_index as usize;
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            let v = read_r(value, eval_rv, eval_rd, scratch_a);
                            loc_rv[li] = v;
                            loc_rd[li * m..(li + 1) * m].copy_from_slice(scratch_a);
                        }
                        crate::ir::ValueType::Int => loc_ints[li] = read_i(value, eval_ints),
                        crate::ir::ValueType::Bool => loc_bools[li] = read_b(value, eval_bools),
                    }
                }
                Op::IntToReal(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = read_i(v, eval_ints) as f64;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::RealToInt(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let r = read_r(v, eval_rv, eval_rd, scratch_a);
                    if !r.is_finite() {
                        return None;
                    }
                    eval_ints[idx] = r as i64;
                }
                Op::ToBool(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let vm = ir.values[v.0 as usize];
                    let b = match vm.ty {
                        crate::ir::ValueType::Real => read_r(v, eval_rv, eval_rd, scratch_a) != 0.0,
                        crate::ir::ValueType::Int => read_i(v, eval_ints) != 0,
                        crate::ir::ValueType::Bool => read_b(v, eval_bools),
                    };
                    eval_bools[idx] = b;
                }
                Op::BoolToInt(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] = i64::from(read_b(v, eval_bools));
                }
                Op::BoolToReal(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = f64::from(u8::from(read_b(v, eval_bools)));
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::UnaryReal(uop, a) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let xv = read_r(a, eval_rv, eval_rd, scratch_a);
                    let rv = eval_unary_slab(uop, xv, scratch_a, scratch_out)?;
                    eval_rv[idx] = rv;
                    eval_rd[idx * m..(idx + 1) * m].copy_from_slice(scratch_out);
                }
                Op::BinaryReal(bop, a, b) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let xv = read_r(a, eval_rv, eval_rd, scratch_a);
                    let yv = read_r(b, eval_rv, eval_rd, scratch_b);
                    let rv = eval_binary_slab(bop, xv, scratch_a, yv, scratch_b, scratch_out)?;
                    eval_rv[idx] = rv;
                    eval_rd[idx * m..(idx + 1) * m].copy_from_slice(scratch_out);
                }
                Op::UnaryInt(uop, a) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] = unary_integer(uop, read_i(a, eval_ints));
                }
                Op::BinaryInt(bop, a, b) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] =
                        binary_integer(bop, read_i(a, eval_ints), read_i(b, eval_ints))?;
                }
                Op::CmpReal(cop, a, b) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let x = read_r(a, eval_rv, eval_rd, scratch_a);
                    let y = read_r(b, eval_rv, eval_rd, scratch_b);
                    if x.is_nan() || y.is_nan() {
                        return None;
                    }
                    eval_bools[idx] = compare_real(cop, x, y);
                }
                Op::CmpInt(cop, a, b) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] =
                        compare_integer(cop, read_i(a, eval_ints), read_i(b, eval_ints));
                }
                Op::BoolNot(a) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] = !read_b(a, eval_bools);
                }
                Op::IfFalseJump { cond, target } => {
                    if !read_b(cond, eval_bools) {
                        pc = target as usize;
                    }
                }
                Op::Jump { target } => pc = target as usize,
                Op::LoopBegin { max_iters } => loop_stack.push(max_iters),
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
                    let v = read_r(value, eval_rv, eval_rd, scratch_a);
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    node_i_v[p] += v;
                    node_i_v[n] -= v;
                    for c in 0..m {
                        node_i_d[p * m + c] += scratch_a[c];
                        node_i_d[n * m + c] -= scratch_a[c];
                    }
                }
                Op::ContributeCharge { pos, neg, value } => {
                    let v = read_r(value, eval_rv, eval_rd, scratch_a);
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    node_q_v[p] += v;
                    node_q_v[n] -= v;
                    for c in 0..m {
                        node_q_d[p * m + c] += scratch_a[c];
                        node_q_d[n * m + c] -= scratch_a[c];
                    }
                }
                Op::ContributeVoltage { branch, value } => {
                    let br = &ir.branches[branch.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[branch.0 as usize].recip();
                    let v = read_r(value, eval_rv, eval_rd, scratch_a) * inv_r;
                    node_i_v[f] += v;
                    node_i_v[g] -= v;
                    for c in 0..m {
                        let d = scratch_a[c] * inv_r;
                        node_i_d[f * m + c] += d;
                        node_i_d[g * m + c] -= d;
                    }
                }
                Op::ContributeFlux { branch, value } => {
                    let br = &ir.branches[branch.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[branch.0 as usize].recip();
                    let v = read_r(value, eval_rv, eval_rd, scratch_a) * inv_r;
                    node_q_v[f] += v;
                    node_q_v[g] -= v;
                    for c in 0..m {
                        let d = scratch_a[c] * inv_r;
                        node_q_d[f * m + c] += d;
                        node_q_d[g * m + c] -= d;
                    }
                }
                Op::ScaleNoise { .. } | Op::EmitWhiteNoise { .. } | Op::EmitFlickerNoise { .. } => {
                }
            }
        }
        out.is_finite().then_some(())
    }
}
