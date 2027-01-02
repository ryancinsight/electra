use super::*;
use std::cell::RefCell;
use workspace::{Registers, Scratch, bytes, reset, reuse};

#[derive(Default)]
struct Spectrum {
    registers: Registers<f64>,
    white_acc: Vec<f64>,
    flicker_acc: Vec<f64>,
    flicker_exp: Vec<f64>,
    emitted: Vec<bool>,
}
impl Scratch for Spectrum {
    const BUDGET: usize = Registers::<f64>::BUDGET;
    fn capacity_bytes(&self) -> usize {
        self.registers.capacity_bytes()
            + bytes(&self.white_acc)
            + bytes(&self.flicker_acc)
            + bytes(&self.flicker_exp)
            + bytes(&self.emitted)
    }
}
thread_local! {static SPECTRUM: RefCell<Spectrum>=RefCell::default();}

impl VaInstance {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn eval_noise_with_init(
        &self,
        volts: &[f64],
        temperature_k: f64,
        init_reals: &[f64],
        init_ints: &[i64],
        init_bools: &[bool],
        init_local_reals: &[f64],
        init_local_ints: &[i64],
        init_local_bools: &[bool],
        branch_r_ref: &[f64],
    ) -> Option<Vec<VaNoiseSample>> {
        let ir = &self.ir;
        let m = ir.total_nodes();
        if volts.len() != m || !volts.iter().all(|v| v.is_finite()) {
            return None;
        }
        if ir.noise_decls.is_empty() {
            return Some(Vec::new());
        }

        reuse(&SPECTRUM, |work| {
            let Spectrum {
                registers,
                white_acc,
                flicker_acc,
                flicker_exp,
                emitted,
            } = work;
            registers.prepare(
                ir.eval_bank_counts,
                init_local_reals,
                init_local_ints,
                init_local_bools,
                std::convert::identity,
            )?;
            let Registers {
                eval_reals,
                eval_ints,
                eval_bools,
                local_reals,
                local_ints,
                local_bools,
                loop_stack,
            } = registers;
            let count = ir.noise_decls.len();
            reset(white_acc, count, 0.)?;
            reset(flicker_acc, count, 0.)?;
            reset(flicker_exp, count, 1.)?;
            reset(emitted, count, false)?;
            let read_r = |id: ValueId, eval_reals: &[f64]| -> f64 {
                let meta = ir.values[id.0 as usize];
                match meta.bias {
                    BiasClass::Init => init_reals[meta.bank_index as usize],
                    BiasClass::Bias => eval_reals[meta.bank_index as usize],
                }
            };
            let read_i = |id: ValueId, eval_ints: &[i64]| -> i64 {
                let meta = ir.values[id.0 as usize];
                match meta.bias {
                    BiasClass::Init => init_ints[meta.bank_index as usize],
                    BiasClass::Bias => eval_ints[meta.bank_index as usize],
                }
            };
            let read_b = |id: ValueId, eval_bools: &[bool]| -> bool {
                let meta = ir.values[id.0 as usize];
                match meta.bias {
                    BiasClass::Init => init_bools[meta.bank_index as usize],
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
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                    }
                    Op::ConstInt(v) => {
                        eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                    }
                    Op::ConstBool(v) => {
                        eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                    }
                    Op::ParamReal(pid) => {
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            self.param_reals[pid.0 as usize];
                    }
                    Op::ParamInt(pid) => {
                        eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            self.param_ints[pid.0 as usize];
                    }
                    Op::ParamGiven(pid) => {
                        eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            self.param_given[pid.0 as usize];
                    }
                    Op::Temperature => {
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            temperature_k;
                    }
                    Op::Vt => {
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            K_B * temperature_k / Q_E;
                    }
                    Op::VtAt(t) => {
                        let v = K_B * read_r(t, eval_reals) / Q_E;
                        if !v.is_finite() {
                            return None;
                        }
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                    }
                    Op::Mfactor => {
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            self.mfactor;
                    }
                    Op::Abstime => return None,
                    Op::IsNoiseEval => {
                        eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] = true;
                    }
                    Op::Analysis(mask)
                        if mask & crate::analysis::analysis_flag::NOISE != 0
                            && crate::analysis::current_analysis()
                                == crate::analysis::AnalysisKind::Unspecified =>
                    {
                        // Standalone noise evaluation is the noise analysis.
                        eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] = true;
                    }
                    Op::Analysis(mask) => {
                        eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            crate::analysis::AnalysisKind::Noise.matches(mask);
                    }
                    Op::NodeDiff { pos, neg } => {
                        let v = volts[pos.0 as usize] - volts[neg.0 as usize];
                        if !v.is_finite() {
                            return None;
                        }
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                    }
                    Op::BranchFlow(br_id) => {
                        let br = &ir.branches[br_id.0 as usize];
                        let f = br.flow_node?.0 as usize;
                        let g = ir.ground_node()?.0 as usize;
                        let inv_r = branch_r_ref[br_id.0 as usize].recip();
                        let v = (volts[f] - volts[g]) * inv_r;
                        if !v.is_finite() {
                            return None;
                        }
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                    }
                    Op::LoadLocal(lid) => {
                        let lm = &ir.locals[lid.0 as usize];
                        let dm = ir.values[inst.dst?.0 as usize];
                        match lm.ty {
                            crate::ir::ValueType::Real => {
                                eval_reals[dm.bank_index as usize] =
                                    local_reals[lm.bank_index as usize];
                            }
                            crate::ir::ValueType::Int => {
                                eval_ints[dm.bank_index as usize] =
                                    local_ints[lm.bank_index as usize];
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
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            read_i(v, eval_ints) as f64;
                    }
                    Op::RealToInt(v) => {
                        let r = read_r(v, eval_reals);
                        if !r.is_finite() {
                            return None;
                        }
                        eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] = r as i64;
                    }
                    Op::ToBool(v) => {
                        let vm = ir.values[v.0 as usize];
                        let b = match vm.ty {
                            crate::ir::ValueType::Real => read_r(v, eval_reals) != 0.0,
                            crate::ir::ValueType::Int => read_i(v, eval_ints) != 0,
                            crate::ir::ValueType::Bool => read_b(v, eval_bools),
                        };
                        eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] = b;
                    }
                    Op::BoolToInt(v) => {
                        eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            i64::from(read_b(v, eval_bools));
                    }
                    Op::BoolToReal(v) => {
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            f64::from(u8::from(read_b(v, eval_bools)));
                    }
                    Op::UnaryReal(uop, a) => {
                        let res = unary_real(uop, read_r(a, eval_reals))?;
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = res;
                    }
                    Op::BinaryReal(bop, a, b) => {
                        let res = binary_real(bop, read_r(a, eval_reals), read_r(b, eval_reals))?;
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = res;
                    }
                    Op::UnaryInt(uop, a) => {
                        eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            unary_integer(uop, read_i(a, eval_ints));
                    }
                    Op::BinaryInt(bop, a, b) => {
                        let res = binary_integer(bop, read_i(a, eval_ints), read_i(b, eval_ints))?;
                        eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] = res;
                    }
                    Op::CmpReal(cop, a, b) => {
                        let x = read_r(a, eval_reals);
                        let y = read_r(b, eval_reals);
                        if x.is_nan() || y.is_nan() {
                            return None;
                        }
                        eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            compare_real(cop, x, y);
                    }
                    Op::CmpInt(cop, a, b) => {
                        eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            compare_integer(cop, read_i(a, eval_ints), read_i(b, eval_ints));
                    }
                    Op::BoolNot(a) => {
                        eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                            !read_b(a, eval_bools);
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
                    Op::ContributeCurrent { .. }
                    | Op::ContributeCharge { .. }
                    | Op::ContributeVoltage { .. }
                    | Op::ContributeFlux { .. } => {}
                    Op::ScaleNoise { psd, gain, divide } => {
                        let raw = read_r(psd, eval_reals);
                        let factor = read_r(gain, eval_reals);
                        if !raw.is_finite() || raw < 0. || !factor.is_finite() {
                            return None;
                        }
                        // Both factors move in the same direction. Squaring the
                        // gain first could overflow even if the result fits.
                        let scaled = if divide {
                            raw / factor / factor
                        } else {
                            raw * factor * factor
                        };
                        if !scaled.is_finite() {
                            return None;
                        }
                        eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = scaled;
                    }
                    Op::EmitWhiteNoise { noise, psd } => {
                        let idx = noise.0 as usize;
                        let raw = read_r(psd, eval_reals);
                        if !raw.is_finite() || raw < 0. {
                            return None;
                        }
                        let decl = &ir.noise_decls[idx];
                        let scaled = match decl.flow_branch {
                            Some(br) => {
                                let r_ref = branch_r_ref[br.0 as usize];
                                raw / r_ref / r_ref
                            }
                            None => raw,
                        };
                        if !scaled.is_finite() {
                            return None;
                        }
                        white_acc[idx] += scaled;
                        if !white_acc[idx].is_finite() {
                            return None;
                        }
                        emitted[idx] = true;
                    }
                    Op::EmitFlickerNoise {
                        noise,
                        psd_1hz,
                        exp,
                    } => {
                        let idx = noise.0 as usize;
                        let raw = read_r(psd_1hz, eval_reals);
                        let ef = read_r(exp, eval_reals);
                        if !raw.is_finite() || raw < 0. || !ef.is_finite() || ef <= 0. {
                            return None;
                        }
                        let decl = &ir.noise_decls[idx];
                        let scaled = match decl.flow_branch {
                            Some(br) => {
                                let r_ref = branch_r_ref[br.0 as usize];
                                raw / r_ref / r_ref
                            }
                            None => raw,
                        };
                        if !scaled.is_finite() {
                            return None;
                        }
                        if scaled > 0. {
                            if flicker_acc[idx] > 0. && flicker_exp[idx] != ef {
                                return None;
                            }
                            flicker_acc[idx] += scaled;
                            if !flicker_acc[idx].is_finite() {
                                return None;
                            }
                            flicker_exp[idx] = ef;
                        }
                        emitted[idx] = true;
                    }
                }
            }

            let mut samples = Vec::with_capacity(ir.noise_decls.len());
            for (idx, decl) in ir.noise_decls.iter().enumerate() {
                if !emitted[idx] {
                    continue;
                }
                samples.push(VaNoiseSample {
                    id: decl.id,
                    label: decl.label.clone(),
                    terminals: [decl.terminals[0].0 as usize, decl.terminals[1].0 as usize],
                    white_psd: white_acc[idx],
                    flicker_psd_1hz: flicker_acc[idx],
                    flicker_exp: flicker_exp[idx],
                });
            }
            Some(samples)
        })
    }
}
