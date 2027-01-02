use super::*;

pub(super) struct InitState {
    pub(super) reals: Vec<f64>,
    pub(super) ints: Vec<i64>,
    pub(super) bools: Vec<bool>,
    pub(super) local_reals: Vec<f64>,
    pub(super) local_ints: Vec<i64>,
    pub(super) local_bools: Vec<bool>,
}

pub(super) fn run_init_insts(
    ir: &VaModuleIr,
    temperature_k: f64,
    mfactor: f64,
    param_reals: &[f64],
    param_ints: &[i64],
    param_given: &[bool],
) -> Result<InitState> {
    let mut reals = vec![0.0; ir.init_bank_counts[0]];
    let mut ints = vec![0i64; ir.init_bank_counts[1]];
    let mut bools = vec![false; ir.init_bank_counts[2]];
    let mut local_reals = vec![0.0; ir.local_bank_counts[0]];
    let mut local_ints = vec![0i64; ir.local_bank_counts[1]];
    let mut local_bools = vec![false; ir.local_bank_counts[2]];

    let read_r = |id: ValueId, reals: &[f64]| -> f64 {
        let meta = ir.values[id.0 as usize];
        reals[meta.bank_index as usize]
    };
    let read_i = |id: ValueId, ints: &[i64]| -> i64 {
        let meta = ir.values[id.0 as usize];
        ints[meta.bank_index as usize]
    };
    let read_b = |id: ValueId, bools: &[bool]| -> bool {
        let meta = ir.values[id.0 as usize];
        bools[meta.bank_index as usize]
    };

    for inst in &ir.init_insts {
        let fail = |msg: &str| Diagnostic::new(DiagnosticKind::Semantic, inst.span, msg);
        match inst.op {
            Op::ConstReal(v) => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = v;
            }
            Op::ConstInt(v) => {
                let dst = inst.dst.expect("dst");
                ints[ir.values[dst.0 as usize].bank_index as usize] = v;
            }
            Op::ConstBool(v) => {
                let dst = inst.dst.expect("dst");
                bools[ir.values[dst.0 as usize].bank_index as usize] = v;
            }
            Op::ParamReal(pid) => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = param_reals[pid.0 as usize];
            }
            Op::ParamInt(pid) => {
                let dst = inst.dst.expect("dst");
                ints[ir.values[dst.0 as usize].bank_index as usize] = param_ints[pid.0 as usize];
            }
            Op::ParamGiven(pid) => {
                let dst = inst.dst.expect("dst");
                bools[ir.values[dst.0 as usize].bank_index as usize] = param_given[pid.0 as usize];
            }
            Op::Temperature => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = temperature_k;
            }
            Op::Vt => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = K_B * temperature_k / Q_E;
            }
            Op::VtAt(t) => {
                let dst = inst.dst.expect("dst");
                let tv = read_r(t, &reals);
                let v = K_B * tv / Q_E;
                if !v.is_finite() {
                    return Err(fail("non-finite `$vt(T)` during module initialization"));
                }
                reals[ir.values[dst.0 as usize].bank_index as usize] = v;
            }
            Op::Mfactor => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = mfactor;
            }
            Op::LoadLocal(lid) => {
                let dst = inst.dst.expect("dst");
                let lm = &ir.locals[lid.0 as usize];
                let dm = ir.values[dst.0 as usize];
                match lm.ty {
                    crate::ir::ValueType::Real => {
                        reals[dm.bank_index as usize] = local_reals[lm.bank_index as usize];
                    }
                    crate::ir::ValueType::Int => {
                        ints[dm.bank_index as usize] = local_ints[lm.bank_index as usize];
                    }
                    crate::ir::ValueType::Bool => {
                        bools[dm.bank_index as usize] = local_bools[lm.bank_index as usize];
                    }
                }
            }
            Op::StoreLocal { local, value } => {
                let lm = &ir.locals[local.0 as usize];
                match lm.ty {
                    crate::ir::ValueType::Real => {
                        local_reals[lm.bank_index as usize] = read_r(value, &reals);
                    }
                    crate::ir::ValueType::Int => {
                        local_ints[lm.bank_index as usize] = read_i(value, &ints);
                    }
                    crate::ir::ValueType::Bool => {
                        local_bools[lm.bank_index as usize] = read_b(value, &bools);
                    }
                }
            }
            Op::IntToReal(v) => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = read_i(v, &ints) as f64;
            }
            Op::RealToInt(v) => {
                let dst = inst.dst.expect("dst");
                let r = read_r(v, &reals);
                if !r.is_finite() {
                    return Err(fail("non-finite real-to-int conversion during init"));
                }
                ints[ir.values[dst.0 as usize].bank_index as usize] = real_to_int(r)
                    .ok_or_else(|| fail("real-to-int conversion out of range during init"))?;
            }
            Op::ToBool(v) => {
                let dst = inst.dst.expect("dst");
                let vm = ir.values[v.0 as usize];
                let b = match vm.ty {
                    crate::ir::ValueType::Real => reals[vm.bank_index as usize] != 0.0,
                    crate::ir::ValueType::Int => ints[vm.bank_index as usize] != 0,
                    crate::ir::ValueType::Bool => bools[vm.bank_index as usize],
                };
                bools[ir.values[dst.0 as usize].bank_index as usize] = b;
            }
            Op::BoolToInt(v) => {
                let dst = inst.dst.expect("dst");
                ints[ir.values[dst.0 as usize].bank_index as usize] = i64::from(read_b(v, &bools));
            }
            Op::BoolToReal(v) => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] =
                    f64::from(u8::from(read_b(v, &bools)));
            }
            Op::UnaryReal(uop, a) => {
                let dst = inst.dst.expect("dst");
                let x = read_r(a, &reals);
                let out = unary_real(uop, x)
                    .ok_or_else(|| fail("domain error in init real unary expression"))?;
                reals[ir.values[dst.0 as usize].bank_index as usize] = out;
            }
            Op::BinaryReal(bop, a, b) => {
                let dst = inst.dst.expect("dst");
                let x = read_r(a, &reals);
                let y = read_r(b, &reals);
                let out = binary_real(bop, x, y)
                    .ok_or_else(|| fail("domain error in init real binary expression"))?;
                reals[ir.values[dst.0 as usize].bank_index as usize] = out;
            }
            Op::UnaryInt(uop, a) => {
                let dst = inst.dst.expect("dst");
                let x = read_i(a, &ints);
                let out = unary_integer(uop, x);
                ints[ir.values[dst.0 as usize].bank_index as usize] = out;
            }
            Op::BinaryInt(bop, a, b) => {
                let dst = inst.dst.expect("dst");
                let x = read_i(a, &ints);
                let y = read_i(b, &ints);
                let out = binary_integer(bop, x, y)
                    .ok_or_else(|| fail("integer division/modulo by zero during init"))?;
                ints[ir.values[dst.0 as usize].bank_index as usize] = out;
            }
            Op::CmpReal(cop, a, b) => {
                let dst = inst.dst.expect("dst");
                let x = read_r(a, &reals);
                let y = read_r(b, &reals);
                bools[ir.values[dst.0 as usize].bank_index as usize] = compare_real(cop, x, y);
            }
            Op::CmpInt(cop, a, b) => {
                let dst = inst.dst.expect("dst");
                let x = read_i(a, &ints);
                let y = read_i(b, &ints);
                bools[ir.values[dst.0 as usize].bank_index as usize] = compare_integer(cop, x, y);
            }
            Op::BoolNot(a) => {
                let dst = inst.dst.expect("dst");
                bools[ir.values[dst.0 as usize].bank_index as usize] = !read_b(a, &bools);
            }
            _ => {
                return Err(fail("unsupported bias-dependent operation in init_insts"));
            }
        }
    }

    Ok(InitState {
        reals,
        ints,
        bools,
        local_reals,
        local_ints,
        local_bools,
    })
}
