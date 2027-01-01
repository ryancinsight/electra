//! Private, bounded scratch. Only capacity survives a call logically. Each
//! evaluator restores every initial value before reading its first instruction.
use super::{Dual, VaInstance};
use std::{cell::RefCell, thread::LocalKey};

pub(super) struct Registers<T> {
    pub eval_reals: Vec<T>,
    pub eval_ints: Vec<i64>,
    pub eval_bools: Vec<bool>,
    pub local_reals: Vec<T>,
    pub local_ints: Vec<i64>,
    pub local_bools: Vec<bool>,
    pub loop_stack: Vec<u32>,
}
impl<T> Default for Registers<T> {
    fn default() -> Self {
        Self {
            eval_reals: Vec::new(),
            eval_ints: Vec::new(),
            eval_bools: Vec::new(),
            local_reals: Vec::new(),
            local_ints: Vec::new(),
            local_bools: Vec::new(),
            loop_stack: Vec::new(),
        }
    }
}

pub(super) fn reset<T: Copy>(v: &mut Vec<T>, len: usize, zero: T) -> Option<()> {
    v.clear();
    v.try_reserve_exact(len).ok()?;
    v.resize(len, zero);
    Some(())
}
fn copy<T: Copy>(dst: &mut Vec<T>, src: &[T]) -> Option<()> {
    dst.clear();
    dst.try_reserve_exact(src.len()).ok()?;
    dst.extend_from_slice(src);
    Some(())
}
pub(super) fn bytes<T>(v: &Vec<T>) -> usize {
    v.capacity() * size_of::<T>()
}
impl<T: Copy> Registers<T> {
    pub fn prepare(
        &mut self,
        counts: [usize; 3],
        reals: &[f64],
        ints: &[i64],
        bools: &[bool],
        make: impl Fn(f64) -> T,
    ) -> Option<()> {
        reset(&mut self.eval_reals, counts[0], make(0.))?;
        reset(&mut self.eval_ints, counts[1], 0)?;
        reset(&mut self.eval_bools, counts[2], false)?;
        self.local_reals.clear();
        self.local_reals.try_reserve_exact(reals.len()).ok()?;
        self.local_reals.extend(reals.iter().copied().map(make));
        copy(&mut self.local_ints, ints)?;
        copy(&mut self.local_bools, bools)?;
        self.loop_stack.clear();
        Some(())
    }
}
pub(super) trait Scratch: Default {
    const BUDGET: usize;
    fn capacity_bytes(&self) -> usize;
}
impl<T> Scratch for Registers<T> {
    // Eight specializations share a 1 MiB per-thread retention allowance.
    const BUDGET: usize = 1024 * 1024 / 8;
    fn capacity_bytes(&self) -> usize {
        bytes(&self.eval_reals)
            + bytes(&self.eval_ints)
            + bytes(&self.eval_bools)
            + bytes(&self.local_reals)
            + bytes(&self.local_ints)
            + bytes(&self.local_bools)
            + bytes(&self.loop_stack)
    }
}
#[derive(Default)]
pub(super) struct Slab {
    pub registers: Registers<f64>,
    pub eval_rd: Vec<f64>,
    pub loc_rd: Vec<f64>,
    pub scratch_a: Vec<f64>,
    pub scratch_b: Vec<f64>,
    pub scratch_out: Vec<f64>,
}
impl Scratch for Slab {
    const BUDGET: usize = 1024 * 1024;
    fn capacity_bytes(&self) -> usize {
        self.registers.capacity_bytes()
            + bytes(&self.eval_rd)
            + bytes(&self.loc_rd)
            + bytes(&self.scratch_a)
            + bytes(&self.scratch_b)
            + bytes(&self.scratch_out)
    }
}
impl Slab {
    pub fn prepare(&mut self, instance: &VaInstance, m: usize) -> Option<()> {
        let ir = &instance.ir;
        self.registers.prepare(
            ir.eval_bank_counts,
            &instance.init_local_reals,
            &instance.init_local_ints,
            &instance.init_local_bools,
            std::convert::identity,
        )?;
        reset(
            &mut self.eval_rd,
            ir.eval_bank_counts[0].checked_mul(m)?,
            0.,
        )?;
        reset(
            &mut self.loc_rd,
            ir.local_bank_counts[0].checked_mul(m)?,
            0.,
        )?;
        reset(&mut self.scratch_a, m, 0.)?;
        reset(&mut self.scratch_b, m, 0.)?;
        reset(&mut self.scratch_out, m, 0.)
    }
}

pub(super) fn reuse<W: Scratch, R>(
    slot: &'static LocalKey<RefCell<W>>,
    mut run: impl FnMut(&mut W) -> R,
) -> R {
    slot.try_with(|cell| {
        let Ok(mut w) = cell.try_borrow_mut() else {
            return run(&mut W::default());
        };
        let result = run(&mut w);
        if w.capacity_bytes() > W::BUDGET {
            *w = W::default();
        }
        result
    })
    .unwrap_or_else(|_| run(&mut W::default()))
}
thread_local! {
    pub(super) static DYNAMIC:RefCell<Slab>=RefCell::default();
    pub(super) static TWO:RefCell<Registers<Dual<2>>>=RefCell::default();
    pub(super) static THREE:RefCell<Registers<Dual<3>>>=RefCell::default();
    pub(super) static FOUR:RefCell<Registers<Dual<4>>>=RefCell::default();
    pub(super) static FIVE:RefCell<Registers<Dual<5>>>=RefCell::default();
    pub(super) static SIX:RefCell<Registers<Dual<6>>>=RefCell::default();
    pub(super) static EIGHT:RefCell<Registers<Dual<8>>>=RefCell::default();
    pub(super) static TWELVE:RefCell<Registers<Dual<12>>>=RefCell::default();
    pub(super) static SIXTEEN:RefCell<Registers<Dual<16>>>=RefCell::default();
}
