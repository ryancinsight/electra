//! A single successful voltage-only evaluation can serve both load and charge.
//! A Weak pointer pins the allocation identity against address reuse without
//! retaining the instance's compiled model, parameters or initial values.
use electra_va::{AnalysisKind, VaEvalResult, VaInstance, current_analysis};
use std::{
    cell::RefCell,
    sync::{Arc, Weak},
};

#[derive(Default)]
struct Evaluation {
    owner: Weak<VaInstance>,
    key: Vec<f64>,
    analysis: AnalysisKind,
    out: VaEvalResult,
}
thread_local! {static LAST:RefCell<Evaluation>=RefCell::default();}

impl Evaluation {
    const MAX_VALUES: usize = 1024 * 1024 / size_of::<f64>();
    fn capacity(&self) -> usize {
        self.key.capacity()
            + self.out.currents.capacity()
            + self.out.charges.capacity()
            + self.out.conductance.capacity()
            + self.out.capacitance.capacity()
    }
    fn matches(&self, instance: &Arc<VaInstance>, volts: &[f64]) -> bool {
        std::ptr::eq(self.owner.as_ptr(), Arc::as_ptr(instance))
            && self.analysis == current_analysis()
            && self.key.len() == volts.len()
            && self
                .key
                .iter()
                .zip(volts)
                .all(|(a, b)| a.to_bits() == b.to_bits())
    }
    fn serve(
        &mut self,
        instance: &Arc<VaInstance>,
        volts: &[f64],
        mut copy: impl FnMut(&VaEvalResult) -> Option<()>,
    ) -> Option<()> {
        if self.matches(instance, volts) {
            return copy(&self.out);
        }
        self.owner = Weak::new();
        self.key.clear();
        let result = instance
            .eval_into(volts, &mut self.out)
            .and_then(|()| copy(&self.out));
        if result.is_some()
            && self.capacity() <= Self::MAX_VALUES
            && self.key.try_reserve_exact(volts.len()).is_ok()
        {
            self.key.extend_from_slice(volts);
            self.analysis = current_analysis();
            self.owner = Arc::downgrade(instance);
        }
        if self.capacity() > Self::MAX_VALUES {
            *self = Self::default();
        }
        result
    }
}

fn map_analysis(kind: electra_circuit::semiconductor::AnalysisKind) -> AnalysisKind {
    use electra_circuit::semiconductor::AnalysisKind as C;
    match kind {
        C::Unspecified => AnalysisKind::Unspecified,
        C::Dc => AnalysisKind::Dc,
        C::TranOp => AnalysisKind::TranOp,
        C::Tran => AnalysisKind::Tran,
        C::AcOp => AnalysisKind::AcOp,
        C::Ac => AnalysisKind::Ac,
        C::NoiseOp => AnalysisKind::NoiseOp,
        C::Noise => AnalysisKind::Noise,
    }
}

pub(super) fn enter_circuit_analysis() -> Option<electra_va::AnalysisGuard> {
    let kind = map_analysis(electra_circuit::semiconductor::current_analysis());
    (kind != AnalysisKind::Unspecified).then(|| electra_va::AnalysisGuard::enter(kind))
}

pub(super) fn evaluate(
    instance: &Arc<VaInstance>,
    volts: &[f64],
    mut copy: impl FnMut(&VaEvalResult) -> Option<()>,
) -> Option<()> {
    let _guard = enter_circuit_analysis();
    LAST.try_with(|cell| {
        if let Ok(mut entry) = cell.try_borrow_mut() {
            entry.serve(instance, volts, &mut copy)
        } else {
            copy(&instance.eval(volts)?)
        }
    })
    .unwrap_or_else(|_| copy(&instance.eval(volts)?))
}
