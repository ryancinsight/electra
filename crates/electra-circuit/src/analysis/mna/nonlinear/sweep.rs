//! Transfer curves from one solution to the next.
use super::solve::Session;
use super::{NewtonOptions, NonlinearCircuit, NonlinearError, NonlinearPoint};
use crate::analysis::{mna::sweep::Cursor, sweep::SweepPlan};
use crate::semiconductor::{DiodeModel, PowerMosfet};
use crate::{MnaError, SourceValue, SweepError, SweepRange};

/// One point of a nonlinear transfer curve.
pub struct NonlinearSample<'p, 'c> {
    /// Excitation applied at this point.
    pub excitation: SourceValue,
    /// Checked result, valid until the next call.
    pub result: &'p NonlinearPoint<'c>,
}

/// Streaming transfer curve. Each point starts from the solution of the last one and takes
/// its pivot order and buffers.
pub struct NonlinearSweep<'c, 'm> {
    session: Session<'c, 'm, &'m DiodeModel, &'m PowerMosfet>,
    cursor: Cursor,
    name: &'c str,
}

impl<'m> NonlinearCircuit<'m> {
    /// Sweep the source of the `.dc` card of the deck.
    pub fn dc_sweep(
        &self,
        options: NewtonOptions,
    ) -> Result<NonlinearSweep<'_, 'm>, NonlinearError> {
        let missing = MnaError::Sweep(SweepError::MissingDirective);
        self.sweep(self.net.circuit.sweep.ok_or(missing)?, options)
    }

    /// Sweep a named independent source over a typed range.
    pub fn sweep_source(
        &self,
        name: &str,
        range: SweepRange,
        options: NewtonOptions,
    ) -> Result<NonlinearSweep<'_, 'm>, NonlinearError> {
        let plan = self
            .net
            .circuit
            .plan(name, range)
            .map_err(MnaError::Sweep)?;
        self.sweep(plan, options)
    }

    fn sweep(
        &self,
        plan: SweepPlan,
        options: NewtonOptions,
    ) -> Result<NonlinearSweep<'_, 'm>, NonlinearError> {
        Ok(NonlinearSweep {
            session: Session::new(&self.net, options, Some(plan.source))?,
            name: self.net.circuit.part_names.get(plan.source),
            cursor: Cursor::new(plan),
        })
    }
}

impl<'c> NonlinearSweep<'c, '_> {
    /// Original name of the source being swept.
    pub fn source_name(&self) -> &'c str {
        self.name
    }

    /// Solve one point. The end of the range and an error both end the stream.
    pub fn next_point(&mut self) -> Result<Option<NonlinearSample<'_, 'c>>, NonlinearError> {
        let mut failure = None;
        let excitation = self.cursor.advance(|source, value| {
            self.session.run(Some((source, value))).map_err(|error| {
                failure = Some(NonlinearError::Point(value, Box::new(error)));
                // The cursor only needs to know that the stream has ended.
                MnaError::Arithmetic
            })
        });
        if let Some(error) = failure {
            return Err(error);
        }
        Ok(excitation?.map(|excitation| NonlinearSample {
            excitation,
            result: &self.session.point,
        }))
    }
}
