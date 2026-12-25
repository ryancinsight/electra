//! Sparse LU factorization for the transient solver's constant systems,
//! factored once per step size and reused across all timesteps.

use super::solve::TranError;
use crate::analysis::mna::direct::sparse::{Pattern, Replay};

/// Sparse LU factorization reusing symbolic ordering and fill pattern across steps.
pub(super) struct Lu {
    replay: Option<Replay>,
}

impl Lu {
    pub(super) fn factor(order: usize, pattern: &Pattern) -> Result<Self, TranError> {
        if order == 0 {
            return Ok(Self { replay: None });
        }
        let replay = Replay::new(pattern).map_err(|_| TranError::Singular)?;
        Ok(Self {
            replay: Some(replay),
        })
    }

    pub(super) fn refresh_or_refactor(&mut self, pattern: &Pattern) -> Result<(), TranError> {
        let Some(replay) = &mut self.replay else {
            return Ok(());
        };
        if !replay.refresh(pattern) {
            *replay = Replay::new(pattern).map_err(|_| TranError::Singular)?;
        }
        Ok(())
    }

    pub(super) fn solve_into(&mut self, rhs: &[f64], x: &mut [f64]) {
        if let Some(replay) = &mut self.replay {
            replay.solve(rhs, x);
        }
    }
}
