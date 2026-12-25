//! Independent sources over time.
use crate::{
    Circuit,
    netlist::waveform::{Defaults, Piece, Waveform},
};

/// Relative difference of a value that is no jump.
const SAME: f64 = 1e-9;

/// Smooth intervals of all waveforms of a circuit, one after the other.
pub(super) struct Intervals<'c> {
    waveforms: &'c [Waveform],
    defaults: Defaults,
    /// Corners closer than this count as one.
    pub tolerance: f64,
    pub pieces: Vec<Piece>,
    /// End of the present interval. It begins at zero, before any step of a source there.
    pub end: f64,
}

impl<'c> Intervals<'c> {
    pub fn new(waveforms: &'c [Waveform], defaults: Defaults, tolerance: f64) -> Self {
        let start = |waveform: &Waveform| Piece::Constant(waveform.start(defaults));
        Self {
            waveforms,
            defaults,
            tolerance,
            pieces: waveforms.iter().map(start).collect(),
            end: 0.,
        }
    }

    /// Go on to the next interval, and tell whether a source jumps where it begins.
    pub fn enter(&mut self) -> bool {
        let begin = self.end;
        let corners = self.waveforms.iter();
        self.end = corners
            .map(|waveform| waveform.corner(begin + self.tolerance, self.defaults))
            .fold(f64::INFINITY, f64::min);
        // The middle tells the piece without regard to the rounding of its ends.
        let inside = if self.end.is_finite() {
            begin + 0.5 * (self.end - begin)
        } else {
            2. * begin + 1.
        };
        let mut jump = false;
        for (piece, waveform) in self.pieces.iter_mut().zip(self.waveforms) {
            let next = waveform.piece(inside, false, self.defaults);
            let (old, new) = (piece.at(begin), next.at(begin));
            jump |= (new - old).abs() > SAME * old.abs().max(new.abs());
            *piece = next;
        }
        jump
    }
}

/// Corners of the waveforms inside `(0, stop)` in order, and whether a source jumps there.
pub(crate) fn collect_breakpoints(
    circuit: &Circuit,
    stop: f64,
    defaults: Defaults,
    tol: f64,
) -> Vec<(f64, bool)> {
    let mut intervals = Intervals::new(&circuit.waveforms, defaults, tol);
    let mut list = Vec::new();
    intervals.enter();
    while intervals.end < stop - tol {
        let corner = intervals.end;
        list.push((corner, intervals.enter()));
    }
    list
}
