//! Independent sources over time.
use crate::{
    Circuit, Element,
    analysis::mna::System,
    netlist::waveform::{Defaults, Piece, Waveform},
};

/// Part of the interval between two instants of the grid below which they are one.
pub(super) const SAME: f64 = 1e-9;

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
            let change = next.at(begin) - piece.at(begin);
            // A steep edge takes the rounding of the time into its value.
            let steepest = piece.slope(begin).abs().max(next.slope(begin).abs());
            let rounding = 8. * f64::EPSILON * begin * steepest;
            jump |= change.abs() > SAME * piece.size().max(next.size()) + rounding;
            *piece = next;
        }
        jump
    }
}

/// Right-hand side of the equations: the sources in the units of their rows.
pub(super) struct Drive {
    constant: Vec<f64>,
    /// Slot of the waveform, with the rows it enters and its weight there.
    moving: Vec<(usize, [(usize, f64); 2])>,
}

impl Drive {
    pub fn new(circuit: &Circuit, system: &System) -> Self {
        let nodes = system.node_count();
        let mut drive = Self {
            constant: vec![0.; nodes - 1 + system.sources.len()],
            moving: Vec::new(),
        };
        let mut branches = (nodes - 1..).zip(&system.sources).peekable();
        for (index, part) in circuit.parts.iter().enumerate() {
            let branch = branches.next_if(|(_, source)| source.part == index);
            let (value, rows) = match part.element {
                Element::Voltage { volts } => {
                    let row = branch.map_or(0, |(row, _)| row);
                    (volts.into_base(), [(row, 1.), (row, 0.)])
                }
                Element::Current { amperes } => {
                    // The reference has no row. Its weight is zero.
                    let row = |node: usize, sign: f64| match node.checked_sub(1) {
                        Some(row) => (row, sign / system.unit(node)),
                        None => (0, 0.),
                    };
                    let rows = [row(part.positive, -1.), row(part.negative, 1.)];
                    (amperes.into_base(), rows)
                }
                _ => continue,
            };
            match part.waveform {
                Some(slot) => drive.moving.push((slot, rows)),
                None => {
                    for (row, weight) in rows {
                        drive.constant[row] += weight * value;
                    }
                }
            }
        }
        drive
    }

    /// Set `out` to the constant sources and the given values of the others.
    pub fn values(&self, out: &mut [f64], value: impl Fn(usize) -> f64) {
        out.copy_from_slice(&self.constant);
        self.add(out, value);
    }

    /// Set `out` to the rates of change, which are zero for constant sources.
    pub fn rates(&self, out: &mut [f64], rate: impl Fn(usize) -> f64) {
        out.fill(0.);
        self.add(out, rate);
    }

    fn add(&self, out: &mut [f64], value: impl Fn(usize) -> f64) {
        for &(slot, rows) in &self.moving {
            let value = value(slot);
            for (row, weight) in rows {
                out[row] += weight * value;
            }
        }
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
