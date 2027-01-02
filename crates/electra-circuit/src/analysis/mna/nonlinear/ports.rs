//! Lines and n-ports in analyses at given frequencies, by the waves that they scatter.
use super::circuit::Open;
use super::nport::TouchstoneNPortSpec;
use super::tline::TransmissionLine;
use super::{MnaError, NonlinearError};
use aequitas::systems::si::quantities::AngularFrequency;
use electra_ac::{Complex64, Frequency, interconnect::TwoPort};

const ZERO: Complex64 = Complex64::new(0., 0.);

/// Lines and n-ports with their places among the unknowns.
#[derive(Clone)]
pub(super) struct Ports {
    pub lines: Vec<PlacedLine>,
    pub ports: Vec<PlacedPorts>,
}

/// A line with two more unknowns, the currents into its ends times its reference impedance.
#[derive(Clone)]
pub(super) struct PlacedLine {
    pub name: String,
    nodes: [usize; 4],
    pub spec: TransmissionLine,
    /// Places of the unknowns and of their equations. Zero is the reference.
    pub branches: [usize; 2],
}

/// An n-port with one more unknown for each port, its current times the root of its reference
/// impedance.
#[derive(Clone)]
pub(super) struct PlacedPorts {
    pub name: String,
    nodes: Vec<[usize; 2]>,
    spec: TouchstoneNPortSpec,
    /// Places of the unknowns and of their equations.
    pub branches: Vec<usize>,
    /// One over the root of each reference impedance.
    scales: Vec<f64>,
}

impl PlacedPorts {
    fn named(&self, error: NonlinearError) -> NonlinearError {
        NonlinearError::Source(format!("{}: {error}", self.name))
    }
}

/// What lines and n-ports scatter at one frequency.
pub(super) struct Scattered {
    pub angular: f64,
    pub lines: Vec<TwoPort>,
    /// Rows of each matrix after each other.
    pub ports: Vec<Vec<Complex64>>,
}

impl Ports {
    /// Give the lines and n-ports of `open` unknowns after those of `units`, which has the unit
    /// of each equation and of each unknown. Calls `stamp` with the coefficients that do not
    /// depend on the frequency, which bring the currents to the nodes.
    pub fn place(
        open: &Open<'_>,
        [rows, columns]: [&mut Vec<f64>; 2],
        mut stamp: impl FnMut(usize, usize, f64),
    ) -> Self {
        let mut next = |[plus, minus]: [usize; 2], scale: f64| {
            let place = columns.len();
            columns.push(scale);
            rows.push(1.);
            for (node, value) in [(plus, scale), (minus, -scale)] {
                if node != 0 {
                    stamp(node, place, value / rows[node]);
                }
            }
            place
        };
        let lines = open.tlines.iter().map(|line| {
            let scale = line.spec.reference_impedance().into_base().recip();
            let [a, b, c, d] = line.nodes;
            PlacedLine {
                name: line.name.clone(),
                nodes: line.nodes,
                spec: line.spec,
                branches: [[a, b], [c, d]].map(|ends| next(ends, scale)),
            }
        });
        let lines = lines.collect();
        let ports = open.nports.iter().map(|ports| {
            let impedances = ports.spec.references().iter();
            let scales = impedances.map(|z| z.into_base().sqrt().recip());
            let scales: Vec<f64> = scales.collect();
            let pairs = ports.ports.iter().zip(&scales);
            PlacedPorts {
                name: ports.name.clone(),
                nodes: ports.ports.clone(),
                spec: ports.spec.clone(),
                branches: pairs.map(|(ends, scale)| next(*ends, *scale)).collect(),
                scales,
            }
        });
        Self {
            ports: ports.collect(),
            lines,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.lines.is_empty() && self.ports.is_empty()
    }

    /// What lines and n-ports reflect and pass on at a frequency, which may be negative.
    pub fn scattering(&self, frequency: Frequency) -> Result<Scattered, NonlinearError> {
        let size = Frequency::from_base(frequency.into_base().abs());
        self.scattered(frequency, |ports| ports.spec.s_at(size))
    }

    /// The same for direct currents, where an n-port may have a value apart from its table.
    pub fn steady(&self) -> Result<Scattered, NonlinearError> {
        self.scattered(Frequency::from_base(0.), |ports| {
            let values = ports.spec.dc_s_matrix()?.into_iter();
            Ok(values.map(|value| Complex64::new(value, 0.)).collect())
        })
    }

    fn scattered(
        &self,
        frequency: Frequency,
        of: impl Fn(&PlacedPorts) -> Result<Vec<Complex64>, NonlinearError>,
    ) -> Result<Scattered, NonlinearError> {
        let angular = AngularFrequency::from_frequency(frequency).into_base();
        if !angular.is_finite() {
            return Err(MnaError::InvalidOptions.into());
        }
        if self.is_empty() {
            return Ok(Scattered {
                angular,
                lines: Vec::new(),
                ports: Vec::new(),
            });
        }
        let size = Frequency::from_base(frequency.into_base().abs());
        // The response to a negative frequency is the conjugate of that to the positive one.
        let side = |value: Complex64| if angular < 0. { value.conj() } else { value };
        let lines = self.lines.iter().map(|line| {
            let port = line.spec.ac_two_port(size).ok_or(MnaError::Arithmetic)?;
            Ok(TwoPort {
                reflection: side(port.reflection),
                transmission: side(port.transmission),
            })
        });
        let ports = self.ports.iter().map(|ports| {
            let mut values = of(ports).map_err(|error| ports.named(error))?;
            values.iter_mut().for_each(|value| *value = side(*value));
            Ok(values)
        });
        Ok(Scattered {
            angular,
            lines: lines.collect::<Result<_, NonlinearError>>()?,
            ports: ports.collect::<Result<_, NonlinearError>>()?,
        })
    }

    /// Call `emit` with the row, the column and the value of each coefficient of the lines and
    /// n-ports, in an order that does not change. Without `at` the values are zero.
    ///
    /// A port with the reference `z` has the equation `v - z i = S (v + z i)`. Its unknown is
    /// `z i` for a line and `sqrt(z) i` for an n-port, whose equations are over `sqrt(z)`.
    #[inline]
    pub fn waves(&self, at: Option<&Scattered>, emit: impl FnMut(usize, usize, Complex64)) {
        // Most circuits have neither, and each solution asks for them several times.
        if !self.is_empty() {
            self.emit_waves(at, emit);
        }
    }

    fn emit_waves(&self, at: Option<&Scattered>, mut emit: impl FnMut(usize, usize, Complex64)) {
        let one = Complex64::new(1., 0.);
        for (k, line) in self.lines.iter().enumerate() {
            let port = at.map(|at| &at.lines[k]);
            let [back, through] =
                port.map_or([ZERO; 2], |port| [port.reflection, port.transmission]);
            for near in [0, 1] {
                for (end, sent) in [(0, near == 0), (1, near == 1)] {
                    let value = if sent { one - back } else { -through };
                    for (node, value) in [
                        (line.nodes[2 * end], value),
                        (line.nodes[2 * end + 1], -value),
                    ] {
                        if node != 0 {
                            emit(line.branches[near], node, value);
                        }
                    }
                }
                for end in [0, 1] {
                    let value = if end == near { one + back } else { through };
                    emit(line.branches[near], line.branches[end], -value);
                }
            }
        }
        for (k, ports) in self.ports.iter().enumerate() {
            let values = at.map(|at| &at.ports[k]);
            let count = ports.nodes.len();
            for (i, &row) in ports.branches.iter().enumerate() {
                let scattered = |j: usize| values.map_or(ZERO, |values| values[i * count + j]);
                let own = |j: usize| if i == j { one } else { ZERO };
                for (j, &[plus, minus]) in ports.nodes.iter().enumerate() {
                    let value = (own(j) - scattered(j)) * ports.scales[j];
                    for (node, value) in [(plus, value), (minus, -value)] {
                        if node != 0 {
                            emit(row, node, value);
                        }
                    }
                }
                for (j, &column) in ports.branches.iter().enumerate() {
                    emit(row, column, -(own(j) + scattered(j)));
                }
            }
        }
    }
}
