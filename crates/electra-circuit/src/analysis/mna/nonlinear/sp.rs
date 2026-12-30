//! Multi-port scattering-parameter (`.sp`) sweep over the small-signal AC kernel.
use super::{NonlinearError, SmallSignal};
use crate::{ElectricalImpedance, Element, Frequency};
use electra_ac::Complex64;
use electra_ac::touchstone::{
    DataFormat, FreqUnit, MatrixFormat, Touchstone1P, Touchstone2P, TouchstoneNP,
};
use std::io;

/// RF port source definition parsed from a `V` card carrying `portnum` and optional `z0`.
#[derive(Clone, Debug, PartialEq)]
pub struct RfPort {
    /// Voltage source instance name (e.g., `"V1"`).
    pub name: Box<str>,
    /// 1-based port index (`portnum`).
    pub port_number: usize,
    /// Positive external port terminal node name.
    pub positive: Box<str>,
    /// Negative external port terminal node name.
    pub negative: Box<str>,
    /// Real positive reference impedance (`z0`, default 50 Ω).
    pub reference: ElectricalImpedance,
}

/// Scattering matrix `S(f)` evaluated at a single frequency point.
#[derive(Clone, Debug, PartialEq)]
pub struct SParameterPoint {
    /// Analysis frequency.
    pub frequency: Frequency,
    /// Row-major `N × N` complex scattering matrix where `matrix[i * N + j] = S_{i+1,j+1}`.
    pub matrix: Vec<Complex64>,
}

/// Typed N-port scattering-parameter sweep result produced by `.sp` analysis.
#[derive(Clone, Debug, PartialEq)]
pub struct SParameterResult {
    /// Number of RF ports `N >= 1`.
    pub ports: usize,
    /// Port source names ordered by port number (`1..=N`).
    pub port_names: Vec<Box<str>>,
    /// Per-port real positive reference impedances ordered by port number (`1..=N`).
    pub references: Vec<ElectricalImpedance>,
    /// Frequency-by-frequency scattering matrices.
    pub points: Vec<SParameterPoint>,
}

impl SParameterResult {
    /// Read `S_{row+1, col+1}` (0-based indices) at `point_index`.
    #[must_use]
    pub fn s(&self, point_index: usize, row: usize, col: usize) -> Option<Complex64> {
        if row >= self.ports || col >= self.ports {
            return None;
        }
        self.points
            .get(point_index)?
            .matrix
            .get(row * self.ports + col)
            .copied()
    }

    /// Convert to a general N-port [`TouchstoneNP`] table (works for any `N >= 1` and per-port `Z0`).
    #[must_use]
    pub fn to_touchstone_np(&self) -> TouchstoneNP {
        TouchstoneNP {
            ports: self.ports,
            references: self.references.clone(),
            points: self
                .points
                .iter()
                .map(|pt| (pt.frequency, pt.matrix.clone()))
                .collect(),
        }
    }

    /// Convert to a 1-port [`Touchstone1P`] table if `self.ports == 1`.
    #[must_use]
    pub fn to_touchstone_1p(&self) -> Option<Touchstone1P> {
        if self.ports != 1 || self.references.len() != 1 {
            return None;
        }
        let mut points = Vec::with_capacity(self.points.len());
        for pt in &self.points {
            points.push((pt.frequency, *pt.matrix.first()?));
        }
        Some(Touchstone1P {
            reference: self.references[0],
            points,
        })
    }

    /// Convert to a 2-port [`Touchstone2P`] table if `self.ports == 2` and both ports share a
    /// common reference impedance.
    #[must_use]
    pub fn to_touchstone_2p(&self) -> Option<Touchstone2P> {
        if self.ports != 2 || self.references.len() != 2 {
            return None;
        }
        let z0 = self.references[0].into_base();
        let z1 = self.references[1].into_base();
        if (z0 - z1).abs() > 1e-12 * z0.max(z1) {
            return None;
        }
        let mut points = Vec::with_capacity(self.points.len());
        for pt in &self.points {
            if pt.matrix.len() != 4 {
                return None;
            }
            points.push((
                pt.frequency,
                [[pt.matrix[0], pt.matrix[1]], [pt.matrix[2], pt.matrix[3]]],
            ));
        }
        Some(Touchstone2P {
            reference: self.references[0],
            points,
        })
    }

    /// Export as Touchstone text delegating directly to `electra-ac`'s writers.
    ///
    /// Writes Touchstone v1 `.s1p` for 1-port, Touchstone v1 `.s2p` for uniform-`Z0` 2-port,
    /// and Touchstone v2.0 `.sNp` for 3+ ports or unequal per-port reference impedances.
    pub fn write_touchstone(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        out: &mut impl io::Write,
    ) -> io::Result<()> {
        if self.ports == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "S-parameter result contains no ports",
            ));
        }
        if let Some(t1p) = self.to_touchstone_1p() {
            t1p.write(freq_unit, format, out)
        } else if let Some(t2p) = self.to_touchstone_2p() {
            t2p.write(freq_unit, format, out)
        } else {
            self.to_touchstone_np()
                .write_v2(freq_unit, format, MatrixFormat::Full, out)
        }
    }

    /// Export as a Touchstone UTF-8 string using `electra-ac`'s writers.
    pub fn to_touchstone_string(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
    ) -> io::Result<String> {
        let mut buf = Vec::new();
        self.write_touchstone(freq_unit, format, &mut buf)?;
        String::from_utf8(buf).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    }
}

fn find_name_ci<'a>(mut names: impl Iterator<Item = &'a str>, want: &str) -> Option<usize> {
    names.position(|name| name.eq_ignore_ascii_case(want))
}

fn find_node_ci(circuit: &crate::Circuit, want: &str) -> Option<usize> {
    if want == "0" || want.eq_ignore_ascii_case("gnd") {
        return Some(0);
    }
    find_name_ci(circuit.names.iter(), want)
}

impl SmallSignal<'_, '_> {
    /// Compute N-port scattering parameters across `frequencies` for `ports`.
    ///
    /// Each port `V_k` must already be connected to the network through its real positive
    /// reference impedance `Z_{0,k}` (as lowered by [`crate::NonlinearDeck`] for `V` cards with
    /// `portnum`/`z0`). At each frequency, the small-signal MNA matrix is factored once and
    /// solved for each column `j = 1..=N` with Thevenin excitation `E_j = 2 * sqrt(Z_{0,j})`
    /// (giving unit incident power wave `a_j = 1` and `a_{k != j} = 0`), yielding
    /// `S_{ij} = (V(p_i) - V(m_i)) / sqrt(Z_{0,i}) - delta_{ij}`.
    pub fn s_parameters(
        &self,
        ports: &[RfPort],
        frequencies: impl IntoIterator<Item = Frequency>,
    ) -> Result<SParameterResult, NonlinearError> {
        if ports.is_empty() {
            return Err(NonlinearError::Source(
                "S-parameter analysis requires at least one RF port (portnum)".into(),
            ));
        }
        let circuit = &self.net.net.circuit;
        let n = ports.len();
        let mut ordered: Vec<&RfPort> = ports.iter().collect();
        ordered.sort_by_key(|port| port.port_number);
        for (idx, port) in ordered.iter().enumerate() {
            if port.port_number == 0 {
                return Err(NonlinearError::Source(format!(
                    "{}: RF port_number must be >= 1",
                    port.name
                )));
            }
            if idx > 0 && ordered[idx - 1].port_number == port.port_number {
                return Err(NonlinearError::Source(format!(
                    "duplicate RF port_number {}",
                    port.port_number
                )));
            }
            if port.port_number != idx + 1 {
                return Err(NonlinearError::Source(format!(
                    "RF port numbers must be contiguous starting at 1 (expected {}, got {})",
                    idx + 1,
                    port.port_number
                )));
            }
        }
        struct ResolvedPort {
            part_idx: usize,
            branch_row: usize,
            positive: usize,
            negative: usize,
            sqrt_z0: f64,
        }
        let mut resolved: Vec<ResolvedPort> = Vec::with_capacity(n);
        let mut port_names = Vec::with_capacity(n);
        let mut references = Vec::with_capacity(n);
        for port in ordered {
            let z0 = port.reference.into_base();
            if !(z0.is_finite() && z0 > 0.0) {
                return Err(NonlinearError::Source(format!(
                    "{}: port reference impedance z0 must be finite and positive",
                    port.name
                )));
            }
            let Some(part_idx) = find_name_ci(circuit.part_names.iter(), &port.name) else {
                return Err(NonlinearError::Source(format!(
                    "{}: no such RF port voltage source",
                    port.name
                )));
            };
            if resolved.iter().any(|r| r.part_idx == part_idx) {
                return Err(NonlinearError::Source(format!(
                    "{}: duplicate RF port voltage source",
                    port.name
                )));
            }
            if !matches!(circuit.parts[part_idx].element, Element::Voltage { .. }) {
                return Err(NonlinearError::Source(format!(
                    "{}: RF port must be an independent voltage source",
                    port.name
                )));
            }
            let Some(branch) = self.branches[part_idx] else {
                return Err(NonlinearError::Source(format!(
                    "{}: RF port voltage source has no MNA branch",
                    port.name
                )));
            };
            let Some(positive) = find_node_ci(circuit, &port.positive) else {
                return Err(NonlinearError::Source(format!(
                    "{}: unknown positive port node '{}'",
                    port.name, port.positive
                )));
            };
            let Some(negative) = find_node_ci(circuit, &port.negative) else {
                return Err(NonlinearError::Source(format!(
                    "{}: unknown negative port node '{}'",
                    port.name, port.negative
                )));
            };
            resolved.push(ResolvedPort {
                part_idx,
                branch_row: self.nodes + branch,
                positive,
                negative,
                sqrt_z0: z0.sqrt(),
            });
            port_names.push(port.name.clone());
            references.push(port.reference);
        }

        let mut work = self.work()?;
        let mut points = Vec::new();
        for frequency in frequencies {
            let factored = self.factor_at(&mut work, frequency)?;
            let mut matrix = vec![Complex64::new(0.0, 0.0); n * n];
            for (j, exc_port) in resolved.iter().enumerate() {
                work.rhs.fill(0.0);
                let row = exc_port.branch_row;
                let e_j = 2.0 * exc_port.sqrt_z0;
                work.rhs[2 * row - 2] = e_j / self.units[1][row];
                let (solution, _) = self.solve_rhs(&mut work, &factored)?;
                for (i, obs_port) in resolved.iter().enumerate() {
                    let v_i = solution[obs_port.positive] - solution[obs_port.negative];
                    let mut s_ij = v_i / obs_port.sqrt_z0;
                    if i == j {
                        s_ij -= Complex64::new(1.0, 0.0);
                    }
                    matrix[i * n + j] = s_ij;
                }
            }
            points.push(SParameterPoint { frequency, matrix });
        }
        Ok(SParameterResult {
            ports: n,
            port_names,
            references,
            points,
        })
    }
}
