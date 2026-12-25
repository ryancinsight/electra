//! IBIS v5/v6 `.ibs` behavioral I/O buffer model parser and piecewise-linear evaluator.
use crate::{ElectricCurrent, ElectricPotential, ElectricalImpedance};
use std::error::Error;
use std::fmt;

/// Process/voltage/temperature corner selector in IBIS data tables.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum IbisCorner {
    /// Typical corner.
    #[default]
    Typ,
    /// Minimum (slow/weak) corner.
    Min,
    /// Maximum (fast/strong) corner.
    Max,
}

/// Standard IBIS `(typ, min, max)` value triple.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct IbisTriple {
    /// Typical value.
    pub typ: Option<f64>,
    /// Minimum value.
    pub min: Option<f64>,
    /// Maximum value.
    pub max: Option<f64>,
}

impl IbisTriple {
    /// Retrieve the selected corner value, falling back to `typ` if `min`/`max` is `NA`.
    #[must_use]
    pub fn get(self, corner: IbisCorner) -> Option<f64> {
        match corner {
            IbisCorner::Typ => self.typ,
            IbisCorner::Min => self.min.or(self.typ),
            IbisCorner::Max => self.max.or(self.typ),
        }
    }
}

/// Piecewise-linear IBIS I-V table keyed by voltage in volts.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct IbisTable {
    /// Sorted `(voltage_V, current_A_triple)` rows.
    pub entries: Vec<(f64, IbisTriple)>,
}

impl IbisTable {
    /// Evaluate current at `voltage` using linear interpolation and endpoint extrapolation.
    #[must_use]
    pub fn eval(&self, corner: IbisCorner, voltage: ElectricPotential) -> Option<ElectricCurrent> {
        let pts: Vec<(f64, f64)> = self
            .entries
            .iter()
            .filter_map(|&(v, t)| t.get(corner).map(|i| (v, i)))
            .collect();
        if pts.is_empty() {
            return None;
        }
        let x = voltage.into_base();
        if pts.len() == 1 {
            return Some(ElectricCurrent::from_base(pts[0].1));
        }
        let (p0, p1) = if x <= pts[0].0 {
            (pts[0], pts[1])
        } else if x >= pts[pts.len() - 1].0 {
            (pts[pts.len() - 2], pts[pts.len() - 1])
        } else {
            let idx = pts.partition_point(|&(v, _)| v < x);
            (pts[idx - 1], pts[idx])
        };
        let dv = p1.0 - p0.0;
        if dv == 0. {
            return Some(ElectricCurrent::from_base(p0.1));
        }
        let i = p0.1 + (p1.1 - p0.1) * ((x - p0.0) / dv);
        i.is_finite().then_some(ElectricCurrent::from_base(i))
    }
}

/// Rising and falling `[Ramp]` slew-rate triples (`dV/dt` in V/s).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct IbisRamp {
    /// Rising edge `dV/dt_r` in V/s.
    pub dv_dt_r: IbisTriple,
    /// Falling edge `dV/dt_f` in V/s.
    pub dv_dt_f: IbisTriple,
}

/// One parsed `[Model]` section inside an IBIS `.ibs` file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct IbisModel {
    /// Model name.
    pub name: String,
    /// Model type (`Output`, `Input`, `I/O`, `3-state`, etc.).
    pub model_type: String,
    /// Die parasitic capacitance `C_comp` in farads.
    pub c_comp: IbisTriple,
    /// Reference supply `[Voltage Range]` in volts.
    pub voltage_range: IbisTriple,
    /// `[Pulldown]` I-V table (referenced to GND).
    pub pulldown: IbisTable,
    /// `[Pullup]` I-V table (referenced to VCC).
    pub pullup: IbisTable,
    /// `[GND Clamp]` I-V table.
    pub gnd_clamp: IbisTable,
    /// `[POWER Clamp]` I-V table.
    pub power_clamp: IbisTable,
    /// Optional `[Ramp]` slew-rate data.
    pub ramp: Option<IbisRamp>,
}

impl IbisModel {
    /// Evaluate `[Pulldown]` current at `voltage`.
    #[must_use]
    pub fn pulldown_current(
        &self,
        corner: IbisCorner,
        voltage: ElectricPotential,
    ) -> Option<ElectricCurrent> {
        self.pulldown.eval(corner, voltage)
    }

    /// Evaluate `[Pullup]` current at `voltage`.
    #[must_use]
    pub fn pullup_current(
        &self,
        corner: IbisCorner,
        voltage: ElectricPotential,
    ) -> Option<ElectricCurrent> {
        self.pullup.eval(corner, voltage)
    }

    /// Evaluate combined `[GND Clamp] + [POWER Clamp]` current at `voltage`.
    #[must_use]
    pub fn clamp_current(
        &self,
        corner: IbisCorner,
        voltage: ElectricPotential,
    ) -> Option<ElectricCurrent> {
        let g = self
            .gnd_clamp
            .eval(corner, voltage)
            .map_or(0., |c| c.into_base());
        let p = self
            .power_clamp
            .eval(corner, voltage)
            .map_or(0., |c| c.into_base());
        if self.gnd_clamp.entries.is_empty() && self.power_clamp.entries.is_empty() {
            return None;
        }
        Some(ElectricCurrent::from_base(g + p))
    }

    /// Estimate small-signal pulldown output impedance `dV/dI` around `voltage`.
    #[must_use]
    pub fn output_impedance(
        &self,
        corner: IbisCorner,
        voltage: ElectricPotential,
    ) -> Option<ElectricalImpedance> {
        let dv = 1e-3;
        let v = voltage.into_base();
        let i_hi = self
            .pulldown
            .eval(corner, ElectricPotential::from_base(v + dv))?
            .into_base();
        let i_lo = self
            .pulldown
            .eval(corner, ElectricPotential::from_base(v - dv))?
            .into_base();
        let di = i_hi - i_lo;
        (di.abs() > 1e-18).then(|| ElectricalImpedance::from_base((2. * dv / di).abs()))
    }
}

/// Parsed IBIS v5/v6 `.ibs` file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct IbisFile {
    /// IBIS specification version string (e.g. `"5.1"`, `"6.1"`).
    pub version: String,
    /// `[Component]` name.
    pub component: String,
    /// Parsed `[Model]` entries.
    pub models: Vec<IbisModel>,
}

/// Failure while parsing an IBIS `.ibs` file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IbisError {
    /// Human-readable error message.
    pub message: String,
}

impl fmt::Display for IbisError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl Error for IbisError {}

fn parse_scaled(tok: &str) -> Option<f64> {
    let t = tok.trim();
    if t.eq_ignore_ascii_case("NA") {
        return None;
    }
    let last = t.chars().last()?;
    let (num_s, mult) = match last {
        'T' => (&t[..t.len() - 1], 1e12),
        'G' => (&t[..t.len() - 1], 1e9),
        'M' => (&t[..t.len() - 1], 1e6),
        'k' | 'K' => (&t[..t.len() - 1], 1e3),
        'm' => (&t[..t.len() - 1], 1e-3),
        'u' | 'U' => (&t[..t.len() - 1], 1e-6),
        'n' | 'N' => (&t[..t.len() - 1], 1e-9),
        'p' | 'P' => (&t[..t.len() - 1], 1e-12),
        'f' | 'F' => (&t[..t.len() - 1], 1e-15),
        _ => (t, 1.),
    };
    let v = num_s.parse::<f64>().ok()?;
    v.is_finite().then_some(v * mult)
}

fn parse_triple(tokens: &[&str]) -> IbisTriple {
    IbisTriple {
        typ: tokens.first().and_then(|s| parse_scaled(s)),
        min: tokens.get(1).and_then(|s| parse_scaled(s)),
        max: tokens.get(2).and_then(|s| parse_scaled(s)),
    }
}

fn parse_ramp_triple(tokens: &[&str]) -> IbisTriple {
    let eval_ratio = |s: &str| -> Option<f64> {
        if s.eq_ignore_ascii_case("NA") {
            return None;
        }
        let (num, den) = s.split_once('/')?;
        let dv = parse_scaled(num)?;
        let dt = parse_scaled(den)?;
        (dt > 0.).then_some(dv / dt)
    };
    IbisTriple {
        typ: tokens.first().and_then(|s| eval_ratio(s)),
        min: tokens.get(1).and_then(|s| eval_ratio(s)),
        max: tokens.get(2).and_then(|s| eval_ratio(s)),
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Section {
    None,
    Pulldown,
    Pullup,
    GndClamp,
    PowerClamp,
    Ramp,
}

impl IbisFile {
    /// Parse an IBIS v5/v6 `.ibs` ASCII document.
    pub fn parse(source: &str) -> Result<Self, IbisError> {
        let mut out = Self::default();
        let mut current: Option<IbisModel> = None;
        let mut section = Section::None;

        for raw in source.lines() {
            let line = raw.split('|').next().unwrap_or("").trim();
            if line.is_empty() {
                continue;
            }
            if line.starts_with('[') {
                let Some(close) = line.find(']') else {
                    return Err(IbisError {
                        message: format!("unterminated IBIS keyword '{line}'"),
                    });
                };
                let key = line[1..close].trim().to_ascii_lowercase();
                let val = line[close + 1..].trim();
                match key.as_str() {
                    "ibis ver" => {
                        out.version = val.to_owned();
                        section = Section::None;
                    }
                    "component" => {
                        out.component = val.to_owned();
                        section = Section::None;
                    }
                    "model" => {
                        if let Some(m) = current.take() {
                            out.models.push(m);
                        }
                        current = Some(IbisModel {
                            name: val.to_owned(),
                            ..Default::default()
                        });
                        section = Section::None;
                    }
                    "voltage range" => {
                        if let Some(ref mut m) = current {
                            let toks: Vec<&str> = val.split_ascii_whitespace().collect();
                            m.voltage_range = parse_triple(&toks);
                        }
                        section = Section::None;
                    }
                    "pulldown" => section = Section::Pulldown,
                    "pullup" => section = Section::Pullup,
                    "gnd clamp" => section = Section::GndClamp,
                    "power clamp" => section = Section::PowerClamp,
                    "ramp" => section = Section::Ramp,
                    "end" => break,
                    _ => section = Section::None,
                }
                continue;
            }

            let Some(ref mut m) = current else {
                continue;
            };
            let toks: Vec<&str> = line.split_ascii_whitespace().collect();
            if toks.is_empty() {
                continue;
            }
            if section == Section::None {
                let key = toks[0].to_ascii_lowercase();
                if key == "model_type" && toks.len() >= 2 {
                    m.model_type = toks[1..].join(" ");
                } else if key == "c_comp" && toks.len() >= 2 {
                    m.c_comp = parse_triple(&toks[1..]);
                }
                continue;
            }
            if section == Section::Ramp {
                let ramp = m.ramp.get_or_insert_with(IbisRamp::default);
                if toks[0].eq_ignore_ascii_case("dV/dt_r") {
                    ramp.dv_dt_r = parse_ramp_triple(&toks[1..]);
                } else if toks[0].eq_ignore_ascii_case("dV/dt_f") {
                    ramp.dv_dt_f = parse_ramp_triple(&toks[1..]);
                }
                continue;
            }
            if let Some(v) = parse_scaled(toks[0]) {
                let triple = parse_triple(&toks[1..]);
                let table = match section {
                    Section::Pulldown => &mut m.pulldown,
                    Section::Pullup => &mut m.pullup,
                    Section::GndClamp => &mut m.gnd_clamp,
                    Section::PowerClamp => &mut m.power_clamp,
                    _ => unreachable!(),
                };
                table.entries.push((v, triple));
            }
        }
        if let Some(mut m) = current {
            sort_tables(&mut m);
            out.models.push(m);
        }
        for m in &mut out.models {
            sort_tables(m);
        }
        if out.version.is_empty() && out.models.is_empty() {
            return Err(IbisError {
                message: "no [IBIS Ver] or [Model] sections found".into(),
            });
        }
        Ok(out)
    }
}

fn sort_tables(m: &mut IbisModel) {
    for t in [
        &mut m.pulldown,
        &mut m.pullup,
        &mut m.gnd_clamp,
        &mut m.power_clamp,
    ] {
        t.entries.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
}
