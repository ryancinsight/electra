use super::{
    Complex64, DataFormat, ElectricalImpedance, FreqUnit, Frequency, MatrixFormat, TouchstoneError,
    TouchstoneNP, TwoPortOrder, check_freq, check_reference,
};

#[derive(Clone, Copy, Debug)]
struct Options {
    freq_unit: FreqUnit,
    format: DataFormat,
    reference: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            freq_unit: FreqUnit::GHz,
            format: DataFormat::Ma,
            reference: 50.,
        }
    }
}

fn parse_option_line(line: &str) -> Result<Options, TouchstoneError> {
    let mut opts = Options::default();
    let mut tokens = line[1..].split_ascii_whitespace();
    let mut seen_unit = false;
    let mut seen_param = false;
    let mut seen_format = false;
    let mut seen_r = false;
    while let Some(tok) = tokens.next() {
        if !seen_unit && let Some(unit) = FreqUnit::parse(tok) {
            opts.freq_unit = unit;
            seen_unit = true;
            continue;
        }
        if !seen_param
            && (tok.eq_ignore_ascii_case("S")
                || tok.eq_ignore_ascii_case("Y")
                || tok.eq_ignore_ascii_case("Z")
                || tok.eq_ignore_ascii_case("H")
                || tok.eq_ignore_ascii_case("G"))
        {
            if !tok.eq_ignore_ascii_case("S") {
                return Err(TouchstoneError::UnsupportedParameter);
            }
            seen_param = true;
            continue;
        }
        if !seen_format && let Some(fmt) = DataFormat::parse(tok) {
            opts.format = fmt;
            seen_format = true;
            continue;
        }
        if !seen_r && tok.eq_ignore_ascii_case("R") {
            let val = tokens
                .next()
                .ok_or(TouchstoneError::InvalidOption)?
                .parse::<f64>()
                .map_err(|_| TouchstoneError::InvalidReference)?;
            if !val.is_finite() || val <= 0. {
                return Err(TouchstoneError::InvalidReference);
            }
            opts.reference = val;
            seen_r = true;
            continue;
        }
        return Err(TouchstoneError::InvalidOption);
    }
    Ok(opts)
}

/// Lines without their comments and without the mark that some editors put before a text.
fn cards(source: &str) -> impl Iterator<Item = &str> {
    let source = source.strip_prefix('\u{feff}').unwrap_or(source);
    let bare = source
        .lines()
        .map(|line| line.split('!').next().unwrap_or("").trim());
    bare.filter(|card| !card.is_empty())
}

/// Option line and the fields of every data line of a version 1 file.
fn tokenize(source: &str) -> Result<(Options, Vec<Vec<&str>>), TouchstoneError> {
    let mut opts = None;
    let mut lines = Vec::new();
    for stripped in cards(source) {
        if stripped.starts_with('#') {
            // The first option line holds. One after data would change what was read.
            if opts.is_none() {
                if !lines.is_empty() {
                    return Err(TouchstoneError::InvalidOption);
                }
                opts = Some(parse_option_line(stripped)?);
            }
            continue;
        }
        if stripped.starts_with('[') {
            return Err(TouchstoneError::InvalidOption);
        }
        lines.push(stripped.split_ascii_whitespace().collect());
    }
    Ok((opts.unwrap_or_default(), lines))
}

/// Join the lines of each record of `stride` fields. A record begins and ends with a line.
///
/// `noise` tells whether noise parameters can follow, which begin where a line of five fields
/// does not raise the frequency.
fn records<'a>(
    lines: &[Vec<&'a str>],
    stride: usize,
    noise: bool,
) -> Result<Vec<Vec<&'a str>>, TouchstoneError> {
    let mut found: Vec<Vec<&str>> = Vec::new();
    let mut open: Vec<&str> = Vec::with_capacity(stride);
    for (at, line) in lines.iter().enumerate() {
        if noise
            && open.is_empty()
            && line.len() == 5
            && let Some(last) = found.last()
        {
            let first = parse_float(line[0])?;
            if first <= parse_float(last[0])? {
                return check_noise(&lines[at..]).map(|()| found);
            }
        }
        // A frequency and pairs begin a record, and only whole pairs continue it.
        if line.len() % 2 != usize::from(open.is_empty()) {
            return Err(TouchstoneError::MalformedData);
        }
        open.extend(line);
        if open.len() > stride {
            return Err(TouchstoneError::MalformedData);
        }
        if open.len() == stride {
            found.push(std::mem::replace(&mut open, Vec::with_capacity(stride)));
        }
    }
    if open.is_empty() {
        Ok(found)
    } else {
        Err(TouchstoneError::MalformedData)
    }
}

/// Check the form of the noise parameters, five numbers a line with rising frequencies.
fn check_noise(lines: &[Vec<&str>]) -> Result<(), TouchstoneError> {
    let mut before = None;
    for line in lines {
        if line.len() != 5 {
            return Err(TouchstoneError::MalformedData);
        }
        let values: Vec<f64> = line
            .iter()
            .map(|token| parse_float(token))
            .collect::<Result<_, _>>()?;
        check_freq(values[0], before)?;
        before = Some(values[0]);
    }
    Ok(())
}

fn parse_float(tok: &str) -> Result<f64, TouchstoneError> {
    let v = tok
        .parse::<f64>()
        .map_err(|_| TouchstoneError::MalformedData)?;
    v.is_finite()
        .then_some(v)
        .ok_or(TouchstoneError::MalformedData)
}

/// Read a number that may be the level of zero.
fn parse_value(tok: &str) -> Result<f64, TouchstoneError> {
    tok.parse().map_err(|_| TouchstoneError::MalformedData)
}

/// Read a frequency in hertz. The unit moves the decimal exponent, which is exact.
fn parse_frequency(tok: &str, unit: FreqUnit) -> Result<f64, TouchstoneError> {
    parse_float(tok)?;
    let (digits, exponent) = tok.split_once(['e', 'E']).unwrap_or((tok, "0"));
    let exponent: i32 = exponent
        .parse()
        .map_err(|_| TouchstoneError::MalformedData)?;
    let shifted = exponent
        .checked_add(unit.exponent())
        .ok_or(TouchstoneError::MalformedData)?;
    parse_float(&format!("{digits}e{shifted}"))
}

impl TouchstoneNP {
    /// Parse a Touchstone v1 `.sNp` file (using `v1_ports`) or a Touchstone v2.0 file
    /// (whose `[Number of Ports]` header overrides `v1_ports`).
    /// V2 requires a version, option line, port and frequency counts, network
    /// data and a final end marker. For compatibility, explicitly delimited
    /// two-port noise is accepted without a count. A supplied count must match.
    pub fn parse(source: &str, v1_ports: usize) -> Result<Self, TouchstoneError> {
        // A version declaration must precede every other non-comment line.
        let is_v2 = cards(source)
            .next()
            .is_some_and(|card| card.starts_with('['));
        if is_v2 {
            Self::parse_v2(source)
        } else {
            Self::parse_v1(source, v1_ports)
        }
    }

    fn parse_v1(source: &str, ports: usize) -> Result<Self, TouchstoneError> {
        if ports == 0 {
            return Err(TouchstoneError::InvalidOption);
        }
        let (reference, points) = parse_v1(source, ports)?;
        Ok(Self {
            ports,
            references: vec![reference; ports],
            points,
        })
    }

    fn parse_v2(source: &str) -> Result<Self, TouchstoneError> {
        /// What the lines without a keyword hold.
        #[derive(PartialEq)]
        enum Section {
            Head,
            Reference,
            Information,
            Network,
            Noise,
            End,
        }
        let invalid = TouchstoneError::InvalidOption;
        let mut input = cards(source);
        let version = input.next().ok_or(invalid)?;
        let (key, value) = version.split_once(']').ok_or(invalid)?;
        if !key.eq_ignore_ascii_case("[version") || !matches!(value.trim(), "2.0" | "2.1") {
            return Err(invalid);
        }
        let option_line = input
            .next()
            .filter(|line| line.starts_with('#'))
            .ok_or(invalid)?;
        let opts = parse_option_line(option_line)?;
        let mut ports = None;
        let mut expected_freqs = None;
        let mut expected_noise = None;
        let mut matrix_format = None;
        let mut explicit_reference = false;
        let mut order = None;
        let mut references: Vec<ElectricalImpedance> = Vec::new();
        let mut section = Section::Head;
        let mut lines: Vec<Vec<&str>> = Vec::new();
        let mut noise: Vec<Vec<&str>> = Vec::new();
        let count = |text: &str| {
            text.parse::<usize>()
                .map_err(|_| TouchstoneError::InvalidOption)
        };
        let mut refer = |text: &str| {
            for token in text.split_ascii_whitespace() {
                let reference = ElectricalImpedance::from_base(parse_float(token)?);
                check_reference(reference)?;
                references.push(reference);
            }
            Ok::<_, TouchstoneError>(())
        };

        for stripped in input {
            if section == Section::End {
                return Err(TouchstoneError::MalformedData);
            }
            let keyword = stripped.strip_prefix('[').map(|rest| {
                let (key, value) = rest.split_once(']').ok_or(TouchstoneError::InvalidOption)?;
                Ok::<_, TouchstoneError>((key.trim().to_ascii_lowercase(), value.trim()))
            });
            if section == Section::Information {
                if matches!(&keyword, Some(Ok((key, _))) if key == "end information") {
                    section = Section::Head;
                }
                continue;
            }
            if let Some(keyword) = keyword {
                let (key, val) = keyword?;
                // Once network records begin, no keyword may change their
                // shape, port order, frequency count or reference impedances.
                if matches!(section, Section::Network | Section::Noise) {
                    section = match key.as_str() {
                        "noise data"
                            if section == Section::Network
                                && ports == Some(2)
                                && val.is_empty() =>
                        {
                            Section::Noise
                        }
                        "end"
                            if val.is_empty()
                                && (section != Section::Noise || !noise.is_empty()) =>
                        {
                            Section::End
                        }
                        _ => return Err(invalid),
                    };
                    continue;
                }
                if ports.is_none() {
                    if key != "number of ports" {
                        return Err(invalid);
                    }
                    ports = Some(count(val)?);
                    continue;
                }
                section = Section::Head;
                match key.as_str() {
                    "number of frequencies" if expected_freqs.is_none() => {
                        expected_freqs = Some(count(val)?)
                    }
                    "two-port data order" if ports == Some(2) && order.is_none() => {
                        order = Some(match val {
                            "21_12" => TwoPortOrder::S21S12,
                            "12_21" => TwoPortOrder::S12S21,
                            _ => return Err(invalid),
                        });
                    }
                    "matrix format" if matrix_format.is_none() => {
                        matrix_format = Some(MatrixFormat::parse(val).ok_or(invalid)?);
                    }
                    "reference" if !explicit_reference => {
                        explicit_reference = true;
                        refer(val)?;
                        section = Section::Reference;
                    }
                    "network data" if val.is_empty() && expected_freqs.is_some() => {
                        section = Section::Network
                    }
                    "number of noise frequencies"
                        if ports == Some(2) && expected_noise.is_none() =>
                    {
                        let n = count(val)?;
                        if n == 0 {
                            return Err(invalid);
                        }
                        expected_noise = Some(n);
                    }
                    "begin information" if val.is_empty() => section = Section::Information,
                    _ => return Err(invalid),
                }
                continue;
            }
            if stripped.starts_with('#') {
                // Touchstone ignores additional option lines.
                continue;
            }
            let fields = || stripped.split_ascii_whitespace().collect();
            match section {
                Section::Network => lines.push(fields()),
                Section::Noise => noise.push(fields()),
                Section::Reference => refer(stripped)?,
                Section::Head | Section::Information | Section::End => {
                    return Err(TouchstoneError::MalformedData);
                }
            }
        }

        if section != Section::End || expected_noise.is_some_and(|n| n != noise.len()) {
            return Err(TouchstoneError::MalformedData);
        }
        let ports = ports
            .filter(|ports| *ports > 0)
            .ok_or(TouchstoneError::InvalidOption)?;
        if lines.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        // The format demands the order of a two-port, and files with either exist.
        let order = match order {
            Some(order) => order,
            None if ports == 2 => return Err(TouchstoneError::InvalidOption),
            None => TwoPortOrder::S21S12,
        };
        check_noise(&noise)?;
        let points = decode_points(
            &lines,
            ports,
            opts.freq_unit,
            opts.format,
            matrix_format.unwrap_or_default(),
            order,
            false,
        )?;
        if Some(points.len()) != expected_freqs {
            return Err(TouchstoneError::MalformedData);
        }
        if !explicit_reference {
            // The data have shown that so many ports exist.
            references = vec![ElectricalImpedance::from_base(opts.reference); ports];
        } else if references.len() != ports {
            return Err(TouchstoneError::InvalidReference);
        }
        Ok(Self {
            ports,
            references,
            points,
        })
    }
}

type Points = Vec<(Frequency, Vec<Complex64>)>;

/// Read a version 1 file as its reference and its matrices in the order of their rows.
pub(super) fn parse_v1(
    source: &str,
    ports: usize,
) -> Result<(ElectricalImpedance, Points), TouchstoneError> {
    let (opts, lines) = tokenize(source)?;
    if lines.is_empty() {
        return Err(TouchstoneError::Empty);
    }
    let points = decode_points(
        &lines,
        ports,
        opts.freq_unit,
        opts.format,
        MatrixFormat::Full,
        TwoPortOrder::S21S12,
        ports == 2,
    )?;
    Ok((ElectricalImpedance::from_base(opts.reference), points))
}

/// Row and column of every element of a record, in its order.
pub(super) fn places(
    ports: usize,
    format: MatrixFormat,
    order: TwoPortOrder,
) -> Vec<(usize, usize)> {
    if ports == 2 && format == MatrixFormat::Full && order == TwoPortOrder::S21S12 {
        return vec![(0, 0), (1, 0), (0, 1), (1, 1)];
    }
    let all = (0..ports).flat_map(|row| (0..ports).map(move |column| (row, column)));
    all.filter(|(row, column)| match format {
        MatrixFormat::Full => true,
        MatrixFormat::Lower => column <= row,
        MatrixFormat::Upper => column >= row,
    })
    .collect()
}

fn decode_points(
    lines: &[Vec<&str>],
    ports: usize,
    freq_unit: FreqUnit,
    format: DataFormat,
    matrix_format: MatrixFormat,
    order: TwoPortOrder,
    implicit_noise: bool,
) -> Result<Points, TouchstoneError> {
    // A number of ports beyond the data must not reserve memory.
    let fields: usize = lines.iter().map(Vec::len).sum();
    if ports.checked_mul(ports).is_none_or(|all| all > fields) {
        return Err(TouchstoneError::MalformedData);
    }
    let places = places(ports, matrix_format, order);
    let records = records(lines, 1 + 2 * places.len(), implicit_noise)?;
    let mut points = Vec::with_capacity(records.len());
    let mut before = None;
    for record in records {
        let frequency = parse_frequency(record[0], freq_unit)?;
        let point = check_freq(frequency, before)?;
        before = Some(frequency);
        let mut matrix = vec![Complex64::new(0., 0.); ports * ports];
        for (&(row, column), pair) in places.iter().zip(record[1..].chunks_exact(2)) {
            let value = format
                .decode(parse_value(pair[0])?, parse_value(pair[1])?)
                .ok_or(TouchstoneError::MalformedData)?;
            matrix[row * ports + column] = value;
            if matrix_format != MatrixFormat::Full {
                matrix[column * ports + row] = value;
            }
        }
        points.push((point, matrix));
    }
    Ok(points)
}
