//! Schematics for the tests, written as KiCad files and read back with the reader of Electra.
use electra_review::{Conditions, Design, Finding, find, review_with};
use std::fmt::Write;

/// Schematic under construction.
#[derive(Default)]
pub struct Sheet {
    /// Name and pins of each drawing. Parts with the same ones share it.
    symbols: Vec<[String; 2]>,
    placed: String,
    count: usize,
    /// Flags of KiCad for the next part, such as `(dnp yes)`.
    flags: String,
    /// Name of the drawing of the next part.
    drawing: String,
}

impl Sheet {
    /// Place a part. Each pin has its number, name and net. A net name makes the connection.
    pub fn part(
        mut self,
        reference: &str,
        value: &str,
        fields: &[(&str, &str)],
        pins: &[(&str, &str, &str)],
    ) -> Self {
        let at = self.count;
        self.count += 1;
        let flags = std::mem::take(&mut self.flags);
        let [x, y] = [100. * (at % 50) as f64, 200. * (at / 50) as f64];
        let mut labels = String::new();
        let mut drawing = [std::mem::take(&mut self.drawing), String::new()];
        for (k, (number, name, net)) in pins.iter().enumerate() {
            let down = 2.54 * k as f64;
            // A name can end with the electrical type of the pin, as in `VCC!power_in`.
            let (name, kind) = name.split_once('!').unwrap_or((name, "passive"));
            // The y axis of a symbol points up, and that of the sheet down.
            write!(
                drawing[1],
                "(pin {kind} line (at 0 {} 0) (length 0) (name \"{name}\") (number \"{number}\"))",
                -down
            )
            .unwrap();
            if !net.is_empty() {
                write!(
                    labels,
                    "(global_label \"{net}\" (shape input) (at {x} {} 0) (uuid \"l{at}-{k}\"))",
                    y + down
                )
                .unwrap();
            }
        }
        let known = self.symbols.iter().position(|other| *other == drawing);
        let symbol = known.unwrap_or_else(|| {
            self.symbols.push(drawing);
            self.symbols.len() - 1
        });
        write!(
            self.placed,
            "(symbol (lib_id \"{}S{symbol}\") (at {x} {y} 0) (unit 1) {flags} (uuid \"u{at}\")
             (property \"Reference\" \"{reference}\" (at 0 0 0)) (property \"Value\" \"{value}\" (at 0 0 0))",
            self.symbols[symbol][0]
        )
        .unwrap();
        for (name, text) in fields {
            write!(self.placed, "(property \"{name}\" \"{text}\" (at 0 0 0))").unwrap();
        }
        self.placed.push_str(")\n");
        self.placed.push_str(&labels);
        self
    }

    /// Set flags of KiCad for the next part.
    pub fn flag(mut self, flags: &str) -> Self {
        flags.clone_into(&mut self.flags);
        self
    }

    /// Set the library and name of the drawing of the next part, to which a number is added.
    pub fn draw(mut self, name: &str) -> Self {
        name.clone_into(&mut self.drawing);
        self
    }

    /// Two-pin part.
    pub fn two(self, reference: &str, value: &str, footprint: &str, [a, b]: [&str; 2]) -> Self {
        let footprint = [("Footprint", footprint)];
        self.part(
            reference,
            value,
            &footprint,
            &[("1", "~", a), ("2", "~", b)],
        )
    }

    pub fn text(&self) -> String {
        let mut symbols = String::new();
        for (at, [name, pins]) in self.symbols.iter().enumerate() {
            let unit = name.rsplit(':').next().unwrap_or_default();
            writeln!(
                symbols,
                "(symbol \"{name}S{at}\" (symbol \"{unit}S{at}_1_1\" {pins}))"
            )
            .unwrap();
        }
        format!(
            "(kicad_sch (version 20250114) (generator \"test\") (uuid \"root\") (paper \"A0\")
             (lib_symbols {symbols}) {})",
            self.placed
        )
    }

    pub fn design(&self) -> Design {
        let text = self.text();
        let document = electra_schematic::kicad::Document::parse(&text).unwrap();
        Design::new(&document.extract_schematic().unwrap())
    }

    /// Findings of one rule.
    pub fn check(&self, rule: &str, conditions: &str) -> Vec<Finding> {
        let conditions: Conditions = conditions.parse().unwrap();
        let report = review_with(&self.design(), &conditions, [find(rule).unwrap()]);
        assert!(report.accepted.is_empty());
        report.findings
    }
}
