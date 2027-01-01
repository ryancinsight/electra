//! Waves of the nets.
use crate::{Level, Net, Simulation, ticks};
use aequitas::systems::si::quantities::Time;
use std::fmt::Write;

/// Direction of a change.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Edge {
    /// To high, from any other level.
    Rise,
    /// To low, from any other level.
    Fall,
}

impl Simulation {
    /// Changes of a net so far, each with the level from then on. The first one is at time zero.
    /// Levels that last for no time are left out. Of a net that is not [watched](Self::watching)
    /// only the last change is there.
    pub fn wave(&self, net: Net) -> impl ExactSizeIterator<Item = (Time, Level)> + '_ {
        let wave = &self.waves[net.0];
        // Of other nets the change before the last one is there too, in case the last is undone.
        let first = if self.watched[net.0] {
            0
        } else {
            wave.len().saturating_sub(1)
        };
        wave[first..]
            .iter()
            .map(|&(at, level)| (ticks::time(at), level))
    }

    /// Level of a net at a time up to the present one. At the instant of a change it is the new one.
    /// Well before the last change of a net that is not [watched](Self::watching) it is unknown.
    #[must_use]
    pub fn level_at(&self, net: Net, time: Time) -> Level {
        let wave = &self.waves[net.0];
        let time = ticks::nearest(time);
        let after = wave.partition_point(|&(at, _)| Some(at) <= time);
        after
            .checked_sub(1)
            .map_or_else(Level::default, |at| wave[at].1)
    }

    /// Times of the edges of a net so far. The level at time zero is no edge.
    pub fn edges(&self, net: Net, edge: Edge) -> impl Iterator<Item = Time> + '_ {
        let to = Level::from(edge == Edge::Rise);
        let changes = self.wave(net).skip(1);
        changes.filter_map(move |(time, level)| (level == to).then_some(time))
    }

    /// The waves of the watched nets as a VCD file, for a viewer such as `GTKWave`.
    #[must_use]
    pub fn vcd(&self) -> String {
        /// Short name of printable letters.
        fn code(mut at: usize) -> String {
            let mut out = String::new();
            loop {
                out.push(char::from(b'!' + (at % 94) as u8));
                at /= 94;
                if at == 0 {
                    return out;
                }
                at -= 1;
            }
        }
        let mut out = String::from("$timescale 1 fs $end\n$scope module electra $end\n");
        for (at, name) in self.names().iter().enumerate() {
            if !self.watched[at] {
                continue;
            }
            let name: String = name
                .chars()
                .map(|c| if c.is_whitespace() { '_' } else { c })
                .collect();
            // Writing to a string cannot fail.
            let _ = writeln!(out, "$var wire 1 {} {name} $end", code(at));
        }
        out.push_str("$upscope $end\n$enddefinitions $end\n");
        let mut changes: Vec<(ticks::Ticks, usize, Level)> = self
            .waves
            .iter()
            .enumerate()
            .filter(|(net, _)| self.watched[*net])
            .flat_map(|(net, wave)| wave.iter().map(move |&(at, level)| (at, net, level)))
            .collect();
        changes.sort_unstable_by_key(|&(at, net, _)| (at, net));
        let mut now = None;
        for (at, net, level) in changes {
            if now.replace(at) != Some(at) {
                let _ = writeln!(out, "#{at}");
            }
            let _ = writeln!(out, "{level}{}", code(net));
        }
        out
    }
}
