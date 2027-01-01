//! Earliest and latest times of events that wait for each other.
use crate::Digraph;
use aequitas::systems::si::quantities::Time;
use std::collections::BinaryHeap;
use std::fmt;

/// Event in a [`DelayGraph`], such as the edge of a clock, of a gate or of an output node.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point(usize);

/// Graph of events and of the delays between them.
///
/// Each delay lies anywhere between its bounds, independently of the others. An event without
/// delays into it happens at time zero. Any other one happens when the last of the events before
/// it has arrived. Give each transition (a rising and a falling edge) a point of its own.
///
/// ```
/// use aequitas::systems::si::quantities::Time;
/// use electra_graph::{DelayGraph, Requirement};
/// let ns = |x: f64| Time::from_base(x * 1e-9);
/// let mut graph = DelayGraph::new();
/// let [clock, off, on] = ["clock", "high side off", "low side on"].map(|name| graph.point(name));
/// let buffered = graph.point("buffered clock");
/// graph.delay("buffer", clock, buffered, [ns(2.), ns(9.)])?;
/// graph.delay("turn-off", buffered, off, [ns(10.), ns(14.)])?;
/// graph.delay("dead time and turn-on", buffered, on, [ns(18.), ns(25.)])?;
/// let arrivals = graph.arrivals()?;
/// // Both paths pass the same buffer, whose spread of 7 ns does not count.
/// let requirement = Requirement::After { later: on, earlier: off, margin: ns(3.) };
/// let slack = arrivals.check(&requirement);
/// assert!((slack.time.into_base() - 1e-9).abs() < 1e-18 && slack.exact);
/// # Ok::<(), electra_graph::DelayError>(())
/// ```
#[derive(Clone, Debug, Default)]
pub struct DelayGraph {
    points: Vec<String>,
    delays: Vec<Delay>,
    into: Vec<Vec<usize>>,
}

#[derive(Clone, Debug)]
struct Delay {
    name: String,
    from: usize,
    to: usize,
    /// Shortest and longest time in seconds.
    bounds: [f64; 2],
}

/// Why a delay or a graph is refused.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DelayError {
    /// The bounds of this delay are not finite or not in order.
    Bounds(String),
    /// These events wait for each other.
    Loop(Vec<String>),
}

impl fmt::Display for DelayError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Bounds(name) => {
                write!(
                    f,
                    "the bounds of delay '{name}' must be finite and in order"
                )
            }
            Self::Loop(points) => write!(f, "events wait for each other: {}", points.join(" -> ")),
        }
    }
}

impl std::error::Error for DelayError {}

impl DelayGraph {
    /// Graph without events.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Add an event.
    pub fn point(&mut self, name: &str) -> Point {
        self.points.push(name.into());
        self.into.push(Vec::new());
        Point(self.points.len() - 1)
    }

    /// Name of an event.
    #[must_use]
    pub fn name(&self, point: Point) -> &str {
        &self.points[point.0]
    }

    /// Let `to` wait for `from` and a delay after it. A negative delay is a lead.
    ///
    /// # Errors
    ///
    /// [`DelayError::Bounds`] if the bounds are not finite or not in order.
    pub fn delay(
        &mut self,
        name: &str,
        from: Point,
        to: Point,
        bounds: [Time; 2],
    ) -> Result<(), DelayError> {
        let bounds = bounds.map(Time::into_base);
        if !(bounds[0] <= bounds[1] && bounds.iter().all(|b| b.is_finite())) {
            return Err(DelayError::Bounds(name.into()));
        }
        self.into[to.0].push(self.delays.len());
        self.delays.push(Delay {
            name: name.into(),
            from: from.0,
            to: to.0,
            bounds,
        });
        Ok(())
    }

    /// Arrival times of all events.
    ///
    /// # Errors
    ///
    /// [`DelayError::Loop`] if events wait for each other.
    pub fn arrivals(&self) -> Result<Arrivals<'_>, DelayError> {
        let mut graph = Digraph::new(self.points.len());
        self.delays.iter().for_each(|d| graph.link(d.from, d.to));
        let order = graph.order().map_err(|points| {
            let names = points.iter().chain(points.first());
            DelayError::Loop(names.map(|p| self.points[*p].clone()).collect())
        })?;
        let mut arrivals = Arrivals {
            graph: self,
            order,
            windows: [Vec::new(), Vec::new()],
        };
        arrivals.windows = [0, 1].map(|end| arrivals.longest(|d| self.delays[d].bounds[end]));
        Ok(arrivals)
    }
}

/// Arrival times of the events of a [`DelayGraph`].
#[derive(Clone, Debug)]
pub struct Arrivals<'g> {
    graph: &'g DelayGraph,
    order: Vec<usize>,
    /// Earliest and latest arrivals in seconds.
    windows: [Vec<f64>; 2],
}

/// Chain of delays that ends at an event.
#[derive(Clone, Debug)]
pub struct Path {
    /// Names of the delays from the first to the last.
    pub delays: Vec<String>,
    /// Sum of their largest values.
    pub time: Time,
}

/// Time from an event to another one.
#[derive(Clone, Copy, Debug)]
pub struct Gap {
    /// Shortest and longest time. It is negative where the order of the events can be reversed.
    pub bounds: [Time; 2],
    /// Whether delays within their bounds reach both ends. Otherwise the bounds are safe but
    /// wider than needed, because very many paths had to be compared.
    pub exact: bool,
}

/// What the times of events have to fulfil.
#[derive(Clone, Copy, Debug)]
pub enum Requirement {
    /// An event comes at least a margin after another one, as with a dead time or a setup time.
    After {
        /// Event that has to come later.
        later: Point,
        /// Event that has to come first.
        earlier: Point,
        /// Least time between them.
        margin: Time,
    },
    /// Two events lie at most this far apart, in either order, as edges of parallel channels.
    Together {
        /// The events.
        points: [Point; 2],
        /// Largest distance.
        limit: Time,
    },
    /// An event comes at the latest at this time.
    Before {
        /// The event.
        point: Point,
        /// Latest time.
        limit: Time,
    },
}

/// Distance of the worst case from a [`Requirement`].
#[derive(Clone, Copy, Debug)]
pub struct Slack {
    /// Time that is left. The requirement can fail if it is negative.
    pub time: Time,
    /// Whether delays within their bounds reach this value, see [`Gap::exact`].
    pub exact: bool,
}

/// Part of a path from `node` to its end, by the longest whole path that it can become.
struct Tail {
    bound: f64,
    length: f64,
    node: usize,
    /// Delays from the end backwards.
    delays: Vec<usize>,
}

impl PartialEq for Tail {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for Tail {}
impl PartialOrd for Tail {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Tail {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.bound.total_cmp(&other.bound)
    }
}

impl Arrivals<'_> {
    /// Longest sum of delays into each event.
    fn longest(&self, value: impl Fn(usize) -> f64) -> Vec<f64> {
        let mut times = vec![0.; self.order.len()];
        for &node in &self.order {
            let into = self.graph.into[node].iter();
            let sums = into.map(|d| times[self.graph.delays[*d].from] + value(*d));
            times[node] = sums.reduce(f64::max).unwrap_or(0.);
        }
        times
    }

    /// Earliest and latest arrival of an event.
    #[must_use]
    pub fn window(&self, point: Point) -> [Time; 2] {
        self.windows
            .each_ref()
            .map(|times| Time::from_base(times[point.0]))
    }

    /// The longest chain of delays into an event.
    #[must_use]
    pub fn critical(&self, point: Point) -> Path {
        let latest = &self.windows[1];
        let (mut node, mut names) = (point.0, Vec::new());
        let sum = |d: &usize| {
            let delay = &self.graph.delays[*d];
            latest[delay.from] + delay.bounds[1]
        };
        while let Some(&d) = self.graph.into[node]
            .iter()
            .max_by(|a, b| sum(a).total_cmp(&sum(b)))
        {
            names.push(self.graph.delays[d].name.clone());
            node = self.graph.delays[d].from;
        }
        names.reverse();
        Path {
            delays: names,
            time: Time::from_base(latest[point.0]),
        }
    }

    /// Range of the time from `earlier` to `later`.
    ///
    /// Delays that the paths to both events share count once: the same buffer cannot be fast for
    /// one of them and slow for the other.
    #[must_use]
    pub fn gap(&self, earlier: Point, later: Point) -> Gap {
        let (most, upper) = self.largest(later.0, earlier.0);
        let (least, lower) = self.largest(earlier.0, later.0);
        Gap {
            bounds: [-least, most].map(Time::from_base),
            exact: upper && lower,
        }
    }

    /// Time that is left to a requirement in the worst case.
    #[must_use]
    pub fn check(&self, requirement: &Requirement) -> Slack {
        let (time, exact) = match *requirement {
            Requirement::After {
                later,
                earlier,
                margin,
            } => {
                let (most, exact) = self.largest(earlier.0, later.0);
                (-most - margin.into_base(), exact)
            }
            Requirement::Together {
                points: [a, b],
                limit,
            } => {
                let [x, y] = [self.largest(a.0, b.0), self.largest(b.0, a.0)];
                (limit.into_base() - x.0.max(y.0), x.1 && y.1)
            }
            Requirement::Before { point, limit } => {
                (limit.into_base() - self.windows[1][point.0], true)
            }
        };
        Slack {
            time: Time::from_base(time),
            exact,
        }
    }

    /// Largest time by which `late` can follow `early`, and whether it is reached.
    ///
    /// For a path to `late` the worst case has the delays of this path at their largest values and
    /// all others at their smallest: a longer delay on the path moves `early` by no more than
    /// `late`, and one beside it moves only `early`. Paths are taken from the longest on, until
    /// the rest cannot give more.
    fn largest(&self, late: usize, early: usize) -> (f64, bool) {
        /// Parts of paths to look at before the bound of the rest is taken instead.
        const PARTS: usize = 20_000;
        if late == early {
            return (0., true);
        }
        let [earliest, latest] = &self.windows;
        let mut best = f64::NEG_INFINITY;
        let mut parts = BinaryHeap::from([Tail {
            bound: latest[late],
            length: 0.,
            node: late,
            delays: Vec::new(),
        }]);
        for _ in 0..PARTS {
            let Some(tail) = parts.pop() else {
                return (best, true);
            };
            if tail.bound - earliest[early] <= best {
                return (best, true);
            }
            let into = &self.graph.into[tail.node];
            if into.is_empty() {
                let mut on_path = vec![false; self.graph.delays.len()];
                tail.delays.iter().for_each(|d| on_path[*d] = true);
                let times = self.longest(|d| self.graph.delays[d].bounds[usize::from(on_path[d])]);
                best = best.max(tail.length - times[early]);
            }
            for &d in into {
                let delay = &self.graph.delays[d];
                let length = tail.length + delay.bounds[1];
                let mut delays = tail.delays.clone();
                delays.push(d);
                parts.push(Tail {
                    bound: length + latest[delay.from],
                    length,
                    node: delay.from,
                    delays,
                });
            }
        }
        let rest = parts.peek().map_or(f64::NEG_INFINITY, |tail| tail.bound);
        (best.max(rest - earliest[early]), false)
    }
}
