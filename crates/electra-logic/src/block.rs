//! Parts whose logic is written in Rust.
use crate::{
    Instant, Level,
    ticks::{Ticks, ticks},
};
use aequitas::systems::si::quantities::Time;

/// Part with logic of its own, such as a controller.
///
/// ```
/// use aequitas::systems::si::quantities::Time;
/// use electra_logic::{Block, Drive, Instant, Level, Logic, Simulation};
///
/// /// Output that is high for a time after each rising edge of the input.
/// struct OneShot { length: Time, before: Level }
///
/// impl Block for OneShot {
///     fn react(&mut self, _: Instant, inputs: &[Level], drive: &mut Drive<'_>) {
///         if (self.before, inputs[0]) == (Level::Low, Level::High) {
///             drive.set(0, Level::High, Time::from_base(0.));
///             drive.set(0, Level::Low, self.length);
///         } else if self.before == Level::Unknown {
///             drive.set(0, Level::Low, Time::from_base(0.));
///         }
///         self.before = inputs[0];
///     }
/// }
///
/// let us = |x: f64| Time::from_base(x * 1e-6);
/// let mut logic = Logic::new();
/// let (start, out) = (logic.net("start"), logic.net("out"));
/// logic.stimulus("steps", start, &[(us(0.), Level::Low), (us(3.), Level::High)])?;
/// let timer = OneShot { length: us(5.), before: Level::Unknown };
/// logic.block("timer", Box::new(timer), &[start], &[out]);
/// let mut simulation = Simulation::new(logic);
/// simulation.advance(Instant::new(us(20.)).unwrap())?;
/// assert_eq!(simulation.level_at(out, Instant::new(us(7.9)).unwrap()), Level::High);
/// assert_eq!(simulation.level(out), Level::Low);
/// # Ok::<(), electra_logic::LogicError>(())
/// ```
pub trait Block {
    /// Take the levels at an instant where an input has changed or a [wake](Drive::wake) is due.
    /// The call comes when all gates without delay have settled. If they change again at the same
    /// instant because of other blocks or flip-flops, there is another call. A call does not always bring
    /// another level: an input can have gone back at the same instant.
    /// The first call comes at time zero, with every input that has no level yet unknown.
    fn react(&mut self, now: Instant, inputs: &[Level], drive: &mut Drive<'_>);
}

pub(crate) enum Order {
    Set(usize, Level, Ticks),
    Wake(Ticks),
}

/// What a [`Block`] orders for its outputs.
pub struct Drive<'a> {
    pub(crate) orders: &'a mut Vec<Order>,
    /// Whether all times could be used.
    pub(crate) valid: bool,
}

impl Drive<'_> {
    /// Bring an output to a level after a time. Earlier orders for a later time are dropped.
    pub fn set(&mut self, output: usize, level: Level, after: Time) {
        match ticks(after) {
            Some(after) => self.orders.push(Order::Set(output, level, after)),
            None => self.valid = false,
        }
    }

    /// Call the block again after a time.
    pub fn wake(&mut self, after: Time) {
        match ticks(after) {
            Some(after) => self.orders.push(Order::Wake(after)),
            None => self.valid = false,
        }
    }
}
