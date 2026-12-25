//! SplitMix64 for repeatable engineering simulations.
pub(super) struct Uniform(pub(super) u64);
impl Uniform {
    const STEP: u64 = 0x9e3779b97f4a7c15;

    /// Generator of one draw in a study. Each draw has its own, so it does not matter in
    /// which order and on which thread they run.
    pub(super) fn of_draw(seed: u64, draw: usize) -> Self {
        let mut numbers = Self(seed.wrapping_add(Self::STEP.wrapping_mul(draw as u64)));
        Self(numbers.bits())
    }
    fn bits(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(Self::STEP);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    pub(super) fn next(&mut self) -> f64 {
        (self.bits() >> 11) as f64 / 9007199254740992.
    }
}
