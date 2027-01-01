//! Numbers for random cases.
/// Generator of Marsaglia (xorshift).
pub struct Coin(pub u64);

impl Coin {
    /// Integer from 0 to below `n`.
    pub fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 33) as usize) % n
    }
}
