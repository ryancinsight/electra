//! Storage indices shared by the sweep and connectivity forest.

pub(super) trait Index: Copy + Ord {
    // The exclusive end of each index range is at most MAX, leaving MAX unused.
    const OPEN_REPORTED: Self;

    /// Store a position below the length of an index range.
    fn encode(position: usize) -> Self;
    fn position(self) -> usize;
}

impl Index for u32 {
    const OPEN_REPORTED: Self = Self::MAX;

    fn encode(position: usize) -> Self {
        position as Self
    }

    fn position(self) -> usize {
        self as usize
    }
}

impl Index for usize {
    const OPEN_REPORTED: Self = Self::MAX;

    fn encode(position: usize) -> Self {
        position
    }

    fn position(self) -> usize {
        self
    }
}

pub(super) fn root<I: Index>(parents: &mut [I], mut index: I) -> I {
    loop {
        let position = index.position();
        let parent = parents[position];
        if parent == index {
            return index;
        }
        let grandparent = parents[parent.position()];
        parents[position] = grandparent;
        index = grandparent;
    }
}
