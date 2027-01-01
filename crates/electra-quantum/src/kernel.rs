//! Product of a small matrix with some of the bits of a long vector.
use eunomia::Complex64;

/// Multiply `state` in place by a matrix of 2^k rows that acts on the `k` bits in `bits`.
/// The first of these is bit 0 of the rows and columns of the matrix.
pub(crate) fn apply(state: &mut [Complex64], matrix: &[Complex64], bits: &[usize]) {
    if let [bit] = *bits {
        return apply_one(state, matrix, bit);
    }
    let size = 1_usize << bits.len();
    debug_assert_eq!(matrix.len(), size * size);
    let mut sorted = bits.to_vec();
    sorted.sort_unstable();
    let offsets: Vec<usize> = (0..size)
        .map(|k| (0..bits.len()).map(|b| (k >> b & 1) << bits[b]).sum())
        .collect();
    let mut part = vec![Complex64::new(0., 0.); size];
    for rest in 0..state.len() >> bits.len() {
        // Put a zero at each of the bits.
        let base = sorted.iter().fold(rest, |index, bit| {
            let low = index & ((1 << bit) - 1);
            (index - low) << 1 | low
        });
        for (value, offset) in part.iter_mut().zip(&offsets) {
            *value = state[base + offset];
        }
        for (row, offset) in matrix.chunks_exact(size).zip(&offsets) {
            let products = row.iter().zip(&part).map(|(m, v)| *m * *v);
            state[base + offset] = products.fold(Complex64::new(0., 0.), |sum, x| sum + x);
        }
    }
}

fn apply_one(state: &mut [Complex64], matrix: &[Complex64], bit: usize) {
    let &[a, b, c, d] = matrix else {
        unreachable!("a matrix for one bit")
    };
    for pair in state.chunks_exact_mut(2 << bit) {
        let (zeros, ones) = pair.split_at_mut(1 << bit);
        for (zero, one) in zeros.iter_mut().zip(ones) {
            (*zero, *one) = (a * *zero + b * *one, c * *zero + d * *one);
        }
    }
}
