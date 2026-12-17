//! Exact vanishing of the three projected triangle areas for finite binary64 inputs.

use super::Triangle;

pub(super) fn collinear(triangle: Triangle) -> bool {
    let [a, b, c] = triangle.vertices;
    zero_area(
        [a.x.millimetres(), b.x.millimetres(), c.x.millimetres()],
        [a.y.millimetres(), b.y.millimetres(), c.y.millimetres()],
    ) && zero_area(
        [a.y.millimetres(), b.y.millimetres(), c.y.millimetres()],
        [a.z.millimetres(), b.z.millimetres(), c.z.millimetres()],
    ) && zero_area(
        [a.z.millimetres(), b.z.millimetres(), c.z.millimetres()],
        [a.x.millimetres(), b.x.millimetres(), c.x.millimetres()],
    )
}

// Each finite IEEE-754 value is sign × significand × 2^(shift − 1074).
// An area is the signed sum of six products. Accumulate their integer digits
// at a common scale of 2^-2148. The largest shift is 2 × 2045, and a product
// has at most 106 bits. 132 base-2^32 digits cover 4224 bits, including carry.
fn zero_area(x: [f64; 3], y: [f64; 3]) -> bool {
    let mut digits = [0_i128; 132];
    for (i, j) in [(0, 1), (1, 2), (2, 0)] {
        accumulate(&mut digits, x[i], y[j], 1);
        accumulate(&mut digits, x[j], y[i], -1);
    }
    let mut carry = 0_i128;
    for digit in digits {
        let sum = digit + carry;
        if sum & i128::from(u32::MAX) != 0 {
            return false;
        }
        carry = sum >> 32;
    }
    carry == 0
}

fn accumulate(digits: &mut [i128; 132], x: f64, y: f64, sign: i128) {
    let (mx, ex) = parts(x);
    let (my, ey) = parts(y);
    let mut product = u128::from(mx) * u128::from(my);
    let shift = ex + ey;
    let sign = if x.is_sign_negative() == y.is_sign_negative() {
        sign
    } else {
        -sign
    };
    for digit in &mut digits[shift / 32..] {
        if product == 0 {
            break;
        }
        let low =
            u32::try_from(product & u128::from(u32::MAX)).expect("invariant: masked to 32 bits");
        *digit += sign * (i128::from(low) << (shift % 32));
        product >>= 32;
    }
}

fn parts(value: f64) -> (u64, usize) {
    let raw = value.to_bits();
    let exponent = u16::try_from((raw >> 52) & 0x7ff).expect("invariant: exponent has 11 bits");
    let fraction = raw & ((1_u64 << 52) - 1);
    if exponent == 0 {
        (fraction, 0)
    } else {
        (fraction | (1_u64 << 52), usize::from(exponent - 1))
    }
}

#[cfg(test)]
mod tests {
    use super::super::FacetMesh;

    #[test]
    fn collinearity_survives_rounding_and_extreme_exponents() {
        for body in [
            "0 0 0 0.1 0.1 0.1 0.2 0.2 0.2",
            "0 0 0 1e200 1e200 1e200 2e200 2e200 2e200",
            "-1e308 -1e308 0 0 0 0 1e308 1e308 0",
        ] {
            let input = format!("mesh mm 1\nbody b\ntri {body}\nend");
            assert_eq!(FacetMesh::parse(&input).unwrap_err().line(), 3);
        }
        for side in ["1e-200", "5e-324", "1e308"] {
            let input = format!("mesh mm 1\nbody b\ntri 0 0 0 {side} 0 0 0 {side} 0\nend");
            assert_eq!(FacetMesh::parse(&input).unwrap().triangle_count(), 1);
        }
    }
}
