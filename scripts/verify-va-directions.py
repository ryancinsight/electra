"""Differential public Dual check using exact rational products of binary64 inputs."""
from fractions import Fraction
import math
from pathlib import Path
import random
import struct
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent.parent
RUST = """
use electra_va::Dual;
use std::io::{self, BufRead};
fn main() {
    for row in io::stdin().lock().lines() {
        let row = row.unwrap();
        let mut words = row.split_whitespace()
            .map(|v| f64::from_bits(u64::from_str_radix(v, 16).unwrap()));
        let mut dual = || Dual { v: words.next().unwrap(), d: [words.next().unwrap()] };
        let (x, y) = (dual(), dual());
        println!("{:016x} {:016x}", (x / y).d[0].to_bits(), x.atan2(y).d[0].to_bits());
    }
}
"""


def inputs():
    # Exponent boundaries for subnormal, reciprocal, square and overflow.
    exponents = [-1074, -1055, -1023, -1022, -1000, -700, -600, -513, -512,
                 -4, -1, 0, 1, 4, 511, 512, 513, 700, 980, 1023]
    generator = random.Random(526)

    def scalar():
        m = generator.uniform(1., 1.99) * generator.choice([-1, 1])
        return math.ldexp(m, generator.choice(exponents))

    yield from ((scalar(), scalar(), scalar(), scalar()) for _ in range(12000))
    yield from ((scalar(), 0., scalar(), scalar()) for _ in range(3000))
    yield from ((scalar(), scalar(), scalar(), 0.) for _ in range(3000))
    for _ in range(1000):
        x, y = scalar(), scalar()
        yield x, x, y, y


def evaluate(points):
    with tempfile.TemporaryDirectory() as work:
        directory = Path(work)
        source = directory / "directions.rs"
        source.write_text(RUST)
        subprocess.run(["cargo", "build", "--locked", "--release", "-p", "electra-va",
                        "--target-dir", work], cwd=ROOT, check=True, timeout=120)
        library = directory / "release" / "libelectra_va.rlib"
        subprocess.run(["rustc", "--edition=2024", "-O", str(source), "--extern",
                        f"electra_va={library}", "-o", str(directory / "directions")],
                       cwd=ROOT, check=True, timeout=60)
        data = "".join(" ".join(struct.pack(">d", v).hex() for v in p) + "\n" for p in points)
        return subprocess.run([str(directory / "directions")], text=True, input=data,
                              stdout=subprocess.PIPE, check=True, timeout=60).stdout.splitlines()


def main():
    points = list(inputs())
    count, largest = [0, 0], [0., 0.]
    for p, row in zip(points, evaluate(points), strict=True):
        x, dx, y, dy = map(Fraction, p)
        cross = dx * y - x * dy
        for index, (word, exact) in enumerate(zip(
                row.split(), (cross / (y*y), cross / (x*x + y*y)), strict=True)):
            if index == 0 and not math.isfinite(p[0] / p[2]):
                continue  # Division itself must be representable.
            try:
                expected = float(exact)
            except OverflowError:
                continue  # The exact directional result is outside binary64.
            actual, = struct.unpack(">d", bytes.fromhex(word))
            distance = abs(actual - expected) / math.ulp(expected)
            if not math.isfinite(actual) or (cross == 0 and actual != 0):
                raise ArithmeticError((p, index, expected, actual))
            count[index] += 1
            largest[index] = max(largest[index], distance)
    # Report observed rounding separately from the finite and exact-cancellation gates.
    print(f"quotient and angle comparisons {count}, maximum observed ulps {largest}")


if __name__ == "__main__":
    main()
