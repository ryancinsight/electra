"""Independent ABCD synthesis for asymmetric, dispersive fixture calibration."""

from cmath import cosh, sinh
from contextlib import ExitStack
from math import pi


def line(z, loss, delay, omega):
    length = complex(loss, omega * delay)
    a, b = cosh(length), sinh(length)
    return a, z * b, b / z, a


def series(z):
    return 1, z, 0, 1


def shunt(y):
    return 1, 0, y, 1


def connect(*elements):
    a, b, c, d = 1, 0, 0, 1
    for e, f, g, h in elements:
        a, b, c, d = a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h
    return a, b, c, d


def scattering(abcd):
    a, b, c, d = abcd
    b, c = b / 50, c * 50
    total = a + b + c + d
    return (a + b - c - d) / total, 2 / total, 2 / total, (-a + b - c + d) / total


def observations(abcd):
    a, b, c, d = abcd
    # Z_in = (A Z + B)/(C Z + D), directly at short, open and load.
    return [
        ((u - 50 * v) / (u + 50 * v),)
        for u, v in [(b, d), (a, c), (50 * a + b, 50 * c + d)]
    ]


def generate(root):
    names = "launch exit thru target.s2p raw ls lo lm rs ro rm".split()
    with ExitStack() as stack:
        streams = [stack.enter_context((root / name).open("w")) for name in names]
        for stream in streams:
            print("# Hz S RI R 50", file=stream)
        for k in range(401):
            f = k * 25e6
            w = 2 * pi * f
            left = connect(
                series(0.4 + 1j * w * 1.2e-9),
                line(42.0, 0.09, 175e-12, w),
                shunt(0.0005 + 1j * w * 0.19e-12),
            )
            right = connect(
                series(0.8 + 1j * w * 0.31e-9),
                line(67.0, 0.17, 93e-12, w),
                shunt(0.002 + 1j * w * 0.39e-12),
            )
            target = connect(
                series(3.0 + 1j * w * 0.71e-9),
                shunt(1 / 300 + 1j * w * 0.35e-12),
                series(1.5 + 1j * w * 0.21e-9),
            )
            networks = [
                left,
                right,
                connect(left, right),
                target,
                connect(left, target, right),
            ]
            a, b, c, d = right
            samples = (
                [scattering(m) for m in networks]
                + observations(left)
                + observations((d, b, c, a))
            )
            for stream, values in zip(streams, samples, strict=True):
                print(f, *(n for z in values for n in (z.real, z.imag)), file=stream)
