"""Manufactured solutions for a locally parameterized, uniform PSP 103.6 channel."""

from math import exp, hypot, log, sqrt

T = 300.15
BETA = 0.002
TOX = 2.2e-9
VFB = -0.95
DOPING = 5e23
# PSP 103.6 manual, constants table. Electra uses SI values instead.
REFERENCE = (1.3806505e-23, 1.6021918e-19, 8.8541878176e-12)
SI = (1.380649e-23, 1.602176634e-19, 8.8541878188e-12)


def material(constants):
    k, q, eps = constants
    vt = T * k / q
    gap = 1.179 - 9.025e-5 * T - 3.05e-7 * T * T
    mass = (1.045 + 4.5e-4 * T) * (0.523 + 1.4e-3 * T - 1.48e-6 * T * T)
    intrinsic = 2.5e25 * mass**0.75 * (T / 300) ** 1.5 * exp(-gap / (2 * vt))
    n = 2 * log(DOPING / intrinsic)
    g = sqrt(2 * q * eps * 11.8 * DOPING / vt) / (eps * 3.9 / TOX)
    return vt, n, g


def manufactured(x):
    """At equal endpoints dI/dVd follows by implicit differentiation of H²."""
    vt, n, g = material(REFERENCE)
    p = x - 1 + exp(-x)
    d = exp(-n) * (exp(x) - 1 - x - x * x / (2 + x * x))
    h = g * sqrt(p + d)
    alpha = 1 + g * (1 - exp(-x)) / (2 * sqrt(p))
    qi = g * g * d / (h + g * sqrt(p))
    slope = 1 - exp(-x) + exp(x - n) - exp(-n) * (1 + 4 * x / (2 + x * x) ** 2)
    derivative = g * g * d / (2 * h + g * g * slope)
    return VFB + vt * (x + h), BETA * vt * (qi + alpha) * derivative


def conductance_interval(gate, x, drain=0.0):
    """Bound the native analytic slope, including the two smoothing operations.

    On 39 < x <= 44 the bound 1e-12 covers exp(-x) and 45 exp(-n).
    At zero drain bias the common body shift is exactly zero. For
    positive d, the ordered lower bias grows with slope at most 1/2.
    Thus |shift'| <= (1 - .925/hypot(.925, .05))/4. This bounds both
    the gate and splitting displacement at the ordered source. Their
    combined effect on x is no larger since F_x − D > 0 implies
    0 < dx/dxg + dx/dn < 1. The effective drain increment lies
    between 0 and d/Vt. The finite secant is taken at fixed shifted
    gate between these two endpoints.
    For t=(x+hypot(x,.05))/2, 0 <= t-x <= .05²/(4x) and
    0 <= 1-t' <= .05²/(4x²). Bound q and dx/dn separately, then
    differentiate q = G (sqrt(P(t)+D)-sqrt(P(t))) in q dx/dn - dq/dn.
    """
    vt, n, g = material(SI)
    e = 1e-12

    def residual(y):
        field = y - 1 + exp(-y) + exp(y - n) - (y + 1) * exp(-n)
        return vt * (y + g * sqrt(field)) + VFB - gate

    # Strictly increasing, so two opposite signs enclose the solution.
    lo, hi = x - 1, x + 1
    for _ in range(24):
        mid = (lo + hi) / 2
        if residual(mid) < 0:
            lo = mid
        else:
            hi = mid
    lo -= 1e-7
    hi += 1e-7
    assert 39 < lo < hi <= 44 and residual(lo) < -e and residual(hi) > e
    # 0 < dx/dn < 1. Endpoint means and integrated derivatives
    # remain enclosed by the same positive interval products.
    displacement = (1 - 0.925 / hypot(0.925, 0.05)) * drain / (4 * vt)
    lo -= displacement
    hi += drain / vt
    assert 39 < lo < hi <= 44
    top = hi + 0.05**2 / (4 * lo)
    dl, du = exp(lo - n - drain / vt - e) - e, exp(hi - n + displacement)
    sl, su = sqrt(lo - 1 + dl), sqrt(top - 1 + e + du)
    pl, pu = sqrt(lo - 1), sqrt(top - 1 + e)
    dxl = g * dl / (2 * su + g * (1 + du))
    dxu = g * du / (2 * sl + g * (1 - e + dl))
    assert 0 < dxl < dxu < 1
    ql, qu = g * dl / (su + pu), g * du / (sl + pl)
    lower = ql * dxl * (
        1 + (1 - e) * (1 - 0.05**2 / (4 * lo**2)) / (2 * su * pu)
    ) + g * (dl * (1 - dxu) - e) / (2 * su)
    upper = qu * dxu * (1 + 1 / (2 * sl * pl)) + g * du * (1 - dxl) / (2 * sl)
    # AX=3. Since Vdsat >= Vt on these manufactured solutions,
    # 1 - Vdse/d <= (d/Vt)^3 / 3 < e by convexity.
    assert (drain / vt) ** 3 / 3 < e
    return BETA * vt * (1 - e) * lower, BETA * vt * upper


def ratio(constants):
    """XCOR ratio at Vsb=.25, Vds=.5, without lateral field or CLM."""
    vt, n, _ = material(constants)
    phi = vt * n

    def lower(a, b):
        return (a + b - hypot(a - b, 0.05 * phi)) / 2

    star = 0.25 - lower(lower(0.25, 0.75) + 0.95 * phi, 0) + lower(0.925 * phi, 0)
    bias = star + (0.5 - (hypot(0.5, 0.1) - 0.1)) / 2
    return (1 + 0.75 * bias) / (1 + 0.15 * bias)
