"""Recompute the trace references with methods that share nothing with Electra's.

Series impedance: finite volumes for the vector potential in and around the copper, on a graded
half plane with a sparse direct solve. Capacitance of thick striplines: exact Schwarz-Christoffel
map. Capacitance of microstrips: finite volumes for the potential. The finite-volume results are
extrapolated from two meshes. Needs NumPy, SciPy and mpmath.
"""
import argparse
import csv
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

FIXTURE = Path(__file__).resolve().parents[1] / "crates/electra-board-field/tests/fixtures/trace.csv"
MU0 = 1.25663706127e-6
RHO = 1.7241e-8
UM = 1e-6
SWEEP = [1e3, 1e5, 1e6, 2e6, 1e7, 1e8]
# Track width and thickness, gap, plane width and thickness in micrometres, and frequencies.
LOOPS = [((500, 35, 200, 10_000, 35), SWEEP), ((200, 35, 100, 4_000, 35), SWEEP),
         ((300, 35, 100, 300, 35), SWEEP), ((1_000, 70, 100, 3_000, 35), [1e7]),
         ((3_000, 105, 200, 5_000, 105), [1e6]), ((10_000, 35, 100, 50_000, 35), [1e7])]
# Track width, copper thickness, substrate height and relative permittivity.
MICROSTRIPS = [(500, 35, 200, 4.3), (200, 35, 100, 4.3), (300, 35, 200, 1.0),
               (1500, 35, 800, 4.3), (100, 18, 200, 10.2), (500, 35, 200, 80.0),
               (500, 35, 200, 1000.0)]
# Track width and copper thickness, centred between planes 1000 apart.
STRIPLINES = [(1000, 100), (500, 50), (200, 87.5), (2000, 200)]


def graded(points, sizes, ratio):
    """Faces through every point, with cells that grow geometrically away from each point."""
    faces = [points[0]]
    for a, b, low, high in zip(points, points[1:], sizes, sizes[1:]):
        left, right = [0.0], [0.0]
        while left[-1] + right[-1] < b - a:
            if low <= high:
                left.append(left[-1] + low)
                low *= ratio
            else:
                right.append(right[-1] + high)
                high *= ratio
        scale = (b - a) / (left[-1] + right[-1])
        faces += [a + scale * v for v in left[1:]] + [b - scale * v for v in right[-2::-1]]
        faces[-1] = b
    return np.array(faces)


def laplacian(links, order):
    a, b, g = (np.concatenate([np.ravel(link[k]) for link in links]) for k in range(3))
    return sp.csc_matrix((np.r_[g, g, -g, -g], (np.r_[a, b, a, b], np.r_[a, b, b, a])), (order, order))


def loop(track, plane, frequencies, n):
    """Resistance and inductance per metre. Conductors are (bottom, width, thickness)."""
    size = max(track[1], plane[1], track[0] + track[2])
    far = 400 * size
    skin = (RHO / (np.pi * max(frequencies) * MU0)) ** 0.5
    fine, ratio = min(skin / 3, track[2] / 6, plane[2] / 6) / n, 1 + 0.25 / n
    faces = sorted({plane[0], plane[0] + plane[2], track[0], track[0] + track[2]})
    edges = sorted({track[1] / 2, plane[1] / 2})
    x = graded([0.0, *edges, far], [track[1] / 12 / n, *[fine] * len(edges), far], ratio)
    y = graded([-far, *faces, far], [far, *[fine] * len(faces), far], ratio)
    dx, dy = np.diff(x), np.diff(y)
    xc, yc = (x[1:] + x[:-1]) / 2, (y[1:] + y[:-1]) / 2
    k = np.arange(len(dx) * len(dy)).reshape(len(dx), len(dy))
    matrix = laplacian([
        (k[:-1], k[1:], dy[None, :] / np.diff(xc)[:, None] / MU0),
        (k[:, :-1], k[:, 1:], dx[:, None] / np.diff(yc)[None, :] / MU0),
    ], k.size)
    outer = np.zeros(k.shape)  # the potential vanishes on the far faces
    outer[-1] += dy / (dx[-1] / 2)
    outer[:, 0] += dx / (dy[0] / 2)
    outer[:, -1] += dx / (dy[-1] / 2)
    matrix = matrix + sp.diags(outer.ravel() / MU0)
    xx, yy = np.meshgrid(xc, yc, indexing="ij")
    area = dx[:, None] * dy[None, :]
    sigma = [(((xx < c[1] / 2) & (yy > c[0]) & (yy < c[0] + c[2])) * area / RHO).ravel()
             for c in (track, plane)]
    result = []
    for frequency in frequencies:
        omega = 2 * np.pi * frequency
        lu = spl.splu(sp.csc_matrix(matrix + 1j * omega * sp.diags(sigma[0] + sigma[1])))
        potential = [lu.solve(s.astype(complex)) for s in sigma]
        admittance = np.array([[2 * ((i == j) * sigma[i].sum() - 1j * omega * (sigma[i] @ potential[j]))
                                for j in range(2)] for i in range(2)])
        volts = np.linalg.solve(admittance, [1.0, -1.0])
        impedance = volts[0] - volts[1]
        result.append((impedance.real, impedance.imag / omega))
    return np.array(result)


def microstrip(width, thickness, height, permittivity, n):
    """Capacitance per metre over the vacuum permittivity, from the field energy."""
    far = 300 * max(width, height)
    fine, ratio = min(thickness, height) / 8 / n, 1 + 0.25 / n
    x = graded([0.0, width / 2, far], [width / 10 / n, fine, far], ratio)
    y = graded([0.0, height, height + thickness, far], [2 * fine, fine, fine, far], ratio)
    dx, dy = np.diff(x), np.diff(y)
    k = np.arange(len(x) * len(y)).reshape(len(x), len(y))
    epsilon = np.where((y[1:] + y[:-1]) / 2 < height, permittivity, 1.0)
    tall = np.convolve(epsilon * dy / 2, [1, 1])
    wide = np.convolve(dx / 2, [1, 1])
    matrix = laplacian([
        (k[:-1], k[1:], tall[None, :] / dx[:, None]),
        (k[:, :-1], k[:, 1:], wide[:, None] * (epsilon / dy)[None, :]),
    ], k.size).tocsr()
    xx, yy = np.meshgrid(x, y, indexing="ij")
    slack = 1e-9 * height
    track = ((xx < width / 2 + slack) & (abs(yy - height - thickness / 2) < thickness / 2 + slack)).ravel()
    ground = ((yy == 0) | (yy == y[-1]) | (xx == x[-1])).ravel()
    free = ~(track | ground)
    volts = track.astype(float)
    volts[free] = spl.spsolve(matrix[free][:, free].tocsc(), -(matrix[free] @ volts))
    return 2 * float(volts @ (matrix @ volts))


def stripline(width, thickness, spacing=1000):
    """Exact capacitance per metre over the permittivity, from a map of one quarter to a half plane.

    The corners of the quarter (0, t/2), (w/2, t/2), (w/2, 0), infinity and (0, b/2) go to
    p1, p2, 0, 1 and infinity.
    """
    mp.mp.dps = 20

    def lengths(p1, p2):
        slope = lambda s: mp.sqrt(abs(s - p2) / (abs(s - p1) * abs(s))) / abs(s - 1)
        half = mp.pi * mp.sqrt((1 - p2) / (1 - p1))
        side = lambda a, b: mp.quad(slope, [a, (a + b) / 2, b]) / half
        return side(p1, p2), side(p2, 0)

    def points(u, v):
        return -mp.exp(u) - mp.exp(v), -mp.exp(v)

    def error(u, v):
        top, side = lengths(*points(u, v))
        return top - mp.mpf(width) / spacing, side - mp.mpf(thickness) / spacing

    p1, _ = points(*mp.findroot(error, (0.5, -2), tol=1e-14))
    modulus = p1 / (p1 - 1)
    return float(4 * mp.ellipk(modulus) / mp.ellipk(1 - modulus))


def references(coarse, fine):
    """All rows. Two meshes give the value for a vanishing cell size."""
    def limit(solve, order):
        a, b = solve(coarse), solve(fine)
        return b + (b - a) / ((fine / coarse) ** order - 1)

    for (width, thickness, gap, plane, under), sweep in LOOPS:
        track, ground = ((under + gap) * UM, width * UM, thickness * UM), (0.0, plane * UM, under * UM)
        for frequency, (r, l) in zip(sweep, limit(lambda n: loop(track, ground, sweep, n), 2)):
            yield "loop", width, thickness, gap, plane, under, "", f"{frequency:.0f}", r, l
    for width, thickness, height, permittivity in MICROSTRIPS:
        # The field at the corners lowers the order to four thirds.
        value = limit(lambda n: microstrip(width * UM, thickness * UM, height * UM, permittivity, n), 4 / 3)
        yield "microstrip", width, thickness, height, "", "", permittivity, "", value, ""
    for width, thickness in STRIPLINES:
        yield "stripline", width, thickness, "", "", "", "", "", stripline(width, thickness), ""


def text(row):
    return [f"{v:.7g}" if isinstance(v, float) else str(v) for v in row]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the fixture")
    parser.add_argument("--meshes", type=float, nargs=2, default=(2.0, 4.0), metavar=("COARSE", "FINE"))
    args = parser.parse_args()
    rows = [text(row) for row in references(*args.meshes)]
    if args.write:
        with FIXTURE.open("w", newline="") as file:
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow("kind width_um thickness_um gap_um plane_um plane_thickness_um permittivity "
                            "frequency_hz ohm_per_m_or_capacitance henry_per_m".split())
            writer.writerows(rows)
        return
    with FIXTURE.open(newline="") as file:
        saved = list(csv.reader(file))[1:]
    worst = 0.0
    for old, new in zip(saved, rows, strict=True):
        if old[:8] != new[:8]:
            raise SystemExit(f"fixture rows differ: {old} {new}")
        for a, b in zip(old[8:], new[8:]):
            if a:
                worst = max(worst, abs(float(b) / float(a) - 1))
    print(f"{len(rows)} references, largest relative difference {worst:.1e}")
    if worst > 1e-3:
        raise SystemExit("a reference differs from its fixture")


if __name__ == "__main__":
    main()
