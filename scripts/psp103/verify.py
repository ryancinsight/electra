"""Run only with an explicitly selected, trusted PSP103_VA 103.6.0 library."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from standards import (
    BETA,
    REFERENCE,
    SI,
    TOX,
    conductance_interval,
    manufactured,
    ratio,
)

ROOT = Path(__file__).resolve().parents[2]


def cases():
    for x in (40, 42, 44):
        gate, _ = manufactured(x)
        for sign in (1, -1):
            yield ("slope", x, sign), (sign, sign * gate, 0, 0, 0, 0, 0, 0, 0)
            yield (
                ("secant", x, sign),
                (sign, sign * gate, sign * 2**-24, 0, 0, 0, 0, 0, 0),
            )
    for gate in (0.25, 0.5, 1.0, 1.5):
        for drain in (1 / 1024, 0.125, 0.5, 1.0):
            yield ("dc", gate, drain), (1, gate, drain, 0, 0, 0, 0, 0, 0)
    for name, params in {
        "bare": (0, 0, 0, 0),
        "xcor": (0.75, 0, 0, 0),
        "sat": (0, 0.8, 0, 0),
        "body": (0, 0.8, 0.15, 0),
        "gate": (0, 0.8, 0.15, 0.1),
        "negative": (0, 0.8, 0.15, -0.1),
    }.items():
        for sign in (1, -1):
            for exchange in (False, True):
                d, s = (0, 0.5) if exchange else (0.5, 0)
                yield (
                    (name, sign, exchange),
                    (sign, sign * 1.5, sign * d, sign * s, -sign * 0.25, *params),
                )


def reference(root, model, rows):
    shutil.copyfile(model, root / "model.osdi")
    betn = BETA / (REFERENCE[2] * 3.9 / TOX)
    deck = ["PSP103 reference", ".temp 27"]
    commands = [".control", "pre_osdi ./model.osdi", "set numdgt=17", "op"]
    for i, (kind, g, d, s, b, x, sat, body, gate) in enumerate(rows):
        deck.extend(
            [
                f"N{i} d{i} g{i} s{i} b{i} mos{i}",
                f".model mos{i} PSP103_VA SWGEO=0 TYPE={kind} TR=27 QMC=0 NP=0 RS=0 MUE=0 "
                f"THESAT={sat} THESATB={body} THESATG={gate} XCOR={x} ALP=0 ALP1=0 ALP2=0 "
                f"CF=0 TOX=2.2n NEFF=5e23 VFB=-.95 BETN={betn:.17g} "
                "SWJUNCAP=0 SWIGATE=0 SWIMPACT=0 SWGIDL=0",
            ]
        )
        for pin, value in zip("dgsb", (d, g, s, b), strict=True):
            deck.append(f"v{pin}{i} {pin}{i} 0 {value:.17g}")
        commands.append(f"print i(vd{i}) @n{i}[gds]")
    (root / "test.cir").write_text(
        "\n".join(deck + commands + ["quit", ".endc", ".end", ""])
    )
    run = subprocess.run(
        ["ngspice", "-n", "-b", "test.cir"],
        cwd=root,
        capture_output=True,
        text=True,
        timeout=60,
        check=True,
    )
    assert not run.stderr and "warning" not in run.stdout.lower(), (
        run.stderr,
        run.stdout,
    )
    for i, (_, _, d, s, *_) in enumerate(rows):

        def read(field):
            (value,) = re.findall(
                rf"^{re.escape(field)}\s*=\s*(\S+)$", run.stdout, re.M
            )
            assert math.isfinite(float(value))
            return float(value)

        # OSDI adds a 1 fS shunt. Device gds uses internal forward orientation,
        # so only compare that slope at zero drain bias.
        yield -read(f"i(vd{i})") - 1e-15 * (d - s), read(f"@n{i}[gds]")


def native(root, rows, version):
    (root / "vectors").write_text("\n".join(" ".join(map(str, r)) for r in rows))
    src = f"={version}" if version else None
    dep = (
        json.dumps(src)
        if src
        else "{ path = " + json.dumps(str(ROOT / "crates/electra-circuit")) + " }"
    )
    (root / "Cargo.toml").write_text(f"""[package]
name="psp-qualification"
version="0.1.0"
edition="2024"
publish=false
[dependencies]
electra-circuit={dep}
aequitas={{version="=0.14.4",default-features=false}}
tracing="=0.1.45"
tracing-subscriber="=0.3.24"
[[test]]
name="compare"
path="compare.rs"
""")
    shutil.copy(Path(__file__).with_name("compare.rs"), root)
    if not src:
        shutil.copy(ROOT / "Cargo.lock", root)
    subprocess.run(
        ["cargo", "nextest", "run", "--release", "--test", "compare"],
        cwd=root,
        check=True,
        timeout=300,
    )
    for line in (root / "native").read_text().splitlines():
        a, b = map(float, line.split())
        yield a, b


def verify(model, version):
    matrix = dict(cases())
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        ref = dict(zip(matrix, reference(root, model, matrix.values()), strict=True))
        got = dict(zip(matrix, native(root, matrix.values(), version), strict=True))
    peak = 0.0
    secants = []
    diagnostic = {}
    for key, (current, slope) in ref.items():
        name, a, b = key
        actual, gd = got[key]
        if name == "slope":
            gate, target = manufactured(a)
            lo, hi = conductance_interval(gate, a)
            assert current == actual == 0
            # Native and VA constants differ. Bound each against its own
            # law, then use the native interval to bound their difference.
            assert lo < gd < hi, (key, lo, gd, hi)
            # SP residual budget 1e-12, per native electrostatic contract.
            assert abs(slope / target - 1) < 1e-12, (key, slope, target)
            assert abs(gd / slope - 1) <= max(abs(lo / slope - 1), abs(hi / slope - 1))
            peak = max(peak, abs(gd / slope - 1))
        elif name == "secant":
            gate, target = manufactured(a)
            lo, hi = conductance_interval(gate, a, 2**-24)
            # Each endpoint residual <= 1.5e-12, root slope > 6, charge
            # and slope < 160, normalized current > 1.5e-5.
            budget = 2 * (1.5e-12 / 6) * 160 / 1.5e-5
            secant = actual / (b * 2**-24)
            assert lo * (1 - budget) < secant < hi * (1 + budget)
            # Both use the same physical Vds. Bound the finite VA
            # excursion from the manufactured differential conductance.
            assert abs(current / (b * 2**-24 * target) - 1) < 2**-24 / 0.025
            secants.append(abs(actual / current - 1))
        elif name == "dc":
            assert current > 0 and actual > 0
            diagnostic[f"{a},{b}"] = actual / current - 1
        else:
            for measurements, constants in ((got, SI), (ref, REFERENCE)):
                value = measurements[key][0]
                forward = measurements[name, a, False][0]
                assert forward * a > 0
                # Current-ratio cancellation on the well-conditioned above-
                # threshold deck. Allow 256 unit-scale roundings in each path.
                assert abs(value / forward - (-1 if b else 1)) < 512 * math.ulp(1.0)
                if name == "xcor":
                    assert abs(
                        value / measurements["bare", a, b][0] - ratio(constants)
                    ) < 512 * math.ulp(1.0)
                if name == "body":
                    assert value == measurements["sat", a, b][0]
                    assert (
                        abs(measurements["gate", a, b][0])
                        < abs(value)
                        < abs(measurements["negative", a, b][0])
                    )
    for key, error in diagnostic.items():
        assert abs(error) <= 0.02, (key, error)
    print(
        json.dumps(
            {
                "model_sha256": hashlib.sha256(model.read_bytes()).hexdigest(),
                "count": len(matrix),
                "max_relative_gds_error": peak,
                "max_relative_secant_error": max(secants),
                "relative_current_error_by_vgs_vds": diagnostic,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--osdi", type=Path, required=True)
    parser.add_argument("--registry-version")
    args = parser.parse_args()
    verify(args.osdi, args.registry_version)
