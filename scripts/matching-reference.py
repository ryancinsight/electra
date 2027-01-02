"""Compare Electra against independently stamped series RLC loads in ngspice."""
import ctypes
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def simulate(deck, work):
    if shutil.which("ngspice"):
        path = work / "case.cir"
        path.write_text(deck)
        subprocess.run(["ngspice", "-b", str(path)], cwd=work, check=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    else:
        # KiCad embeds this same shared implementation. This fallback runs
        # once per child process so no vectors or options survive a case.
        subprocess.run([sys.executable, str(Path(__file__).resolve()), "--shared"],
                       cwd=work, input=deck, text=True, check=True)
    fields = (work / "out.dat").read_text().split()
    if len(fields) != 2:
        raise ValueError(fields)
    return float(fields[1])


def main():
    rows = sys.stdin.read().splitlines()
    cases = {(f, q, r) for f in [220e3, 1e6, 2e6, 4e6]
             for q in [10., 100.] for r in [0.9, 1., 1.1]}
    worst = 0.
    for row in rows:
        f, q, ratio, gain = map(float, row.split())
        cases.remove((f, q, ratio))
        deck = f"""Loaded ultrasonic drive
Vdrive src 0 AC 1
Rs src a 50
Rloss a b {250/q}
Lmatch b load {250/(math.tau*f)}
Cload load r {1/(250*math.tau*f)}
Rload r 0 25
.control
set numdgt=17
ac lin 1 {f*ratio} {f*ratio}
wrdata out.dat mag(v(r))
quit
.endc
.end
"""
        with tempfile.TemporaryDirectory() as directory:
            volts = simulate(deck, Path(directory))
        reference = 4 * 50 * volts**2 / 25
        if not math.isclose(gain, reference, rel_tol=1e-9, abs_tol=1e-12):
            raise ValueError((row, reference))
        worst = max(worst, abs(reference-gain))
    if cases:
        raise ValueError(cases)
    print(f"{len(rows)} ngspice AC comparisons, max absolute gain error {worst:.3g}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--shared"]:
        lib = ctypes.CDLL("libngspice.so.0")
        if lib.ngSpice_Init(None, None, None, None, None, None, None):
            raise RuntimeError("ngspice initialization")
        Path("case.cir").write_text(sys.stdin.read().replace("quit\n", ""))
        if lib.ngSpice_Command(b"source case.cir"):
            raise RuntimeError("ngspice source")
    else:
        main()
