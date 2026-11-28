"""Replay fabrication export and adversarial readback against a saved KiCad board."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import pcbnew

from electra_pcb.fabricator import FabricationError, export, snapshot_csv


FIXTURE = Path(__file__).parent / "fixtures" / "fabrication.kicad_pcb"


def _replace(path, old, new):
    source = path.read_text(encoding="utf-8")
    if old not in source:
        raise AssertionError(f"mutation source {old!r} is absent from {path.name}")
    path.write_text(source.replace(old, new, 1), encoding="utf-8")


def _rejected(reader, snapshot, package, mutation):
    altered = package.parent / mutation
    shutil.copytree(package, altered)
    if mutation == "gerber-net":
        target = next(altered.glob("*-F_Cu.gbr"))
        _replace(target, "%TO.N,N1*%", "%TO.N,ALTERED*%")
    elif mutation == "profile-routing":
        target = next(altered.glob("*-Edge_Cuts.gbr"))
        _replace(target, "X40000000Y0D01*", "X20000000Y-14000000D01*")
    elif mutation == "excellon-diameter":
        target = next(path for path in altered.glob("*.drl") if "NPTH" not in path.name)
        _replace(target, "T1C0.400", "T1C0.500")
    elif mutation == "bom-designator":
        _replace(altered / "bom.csv", "J1", "J9")
    elif mutation == "placement-side":
        _replace(altered / "placement.pos", " bottom", " top")
    else:
        raise AssertionError(f"unknown mutation {mutation}")
    result = subprocess.run(
        [str(reader), "verify", str(altered)],
        input=snapshot,
        text=True,
        capture_output=True,
        check=False,
        timeout=60,
    )
    if result.returncode == 0 or "fabrication readback mismatch" not in result.stderr:
        raise AssertionError(
            f"{mutation} was accepted: code={result.returncode}, stderr={result.stderr!r}"
        )


def main():
    reader = Path(sys.argv[1] if len(sys.argv) > 1 else "target/debug/electra-fabrication")
    kicad_cli = sys.argv[2] if len(sys.argv) > 2 else "kicad-cli"
    board = pcbnew.LoadBoard(str(FIXTURE))
    snapshot = snapshot_csv(board)
    with tempfile.TemporaryDirectory(prefix="electra-fabrication-") as temporary:
        interrupted = Path(temporary) / "interrupted"
        try:
            export(
                FIXTURE,
                interrupted,
                kicad_cli=kicad_cli,
                reader=reader,
                timeout=0.05,
            )
        except FabricationError:
            if interrupted.exists():
                raise AssertionError("interrupted export left its fresh output directory")
        else:
            raise AssertionError("short export deadline unexpectedly completed")
        package = Path(temporary) / "package"
        summary = export(
            FIXTURE,
            package,
            kicad_cli=kicad_cli,
            reader=reader,
            timeout=300,
        )
        observed = (
            summary.grid_nm,
            summary.layers,
            summary.pads,
            summary.plated_holes,
            summary.non_plated_holes,
            summary.bom_designators,
            summary.placements,
        )
        expected = (
            1_000,
            ("F.Cu", "In1.Cu", "In2.Cu", "B.Cu"),
            6,
            4,
            1,
            4,
            4,
        )
        if observed != expected:
            raise AssertionError(f"fabrication summary {observed!r} != {expected!r}")
        for mutation in (
            "gerber-net",
            "profile-routing",
            "excellon-diameter",
            "bom-designator",
            "placement-side",
        ):
            _rejected(reader, snapshot, package, mutation)
    print("fabrication replay passed: 4 copper layers, 6 pads, 5 holes, 4 placements")


if __name__ == "__main__":
    main()
