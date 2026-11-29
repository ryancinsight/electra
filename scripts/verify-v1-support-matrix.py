"""Check that the beta support matrix names live fixtures and explicit limits."""

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MATRIX = ROOT / "docs" / "design-evidence.md"


def main() -> None:
    text = MATRIX.read_text(encoding="utf-8")
    required = (
        "### 1.0 beta evidence refresh",
        "| Components and analyses |",
        "| SPICE syntax |",
        "| KiCad interchange |",
        "| Physical quantities |",
        "| Presentation |",
        "| Field extraction |",
        "KiCad file formats",
        "KiCad SPICE simulation",
        "ngspice manual",
        "Verilog-A",
        "Unsupported KiCad versions",
        "scripts/verify-v1-support-matrix.py",
    )
    missing = [item for item in required if item not in text]
    if missing:
        raise SystemExit("support matrix is missing: " + ", ".join(missing))

    fixtures = (
        "crates/electra-circuit/tests/",
        "crates/electra-ac/tests/",
        "crates/electra-schematic/tests/kicad.rs",
        "integrations/kicad-board/fabrication_replay.py",
        "integrations/metis-probe/tests/",
        "integrations/iris-ac/tests/",
        "crates/electra-board-field/examples/heater_coupon/",
    )
    for fixture in fixtures:
        if not (ROOT / fixture).exists():
            raise SystemExit(f"support fixture is absent: {fixture}")

    print(f"v1 beta support matrix passed: {len(fixtures)} fixture roots")


if __name__ == "__main__":
    main()
