"""Failure cases for DHAT allocation evidence."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
from allocation_resource import (
    ALLOCATION_CEILINGS,
    enforce_allocation_ceilings,
    parse_dhat_profiles,
    parse_expected_processes,
    write_allocation_totals,
)


class AllocationEvidenceTests(unittest.TestCase):
    """Require one valid DHAT heap profile for every observed process."""

    PROFILE = {
        "dhatFileVersion": 2,
        "mode": "heap",
        "pps": [{"tb": 56_000, "tbk": 1_200}, {"tb": 789, "tbk": 34}],
    }

    def write_profile(self, directory: str, name: str = "one.json") -> Path:
        path = Path(directory) / name
        path.write_text(json.dumps(self.PROFILE), encoding="utf-8")
        return path

    def test_omitted_process_profile_fails(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            profile = self.write_profile(directory)
            with self.assertRaisesRegex(RuntimeError, "1 process profiles; expected 2"):
                parse_dhat_profiles([profile], 2)

    def test_omitted_workload_count_fails_before_measurement(self) -> None:
        with self.assertRaisesRegex(ValueError, "must name"):
            parse_expected_processes(["linear=1", "nonlinear=3"])

    def test_program_point_totals_aggregate_across_processes(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            profiles = [self.write_profile(directory, f"{index}.json") for index in range(2)]
            self.assertEqual(
                parse_dhat_profiles(profiles, 2),
                {"allocations": 2_468, "allocated_bytes": 113_578, "processes": 2},
            )

    def test_malformed_total_fails(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            self.PROFILE["pps"][0]["tbk"] = True
            try:
                profile = self.write_profile(directory)
                with self.assertRaisesRegex(RuntimeError, "malformed DHAT totals"):
                    parse_dhat_profiles([profile], 1)
            finally:
                self.PROFILE["pps"][0]["tbk"] = 1_200

    def test_allocation_ceilings_include_the_boundary(self) -> None:
        totals = {
            name: {**ceilings, "processes": 1}
            for name, ceilings in ALLOCATION_CEILINGS.items()
        }
        enforce_allocation_ceilings(totals)

    def test_allocation_ceiling_reports_unchanged_observation(self) -> None:
        totals = {
            name: {**ceilings, "processes": 1}
            for name, ceilings in ALLOCATION_CEILINGS.items()
        }
        totals["board"]["allocated_bytes"] += 1
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "observed.json"
            with self.assertRaisesRegex(
                RuntimeError, "board allocated_bytes observed 4294967297; ceiling 4294967296"
            ):
                write_allocation_totals(output, totals)
            self.assertEqual(json.loads(output.read_text(encoding="utf-8")), totals)


if __name__ == "__main__":
    unittest.main()
