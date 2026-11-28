"""Failure and boundary cases for release-workload measurement."""
import argparse
import importlib.util
import sys
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "measure-resource-budgets.py"
sys.path.insert(0, str(SCRIPT.parent))
SPEC = importlib.util.spec_from_file_location("measure_resource_budgets", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
MEASURE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MEASURE
SPEC.loader.exec_module(MEASURE)


class ResourcePolicyTests(unittest.TestCase):
    def test_incomplete_workload_output_fails(self) -> None:
        cases = (
            (lambda: MEASURE.assert_linear("1 2 3 1e-3 0"), "residual"),
            (
                lambda: MEASURE.assert_test_binary("test result: ok. 1 passed; 0 failed", ["a", "b"]),
                "all 2 cases",
            ),
            (lambda: MEASURE.assert_board("baseline []"), "acceptance marker"),
        )
        for action, message in cases:
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                action()

    def test_capacity_boundaries_and_sample_counts(self) -> None:
        self.assertEqual(MEASURE.next_binary_capacity(31_255_000, 1_000_000), 64_000_000)
        self.assertEqual(MEASURE.next_binary_capacity(32_000_000, 1_000_000), 64_000_000)
        self.assertEqual(MEASURE.next_binary_capacity(0, 1_000_000), 2_000_000)
        with self.assertRaisesRegex(ValueError, "positive quantum"):
            MEASURE.next_binary_capacity(1, 0)
        for value in ("0", "-1"):
            with self.subTest(value=value), self.assertRaisesRegex(argparse.ArgumentTypeError, "positive"):
                MEASURE.positive_count(value)
