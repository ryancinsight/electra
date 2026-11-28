"""Value-semantic smoke tests for native process measurement."""

from __future__ import annotations

import os
import sys
import unittest
import ctypes
from pathlib import Path


SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
from process_resource import file_identity, measure_process, verify_file_identities


class ProcessMeasurementTests(unittest.TestCase):
    """Exercise a real child process through the platform measurement path."""

    def environment(self) -> dict[str, str]:
        return dict(os.environ, CARGO_TARGET_DIR="D:/atlas/target")

    def test_captures_output_status_time_and_memory(self) -> None:
        reading = measure_process(
            [sys.executable, "-c", "print('measured-child')"],
            SCRIPTS,
            self.environment(),
        )
        self.assertEqual(reading.return_code, 0)
        self.assertEqual(reading.stdout.strip(), b"measured-child")
        self.assertEqual(reading.stderr, b"")
        self.assertGreater(reading.elapsed_ns, 0)
        self.assertGreater(reading.peak_memory_bytes, 0)

    def test_preserves_nonzero_exit_status(self) -> None:
        reading = measure_process(
            [sys.executable, "-c", "raise SystemExit(7)"],
            SCRIPTS,
            self.environment(),
        )
        self.assertEqual(reading.return_code, 7)

    def test_retires_a_descendant_before_returning(self) -> None:
        source = (
            "import subprocess, sys; "
            "child = subprocess.Popen([sys.executable, '-c', "
            "'import time; time.sleep(30)'], stdin=subprocess.DEVNULL, "
            "stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); "
            "print(child.pid, flush=True)"
        )
        reading = measure_process(
            [sys.executable, "-c", source],
            SCRIPTS,
            self.environment(),
        )
        child = int(reading.stdout.strip())
        self.assertFalse(self.process_is_running(child))

    @staticmethod
    def process_is_running(process: int) -> bool:
        if os.name != "nt":
            stat = Path(f"/proc/{process}/stat")
            if stat.is_file():
                return stat.read_text(encoding="utf-8").rsplit(") ", 1)[1][0] != "Z"
            try:
                os.kill(process, 0)
            except ProcessLookupError:
                return False
            return True
        synchronize = 0x00100000
        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel32.OpenProcess.argtypes = [ctypes.c_ulong, ctypes.c_int, ctypes.c_ulong]
        kernel32.OpenProcess.restype = ctypes.c_void_p
        kernel32.WaitForSingleObject.argtypes = [ctypes.c_void_p, ctypes.c_ulong]
        kernel32.WaitForSingleObject.restype = ctypes.c_ulong
        kernel32.CloseHandle.argtypes = [ctypes.c_void_p]
        kernel32.CloseHandle.restype = ctypes.c_int
        handle = kernel32.OpenProcess(synchronize, False, process)
        if not handle:
            return False
        try:
            return kernel32.WaitForSingleObject(handle, 0) == 0x00000102
        finally:
            kernel32.CloseHandle(handle)


class ArtifactIdentityTests(unittest.TestCase):
    """Reject a path whose content changes after manifest creation."""

    def test_replaced_artifact_fails(self) -> None:
        artifact = SCRIPTS / "tests" / "test_process_resource.py"
        identities = {str(artifact.resolve()): file_identity(artifact)}
        verify_file_identities(identities, [artifact])
        with self.assertRaisesRegex(ValueError, "artifact set"):
            verify_file_identities({}, [artifact])
        with self.assertRaisesRegex(ValueError, "identity changed"):
            verify_file_identities({str(artifact.resolve()): "0" * 64}, [artifact])


if __name__ == "__main__":
    unittest.main()
