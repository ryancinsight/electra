"""Value-semantic smoke tests for native process measurement."""

from __future__ import annotations

import ctypes
import os
import signal
import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch


SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
from process_resource import (
    _linux_group_rss,
    _memory_metric,
    _posix_group_is_live,
    file_identity,
    measure_process,
    verify_file_identities,
)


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


class ProcParsingTests(unittest.TestCase):
    def test_platform_memory_metric_names_the_observed_scope(self) -> None:
        with (
            patch("process_resource.os.name", "posix"),
            patch("process_resource.platform.system", return_value="Linux"),
        ):
            self.assertIn("process-group RSS", _memory_metric())
        with (
            patch("process_resource.os.name", "posix"),
            patch("process_resource.platform.system", return_value="Darwin"),
        ):
            self.assertEqual(_memory_metric(), "wait4 direct-process maximum resident set size")

    def test_vanishing_proc_member_is_not_a_sampling_failure(self) -> None:
        stat = Path("/proc/123/stat")
        with (
            patch.object(Path, "is_dir", return_value=True),
            patch.object(Path, "glob", return_value=[stat]),
            patch.object(
                Path,
                "read_text",
                side_effect=["123 (child) S 1 123", ProcessLookupError(3, "vanished")],
            ),
            patch("process_resource.os.sysconf", create=True, return_value=4096),
        ):
            self.assertEqual(_linux_group_rss(123), 0)

        with (
            patch.object(Path, "is_dir", return_value=True),
            patch.object(Path, "glob", return_value=[stat]),
            patch.object(Path, "read_text", side_effect=ProcessLookupError(3, "vanished")),
        ):
            self.assertFalse(_posix_group_is_live(123))

    def test_malformed_proc_member_is_reported(self) -> None:
        stat = Path("/proc/123/stat")
        with (
            patch.object(Path, "is_dir", return_value=True),
            patch.object(Path, "glob", return_value=[stat]),
            patch.object(Path, "read_text", return_value="malformed"),
            self.assertRaises(IndexError),
        ):
            _linux_group_rss(123)

        with (
            patch.object(Path, "is_dir", return_value=True),
            patch.object(Path, "glob", return_value=[stat]),
            patch.object(Path, "read_text", return_value="malformed"),
            self.assertRaises(IndexError),
        ):
            _posix_group_is_live(123)


@unittest.skipUnless(sys.platform.startswith("linux"), "Linux /proc evidence")
class LinuxResidentMemoryTests(unittest.TestCase):
    def test_process_group_sampler_observes_a_live_descendant(self) -> None:
        descendant = (
            "import sys; held=bytearray(4*1024*1024); "
            "print('ready', flush=True); sys.stdin.read(1)"
        )
        source = (
            "import subprocess, sys; "
            f"child=subprocess.Popen([sys.executable, '-c', {descendant!r}], "
            "stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True); "
            "print(child.stdout.readline().strip(), flush=True); sys.stdin.read(1); "
            "child.stdin.write('x'); child.stdin.flush(); raise SystemExit(child.wait())"
        )
        root = subprocess.Popen(
            [sys.executable, "-c", source],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
            start_new_session=True,
        )
        try:
            self.assertEqual(root.stdout.readline(), "ready\n")
            self.assertGreater(_linux_group_rss(root.pid), 0)
            root.stdin.write("x")
            root.stdin.flush()
            self.assertEqual(root.wait(timeout=5), 0)
        finally:
            if root.poll() is None:
                os.killpg(root.pid, signal.SIGKILL)
                root.wait(timeout=5)


if __name__ == "__main__":
    unittest.main()
