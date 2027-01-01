"""Native process memory and machine identity for resource measurements."""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import math
import os
import platform
import signal
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path


CLEANUP_TIMEOUT_SECONDS = 5.0
RSS_SAMPLE_SECONDS = 0.001


@dataclass(frozen=True)
class ProcessReading:
    """Observed direct-process metrics and captured byte streams."""

    elapsed_ns: int
    peak_memory_bytes: int
    return_code: int
    stdout: bytes
    stderr: bytes


def file_identity(path: Path) -> str:
    """Return the SHA-256 content identity of one pinned artifact."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_file_identities(identities: object, paths: list[Path]) -> None:
    """Reject missing, extra, replaced, or malformed pinned artifacts."""
    if not isinstance(identities, dict):
        raise ValueError("workload manifest has no artifact identities")
    expected = {str(path.resolve()) for path in paths}
    if set(identities) != expected:
        raise ValueError("workload manifest artifact set does not match its entry points")
    for path in paths:
        resolved = path.resolve()
        recorded = identities[str(resolved)]
        if not isinstance(recorded, str) or file_identity(resolved) != recorded:
            raise ValueError(f"workload artifact identity changed: {resolved}")


def positive_count(value: str) -> int:
    """Parse a strictly positive repetition count."""
    count = int(value)
    if count <= 0:
        raise argparse.ArgumentTypeError("count must be positive")
    return count


def _windows_job_peak(job: int, atlas_scripts: Path) -> int:
    """Return aggregate peak committed bytes for a completed Windows job."""
    sys.path.insert(0, str(atlas_scripts))
    try:
        import windows_process

        information = windows_process._ExtendedLimitInformation()
        kernel32 = windows_process._kernel32()
        kernel32.QueryInformationJobObject.argtypes = [
            ctypes.c_void_p,
            ctypes.c_int,
            ctypes.c_void_p,
            ctypes.c_ulong,
            ctypes.POINTER(ctypes.c_ulong),
        ]
        kernel32.QueryInformationJobObject.restype = ctypes.c_int
        returned = ctypes.c_ulong()
        if not kernel32.QueryInformationJobObject(
            ctypes.c_void_p(job),
            windows_process._JOB_OBJECT_EXTENDED_LIMIT_INFORMATION,
            ctypes.byref(information),
            ctypes.sizeof(information),
            ctypes.byref(returned),
        ):
            raise ctypes.WinError(ctypes.get_last_error())
        return int(information.peak_job_memory_used)
    finally:
        sys.path.remove(str(atlas_scripts))


def _measure_windows(
    command: list[str], cwd: Path, environment: dict[str, str]
) -> ProcessReading:
    target = Path(environment["CARGO_TARGET_DIR"])
    atlas_scripts = target.parent / "scripts"
    sys.path.insert(0, str(atlas_scripts))
    job = None
    try:
        import windows_process

        job = windows_process.create_kill_job()
        started = time.perf_counter_ns()
        process = subprocess.Popen(
            command,
            cwd=cwd,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            creationflags=windows_process.CREATE_SUSPENDED,
        )
        windows_process.assign_process(job, process)
        windows_process.resume(process)
        stdout, stderr = process.communicate()
        elapsed = time.perf_counter_ns() - started
        cleanup_error = windows_process.terminate_job(job, CLEANUP_TIMEOUT_SECONDS)
        peak = _windows_job_peak(job, atlas_scripts)
        close_error = windows_process.close_job(job)
        job = None
        if cleanup_error is not None:
            raise RuntimeError(cleanup_error)
        if close_error is not None:
            raise RuntimeError(close_error)
        return ProcessReading(elapsed, peak, int(process.returncode), stdout, stderr)
    finally:
        if job is not None:
            import windows_process

            windows_process.close_job(job)
        sys.path.remove(str(atlas_scripts))


def _measure_posix(
    command: list[str], cwd: Path, environment: dict[str, str]
) -> ProcessReading:
    with tempfile.TemporaryFile() as stdout_file, tempfile.TemporaryFile() as stderr_file:
        started = time.perf_counter_ns()
        process = subprocess.Popen(
            command,
            cwd=cwd,
            env=environment,
            stdout=stdout_file,
            stderr=stderr_file,
            start_new_session=True,
        )
        peak = 0
        while True:
            peak = max(peak, _linux_group_rss(process.pid))
            waited, status, usage = os.wait4(process.pid, os.WNOHANG)
            if waited == process.pid:
                break
            time.sleep(RSS_SAMPLE_SECONDS)
        elapsed = time.perf_counter_ns() - started
        process.returncode = os.waitstatus_to_exitcode(status)
        _retire_posix_group(process.pid)
        stdout_file.seek(0)
        stderr_file.seek(0)
        direct_peak = int(usage.ru_maxrss)
        if platform.system() != "Darwin":
            direct_peak *= 1024
        peak = max(peak, direct_peak)
        return ProcessReading(
            elapsed,
            peak,
            int(process.returncode),
            stdout_file.read(),
            stderr_file.read(),
        )


def _linux_group_rss(group: int) -> int:
    """Sample aggregate resident bytes for live members of one process group."""
    proc = Path("/proc")
    if not proc.is_dir():
        return 0
    resident_pages = 0
    for stat in proc.glob("[0-9]*/stat"):
        try:
            stat_text = stat.read_text(encoding="utf-8")
        except (FileNotFoundError, ProcessLookupError):
            continue
        suffix = stat_text.rsplit(") ", 1)[1].split()
        if int(suffix[2]) != group or suffix[0] == "Z":
            continue
        try:
            statm_text = (stat.parent / "statm").read_text(encoding="utf-8")
        except (FileNotFoundError, ProcessLookupError):
            continue
        resident_pages += int(statm_text.split()[1])
    return resident_pages * int(os.sysconf("SC_PAGE_SIZE"))


def _retire_posix_group(group: int) -> None:
    """Terminate descendants and wait until no live group member remains."""
    try:
        os.killpg(group, signal.SIGKILL)
    except ProcessLookupError:
        return
    deadline = time.monotonic() + CLEANUP_TIMEOUT_SECONDS
    while _posix_group_is_live(group):
        if time.monotonic() >= deadline:
            raise RuntimeError(
                f"process group did not exit within {CLEANUP_TIMEOUT_SECONDS:g} seconds"
            )
        time.sleep(0.005)


def _posix_group_is_live(group: int) -> bool:
    """Report executable group members; Linux zombies no longer run code."""
    proc = Path("/proc")
    if proc.is_dir():
        for stat in proc.glob("[0-9]*/stat"):
            try:
                stat_text = stat.read_text(encoding="utf-8")
            except (FileNotFoundError, ProcessLookupError):
                continue
            suffix = stat_text.rsplit(") ", 1)[1].split()
            if int(suffix[2]) == group and suffix[0] != "Z":
                return True
        return False
    try:
        os.killpg(group, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        # Darwin can deny a signal-zero probe between successful SIGKILL
        # and reaping. Only ESRCH proves absence. A persistent denial must
        # still hit the caller's cleanup deadline.
        return True
    return True


def measure_process(
    command: list[str], cwd: Path, environment: dict[str, str]
) -> ProcessReading:
    """Measure one process tree; the caller's bounded runner owns its deadline."""
    if os.name == "nt":
        return _measure_windows(command, cwd, environment)
    return _measure_posix(command, cwd, environment)


def _run_text(command: list[str], cwd: Path) -> str:
    result = subprocess.run(
        command, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"identity command failed with {result.returncode}: {command!r}\n{result.stderr}"
        )
    return result.stdout.strip()


def machine_identity(root: Path, manifest: dict[str, object]) -> dict[str, object]:
    """Record the hardware and exact tool versions that qualify a budget."""
    import mmap

    identity: dict[str, object] = {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
        "logical_cpus": os.cpu_count(),
        "python": sys.version.splitlines()[0],
        "timer_resolution_ns": math.ceil(time.get_clock_info("perf_counter").resolution * 1e9),
        "memory_page_bytes": int(mmap.PAGESIZE),
        "memory_metric": _memory_metric(),
    }
    if os.name == "nt":
        import winreg

        with winreg.OpenKey(
            winreg.HKEY_LOCAL_MACHINE,
            r"HARDWARE\DESCRIPTION\System\CentralProcessor\0",
        ) as key:
            identity["processor"] = winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
        identity["processor_topology"] = json.loads(
            _run_text(
                [
                    "powershell.exe",
                    "-NoProfile",
                    "-Command",
                    "Get-CimInstance Win32_Processor | "
                    "Select-Object Name,NumberOfCores,NumberOfLogicalProcessors,L2CacheSize,L3CacheSize | "
                    "ConvertTo-Json -Compress",
                ],
                root,
            )
        )
        identity["physical_memory"] = json.loads(
            _run_text(
                [
                    "powershell.exe",
                    "-NoProfile",
                    "-Command",
                    "Get-CimInstance Win32_ComputerSystem | "
                    "Select-Object TotalPhysicalMemory | ConvertTo-Json -Compress",
                ],
                root,
            )
        )
    identity["rustc"] = _run_text(["rustc", "-Vv"], root)
    kicad = Path(str(manifest["kicad_bin"])) / (
        "kicad-cli.exe" if os.name == "nt" else "kicad-cli"
    )
    identity["kicad"] = _run_text([str(kicad), "version"], root)
    return identity


def _memory_metric() -> str:
    if os.name == "nt":
        return "aggregate peak committed bytes from Windows Job Object"
    if platform.system() == "Linux":
        return "max of nominal 1 ms process-group RSS samples and wait4 root high-water"
    return "wait4 direct-process maximum resident set size"
