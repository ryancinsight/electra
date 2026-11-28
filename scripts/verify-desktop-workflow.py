"""Replay one saved desktop project through native input and board fabrication."""

import argparse
import json
import math
import os
from pathlib import Path
import queue
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time

from desktop_input import platform_input


# The CLI prints 13 decimal places; half a final decimal unit is at most 5e-13
# relative to the smallest asserted voltage (1/3 V).
CLI_RELATIVE_BOUND = 5e-13
ROOT = Path(__file__).resolve().parents[1]
PRIOR_PROJECT = ROOT / "integrations/metis-probe/tests/fixtures/prior-divider-v3.elcp"
BOARD_FIXTURE = ROOT / "integrations/kicad-board/fixtures/fabrication.kicad_pcb"
BINDINGS_FIXTURE = (
    ROOT / "integrations/kicad-board/fixtures/desktop-divider-bindings.json"
)


def output_reader(stream, lines):
    for line in stream:
        line = line.strip()
        if line:
            print(f"editor: {line}", flush=True)
            lines.put(line)


def next_status(lines, process):
    deadline = time.monotonic() + 20
    while time.monotonic() < deadline:
        if process.poll() is not None:
            raise RuntimeError(f"editor exited with status {process.returncode}")
        try:
            line = lines.get(timeout=min(0.2, deadline - time.monotonic()))
        except queue.Empty:
            continue
        if line != "Desktop window ready":
            return line
    raise TimeoutError("editor produced no command result")


def command(input_device, lines, process, text, prefix=None):
    input_device.type(text)
    input_device.key("enter")
    result = next_status(lines, process)
    expected = prefix if prefix is not None else f"{text.split()[0]} complete"
    if not result.startswith(expected):
        raise AssertionError((text, result, expected))
    return result


def select_second_resistor(input_device):
    input_device.key("home")
    for _ in range(3):
        input_device.key("down")


def inspect_value(input_device, lines, process):
    result = command(input_device, lines, process, "inspect", "sheet")
    match = re.fullmatch(r"sheet \S+ part (\d+) pin \d+ model (\S+) \[[^]]+\]", result)
    if not match:
        raise AssertionError(f"unexpected inspect result: {result}")
    return int(match.group(1)), match.group(2)


def simulated_voltage(input_device, lines, process):
    result = command(input_device, lines, process, "simulate", prefix="")
    match = re.search(r"voltage=(\S+) V", result)
    if not match:
        raise AssertionError(f"unexpected simulation result: {result}")
    return float(match.group(1))


def run_checked(command_line, *, environment=None):
    result = subprocess.run(
        [str(argument) for argument in command_line],
        check=False,
        capture_output=True,
        text=True,
        timeout=300,
        env=environment,
    )
    if result.returncode:
        command_text = " ".join(str(argument) for argument in command_line)
        raise RuntimeError(
            f"command failed ({result.returncode}): {command_text}\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        )
    return result


def board_environment():
    environment = os.environ.copy()
    integration = str(ROOT / "integrations/kicad-board")
    previous = environment.get("PYTHONPATH")
    environment["PYTHONPATH"] = integration if not previous else integration + os.pathsep + previous
    return environment


def pcb_command(python, *arguments):
    integration = str(ROOT / "integrations/kicad-board")
    runner = (
        "import runpy,sys;"
        f"sys.path.insert(0,{integration!r});"
        "runpy.run_module('electra_pcb',run_name='__main__')"
    )
    return [python, "-c", runner, *arguments]


def replay(args):
    with tempfile.TemporaryDirectory(prefix="electra-desktop-") as directory:
        work = Path(directory)
        project = work / "prior-divider.elcp"
        board = work / "divider.kicad_pcb"
        bindings = work / "divider-bindings.json"
        package = work / "fabrication"
        shutil.copy2(PRIOR_PROJECT, project)
        shutil.copy2(BOARD_FIXTURE, board)
        shutil.copy2(BINDINGS_FIXTURE, bindings)
        original_project = project.read_bytes()

        pin_rows = run_checked([args.pin_table, project]).stdout.splitlines()
        expected_rows = {"1 1 1", "1 2 0", "2 1 1", "2 2 2", "3 1 2", "3 2 0"}
        if set(pin_rows) != expected_rows:
            raise AssertionError(f"prior v3 occurrence table changed: {pin_rows}")

        process = subprocess.Popen(
            [str(args.editor), str(project)],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        lines = queue.Queue()
        reader = threading.Thread(
            target=output_reader, args=(process.stdout, lines), daemon=True
        )
        reader.start()
        input_device = None
        try:
            input_device = platform_input(process)
            command(input_device, lines, process, "open")
            select_second_resistor(input_device)
            occurrence, original_value = inspect_value(
                input_device, lines, process
            )
            if (occurrence, original_value) != (2, "R1k"):
                raise AssertionError((occurrence, original_value))
            if not math.isclose(
                simulated_voltage(input_device, lines, process), 0.5, rel_tol=1e-15
            ):
                raise AssertionError("the prior 1 kΩ / 1 kΩ divider did not solve to 0.5 V")

            command(input_device, lines, process, "bind r2k 1 2")
            edited_occurrence, edited_value = inspect_value(
                input_device, lines, process
            )
            if (edited_occurrence, edited_value) != (occurrence, "R2k"):
                raise AssertionError((edited_occurrence, edited_value))
            expected_voltage = 1000.0 / (2000.0 + 1000.0)
            ui_voltage = simulated_voltage(input_device, lines, process)
            if not math.isclose(ui_voltage, expected_voltage, rel_tol=1e-15):
                raise AssertionError((ui_voltage, expected_voltage))

            interrupted = Path(f"{project}.{process.pid}.tmp")
            interrupted.write_bytes(b"partial replacement")
            command(input_device, lines, process, "save", "Error:")
            if project.read_bytes() != original_project:
                raise AssertionError("failed save damaged the recoverable prior project")
            interrupted.unlink()
            command(input_device, lines, process, "save")
            if project.read_bytes() == original_project:
                raise AssertionError("successful save did not persist the edited value")
            command(input_device, lines, process, "export")

            dc = run_checked([args.circuit_cli, "dc", project.with_suffix(".cir")]).stdout
            values = [
                float(value)
                for value in re.findall(r"^V\(2\) = ([^ ]+)", dc, re.MULTILINE)
            ]
            if not values or not math.isclose(
                values[0], expected_voltage, rel_tol=CLI_RELATIVE_BOUND
            ):
                raise AssertionError((values, expected_voltage))
            if not math.isclose(
                ui_voltage, values[0], rel_tol=CLI_RELATIVE_BOUND
            ):
                raise AssertionError((ui_voltage, values[0]))

            initial_actions = work / "initial-values.json"
            initial_actions.write_text(
                json.dumps(
                    [
                        {"op": "value", "occurrence": 1, "value": "V2"},
                        {"op": "value", "occurrence": 2, "value": "R1k"},
                        {"op": "value", "occurrence": 3, "value": "R1k"},
                    ]
                )
            )
            environment = board_environment()
            run_checked(
                pcb_command(
                    args.pcb_python,
                    board,
                    bindings,
                    "edit",
                    initial_actions,
                    "--pin-table",
                    args.pin_table,
                ),
                environment=environment,
            )
            edited_action = work / "edited-value.json"
            edited_action.write_text(
                json.dumps(
                    [{"op": "value", "occurrence": occurrence, "value": edited_value}]
                )
            )
            board_run = run_checked(
                pcb_command(
                    args.pcb_python,
                    board,
                    bindings,
                    "desktop",
                    package,
                    "--actions",
                    edited_action,
                    "--kicad-cli",
                    args.kicad_cli,
                    "--reader",
                    args.fabrication_reader,
                ),
                environment=environment,
            )
            board_result = json.loads(board_run.stdout.splitlines()[-1])
            expected_board_values = {"1": "V2", "2": "R2k", "3": "R1k"}
            if board_result["board_values"] != expected_board_values:
                raise AssertionError(board_result["board_values"])
            if board_result["drc_errors"] != 0:
                raise AssertionError(board_result)
            fabrication = board_result["fabrication"]
            if fabrication["layers"] != ["F.Cu", "In1.Cu", "In2.Cu", "B.Cu"]:
                raise AssertionError(fabrication)
            if (
                fabrication["grid_nm"] != 1000
                or fabrication["pads"] != 6
                or fabrication["bom_designators"] != 4
                or fabrication["placements"] != 4
                or fabrication["non_plated_holes"] != 1
            ):
                raise AssertionError(fabrication)
            files = {path.name for path in package.iterdir() if path.is_file()}
            required_files = {"bom.csv", "layer-map.csv", "placement.pos"}
            if not required_files <= files:
                raise AssertionError((files, required_files))
            if sum(name.endswith(".gbr") for name in files) != 5:
                raise AssertionError(f"unexpected Gerber set: {sorted(files)}")
            if not any(name.endswith(".drl") for name in files):
                raise AssertionError(f"missing drill readback: {sorted(files)}")

            command(input_device, lines, process, "open")
            select_second_resistor(input_device)
            reopened_occurrence, reopened_value = inspect_value(
                input_device, lines, process
            )
            if (
                reopened_occurrence != occurrence
                or reopened_value != edited_value
                or board_result["board_values"][str(occurrence)] != reopened_value
            ):
                raise AssertionError(
                    (reopened_occurrence, reopened_value, board_result["board_values"])
                )
            input_device.close()
            if process.wait(timeout=15) != 0:
                raise RuntimeError("editor failed while closing")
        finally:
            if process.poll() is None:
                process.kill()
            process.wait()
            reader.join(timeout=2)
            process.stdout.close()

    print(
        "Desktop workflow passed: v3 project, OS input, analytical/CLI DC, "
        "occurrence backannotation, KiCad DRC, fabrication, reopen, recovery."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--editor", type=Path, required=True)
    parser.add_argument("--circuit-cli", type=Path, required=True)
    parser.add_argument("--pin-table", type=Path, required=True)
    parser.add_argument("--fabrication-reader", type=Path, required=True)
    parser.add_argument("--pcb-python", type=Path, default=Path(sys.executable))
    parser.add_argument("--kicad-cli", type=Path, default=Path("kicad-cli"))
    replay(parser.parse_args())
