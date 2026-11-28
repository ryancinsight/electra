"""Inject native keyboard input into Electra's desktop window."""

import ctypes
from ctypes import wintypes
import subprocess
import sys
import time


TITLE = "Electra schematic editor"


class WindowsInput:
    def __init__(self, process):
        self.process = process
        self.user = ctypes.WinDLL("user32", use_last_error=True)
        self.user.FindWindowW.argtypes = [wintypes.LPCWSTR, wintypes.LPCWSTR]
        self.user.FindWindowW.restype = wintypes.HWND
        self.user.PostMessageW.argtypes = [
            wintypes.HWND,
            wintypes.UINT,
            wintypes.WPARAM,
            wintypes.LPARAM,
        ]
        self.user.GetWindowThreadProcessId.argtypes = [
            wintypes.HWND,
            ctypes.POINTER(wintypes.DWORD),
        ]
        deadline = time.monotonic() + 30
        while time.monotonic() < deadline:
            window = self.user.FindWindowW(None, TITLE)
            owner = wintypes.DWORD()
            if (
                window
                and self.user.GetWindowThreadProcessId(window, ctypes.byref(owner))
                and owner.value == process.pid
            ):
                self.window = window
                return
            if process.poll() is not None:
                break
            time.sleep(0.05)
        raise RuntimeError("editor did not create its native Windows window")

    def _post(self, message, parameter=0, detail=0):
        if not self.user.PostMessageW(self.window, message, parameter, detail):
            raise ctypes.WinError(ctypes.get_last_error())

    def type(self, text):
        for character in text:
            self._post(0x0102, ord(character), 1)

    def key(self, name):
        code = {"enter": 0x0D, "home": 0x24, "down": 0x28}[name]
        self._post(0x0100, code, 1)
        self._post(0x0101, code, 0xC0000001)

    def close(self):
        self._post(0x0010)


class X11Input:
    def __init__(self, process):
        self.process = process
        deadline = time.monotonic() + 30
        while time.monotonic() < deadline:
            found = subprocess.run(
                ["xdotool", "search", "--pid", str(process.pid), "--name", TITLE],
                check=False,
                capture_output=True,
                text=True,
            )
            windows = found.stdout.splitlines()
            if found.returncode == 0 and windows:
                self.window = windows[-1]
                subprocess.run(
                    ["xdotool", "windowfocus", "--sync", self.window], check=True
                )
                return
            if process.poll() is not None:
                break
            time.sleep(0.05)
        raise RuntimeError("editor did not create its native X11 window")

    def type(self, text):
        subprocess.run(
            ["xdotool", "type", "--clearmodifiers", "--delay", "10", text],
            check=True,
        )

    def key(self, name):
        key = {"enter": "Return", "home": "Home", "down": "Down"}[name]
        subprocess.run(["xdotool", "key", "--clearmodifiers", key], check=True)

    def close(self):
        subprocess.run(["xdotool", "key", "Escape"], check=True)


class MacInput:
    CHARACTER_KEYS = {
        **dict(
            zip(
                "abcdefghijklmnopqrstuvwxyz",
                [0, 11, 8, 2, 14, 3, 5, 4, 34, 38, 40, 37, 46, 45, 31, 35, 12, 15, 1, 17, 32, 9, 13, 7, 16, 6],
            )
        ),
        **dict(zip("1234567890", [18, 19, 20, 21, 23, 22, 26, 28, 25, 29])),
        " ": 49,
    }

    def __init__(self, process):
        self.process = process
        self.api = ctypes.CDLL(
            "/System/Library/Frameworks/ApplicationServices.framework/ApplicationServices"
        )
        self.api.CGEventCreateKeyboardEvent.argtypes = [
            ctypes.c_void_p,
            ctypes.c_ushort,
            ctypes.c_bool,
        ]
        self.api.CGEventCreateKeyboardEvent.restype = ctypes.c_void_p
        self.api.CGEventPostToPid.argtypes = [ctypes.c_int, ctypes.c_void_p]
        self.api.CFRelease.argtypes = [ctypes.c_void_p]
        self.api.CGPreflightPostEventAccess.restype = ctypes.c_bool
        if not self.api.CGPreflightPostEventAccess():
            raise PermissionError("the macOS runner did not grant Quartz event-post access")
        time.sleep(0.5)
        if process.poll() is not None:
            raise RuntimeError("editor exited before accepting Quartz input")

    def _keycode(self, code):
        for pressed in (True, False):
            event = self.api.CGEventCreateKeyboardEvent(None, code, pressed)
            if not event:
                raise RuntimeError("Quartz could not allocate a keyboard event")
            self.api.CGEventPostToPid(self.process.pid, event)
            self.api.CFRelease(event)
        time.sleep(0.01)

    def type(self, text):
        for character in text:
            self._keycode(self.CHARACTER_KEYS[character])

    def key(self, name):
        self._keycode({"enter": 36, "home": 115, "down": 125}[name])

    def close(self):
        self._keycode(53)


def platform_input(process):
    if sys.platform == "win32":
        return WindowsInput(process)
    if sys.platform == "darwin":
        return MacInput(process)
    return X11Input(process)
