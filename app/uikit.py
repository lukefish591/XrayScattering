"""Small UI helpers shared by the app's tabs."""

from __future__ import annotations

import sys


def in_pyodide() -> bool:
    return sys.platform == "emscripten" or "pyodide" in sys.modules


def debounced(fn, delay: float = 0.18):
    """Run fn after `delay` s of quiet on the server; immediately in Pyodide."""
    handle = {"h": None}

    def run(*_a, **_k):
        if in_pyodide():
            fn()
            return
        try:
            from tornado.ioloop import IOLoop

            loop = IOLoop.current()
        except Exception:
            fn()
            return
        if handle["h"] is not None:
            try:
                loop.remove_timeout(handle["h"])
            except Exception:
                pass
        handle["h"] = loop.call_later(delay, fn)

    return run
