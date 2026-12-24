"""Standalone desktop window launcher (pywebview if installed, else zero-bloat system Edge/Chrome --app mode)."""

from __future__ import annotations

import socket
import subprocess
import sys
import threading
import time

import uvicorn

from figmol.adapters.headless_renderer import discover_system_browser
from figmol.engine import StudioEngine
from figmol.server.app import create_app


def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


def launch_desktop(structure: str | None = None, template_id: str | None = None) -> None:
    port = _free_port()
    engine = StudioEngine()
    if structure:
        engine.open_structure(structure, template_id=template_id)
    app = create_app(engine=engine)
    url = f"http://127.0.0.1:{port}"

    server = uvicorn.Server(uvicorn.Config(app, host="127.0.0.1", port=port, log_level="warning"))
    th = threading.Thread(target=server.run, daemon=True)
    th.start()

    deadline = time.time() + 10.0
    while time.time() < deadline:
        try:
            with socket.create_connection(("127.0.0.1", port), timeout=0.2):
                break
        except OSError:
            time.sleep(0.05)

    try:
        import webview

        webview.create_window(
            "FigMOL - Protein Structure & Publication Figure Studio",
            url,
            width=1440,
            height=920,
            min_size=(1024, 680),
        )
        webview.start()
    except ImportError:
        browser = discover_system_browser()
        if browser:
            proc = subprocess.Popen([browser, f"--app={url}", "--window-size=1440,920"])
            proc.wait()
        else:
            print(f"FigMOL running at {url} (Press Ctrl+C to stop)")
            th.join()
    finally:
        server.should_exit = True


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else None
    launch_desktop(arg)
