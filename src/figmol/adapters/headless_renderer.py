"""Warm zero-Node headless Edge/Chromium renderer producing exact pixel-locked 3D PNG + Vector SVG + Composite PNG."""

from __future__ import annotations

import base64
import io
import os
import shutil
import socket
import sys
import threading
import time
from pathlib import Path
from typing import Any

import uvicorn
from PIL import Image
from playwright.sync_api import Browser, Page, Playwright, sync_playwright

from figmol.engine import (
    StudioEngine,
    compute_panel_layout,
    safe_child_path,
    validate_safe_out_dir,
    validate_safe_stem,
)
from figmol.server.app import create_app


def discover_system_browser() -> str | None:
    """Locate pre-installed Edge/Chrome/Chromium across Windows, macOS, and Linux."""
    env_bin = os.environ.get("FIGMOL_BROWSER")
    if env_bin and Path(env_bin).exists():
        return env_bin
    candidates = [
        # Windows
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
        # macOS
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
        # Linux
        "/usr/bin/google-chrome",
        "/usr/bin/chromium",
        "/usr/bin/chromium-browser",
        "/usr/bin/microsoft-edge",
    ]
    for c in candidates:
        if Path(c).exists():
            return c
    for cmd in ("msedge", "google-chrome", "chromium", "chromium-browser"):
        found = shutil.which(cmd)
        if found:
            return found
    return None


def build_browser_launch_options(executable_path: str | None = None) -> dict[str, Any]:
    """Build Playwright Chromium launch kwargs with OS sandbox ENABLED by default (chromium_sandbox=True)."""
    disable_sandbox = os.environ.get("FIGMOL_NO_SANDBOX") == "1"
    args = [
        "--use-gl=angle",
        "--enable-webgl",
        "--ignore-gpu-blocklist",
        "--disable-dev-shm-usage",
    ]
    # On GPU-less headless Linux servers / CI runners, Chromium >=137 requires SwiftShader opt-in for WebGL2.
    if sys.platform.startswith("linux") or os.environ.get("FIGMOL_SWIFTSHADER") == "1":
        args.extend(["--use-angle=swiftshader", "--enable-unsafe-swiftshader"])
    opts: dict[str, Any] = {
        "headless": True,
        "chromium_sandbox": not disable_sandbox,
        "args": args,
    }
    if executable_path:
        opts["executable_path"] = executable_path
    return opts


def _pick_free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


class HeadlessRenderer:
    """Warm singleton headless browser renderer using the exact bundled Mol* static UI."""

    def __init__(self, engine: StudioEngine) -> None:
        self.engine = engine
        self._lock = threading.Lock()
        self._port: int | None = None
        self._session_token: str | None = None
        self._server: uvicorn.Server | None = None
        self._thread: threading.Thread | None = None
        self._pw: Playwright | None = None
        self._browser: Browser | None = None
        self._page: Page | None = None

    def _ensure_started(self) -> None:
        with self._lock:
            if self._page is not None:
                return
            port = _pick_free_port()
            app = create_app(engine=self.engine)
            self._session_token = app.state.session_token
            config = uvicorn.Config(app, host="127.0.0.1", port=port, log_level="error")
            server = uvicorn.Server(config)
            thread = threading.Thread(target=server.run, daemon=True)
            thread.start()

            deadline = time.time() + 10.0
            while time.time() < deadline:
                try:
                    with socket.create_connection(("127.0.0.1", port), timeout=0.25):
                        break
                except OSError:
                    time.sleep(0.05)

            self._port = port
            self._server = server
            self._thread = thread

            self._pw = sync_playwright().start()
            exe = discover_system_browser()
            # Explicitly enable Chromium OS sandbox (Playwright defaults chromium_sandbox=False unless set True!)
            launch_opts = build_browser_launch_options(executable_path=exe)
            self._browser = self._pw.chromium.launch(**launch_opts)

            ctx = self._browser.new_context(viewport={"width": 1600, "height": 1000}, device_scale_factor=1)
            page = ctx.new_page()
            page.goto(f"http://127.0.0.1:{port}/?headless=1", wait_until="networkidle", timeout=30000)
            page.wait_for_function("() => Boolean(window.__figmolHeadlessReady)", timeout=25000)
            self._page = page

    def close(self) -> None:
        with self._lock:
            try:
                if self._browser:
                    self._browser.close()
            finally:
                self._browser = None
                self._page = None
            try:
                if self._pw:
                    self._pw.stop()
            finally:
                self._pw = None
            if self._server:
                self._server.should_exit = True
                if self._thread and self._thread.is_alive():
                    self._thread.join(timeout=3.0)
                self._server = None
                self._thread = None
                self._port = None

    def render_figure_bundle(
        self,
        out_dir: Path,
        stem: str = "figure",
        dpi_override: int | None = None,
        include_escape_hatches: bool = False,
        generate_preview: bool = True,
        include_pdf: bool = False,
        include_sheet_pdf: bool = False,
        background_override: str | None = None,
        transparent_bg: bool | None = None,
    ) -> dict[str, Any]:
        """Render publication 4-piece bundle: composite PNG, transparent 3D PNG, editable SVG, YAML/MVSJ/Methods."""
        if self.engine.active_complex is None:
            raise RuntimeError("No structure loaded in StudioEngine.")
        t0 = time.perf_counter()
        self._ensure_started()
        assert self._page is not None and self._port is not None

        bg_clean = self.engine._normalize_bg_override(background_override)
        safe_dir = validate_safe_out_dir(str(out_dir))
        safe_stem = validate_safe_stem(stem)
        safe_dir.mkdir(parents=True, exist_ok=True)
        dpi = dpi_override or self.engine.spec.layout.dpi
        total_w, total_h, panel_boxes = compute_panel_layout(self.engine.spec, dpi_override=dpi)
        payload = self.engine.build_view_payload(
            api_base=f"http://127.0.0.1:{self._port}",
            auth_token=self._session_token,
        )
        render_post = dict(payload["spec"]["postprocessing"])
        if bg_clean:
            render_post["background"] = bg_clean

        # 1. Render Layer A transparent 3D PNG(s) & collect EXACT Mol* camera projections
        primary_box = panel_boxes["primary"]
        p_w, p_h = int(round(primary_box[2])), int(round(primary_box[3]))
        res_primary = self._page.evaluate(
            """async (args) => await window.__figmolRenderPanel(args)""",
            {
                "mvs": payload["mvs_primary"],
                "postprocessing": render_post,
                "anchors": payload["anchors_3d"],
                "width": p_w,
                "height": p_h,
                "transparent": True,
            },
        )
        primary_png_bytes = base64.b64decode(res_primary["png_base64"])
        projected_primary: dict[str, list[float]] = res_primary["projected"]
        mvs_issues: list[str] = res_primary.get("mvs_issues", [])

        overview_png_bytes: bytes | None = None
        projected_overview: dict[str, list[float]] | None = None
        inset_box_px: list[float] | None = None

        if "overview" in panel_boxes and payload.get("mvs_overview") is not None:
            ov_box = panel_boxes["overview"]
            o_w, o_h = int(round(ov_box[2])), int(round(ov_box[3]))
            res_ov = self._page.evaluate(
                """async (args) => await window.__figmolRenderPanel(args)""",
                {
                    "mvs": payload["mvs_overview"],
                    "postprocessing": payload["spec"]["postprocessing"],
                    "anchors": payload["anchors_3d"],
                    "width": o_w,
                    "height": o_h,
                    "transparent": True,
                },
            )
            overview_png_bytes = base64.b64decode(res_ov["png_base64"])
            projected_overview = res_ov["projected"]
            # Compute tight inset rectangle around projected pocket_corner_0..7
            corners = [projected_overview[f"pocket_corner_{i}"] for i in range(8) if f"pocket_corner_{i}" in projected_overview]
            if corners:
                xs = [c[0] for c in corners]
                ys = [c[1] for c in corners]
                pad_b = max(10.0, o_w * 0.025)
                x0 = max(6.0, min(xs) - pad_b)
                y0 = max(6.0, min(ys) - pad_b)
                x1 = min(o_w - 6.0, max(xs) + pad_b)
                y1 = min(o_h - 6.0, max(ys) + pad_b)
                if (x1 - x0) >= 18 and (y1 - y0) >= 18:
                    inset_box_px = [x0, y0, x1 - x0, y1 - y0]

        # Assemble Layer A full-canvas transparent 3D PNG (pixel-locked to total_w x total_h)
        layer_3d = Image.new("RGBA", (total_w, total_h), (0, 0, 0, 0))
        img_p = Image.open(io.BytesIO(primary_png_bytes)).convert("RGBA")
        if img_p.size != (p_w, p_h):
            img_p = img_p.resize((p_w, p_h), Image.Resampling.LANCZOS)
        layer_3d.alpha_composite(img_p, (int(round(primary_box[0])), int(round(primary_box[1]))))

        if overview_png_bytes is not None and "overview" in panel_boxes:
            ov_box = panel_boxes["overview"]
            o_w, o_h = int(round(ov_box[2])), int(round(ov_box[3]))
            img_o = Image.open(io.BytesIO(overview_png_bytes)).convert("RGBA")
            if img_o.size != (o_w, o_h):
                img_o = img_o.resize((o_w, o_h), Image.Resampling.LANCZOS)
            layer_3d.alpha_composite(img_o, (int(round(ov_box[0])), int(round(ov_box[1]))))

        path_3d = safe_child_path(safe_dir, f"{safe_stem}_3d.png")
        layer_3d.save(path_3d, format="PNG", dpi=(dpi, dpi))

        # 2. Compose Layer B pure editable vector SVG co-registered 1:1 with total_w x total_h
        svg_text, placed_labels = self.engine.compose_svg_from_projections(
            projected_primary=projected_primary,
            projected_overview=projected_overview,
            inset_box_px=inset_box_px,
            dpi_override=dpi,
            background_override=bg_clean,
        )
        path_svg = safe_child_path(safe_dir, f"{safe_stem}_annotations.svg")
        path_svg.write_text(svg_text, encoding="utf-8")

        # 3. Rasterize Layer B SVG through the SAME warm browser at exact 1:1 pixels (zero Cairo DLL pain!)
        svg_png_b64 = self._page.evaluate(
            """async (args) => await window.__figmolRasterizeSvg(args.svg, args.width, args.height)""",
            {"svg": svg_text, "width": total_w, "height": total_h},
        )
        layer_svg = Image.open(io.BytesIO(base64.b64decode(svg_png_b64))).convert("RGBA")
        if layer_svg.size != (total_w, total_h):
            layer_svg = layer_svg.resize((total_w, total_h), Image.Resampling.LANCZOS)

        # 4. Composite Layer A + Layer B onto effective background (honoring Print-Ready White override!)
        bg_hex = (bg_clean or self.engine.spec.postprocessing.background).lstrip("#")
        if len(bg_hex) == 6:
            bg_rgb = (int(bg_hex[0:2], 16), int(bg_hex[2:4], 16), int(bg_hex[4:6], 16), 255)
        else:
            bg_rgb = (255, 255, 255, 255)
        composite = Image.new("RGBA", (total_w, total_h), bg_rgb)
        composite.alpha_composite(layer_3d)
        composite.alpha_composite(layer_svg)

        path_comp = safe_child_path(safe_dir, f"{safe_stem}_composite.png")
        composite.convert("RGB").save(path_comp, format="PNG", dpi=(dpi, dpi))

        # Optional compact preview PNG for fast VLM Vision QA in WorkBuddy/Claude
        preview_path: str | None = None
        if generate_preview:
            prev = composite.convert("RGB").copy()
            prev.thumbnail((1280, 960), Image.Resampling.LANCZOS)
            p_prev = safe_child_path(safe_dir, f"{safe_stem}_preview.png")
            prev.save(p_prev, format="PNG")
            preview_path = str(p_prev)

        # 5. Reproducibility assets (YAML recipe, MVSJ, Methods paragraph, provenance.json — strictly synced with actual DPI!)
        repro = self.engine.write_reproducibility_assets(
            safe_dir, stem=safe_stem, dpi_override=dpi, include_escape_hatches=include_escape_hatches
        )

        # 6. Optional zero-GPL native vector Publication PDF & A4 Manuscript Sheet PDF (0 extra WebGL frames!)
        pdf_paths: dict[str, str] = {}
        if include_pdf or include_sheet_pdf:
            if include_pdf:
                pdf_p = safe_child_path(safe_dir, f"{safe_stem}.pdf")
                self.engine.export_publication_pdf(
                    layer_3d,
                    svg_text,
                    include_sheet=False,
                    transparent_bg=transparent_bg,
                    background_override=bg_clean,
                    out_path=pdf_p,
                )
                pdf_paths["publication_pdf"] = str(pdf_p)
            if include_sheet_pdf:
                sheet_p = safe_child_path(safe_dir, f"{safe_stem}_sheet.pdf")
                self.engine.export_publication_pdf(
                    layer_3d,
                    svg_text,
                    include_sheet=True,
                    transparent_bg=False,
                    background_override=bg_clean,
                    out_path=sheet_p,
                )
                pdf_paths["manuscript_sheet_pdf"] = str(sheet_p)

        elapsed_ms = round((time.perf_counter() - t0) * 1000.0, 1)

        return {
            "composite_png": str(path_comp),
            "transparent_3d_png": str(path_3d),
            "annotations_svg": str(path_svg),
            "preview_png": preview_path,
            **pdf_paths,
            **repro,
            "width_px": total_w,
            "height_px": total_h,
            "dpi": dpi,
            "placed_labels": len(placed_labels),
            "mvs_validation_issues": mvs_issues,
            "render_ms": elapsed_ms,
        }
