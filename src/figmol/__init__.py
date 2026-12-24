"""FigMOL Python SDK: AI-first publication-grade protein visualization and MCP studio."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from figmol._version import __version__
from figmol.adapters.headless_renderer import HeadlessRenderer
from figmol.compiler.html_exporter import export_standalone_interactive_html
from figmol.engine import StudioEngine
from figmol.science.batch_triage import triage_folder


def inspect_structure(path_or_id: str) -> dict[str, Any]:
    """Quickly inspect chains, ligands, cyclic closures, and confidence metadata."""
    engine = StudioEngine()
    return engine.store.load(path_or_id).to_inspect_dict()


def export_interactive_html(
    path_or_id: str,
    out_path: str | Path = "./figmol_share.html",
    template: str | None = None,
) -> Path:
    """Export a single-file offline interactive 3D+2D HTML share page."""
    engine = StudioEngine()
    engine.open_structure(path_or_id, template_id=template)
    return export_standalone_interactive_html(engine, out_path)


def render_figure(
    path_or_id: str,
    out_dir: str | Path = "./output",
    stem: str = "figure",
    template: str | None = None,
    dpi: int | None = None,
    compare: str | None = None,
    ask: str | None = None,
    include_escape_hatches: bool = False,
) -> dict[str, Any]:
    """One-line Python API to render a publication-grade 3D+2D figure bundle."""
    engine = StudioEngine()
    engine.open_structure(path_or_id, template_id=template, mobile_path_or_id=compare)
    if ask:
        engine.apply_nl_command(ask)
    effective_dpi = dpi if dpi is not None else engine.spec.layout.dpi
    renderer = HeadlessRenderer(engine)
    try:
        return renderer.render_figure_bundle(
            out_dir=Path(out_dir),
            stem=stem,
            dpi_override=effective_dpi,
            include_escape_hatches=include_escape_hatches,
        )
    finally:
        renderer.close()


__all__ = [
    "HeadlessRenderer",
    "StudioEngine",
    "__version__",
    "export_interactive_html",
    "inspect_structure",
    "render_figure",
    "triage_folder",
]
