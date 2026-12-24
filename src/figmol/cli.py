"""Unified CLI (`figmol`) for opening interactive UI, rendering publication figures, managing templates, and WorkBuddy MCP."""

from __future__ import annotations

import json
import os
import subprocess
import threading
import time
import webbrowser
from pathlib import Path

import typer
import uvicorn
from rich.console import Console
from rich.table import Table

from figmol.adapters.headless_renderer import HeadlessRenderer, discover_system_browser
from figmol.engine import StudioEngine
from figmol.mcp_server.server import build_mcp_server, get_mcp_config_snippet, install_mcp_config
from figmol.server.app import create_app
from figmol.spec.models import SpecPatch

app = typer.Typer(name="figmol", help="FigMOL — AI-first protein visualization, 3D+2D interaction & publication figure CLI.")
mcp_app = typer.Typer(help="Start or install FigMOL MCP Server for WorkBuddy, Claude Code, Claude Desktop, and Cursor.")
app.add_typer(mcp_app, name="mcp")
console = Console()


@app.command()
def open(
    structure: str | None = typer.Argument(None, help="Local .cif/.pdb path or 4-char PDB ID (optional)"),
    template: str | None = typer.Option(None, "--template", "-t", help="Template ID (e.g. T1_overview_inset, T2_pocket_2d_split)"),
    compare: str | None = typer.Option(None, "--compare", help="Optional second structure for T4 epitope superposition"),
    port: int = typer.Option(8765, "--port", "-p", help="Localhost port (binds strictly to 127.0.0.1)"),
    app_window: bool = typer.Option(False, "--app", help="Open as a clean frameless desktop app window via system Edge/Chrome"),
    no_browser: bool = typer.Option(False, "--no-browser", help="Start server without launching browser"),
    offline: bool = typer.Option(False, "--offline", help="Strictly block all outbound RCSB/EBI downloads (100% air-gapped)"),
) -> None:
    """Launch the minimalist local FigMOL UI and optionally load a structure immediately."""
    if offline:
        os.environ["FIGMOL_OFFLINE"] = "1"
    engine = StudioEngine()
    if structure:
        engine.open_structure(structure, template_id=template, mobile_path_or_id=compare)
    fastapi_app = create_app(engine=engine)
    url = f"http://127.0.0.1:{port}"
    console.print(f"[bold cyan]FigMOL[/bold cyan] running locally at [underline]{url}[/underline] (127.0.0.1 only, privacy-first)")

    if not no_browser:
        def _launch() -> None:
            time.sleep(0.6)
            if app_window:
                browser = discover_system_browser()
                if browser:
                    subprocess.Popen([browser, f"--app={url}", "--window-size=1440,920"])
                    return
            webbrowser.open(url)

        threading.Thread(target=_launch, daemon=True).start()

    uvicorn.run(fastapi_app, host="127.0.0.1", port=port, log_level="warning")


@app.command()
def render(
    structure: str = typer.Argument(..., help="Local .cif/.pdb path or 4-char PDB ID"),
    out_dir: Path = typer.Option(Path("./output"), "--out-dir", "-o", help="Output directory"),
    stem: str = typer.Option("figure", "--stem", "-s", help="Output filename prefix ([A-Za-z0-9._-]+)"),
    template: str | None = typer.Option(None, "--template", "-t", help="Template ID (T1–T8 or custom)"),
    palette: str | None = typer.Option(None, "--palette", help="Palette name (nature_clean, jmc_editorial, goodsell_pastel, okabe_ito_safe)"),
    dpi: int | None = typer.Option(None, "--dpi", help="Explicit export DPI override (e.g. 300 or 600); if omitted, template/--ask value is used"),
    numbering: str = typer.Option("auth", "--numbering", help="Residue numbering: auth or label"),
    compare: str | None = typer.Option(None, "--compare", help="Second structure for T4 superposition"),
    ask: str | None = typer.Option(None, "--ask", help="Optional Chinese/English spoken instruction to apply before rendering"),
    offline: bool = typer.Option(False, "--offline", help="Strictly block all outbound RCSB/EBI downloads"),
    escape_hatches: bool = typer.Option(False, "--escape-hatches", help="Also emit PyMOL (.pml) and ChimeraX (.cxc) scripts"),
    html: bool = typer.Option(False, "--html", help="Also emit a single-file offline interactive HTML share page"),
) -> None:
    """Headlessly render a publication figure bundle (composite PNG + transparent 3D PNG + editable SVG + YAML + Methods)."""
    if offline:
        os.environ["FIGMOL_OFFLINE"] = "1"
    engine = StudioEngine()
    engine.open_structure(structure, template_id=template, mobile_path_or_id=compare)
    updates: dict[str, object] = {"numbering": numbering}
    if palette:
        updates["palette"] = palette
    if dpi is not None:
        updates["layout"] = {"dpi": dpi}
    engine.apply_patch(SpecPatch(reason="cli-render", updates=updates))
    if ask:
        engine.apply_nl_command(ask)

    effective_dpi = dpi if dpi is not None else engine.spec.layout.dpi
    renderer = HeadlessRenderer(engine)
    try:
        res = renderer.render_figure_bundle(
            out_dir=out_dir, stem=stem, dpi_override=effective_dpi, include_escape_hatches=escape_hatches
        )
    finally:
        renderer.close()

    console.print(f"[bold green]Rendered in {res['render_ms']} ms[/bold green] ({res['width_px']}×{res['height_px']} px @ {res['dpi']} DPI)")
    console.print(f"  Composite PNG : {res['composite_png']}")
    console.print(f"  3D Layer PNG  : {res['transparent_3d_png']}")
    console.print(f"  Editable SVG  : {res['annotations_svg']}")
    console.print(f"  Recipe YAML   : {res['recipe_yaml']}")
    console.print(f"  Methods Text  : {res['methods_txt']}")
    if html:
        from figmol.compiler.html_exporter import export_standalone_interactive_html

        html_path = export_standalone_interactive_html(engine, out_dir / f"{stem}_interactive.html")
        console.print(f"  Offline HTML  : {html_path}")


@app.command()
def triage(
    folder: Path = typer.Argument(..., help="Folder of AF3/Boltz-2/PDB structures (.cif/.pdb)"),
    out_dir: Path | None = typer.Option(None, "--out-dir", "-o", help="Optional output folder for triage_summary.csv & ifp_heatmap.svg"),
    anchors: str | None = typer.Option(None, "--anchors", help="Comma-separated hotspot residue labels (e.g. Tyr56,Met769)"),
    max_files: int = typer.Option(200, "--max-files", help="Max structures to scan"),
    recursive: bool = typer.Option(False, "--recursive", "-r", help="Scan subdirectories recursively"),
) -> None:
    """Batch-triage a folder of predicted/experimental complexes by ipSAE, pDockQ2, ΔSASA, clashes & IFP heatmap."""
    from figmol.science.batch_triage import export_triage_csv, triage_folder

    anchor_list = [x.strip() for x in anchors.split(",")] if anchors else None
    res = triage_folder(folder, anchor_residues=anchor_list, max_files=max_files, recursive=recursive)
    tbl = Table(title=f"FigMOL Batch Pose Triage ({res['succeeded_count']}/{res['scanned_count']})")
    tbl.add_column("#", justify="right", style="cyan bold")
    tbl.add_column("Candidate")
    tbl.add_column("Score", justify="right")
    tbl.add_column("ipSAE", justify="right")
    tbl.add_column("ΔSASA (Å²)", justify="right")
    tbl.add_column("HB/SB/π", justify="center")
    tbl.add_column("Clashes", justify="right")
    for row in res["candidates"][:25]:
        ipsae_s = f"{row['ipsae']:.2f}" if row["ipsae"] is not None else "—"
        tbl.add_row(
            str(row["rank"]),
            row["name"][:24],
            f"{row['composite_score']:.3f}",
            ipsae_s,
            f"{row['buried_area_a2']:.0f}",
            f"{row['hbonds']}/{row['salt_bridges']}/{row['pi_stacking']}",
            str(row["steric_clashes"]),
        )
    console.print(tbl)
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        csv_p = out_dir / "triage_summary.csv"
        svg_p = out_dir / "ifp_heatmap.svg"
        csv_p.write_text(export_triage_csv(res), encoding="utf-8", newline="\n")
        svg_p.write_text(res["ifp_heatmap_svg"], encoding="utf-8", newline="\n")
        console.print(f"[green]Exported CSV:[/green] {csv_p}")
        console.print(f"[green]Exported IFP Heatmap SVG:[/green] {svg_p}")


@app.command()
def inspect(structure: str = typer.Argument(..., help="Local .cif/.pdb path or PDB ID")) -> None:
    """Inspect chains, roles, ligands, cyclic closures, and pLDDT/PAE availability."""
    engine = StudioEngine()
    cpx = engine.store.load(structure)
    console.print_json(json.dumps(cpx.to_inspect_dict(), ensure_ascii=False))


@app.command()
def templates() -> None:
    """List all built-in T1–T8 and custom publication templates."""
    engine = StudioEngine()
    tbl = Table(title="FigMOL Publication Templates")
    tbl.add_column("ID", style="cyan bold")
    tbl.add_column("Name")
    tbl.add_column("Layout")
    tbl.add_column("Palette")
    for r in engine.templates.list_recipes():
        tbl.add_row(r.id, r.name_zh, r.layout.mode, r.palette)
    console.print(tbl)


@mcp_app.command("serve")
def mcp_serve(
    transport: str = typer.Option("stdio", "--transport", help="MCP transport: stdio or streamable-http"),
) -> None:
    """Start the FigMOL MCP server (default: stdio for WorkBuddy / Claude / Codex / Cursor)."""
    mcp = build_mcp_server()
    mcp.run(transport=transport)


@mcp_app.command("install")
def mcp_install(
    client: str = typer.Argument("workbuddy", help="Target AI Agent client: workbuddy | claude-code | claude-desktop | cursor"),
    dry_run: bool = typer.Option(False, "--dry-run", help="Preview config diff without writing"),
) -> None:
    """Safely register FigMOL MCP into WorkBuddy (~/.workbuddy/mcp.json), Claude Code, Claude Desktop, or Cursor."""
    res = install_mcp_config(client=client, dry_run=dry_run)
    console.print_json(json.dumps(res, ensure_ascii=False))


@mcp_app.command("snippet")
def mcp_snippet() -> None:
    """Print the JSON snippet to paste into WorkBuddy / Claude / Cursor MCP settings."""
    console.print_json(json.dumps({"mcpServers": {"figmol": get_mcp_config_snippet()}}, ensure_ascii=False))


if __name__ == "__main__":
    app()
