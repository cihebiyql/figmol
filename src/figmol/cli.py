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
    assembly: str = typer.Option("asu", "--assembly", help="Assembly mode: asu or bioassembly"),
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
        engine.open_structure(structure, template_id=template, mobile_path_or_id=compare, assembly_mode=assembly)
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
    receptor: str | None = typer.Option(None, "--receptor", help="Receptor chain (auth_asym_id)"),
    partner: str | None = typer.Option(None, "--partner", help="Partner chain (auth_asym_id)"),
    ligand: str | None = typer.Option(None, "--ligand", help="Partner ligand residue name (e.g. AQ4)"),
    compare: str | None = typer.Option(None, "--compare", help="Second structure for T4 superposition"),
    assembly: str = typer.Option("asu", "--assembly", help="Assembly mode: asu or bioassembly"),
    ask: str | None = typer.Option(None, "--ask", help="Optional Chinese/English spoken instruction to apply before rendering"),
    offline: bool = typer.Option(False, "--offline", help="Strictly block all outbound RCSB/EBI downloads"),
    escape_hatches: bool = typer.Option(False, "--escape-hatches", help="Also emit PyMOL (.pml) and ChimeraX (.cxc) scripts"),
    html: bool = typer.Option(False, "--html", help="Also emit a single-file offline interactive HTML share page"),
    pptx: bool = typer.Option(False, "--pptx", help="Also emit an editable native PowerPoint (.pptx) presentation deck"),
    pdf: bool = typer.Option(False, "--pdf", help="Also emit an exact physical-size native vector Publication PDF (.pdf)"),
    pdf_sheet: bool = typer.Option(False, "--pdf-sheet", help="Also emit a 2+-page A4 Manuscript Figure & Table S1 Review Sheet PDF"),
) -> None:
    """Headlessly render a publication figure bundle (composite PNG + transparent 3D PNG + editable SVG + YAML + Methods)."""
    if offline:
        os.environ["FIGMOL_OFFLINE"] = "1"
    engine = StudioEngine()
    engine.open_structure(
        structure,
        template_id=template,
        receptor_chain=receptor,
        partner_chain=partner,
        partner_resname=ligand,
        mobile_path_or_id=compare,
        assembly_mode=assembly,
    )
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
            out_dir=out_dir,
            stem=stem,
            dpi_override=effective_dpi,
            include_escape_hatches=escape_hatches,
            include_pdf=pdf,
            include_sheet_pdf=pdf_sheet,
        )
    finally:
        renderer.close()

    console.print(f"[bold green]Rendered in {res['render_ms']} ms[/bold green] ({res['width_px']}×{res['height_px']} px @ {res['dpi']} DPI)")
    console.print(f"  Composite PNG : {res['composite_png']}")
    console.print(f"  3D Layer PNG  : {res['transparent_3d_png']}")
    console.print(f"  Editable SVG  : {res['annotations_svg']}")
    if res.get("publication_pdf"):
        console.print(f"  Vector PDF    : {res['publication_pdf']}")
    if res.get("manuscript_sheet_pdf"):
        console.print(f"  A4 Sheet PDF  : {res['manuscript_sheet_pdf']}")
    console.print(f"  Recipe YAML   : {res['recipe_yaml']}")
    console.print(f"  Methods Text  : {res['methods_txt']}")
    if html:
        from figmol.compiler.html_exporter import export_standalone_interactive_html

        html_path = export_standalone_interactive_html(engine, out_dir / f"{stem}_interactive.html")
        console.print(f"  Offline HTML  : {html_path}")
    if pptx:
        pptx_path = out_dir / f"{stem}_slides.pptx"
        engine.export_pptx_slide(Path(res["composite_png"]).read_bytes(), out_path=pptx_path)
        console.print(f"  Editable PPTX : {pptx_path}")


@app.command()
def triage(
    folder: Path = typer.Argument(..., help="Folder of AF3/Boltz-2/PDB structures (.cif/.pdb)"),
    out_dir: Path | None = typer.Option(None, "--out-dir", "-o", help="Optional output folder for triage_summary.csv & ifp_heatmap.svg"),
    anchors: str | None = typer.Option(None, "--anchors", help="Comma-separated hotspot residue labels (e.g. Tyr56,Met769)"),
    max_files: int = typer.Option(200, "--max-files", help="Max structures to scan"),
    recursive: bool = typer.Option(False, "--recursive", "-r", help="Scan subdirectories recursively"),
    affinity_threshold_nm: float | None = typer.Option(
        None,
        "--affinity-threshold-nm",
        help="Override the declared Kd/Ki potency line for this project or batch (default 100 nM, recorded as threshold_source=user)",
    ),
    ec50_criterion: str | None = typer.Option(
        None,
        "--ec50-criterion",
        help=(
            "Declare a SCOPED EC50 criterion as JSON, e.g. "
            '\'{"value_nm": 50, "readout": "cAMP accumulation", "cell_system": "HEK293-GPCR"}\'. '
            "No default exists; a bare number is rejected, because a criterion only means something "
            "together with the readout and cell system it was set for."
        ),
    ),
    ambiguous_band_factor: float | None = typer.Option(
        None,
        "--ambiguous-band-factor",
        help="Soft-zone width for the ambiguous band (default 10x; 3x is the defensible floor if you want to be more decisive)",
    ),
) -> None:
    """Batch-triage a folder of predicted/experimental complexes by ipSAE, pDockQ2, ΔSASA, clashes & IFP heatmap."""
    from figmol.science.batch_triage import (
        _concordance_scope_note,
        export_triage_csv,
        export_triage_policy_sidecar,
        format_concordance_pct,
        triage_folder,
    )

    anchor_list = [x.strip() for x in anchors.split(",")] if anchors else None
    # Surface a rejected policy override as a clean CLI error, not a traceback. The failure itself
    # must stay loud: silently falling back to the default would report `source="default"` for a
    # value the user did in fact supply.
    try:
        criterion = json.loads(ec50_criterion) if ec50_criterion else None
    except json.JSONDecodeError as exc:
        raise typer.BadParameter(f"--ec50-criterion must be valid JSON: {exc}") from exc
    try:
        res = triage_folder(
            folder,
            anchor_residues=anchor_list,
            max_files=max_files,
            recursive=recursive,
            affinity_threshold_nm=affinity_threshold_nm,
            ec50_criterion=criterion,
            ambiguous_band_factor=ambiguous_band_factor,
        )
    except (ValueError, TypeError) as exc:
        raise typer.BadParameter(str(exc)) from exc
    tbl = Table(title=f"FigMOL Batch Pose Triage ({res['succeeded_count']}/{res['scanned_count']})")
    tbl.add_column("#", justify="right", style="cyan bold")
    tbl.add_column("Candidate")
    tbl.add_column("Score", justify="right")
    tbl.add_column("Pareto", justify="center", no_wrap=True)
    tbl.add_column("ipSAE", justify="right")
    tbl.add_column("ΔSASA (Å²)", justify="right")
    tbl.add_column("HB/SB/π", justify="center")
    tbl.add_column("Clashes", justify="right")
    for row in res["candidates"][:25]:
        ipsae_s = f"{row['ipsae']:.2f}" if row["ipsae"] is not None else "—"
        pareto = "Yes" if row["is_pareto_optimal"] else "—"
        if row["pareto_excluded_reason"] == "assay_qc_fail":
            pareto = "[red]QC FAIL[/red]"
        elif row["pareto_excluded_reason"] == "assay_qc_unrecognized":
            pareto = "[yellow]QC UNREC[/yellow]"
        tbl.add_row(
            str(row["rank"]),
            row["name"][:24],
            f"{row['composite_score']:.3f}",
            pareto,
            ipsae_s,
            f"{row['buried_area_a2']:.0f}",
            f"{row['hbonds']}/{row['salt_bridges']}/{row['pi_stacking']}",
            str(row["steric_clashes"]),
        )
    console.print(tbl)
    wet_summary = res.get("wet_assessment_summary") or {}
    if wet_summary:
        head = wet_summary["headline_concordance"]
        if head["n"]:
            pct = format_concordance_pct(head["rate"], concordant=head["concordant"], n=head["n"])
            console.print(f"Dry-Wet headline ({head['dry_evidence_type']}, direct): {pct} (n={head['n']})")
        elif wet_summary["concordance_rate_direct"]["n"] == 0:
            console.print("Dry-Wet Concordance (direct): n/a (n=0). No single headline concordance rate.")
        else:
            console.print("Direct strata are tied. No single headline concordance rate.")
    if wet_summary.get("concordance_denominator", 0) > 0:
        by_dry = wet_summary.get("by_dry_evidence_type") or {}
        strata_parts = []
        for dtype, entry in by_dry.items():
            d_r = entry["direct"]
            i_r = entry["including_derived"]
            d_pct = format_concordance_pct(d_r["rate"], concordant=d_r["concordant"], n=d_r["n"])
            i_pct = format_concordance_pct(i_r["rate"], concordant=i_r["concordant"], n=i_r["n"])
            flags = entry["assumed_competitive_counts"]
            strata_parts.append(
                f"{dtype}: direct {d_pct} (n={d_r['n']}), incl. derived {i_pct} (n={i_r['n']}) "
                f"(assumed competitive: direct {flags['direct']}, incl. derived {flags['including_derived']})"
            )
        if wet_summary.get("dry_evidence_homogeneous", True):
            console.print(f"[cyan]Dry-Wet Concordance (homogeneous):[/cyan] {'; '.join(strata_parts)}")
        else:
            console.print(
                f"[yellow]Dry-Wet Concordance (mixed dry sources, do not pool):[/yellow] {'; '.join(strata_parts)}"
            )
    if wet_summary:
        console.print(_concordance_scope_note(wet_summary))
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        csv_p = out_dir / "triage_summary.csv"
        svg_p = out_dir / "ifp_heatmap.svg"
        pol_p = out_dir / "triage_summary.policy.json"
        csv_p.write_text(export_triage_csv(res), encoding="utf-8", newline="\n")
        svg_p.write_text(res["ifp_heatmap_svg"], encoding="utf-8", newline="\n")
        # Batch-level provenance that cannot live in a CSV row: the policy and the two concordance
        # denominators. Without it nobody plotting from the CSV can state which line they used.
        pol_p.write_text(export_triage_policy_sidecar(res), encoding="utf-8", newline="\n")
        console.print(f"[green]Exported CSV:[/green] {csv_p}")
        console.print(f"[green]Exported policy sidecar:[/green] {pol_p}")
        console.print(f"[green]Exported IFP Heatmap SVG:[/green] {svg_p}")


@app.command()
def contacts(
    structure: str = typer.Argument(..., help="Local .cif/.pdb path or 4-char PDB ID"),
    fmt: str = typer.Option("markdown", "--fmt", "-f", help="Table format: csv, tsv or markdown"),
    out: Path | None = typer.Option(None, "--out", "-o", help="Write the table to this file instead of stdout"),
    receptor: str | None = typer.Option(None, "--receptor", help="Receptor chain (auth_asym_id)"),
    partner: str | None = typer.Option(None, "--partner", help="Partner chain (auth_asym_id)"),
    partner_resname: str | None = typer.Option(None, "--ligand", help="Partner ligand residue name (e.g. AQ4)"),
    numbering: str = typer.Option("auth", "--numbering", help="Residue numbering: auth or label"),
) -> None:
    """Export a publication Supplementary Table of all interface contacts (CSV / TSV / Markdown)."""
    engine = StudioEngine()
    engine.open_structure(
        structure, receptor_chain=receptor, partner_chain=partner, partner_resname=partner_resname
    )
    if numbering != "auth":
        engine.apply_patch(SpecPatch(reason="cli-contacts", updates={"numbering": numbering}))
    text = engine.export_contacts_table(fmt=fmt)
    if out is not None:
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text, encoding="utf-8", newline="\n")
        console.print(f"[green]Exported contacts table:[/green] {out}")
    else:
        # Raw stdout: never let Rich re-wrap a table meant for Excel / Markdown paste or a pipe.
        typer.echo(text)


@app.command()
def inspect(structure: str = typer.Argument(..., help="Local .cif/.pdb path or PDB ID")) -> None:
    """Inspect chains, roles, ligands, cyclic closures, and pLDDT/PAE availability."""
    engine = StudioEngine()
    cpx = engine.store.load(structure)
    console.print_json(json.dumps(cpx.to_inspect_dict(), ensure_ascii=False))


@app.command()
def lint(
    structure: str = typer.Argument(..., help="Local .cif/.pdb path or PDB ID"),
    sarif_out: Path | None = typer.Option(None, "--sarif", help="Write SARIF v2.1.0 report to file"),
    clash_overlap: float = typer.Option(0.40, "--clash-overlap", help="vdW overlap threshold (Å)"),
) -> None:
    """Run zero-GPL StructLint structural hygiene check (clashes, Ramachandran, chirality, breaks, PoseBusters-style)."""
    engine = StudioEngine()
    engine.open_structure(structure)
    res = engine.lint_active_structure(clash_overlap_threshold=clash_overlap)
    console.print(
        f"[bold]StructLint Grade {res['grade']}[/bold] (Score {res['score']}/100) — "
        f"Errors: {res['counts']['error']}, Warnings: {res['counts']['warning']}, "
        f"Clashscore: {res['stats']['clashscore']}, Rama Favored: {res['stats']['rama_favored_pct']}%"
    )
    if sarif_out is not None:
        sarif_out.parent.mkdir(parents=True, exist_ok=True)
        sarif_out.write_text(json.dumps(res["sarif"], indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        console.print(f"[green]SARIF written:[/green] {sarif_out}")


@app.command()
def fix(
    structure: str = typer.Argument(..., help="Local .cif/.pdb path"),
    out_dir: Path = typer.Option(Path("./output"), "--out-dir", "-o", help="Output directory for fixed mmCIF"),
    stem: str = typer.Option("fixed_structure", "--stem", "-s", help="Output filename stem"),
    strip_waters: bool = typer.Option(False, "--strip-waters", help="Remove crystallographic water molecules"),
    keep_buffers: bool = typer.Option(False, "--keep-buffers", help="Keep buffer/solvent molecules"),
) -> None:
    """Run deterministic zero-GPL StructFixer and emit before/after hygiene diff."""
    engine = StudioEngine()
    engine.open_structure(structure)
    res = engine.fix_active_structure(
        out_dir=out_dir, stem=stem, strip_waters=strip_waters, strip_buffers=not keep_buffers
    )
    console.print_json(json.dumps(res, ensure_ascii=False))


@app.command()
def diff(
    reference: str = typer.Argument(..., help="Reference (WT) .cif/.pdb path or PDB ID"),
    variant: str = typer.Argument(..., help="Variant (mutant/modified) .cif/.pdb path or PDB ID"),
    svg_out: Path | None = typer.Option(None, "--svg", help="Optional output path for Δ-Difference 2D Vector SVG"),
) -> None:
    """Compute 3D/2D Δ-Difference interactions and ΔΔSASA between Reference and Variant complexes."""
    engine = StudioEngine()
    engine.open_structure(reference)
    res = engine.compare_with_variant(variant)
    console.print_json(json.dumps(res["summary"], ensure_ascii=False))
    if svg_out is not None:
        svg_out.parent.mkdir(parents=True, exist_ok=True)
        svg_out.write_text(res["delta_svg"], encoding="utf-8", newline="\n")
        console.print(f"[green]Δ-Interaction SVG written:[/green] {svg_out}")


@app.command()
def developability(
    structure: str = typer.Argument(..., help="Local .cif/.pdb path or PDB ID"),
    chain: str | None = typer.Option(None, "--chain", "-c", help="Target chain ID (defaults to partner/binder)"),
) -> None:
    """Run green-light developability assessment (PTM, SASA, TAP PSH/PPC/PNC, 3D risk map; SAP patent US9922164B2 avoided)."""
    engine = StudioEngine()
    engine.open_structure(structure)
    res = engine.assess_developability(target_chain=chain)
    summary = {k: v for k, v in res.items() if k != "surface_heatmap"}
    console.print_json(json.dumps(summary, ensure_ascii=False))


@app.command("peptide-compile")
def peptide_compile_cmd(
    sequence: str = typer.Argument(..., help="Peptide 1-letter scaffold sequence"),
    out_dir: Path = typer.Option(Path("./output"), "--out-dir", "-o", help="Output folder for Boltz-2/Protenix-v1/AF3/CRO files"),
    name: str = typer.Option("cyclic_design", "--name", help="Design name"),
    cyclic: bool = typer.Option(False, "--cyclic", help="Add head-to-tail macrocyclization"),
    mod: list[str] = typer.Option([], "--mod", help="Modification as POS:CCD (e.g. 2:AIB 5:MLE)"),
) -> None:
    """Compile a modified/cyclic peptide into Boltz-2 YAML, Protenix-v1 JSON, AF3 JSON, HELM & CRO synthesis CSV."""
    from figmol.science.peptide_cofold import (
        CyclizationBridgeSpec,
        PeptideDesignSpec,
        PeptideModificationSpec,
        compile_peptide_cofold,
    )

    mods: list[PeptideModificationSpec] = []
    for item in mod:
        pos_s, ccd = item.split(":", 1)
        mods.append(PeptideModificationSpec(position=int(pos_s), ccd_code=ccd.strip().upper()))
    bridges = [CyclizationBridgeSpec(bridge_type="head_to_tail", pos1=1, pos2=len(sequence))] if cyclic else []
    spec = PeptideDesignSpec(name=name, sequence=sequence, modifications=mods, bridges=bridges)
    res = compile_peptide_cofold(spec)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / f"{name}_boltz2.yaml").write_text(res["boltz2_yaml"], encoding="utf-8", newline="\n")
    (out_dir / f"{name}_protenix_v1.json").write_text(res["protenix_v1_json"], encoding="utf-8", newline="\n")
    (out_dir / f"{name}_af3.json").write_text(res["af3_json"], encoding="utf-8", newline="\n")
    (out_dir / f"{name}_cro.csv").write_text(res["cro_synthesis_csv"], encoding="utf-8", newline="\n")
    console.print(f"[bold green]Compiled {name}[/bold green] (HELM: {res['helm']}, MW≈{res['estimated_mw_da']} Da) -> {out_dir}")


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
