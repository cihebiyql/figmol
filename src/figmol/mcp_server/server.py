"""Standard MCP Server (stdio / streamable-http) with 19 high-semantic tools, per-session isolation, and WorkBuddy installer."""

from __future__ import annotations

import json
import re
import shutil
import sys
import threading
from collections import OrderedDict
from collections.abc import Iterator
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path
from typing import Any

try:
    from mcp.server.mcpserver import MCPServer
except ImportError:  # mcp 1.x fallback
    from mcp.server.fastmcp import FastMCP as MCPServer

try:
    from mcp.server.mcpserver.exceptions import ToolError
except ImportError:  # pragma: no cover - mcp 1.x fallback keeps the message in a plain error
    try:
        from mcp.server.fastmcp.exceptions import ToolError
    except ImportError:  # pragma: no cover
        class ToolError(RuntimeError):  # type: ignore[no-redef]
            """Fallback so a rejected override still reports its reason, not a generic failure."""

from figmol.adapters.headless_renderer import HeadlessRenderer
from figmol.engine import StudioEngine, safe_child_path, validate_safe_out_dir, validate_safe_stem

_SESSION_ID_RE = re.compile(r"^[A-Za-z0-9_.-]{1,64}$")
MAX_MCP_SESSIONS = 32


class _SessionPool:
    """Thread-safe bounded per-session StudioEngine + HeadlessRenderer registry with active-pinning RLocks & LRU eviction."""

    def __init__(self, max_sessions: int = MAX_MCP_SESSIONS) -> None:
        self._pool_lock = threading.Lock()
        self._max_sessions = max(2, int(max_sessions))
        self._session_locks: OrderedDict[str, threading.RLock] = OrderedDict()
        self._engines: OrderedDict[str, StudioEngine] = OrderedDict()
        self._renderers: OrderedDict[str, HeadlessRenderer] = OrderedDict()
        self._in_use: dict[str, int] = {}

    def _validate_id(self, session_id: str) -> str:
        sid = str(session_id or "default").strip() or "default"
        if not _SESSION_ID_RE.match(sid):
            raise ValueError("Invalid session_id: must be 1-64 ASCII characters [A-Za-z0-9_.-].")
        return sid

    def _touch_and_evict_locked(self, sid: str) -> None:
        if sid in self._session_locks:
            self._session_locks.move_to_end(sid)
        if sid in self._engines:
            self._engines.move_to_end(sid)
        while len(self._session_locks) > self._max_sessions:
            # NEVER evict `"default"`, current `sid`, or ANY session currently holding its lock (`_in_use > 0`)!
            evict_id = next(
                (k for k in self._session_locks if k != "default" and k != sid and self._in_use.get(k, 0) == 0),
                None,
            )
            if evict_id is None:
                break
            self._session_locks.pop(evict_id, None)
            self._engines.pop(evict_id, None)
            self._renderers.pop(evict_id, None)
            self._in_use.pop(evict_id, None)

    def lock(self, session_id: str = "default") -> Any:
        """Validate session_id eagerly and return a context manager that acquires & pins the per-session RLock."""
        sid = self._validate_id(session_id)

        @contextmanager
        def _pin_and_lock() -> Iterator[None]:
            with self._pool_lock:
                lk = self._session_locks.get(sid)
                if lk is None:
                    lk = threading.RLock()
                    self._session_locks[sid] = lk
                self._in_use[sid] = self._in_use.get(sid, 0) + 1
                self._touch_and_evict_locked(sid)
            try:
                with lk:
                    yield
            finally:
                with self._pool_lock:
                    rem = self._in_use.get(sid, 1) - 1
                    if rem <= 0:
                        self._in_use.pop(sid, None)
                    else:
                        self._in_use[sid] = rem
                    self._touch_and_evict_locked(sid)

        return _pin_and_lock()

    def engine(self, session_id: str = "default") -> StudioEngine:
        sid = self._validate_id(session_id)
        with self._pool_lock:
            if sid not in self._engines:
                self._engines[sid] = StudioEngine()
            if sid not in self._session_locks:
                self._session_locks[sid] = threading.RLock()
            self._touch_and_evict_locked(sid)
            return self._engines[sid]

    def renderer(self, session_id: str = "default") -> HeadlessRenderer:
        sid = self._validate_id(session_id)
        with self._pool_lock:
            eng = self._engines.get(sid)
            if eng is None:
                eng = StudioEngine()
                self._engines[sid] = eng
            if sid not in self._renderers:
                self._renderers[sid] = HeadlessRenderer(eng)
            self._touch_and_evict_locked(sid)
            return self._renderers[sid]


def build_mcp_server(default_engine: StudioEngine | None = None) -> MCPServer:
    """Create the FigMOL MCPServer exposing 19 thread-safe, per-session-isolated, schema-validated tools."""
    pool = _SessionPool()
    if default_engine is not None:
        pool._engines["default"] = default_engine

    mcp = MCPServer("figmol")

    @mcp.tool()
    def inspect_structure(path_or_id: str, session_id: str = "default") -> dict[str, Any]:
        """Inspect a local PDB/mmCIF structure or 4-char PDB ID before drawing (strictly read-only)."""
        with pool.lock(session_id):
            cpx = pool.engine(session_id).store.load(path_or_id)
            return cpx.to_inspect_dict()

    @mcp.tool()
    def list_templates(session_id: str = "default") -> list[dict[str, Any]]:
        """List all built-in T1–T8 publication figure templates and user-saved custom YAML recipes."""
        with pool.lock(session_id):
            return [
                {
                    "id": r.id,
                    "name": r.name,
                    "name_zh": r.name_zh,
                    "description": r.description,
                    "description_en": r.description_en or r.description,
                    "journal_ref": r.journal_ref,
                    "layout_mode": r.layout.mode,
                    "palette": r.palette,
                }
                for r in pool.engine(session_id).templates.list_recipes()
            ]

    @mcp.tool()
    def get_state(session_id: str = "default") -> dict[str, Any]:
        """Inspect the active session's FigureSpec state, loaded structure, undo depth, and equivalent CLI."""
        with pool.lock(session_id):
            p = pool.engine(session_id).build_view_payload()
            return {
                "session_id": session_id,
                "loaded": p["loaded"],
                "template_id": p["spec"]["template_id"],
                "palette": p["spec"]["palette"],
                "numbering": p["spec"]["numbering"],
                "dpi": p["spec"]["layout"]["dpi"],
                "history": p["history"],
                "equivalent_cli": p.get("equivalent_cli"),
                "source_name": p.get("inspect", {}).get("source_name"),
            }

    @mcp.tool()
    def undo(session_id: str = "default") -> dict[str, Any]:
        """Undo the most recent edit in the active session (O(1) immutable FigureSpec rollback)."""
        with pool.lock(session_id):
            p = pool.engine(session_id).undo()
            return {
                "session_id": session_id,
                "template_id": p["spec"]["template_id"],
                "palette": p["spec"]["palette"],
                "can_undo": p["history"]["can_undo"],
                "can_redo": p["history"]["can_redo"],
            }

    @mcp.tool()
    def apply_template(
        path_or_id: str,
        template_id: str = "T1_overview_inset",
        receptor_chain: str | None = None,
        partner_chain: str | None = None,
        partner_resname: str | None = None,
        mobile_path_or_id: str | None = None,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Load a structure (and optional comparison structure for T4 superposition) and apply a publication template."""
        with pool.lock(session_id):
            payload = pool.engine(session_id).open_structure(
                path_or_id=path_or_id,
                template_id=template_id,
                receptor_chain=receptor_chain,
                partner_chain=partner_chain,
                partner_resname=partner_resname,
                mobile_path_or_id=mobile_path_or_id,
            )
            return {
                "session_id": session_id,
                "loaded": payload["loaded"],
                "template_id": payload["spec"]["template_id"],
                "palette": payload["spec"]["palette"],
                "inspect": payload["inspect"],
                "interaction_counts": payload["interactions"]["summary_counts"],
                "equivalent_cli": payload["equivalent_cli"],
                "methods_snippet": payload["methods_snippet"],
            }

    @mcp.tool()
    def write_template(
        recipe_id: str,
        name: str,
        description: str = "",
        base_template_id: str | None = None,
        updates: dict[str, Any] | None = None,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Create and persist a reusable YAML publication template from the active state or a base template + updates."""
        with pool.lock(session_id):
            return pool.engine(session_id).write_template(
                recipe_id=recipe_id,
                name=name,
                description=description,
                base_template_id=base_template_id,
                updates=updates,
            )

    @mcp.tool()
    def analyze_interactions(
        path_or_id: str,
        receptor_chain: str | None = None,
        partner_chain: str | None = None,
        hbond_cutoff: float = 3.5,
        numbering: str = "auth",
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Pure read-only contact analysis (never mutates session state). Computes donor-acceptor H-bonds, salt bridges, pi-pi, cation-pi, water bridges, IMHB, cyclic bridges."""
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            cpx = eng.store.load(path_or_id)
            # STRICTLY copy InteractionRuleSpec so this read-only tool NEVER mutates session state!
            local_rules = eng.spec.interactions.model_copy(deep=True)
            local_rules.hbond_cutoff = max(2.2, min(4.5, float(hbond_cutoff)))
            report = eng.interactions.analyze(
                cpx,
                local_rules,
                receptor_chain=receptor_chain,
                partner_chain=partner_chain,
                numbering=numbering,
            )
            data = report.to_dict(numbering=numbering)
            return {
                "partner_chain": data["partner_chain"],
                "partner_resname": data["partner_resname"],
                "receptor_chain": data["receptor_chain"],
                "summary_counts": data["summary_counts"],
                "top_contacts": data["contacts"][:20],
                "top_receptor_hotspots": data["interface_receptor_residues"][:10],
                "engine_meta": data["engine_meta"],
            }

    @mcp.tool()
    def export_contacts_table(
        fmt: str = "markdown",
        out_path: str | None = None,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Export all detected interface contacts of the active session as a Supplementary Table (csv / tsv / markdown)."""
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            text = eng.export_contacts_table(fmt=fmt)
            written: str | None = None
            if out_path:
                target = Path(out_path)
                safe_dir = validate_safe_out_dir(target.parent)
                safe_name = validate_safe_stem(target.stem) + (target.suffix or ".txt")
                safe_dir.mkdir(parents=True, exist_ok=True)
                dest = safe_child_path(safe_dir, safe_name)
                dest.write_text(text, encoding="utf-8")
                written = str(dest)
            return {"session_id": session_id, "format": fmt, "table": text, "written_path": written}

    @mcp.tool()
    def natural_language_edit(instruction: str, session_id: str = "default") -> dict[str, Any]:
        """Apply a spoken Chinese or English visual edit with Schema validation and Undo support."""
        with pool.lock(session_id):
            payload = pool.engine(session_id).apply_nl_command(instruction)
            return {
                "session_id": session_id,
                "explanation": payload.get("nl_explanation", ""),
                "template_id": payload["spec"]["template_id"],
                "palette": payload["spec"]["palette"],
                "dpi": payload["spec"]["layout"]["dpi"],
                "can_undo": payload["history"]["can_undo"],
                "equivalent_cli": payload["equivalent_cli"],
            }

    @mcp.tool()
    def query_modifications(
        chain: str,
        auth_seq_id: int,
        goal: str = "",
        export_boltz2_ccd: str | None = None,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Check 3D interface risk for a residue and query the read-only local verified peptide modification database."""
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            res = eng.query_modifications(chain=chain, auth_seq_id=auth_seq_id, goal=goal)
            if export_boltz2_ccd:
                res["boltz2_yaml"] = eng.export_boltz2_modification(
                    chain=chain, auth_seq_id=auth_seq_id, ccd_code=export_boltz2_ccd
                )
            return res

    @mcp.tool()
    def render_figure(
        out_dir: str,
        stem: str = "figure",
        dpi: int | None = None,
        include_escape_hatches: bool = False,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Render publication-grade composite PNG + transparent 3D PNG + editable vector SVG + YAML + provenance + Methods."""
        safe_dir = validate_safe_out_dir(out_dir)
        safe_stem = validate_safe_stem(stem)
        with pool.lock(session_id):
            r = pool.renderer(session_id)
            return r.render_figure_bundle(
                out_dir=safe_dir,
                stem=safe_stem,
                dpi_override=dpi,
                include_escape_hatches=include_escape_hatches,
                generate_preview=True,
            )

    @mcp.tool()
    def triage_folder(
        folder: str,
        anchor_residues: list[str] | None = None,
        out_dir: str | None = None,
        max_files: int = 100,
        session_id: str = "default",
        affinity_threshold_nm: float | None = None,
        ec50_criterion: dict[str, Any] | None = None,
        ambiguous_band_factor: float | None = None,
    ) -> dict[str, Any]:
        """Batch-triage a folder of AF3/Boltz-2/PDB complexes by ipSAE, pDockQ2, ΔSASA, clashes, and IFP heatmap.

        `top_candidates` retains the first 20 dry-ranked rows. `pareto_frontier_paths` lists the
        non-dominated candidates from the full batch after excluding rows marked with
        `pareto_excluded_reason` of `assay_qc_fail` or `assay_qc_unrecognized`.

        `affinity_threshold_nm` overrides the declared Kd/Ki potency line (default 100 nM).
        `ec50_criterion` declares a SCOPED EC50 criterion -- {"value_nm", "readout", "cell_system"} --
        which is absent by default, rejects a bare number, and is never pooled into dry-wet
        concordance. `ambiguous_band_factor` is the soft-zone width (default 10x, floor 3x). All are
        echoed back in `result["wet_potency_policy"]`, and `result["wet_assessment_summary"]`
        stratifies dry-wet concordance by both wet evidence tier (direct vs derived) and dry
        evidence type (`by_dry_evidence_type`, with `dry_evidence_homogeneous` and
        `headline_concordance`).
        """
        from figmol.science.batch_triage import export_triage_csv, export_triage_policy_sidecar
        from figmol.science.batch_triage import triage_folder as _triage_folder

        safe_in = validate_safe_out_dir(folder)
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            try:
                res = _triage_folder(
                    safe_in,
                    store=eng.store,
                    interaction_engine=eng.interactions,
                    anchor_residues=anchor_residues,
                    max_files=max_files,
                    affinity_threshold_nm=affinity_threshold_nm,
                    ec50_criterion=ec50_criterion,
                    ambiguous_band_factor=ambiguous_band_factor,
                )
            except (ValueError, TypeError) as exc:
                # Surface WHY a policy override was rejected. Letting this escape raw turns into a
                # bare "Error executing tool triage_folder", which hides the one piece of
                # information the caller needs to fix their request.
                raise ToolError(f"Invalid triage policy override: {exc}") from exc
        out_files: dict[str, str] = {}
        if out_dir:
            safe_out = validate_safe_out_dir(out_dir)
            safe_out.mkdir(parents=True, exist_ok=True)
            csv_p = safe_child_path(safe_out, "triage_summary.csv")
            svg_p = safe_child_path(safe_out, "ifp_heatmap.svg")
            pol_p = safe_child_path(safe_out, "triage_summary.policy.json")
            csv_p.write_text(export_triage_csv(res), encoding="utf-8", newline="\n")
            svg_p.write_text(res["ifp_heatmap_svg"], encoding="utf-8", newline="\n")
            pol_p.write_text(export_triage_policy_sidecar(res), encoding="utf-8", newline="\n")
            out_files = {"csv": str(csv_p), "ifp_heatmap_svg": str(svg_p), "policy": str(pol_p)}
        return {
            "folder": res["folder"],
            "scanned_count": res["scanned_count"],
            # Truncation and sidecar-warning honesty must survive the hand-picked projection: a caller
            # reading only `scanned_count` would otherwise take it for the whole folder.
            "discovered_count": res["discovered_count"],
            "files_truncated": res["files_truncated"],
            "succeeded_count": res["succeeded_count"],
            # Both blocks are promised by this docstring and by docs/WET_LAB_POTENCY_POLICY.md, so
            # they must actually be returned: a caller seeing only `top_candidates` cannot tell which
            # threshold was applied, nor that the headline concordance rate has a reduced denominator.
            "wet_potency_policy": res["wet_potency_policy"],
            "wet_assessment_summary": res["wet_assessment_summary"],
            "hotspots": res["hotspots"],
            "pareto_frontier_paths": res["pareto_frontier_paths"],
            "top_candidates": res["candidates"][:20],
            # Sidecar warnings must reach MCP clients too: a caller that only sees `succeeded_count`
            # cannot tell that a whole assay sidecar was skipped.
            "sidecar_warning_count": res["sidecar_warning_count"],
            "sidecar_warning_total": res["sidecar_warning_total"],
            "sidecar_warnings_suppressed": res["sidecar_warnings_suppressed"],
            "sidecar_warnings_truncated": res["sidecar_warnings_truncated"],
            "sidecar_warnings": res["sidecar_warnings"],
            "exported_files": out_files,
        }

    @mcp.tool()
    def export_interactive_html(
        out_dir: str,
        stem: str = "figmol_share",
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Export a 100% self-contained single-file offline interactive HTML (3D rotatable + 2D vector SVG + metrics)."""
        from figmol.compiler.html_exporter import export_standalone_interactive_html

        safe_dir = validate_safe_out_dir(out_dir)
        safe_stem = validate_safe_stem(stem)
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            html_path = export_standalone_interactive_html(eng, safe_child_path(safe_dir, f"{safe_stem}.html"))
        return {"html_path": str(html_path), "size_bytes": html_path.stat().st_size}

    @mcp.tool()
    def lint_structure(
        path_or_id: str | None = None,
        clash_overlap: float = 0.40,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Run zero-GPL StructLint structural checkup (clashes, Ramachandran, chirality, breaks, SARIF)."""
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            if path_or_id:
                eng.open_structure(path_or_id)
            res = eng.lint_active_structure(clash_overlap_threshold=clash_overlap)
            return {
                "source_name": res["source_name"],
                "score": res["score"],
                "grade": res["grade"],
                "counts": res["counts"],
                "stats": res["stats"],
                "top_diagnostics": res["diagnostics"][:25],
            }

    @mcp.tool()
    def compare_interactions(
        reference_path_or_id: str,
        variant_path_or_id: str,
        svg_out_dir: str | None = None,
        stem: str = "delta_interactions",
        overlay_3d: bool = False,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Compute 3D/2D Δ-Difference interactions (gained/lost/strengthened/weakened + ΔΔSASA) between two complexes."""
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            eng.open_structure(reference_path_or_id)
            if overlay_3d:
                eng.apply_diff_3d_overlay(variant_path_or_id)
                res = eng._active_diff or eng.compare_with_variant(variant_path_or_id)
            else:
                res = eng.compare_with_variant(variant_path_or_id)
        svg_path = None
        if svg_out_dir:
            safe_dir = validate_safe_out_dir(svg_out_dir)
            safe_stem = validate_safe_stem(stem)
            safe_dir.mkdir(parents=True, exist_ok=True)
            dest = safe_child_path(safe_dir, f"{safe_stem}.svg")
            dest.write_text(res["delta_svg"], encoding="utf-8", newline="\n")
            svg_path = str(dest)
        return {
            "summary": res["summary"],
            "overlay_3d_active": overlay_3d,
            "top_diffs": res["diff_contacts"][:25],
            "top_sasa_deltas": res["residue_sasa_deltas"][:10],
            "svg_path": svg_path,
        }

    @mcp.tool()
    def assess_developability(
        path_or_id: str | None = None,
        target_chain: str | None = None,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Run green-light developability check (PTM hotspots, SASA, TAP patches, 3D risk map; SAP US9922164B2 avoided)."""
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            if path_or_id:
                eng.open_structure(path_or_id)
            res = eng.assess_developability(target_chain=target_chain)
            return {
                "chain": res["chain"],
                "overall_status": res["overall_status"],
                "flags": res["flags"],
                "compliance_guard": res["compliance_guard"],
                "physicochem": res["physicochem"],
                "tap_surface_patches": res["tap_surface_patches"],
                "liability_summary": res["liability_summary"],
                "top_liabilities": res["liabilities"][:15],
                "high_risk_residues": res["surface_heatmap"]["high_risk_residues"],
            }

    @mcp.tool()
    def compile_peptide_cofold(
        sequence: str,
        name: str = "cyclic_design",
        modifications: list[dict[str, Any]] | None = None,
        bridges: list[dict[str, Any]] | None = None,
        receptors: list[dict[str, Any]] | None = None,
    ) -> dict[str, Any]:
        """Compile a modified/cyclic peptide into Boltz-2 YAML, Protenix-v1 JSON, AF3 JSON, HELM & CRO synthesis CSV."""
        from figmol.science.peptide_cofold import PeptideDesignSpec
        from figmol.science.peptide_cofold import compile_peptide_cofold as _compile

        spec = PeptideDesignSpec.model_validate(
            {
                "name": name,
                "sequence": sequence,
                "modifications": modifications or [],
                "bridges": bridges or [],
                "receptors": receptors or [],
            }
        )
        return _compile(spec)

    @mcp.tool()
    def export_pptx_slide(
        out_dir: str,
        stem: str = "figmol_slides",
        dpi: int | None = None,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Render the active figure and export an editable native 16:9 PowerPoint (.pptx) deck with Table S1 & Methods."""
        safe_dir = validate_safe_out_dir(out_dir)
        safe_stem = validate_safe_stem(stem)
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            if eng.active_complex is None:
                raise RuntimeError("No structure loaded in this session. Call apply_template first.")
            r = pool.renderer(session_id)
            rendered = r.render_figure_bundle(
                out_dir=safe_dir,
                stem=f"{safe_stem[:120]}_fig",
                dpi_override=dpi or 220,
                include_escape_hatches=False,
                generate_preview=False,
            )
            png_bytes = Path(rendered["composite_png"]).read_bytes()
            pptx_path = safe_child_path(safe_dir, f"{safe_stem}.pptx")
            eng.export_pptx_slide(png_bytes, out_path=pptx_path)
            has_diff_slide = eng._active_diff is not None
        return {
            "pptx_path": str(pptx_path),
            "size_bytes": pptx_path.stat().st_size,
            "composite_png": rendered["composite_png"],
            "has_diff_slide": has_diff_slide,
        }

    @mcp.tool()
    def export_publication_pdf(
        out_dir: str,
        stem: str = "figmol_figure",
        dpi: int | None = None,
        include_sheet: bool = False,
        background_override: str | None = None,
        transparent_bg: bool | None = None,
        session_id: str = "default",
    ) -> dict[str, Any]:
        """Render the active figure and export an exact-size native vector Publication PDF (or 2+-page A4 Review Sheet PDF)."""
        safe_dir = validate_safe_out_dir(out_dir)
        safe_stem = validate_safe_stem(stem)
        with pool.lock(session_id):
            eng = pool.engine(session_id)
            if eng.active_complex is None:
                raise RuntimeError("No structure loaded in this session. Call apply_template first.")
            r = pool.renderer(session_id)
            rendered = r.render_figure_bundle(
                out_dir=safe_dir,
                stem=safe_stem,
                dpi_override=dpi or eng.spec.layout.dpi,
                include_escape_hatches=False,
                generate_preview=False,
                include_pdf=not include_sheet,
                include_sheet_pdf=include_sheet,
                background_override=background_override,
                transparent_bg=transparent_bg,
            )
        pdf_path = Path(rendered["manuscript_sheet_pdf"] if include_sheet else rendered["publication_pdf"])
        return {
            "pdf_path": str(pdf_path),
            "size_bytes": pdf_path.stat().st_size,
            "include_sheet": include_sheet,
            "background_override": background_override,
            "width_px": rendered["width_px"],
            "height_px": rendered["height_px"],
            "dpi": rendered["dpi"],
        }

    return mcp


def get_mcp_config_snippet() -> dict[str, Any]:
    """Return a ready-to-paste stdio MCP server entry for WorkBuddy / Claude / Codex / Cursor."""
    exe_dir = Path(sys.executable).parent
    figmol_mcp = exe_dir / ("figmol-mcp.exe" if sys.platform == "win32" else "figmol-mcp")
    if figmol_mcp.exists():
        return {"command": str(figmol_mcp), "args": []}
    return {"command": sys.executable, "args": ["-m", "figmol.mcp_server"]}


def _claude_desktop_config_path() -> Path:
    if sys.platform == "win32":
        import os

        appdata = Path(os.environ.get("APPDATA", str(Path.home() / "AppData" / "Roaming")))
        return appdata / "Claude" / "claude_desktop_config.json"
    if sys.platform == "darwin":
        return Path.home() / "Library" / "Application Support" / "Claude" / "claude_desktop_config.json"
    return Path.home() / ".config" / "Claude" / "claude_desktop_config.json"


def install_mcp_config(client: str = "workbuddy", config_path_override: Path | None = None, dry_run: bool = False) -> dict[str, Any]:
    """Safely register figmol MCP entry into WorkBuddy, Claude Code, Claude Desktop, or Cursor without clobbering existing servers."""
    client_key = client.lower().strip()
    targets = {
        "workbuddy": Path.home() / ".workbuddy" / "mcp.json",
        "claude": Path.home() / ".claude.json",
        "claude-code": Path.home() / ".claude.json",
        "claude-desktop": _claude_desktop_config_path(),
        "cursor": Path.home() / ".cursor" / "mcp.json",
    }
    target_path = config_path_override or targets.get(client_key)
    if target_path is None:
        raise ValueError(f"Unsupported client '{client}'. Supported: {', '.join(targets)}")

    snippet = get_mcp_config_snippet()
    existing: dict[str, Any] = {}
    backup_path: Path | None = None
    if target_path.exists():
        raw = target_path.read_text(encoding="utf-8")
        if raw.strip():
            existing = json.loads(raw)
        if not dry_run:
            ts = datetime.now().strftime("%Y%m%d_%H%M%S")
            backup_path = target_path.with_suffix(f".bak_{ts}.json")
            shutil.copy2(target_path, backup_path)

    if "mcpServers" not in existing or not isinstance(existing["mcpServers"], dict):
        existing["mcpServers"] = {}
    existing["mcpServers"]["figmol"] = snippet

    if not dry_run:
        target_path.parent.mkdir(parents=True, exist_ok=True)
        target_path.write_text(json.dumps(existing, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    return {
        "client": client_key,
        "config_path": str(target_path),
        "backup_path": str(backup_path) if backup_path else None,
        "entry": {"figmol": snippet},
        "dry_run": dry_run,
    }


def main() -> None:
    mcp = build_mcp_server()
    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
