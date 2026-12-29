"""Local-only FastAPI + WebSocket server hosting the bundled static UI and StudioEngine."""

from __future__ import annotations

import logging
import re
import secrets
from pathlib import Path
from typing import Any

from fastapi import (
    Depends,
    FastAPI,
    File,
    Header,
    HTTPException,
    Query,
    Request,
    UploadFile,
    WebSocket,
    WebSocketDisconnect,
)
from fastapi.middleware.cors import CORSMiddleware
from fastapi.middleware.trustedhost import TrustedHostMiddleware
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, PlainTextResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from figmol._version import __version__
from figmol.engine import StudioEngine, validate_safe_out_dir, validate_safe_stem
from figmol.spec.models import CameraPose, SpecPatch

logger = logging.getLogger("figmol.server")

MAX_UPLOAD_BYTES = 50 * 1024 * 1024  # 50 MB upload cap
SHA_PREFIX_RE = re.compile(r"^[0-9a-fA-F]{8,64}$")
STATIC_UI_DIR = Path(__file__).resolve().parent.parent / "static_ui"
_ABS_PATH_REDACT_RE = re.compile(r"(?:[A-Za-z]:\\[^\s'\",;)]+|(?:/(?:Users|home|var|tmp|opt|etc|root)/[^\s'\",;)]+))")


def _safe_error_detail(exc: Exception, fallback: str = "Request could not be completed.") -> str:
    """Log raw exception server-side and return a client-safe message stripped of local absolute paths."""
    logger.warning("FigMOL API error (%s): %s", type(exc).__name__, exc)
    raw = str(exc).strip()
    if not raw:
        return fallback
    sanitized = _ABS_PATH_REDACT_RE.sub("<local-path>", raw)
    return sanitized[:260]


class OpenRequest(BaseModel):
    path_or_id: str
    template_id: str | None = None
    receptor_chain: str | None = None
    partner_chain: str | None = None
    partner_resname: str | None = None
    mobile_path_or_id: str | None = None
    assembly_mode: str = "asu"


class TemplateApplyRequest(BaseModel):
    template_id: str
    preserve_camera: bool = False


class SaveTemplateRequest(BaseModel):
    recipe_id: str
    name: str
    description: str = ""
    base_template_id: str | None = None
    updates: dict[str, Any] | None = None


class NLRequest(BaseModel):
    text: str


class CameraUpdateRequest(BaseModel):
    pose: CameraPose
    is_overview: bool = False
    record_history: bool = True


class ContactsTableRequest(BaseModel):
    fmt: str = "csv"


class LabelOverrideRequest(BaseModel):
    label_id: str
    dx: float = 0.0
    dy: float = 0.0
    hidden: bool = False
    custom_text: str | None = None


class OverlayRequest(BaseModel):
    projected_primary: dict[str, list[float]]
    projected_overview: dict[str, list[float]] | None = None
    inset_box_px: list[float] | None = None
    dpi_override: int | None = None
    background_override: str | None = None


class ExportBundleRequest(BaseModel):
    out_dir: str
    stem: str = "figure"
    dpi: int | None = None
    include_escape_hatches: bool = False


class BoltzExportRequest(BaseModel):
    chain: str
    auth_seq_id: int
    ccd_code: str = "AIB"
    ligand_smiles: str | None = None
    covalent_atom: str = "NZ"


class BatchTriageRequest(BaseModel):
    folder: str | None = None
    anchor_residues: list[str] = []
    max_files: int = 100
    recursive: bool = True
    seq_cluster_identity: float = 0.70
    epitope_jaccard_threshold: float = 0.45
    # Declared, overridable potency policy (see `figmol.science.batch_triage.WetPotencyPolicy`).
    # `affinity_threshold_nm` gates Kd/Ki only. `ec50_criterion` must be SCOPED --
    # {"value_nm", "readout", "cell_system"} -- there is deliberately no default and a bare number is
    # rejected. `ambiguous_band_factor` is the soft-zone width (default 10x, defensible floor 3x).
    affinity_threshold_nm: float | None = None
    ec50_criterion: dict[str, Any] | None = None
    ambiguous_band_factor: float | None = None


class TriageLedgerUpdateRequest(BaseModel):
    folder: str
    candidate_key: str
    decision: str  # accept | hold | veto | unreviewed
    reasons: list[str] = []
    note: str = ""
    starred: bool | None = None


class TriageFastaRequest(BaseModel):
    folder: str | None = None
    anchor_residues: list[str] = []
    max_files: int = 200
    recursive: bool = True
    only_accepted_or_starred: bool = False
    canonical_only: bool = True
    top_n: int = 96


class DiffInteractionsRequest(BaseModel):
    variant_path_or_id: str


class AssemblySwitchRequest(BaseModel):
    mode: str = "asu"  # asu | bioassembly


class ExportPptxRequest(BaseModel):
    figure_png_base64: str
    stem: str = "figmol_slides"
    background_override: str | None = None


class ExportPdfRequest(BaseModel):
    layer_3d_png_base64: str
    svg: str
    stem: str = "figmol_figure"
    include_sheet: bool = False
    transparent_bg: bool | None = None
    background_override: str | None = None


class PaperTextRequest(BaseModel):
    text: str
    title: str = "Paper Excerpt"


class CuratedPaperOpenRequest(BaseModel):
    open_structure: bool = True


class Layout2DOverrideRequest(BaseModel):
    node_id: str
    x: float
    y: float


class Layout2DImportRequest(BaseModel):
    overrides: dict[str, dict[str, float]] = {}


class StructFixRequest(BaseModel):
    out_dir: str
    stem: str = "fixed_structure"
    strip_waters: bool = False
    strip_buffers: bool = True
    strip_altlocs: bool = True


class DevelopabilityRequest(BaseModel):
    target_chain: str | None = None


class PeptideCompileRequest(BaseModel):
    spec: dict[str, Any]


class PeptideAuditRequest(BaseModel):
    peptide_chain: str | None = None
    expected_spec: dict[str, Any] | None = None


class StandaloneHtmlRequest(BaseModel):
    out_dir: str | None = None
    stem: str = "figmol_share"


class WithinSelectionRequest(BaseModel):
    name: str = "Pocket 5Å"
    radius_angstrom: float = 5.0
    representation: str = "ball_and_stick"
    color: str = "#F59E0B"
    opacity: float = 1.0


class SuperposeRequest(BaseModel):
    mobile_path_or_id: str


def create_app(engine: StudioEngine | None = None, session_token: str | None = None) -> FastAPI:
    eng = engine or StudioEngine()
    token = session_token or secrets.token_urlsafe(24)

    app = FastAPI(title="FigMOL Local Server", version=__version__, docs_url=None, redoc_url=None, openapi_url=None)
    app.state.engine = eng
    app.state.session_token = token
    ws_clients: set[WebSocket] = set()

    # Defense against DNS rebinding (reject arbitrary external Host headers before serving token-bearing HTML)
    app.add_middleware(TrustedHostMiddleware, allowed_hosts=["127.0.0.1", "localhost", "testserver"])

    # Strict same-origin policy (no cross-origin localhost port can read token-bearing HTML or APIs!)
    app.add_middleware(
        CORSMiddleware,
        allow_origins=[],
        allow_credentials=False,
        allow_methods=["GET", "POST"],
        allow_headers=["Content-Type", "X-FigMOL-Token"],
    )

    def _token_matches(supplied: str) -> bool:
        return secrets.compare_digest(supplied.encode("utf-8"), token.encode("utf-8"))

    @app.middleware("http")
    async def enforce_local_session_token(request: Request, call_next):
        """Enforce session token BEFORE body parsing on EVERY /api/* route except /api/health."""
        path = request.url.path
        if request.method != "OPTIONS" and path.startswith("/api/") and path != "/api/health":
            supplied = request.headers.get("x-figmol-token") or request.query_params.get("token") or ""
            if not _token_matches(supplied):
                return JSONResponse(status_code=403, content={"detail": "Invalid or missing local session token."})
        return await call_next(request)

    def _verify_token(x_figmol_token: str | None, query_token: str | None = None) -> None:
        supplied = x_figmol_token or query_token or ""
        if not _token_matches(supplied):
            raise HTTPException(status_code=403, detail="Invalid or missing local session token.")

    # Reopening the same bytes also starts a new selection context.
    current_structure = eng.active_complex
    structure_revision = 0

    def _view_payload() -> dict[str, Any]:
        nonlocal current_structure, structure_revision
        if current_structure is not eng.active_complex:
            current_structure = eng.active_complex
            structure_revision += 1
        payload = eng.build_view_payload(auth_token=token)
        payload["structure_revision"] = structure_revision
        return payload

    async def _check_structure_revision(x_figmol_structure_revision: int | None = Header(default=None)) -> None:
        if x_figmol_structure_revision is not None and (
            current_structure is not eng.active_complex or x_figmol_structure_revision != structure_revision
        ):
            raise HTTPException(status_code=409, detail="Structure changed before the selection was applied.")

    async def _broadcast_state(payload: dict[str, Any]) -> None:
        stale: list[WebSocket] = []
        for ws in list(ws_clients):
            try:
                await ws.send_json({"type": "state", "payload": payload})
            except Exception:
                stale.append(ws)
        for s in stale:
            ws_clients.discard(s)

    @app.get("/api/health")
    async def health() -> dict[str, Any]:
        return {"ok": True, "version": __version__}

    @app.get("/api/state")
    async def get_state(x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        return _view_payload()

    @app.get("/api/benchmarks")
    async def list_benchmarks(x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """Discover local workspace benchmarks or wheel-bundled CC0 sample structures."""
        _verify_token(x_figmol_token)
        items: list[dict[str, str]] = []
        seen: set[str] = set()
        candidates = [
            Path(__file__).resolve().parents[3] / "benchmarks",
            Path(__file__).resolve().parent.parent / "samples",
        ]
        for folder in candidates:
            if not folder.exists():
                continue
            for p in sorted(folder.glob("*.cif")):
                if p.stem not in seen:
                    seen.add(p.stem)
                    items.append({"name": p.stem, "path": str(p)})
        return {"benchmarks": items}

    @app.get("/api/structure/{sha_prefix}.cif")
    async def serve_structure(
        sha_prefix: str,
        asm: str = Query(default="asu"),
        token_q: str | None = Query(default=None, alias="token"),
        x_figmol_token: str | None = Header(default=None),
    ) -> FileResponse:
        _verify_token(x_figmol_token, token_q)
        if not SHA_PREFIX_RE.match(sha_prefix):
            raise HTTPException(status_code=400, detail="Invalid structure identifier format.")
        is_bio = asm.strip().lower() in ("bioassembly", "bio", "assembly", "1")
        cpx = eng.active_complex
        if (
            cpx is not None
            and cpx.sha256.startswith(sha_prefix)
            and ((is_bio and cpx.active_assembly_mode == "bioassembly") or (not is_bio and cpx.active_assembly_mode == "asu"))
            and cpx.served_cif_path.exists()
        ):
            return FileResponse(cpx.served_cif_path, media_type="chemical/x-cif")
        suffix = "_bioasm_served.cif" if is_bio else "_served.cif"
        cand = eng.store.cache_dir / f"{sha_prefix}{suffix}"
        if cand.exists():
            return FileResponse(cand, media_type="chemical/x-cif")
        fallback = eng.store.cache_dir / f"{sha_prefix}_served.cif"
        if fallback.exists():
            return FileResponse(fallback, media_type="chemical/x-cif")
        raise HTTPException(status_code=404, detail="Structure CIF not found in local cache.")

    @app.get("/api/aligned/{filename}")
    async def serve_aligned(
        filename: str,
        token_q: str | None = Query(default=None, alias="token"),
        x_figmol_token: str | None = Header(default=None),
    ) -> FileResponse:
        _verify_token(x_figmol_token, token_q)
        safe = Path(filename).name
        cand = eng.store.cache_dir / safe
        if cand.exists():
            return FileResponse(cand, media_type="chemical/x-cif")
        raise HTTPException(status_code=404, detail="Aligned CIF not found.")

    @app.post("/api/open")
    async def open_structure(req: OpenRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        try:
            eng.open_structure(
                req.path_or_id,
                template_id=req.template_id,
                receptor_chain=req.receptor_chain,
                partner_chain=req.partner_chain,
                partner_resname=req.partner_resname,
                mobile_path_or_id=req.mobile_path_or_id,
                assembly_mode=req.assembly_mode,
            )
            payload = _view_payload()
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_error_detail(exc, "Failed to open structure.")) from exc
        await _broadcast_state(payload)
        return payload

    @app.post("/api/upload")
    async def upload_structure(
        file: UploadFile = File(...),
        template_id: str | None = Query(default=None),
        x_figmol_token: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        raw = await file.read(MAX_UPLOAD_BYTES + 1)
        if len(raw) > MAX_UPLOAD_BYTES:
            raise HTTPException(status_code=413, detail="Uploaded structure exceeds 50 MB limit.")
        suffix = Path(file.filename or "upload.cif").suffix or ".cif"
        safe_name = "".join(c if c.isalnum() or c in "-_." else "_" for c in (file.filename or "upload.cif"))
        dest = eng.store.cache_dir / f"upload_{safe_name}"
        if not dest.suffix:
            dest = dest.with_suffix(suffix)
        dest.write_bytes(raw)
        try:
            eng.open_structure(str(dest), template_id=template_id)
            payload = _view_payload()
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_error_detail(exc, "Failed to parse uploaded structure.")) from exc
        await _broadcast_state(payload)
        return payload

    @app.post("/api/template")
    async def apply_template(req: TemplateApplyRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        try:
            eng.apply_template(req.template_id, preserve_camera=req.preserve_camera)
            payload = _view_payload()
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        await _broadcast_state(payload)
        return payload

    @app.post("/api/save-template")
    async def save_template(req: SaveTemplateRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        try:
            res = eng.write_template(
                recipe_id=req.recipe_id,
                name=req.name,
                description=req.description,
                base_template_id=req.base_template_id,
                updates=req.updates,
            )
            await _broadcast_state(_view_payload())
            return res
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/nl")
    async def nl_command(req: NLRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        try:
            res = eng.apply_nl_command(req.text)
            payload = _view_payload()
            payload["nl_explanation"] = res.get("nl_explanation")
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        await _broadcast_state(payload)
        return payload

    @app.post("/api/patch", dependencies=[Depends(_check_structure_revision)])
    async def apply_patch(req: SpecPatch, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        try:
            eng.apply_patch(req)
            payload = _view_payload()
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        await _broadcast_state(payload)
        return payload

    @app.post("/api/camera")
    async def update_camera(req: CameraUpdateRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        return eng.update_camera(
            req.pose,
            is_overview=req.is_overview,
            record_history=req.record_history,
            # Live camera settles (record_history=False) must stay cheap: no interaction/MVS recompute.
            return_payload=req.record_history,
        )

    @app.post("/api/interactions/table")
    async def interactions_table(
        req: ContactsTableRequest, x_figmol_token: str | None = Header(default=None)
    ) -> PlainTextResponse:
        """Publication Supplementary Table S1 of every detected interface contact (CSV / TSV / Markdown)."""
        _verify_token(x_figmol_token)
        try:
            text = eng.export_contacts_table(fmt=req.fmt)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        media = {
            "csv": "text/csv",
            "tsv": "text/tab-separated-values",
            "markdown": "text/markdown",
            "md": "text/markdown",
        }.get(req.fmt.lower().strip(), "text/plain")
        return PlainTextResponse(text, media_type=media)

    @app.post("/api/label-override")
    async def label_override(req: LabelOverrideRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        eng.update_label_override(req.label_id, req.dx, req.dy, req.hidden, req.custom_text)
        payload = _view_payload()
        await _broadcast_state(payload)
        return payload

    @app.post("/api/undo", dependencies=[Depends(_check_structure_revision)])
    async def undo(x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        eng.undo()
        payload = _view_payload()
        await _broadcast_state(payload)
        return payload

    @app.post("/api/redo", dependencies=[Depends(_check_structure_revision)])
    async def redo(x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        eng.redo()
        payload = _view_payload()
        await _broadcast_state(payload)
        return payload

    def _clean_bg_override(raw: str | None) -> str | None:
        return StudioEngine._normalize_bg_override(raw)

    @app.post("/api/overlay-svg")
    async def overlay_svg(req: OverlayRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        try:
            svg, placed = eng.compose_svg_from_projections(
                projected_primary=req.projected_primary,
                projected_overview=req.projected_overview,
                inset_box_px=req.inset_box_px,
                dpi_override=req.dpi_override,
                background_override=_clean_bg_override(req.background_override),
            )
            return {"svg": svg, "labels": placed}
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_error_detail(exc, "Failed to compose SVG overlay.")) from exc

    @app.get("/api/modifications")
    async def query_modifications(
        chain: str,
        auth_seq_id: int,
        goal: str = "",
        limit: int = 8,
        x_figmol_token: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        try:
            return eng.query_modifications(chain=chain, auth_seq_id=auth_seq_id, goal=goal, limit=limit)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/modifications/boltz2-yaml")
    async def boltz2_yaml(req: BoltzExportRequest, x_figmol_token: str | None = Header(default=None)) -> PlainTextResponse:
        _verify_token(x_figmol_token)
        try:
            yml = eng.export_boltz2_modification(
                chain=req.chain,
                auth_seq_id=req.auth_seq_id,
                ccd_code=req.ccd_code,
                ligand_smiles=req.ligand_smiles,
                covalent_atom=req.covalent_atom,
            )
            return PlainTextResponse(yml, media_type="text/yaml")
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/export-repro")
    async def export_repro(req: ExportBundleRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        _verify_token(x_figmol_token)
        try:
            safe_dir = validate_safe_out_dir(req.out_dir)
            safe_stem = validate_safe_stem(req.stem)
            return eng.write_reproducibility_assets(
                safe_dir, stem=safe_stem, dpi_override=req.dpi, include_escape_hatches=req.include_escape_hatches
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/batch/triage")
    async def batch_triage(req: BatchTriageRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """Scan a local directory of heterogeneous AI/PDB structures and return clustered Lightroom triage + IFP heatmap."""
        _verify_token(x_figmol_token)
        from figmol.science.batch_triage import triage_folder

        target_dir = req.folder
        if not target_dir:
            bdir = Path(__file__).resolve().parents[3] / "benchmarks"
            sdir = Path(__file__).resolve().parent.parent / "samples"
            target_dir = str(bdir if bdir.exists() else sdir)
        try:
            safe_folder = validate_safe_out_dir(target_dir)
            return triage_folder(
                safe_folder,
                store=eng.store,
                interaction_engine=eng.interactions,
                anchor_residues=req.anchor_residues,
                max_files=req.max_files,
                recursive=req.recursive,
                seq_cluster_identity=req.seq_cluster_identity,
                epitope_jaccard_threshold=req.epitope_jaccard_threshold,
                affinity_threshold_nm=req.affinity_threshold_nm,
                ec50_criterion=req.ec50_criterion,
                ambiguous_band_factor=req.ambiguous_band_factor,
            )
        except (ValueError, TypeError) as exc:
            # Policy overrides are rejected with a specific reason; `str(exc)` alone can be empty
            # for some exception types, which would leave the caller with a bare 400.
            detail = str(exc).strip() or f"{type(exc).__name__} while applying the triage policy"
            raise HTTPException(status_code=400, detail=f"Invalid triage policy override: {detail}") from exc
        except Exception as exc:
            detail = str(exc).strip() or type(exc).__name__
            raise HTTPException(status_code=400, detail=detail) from exc

    @app.post("/api/triage/ledger")
    async def triage_ledger_update(
        req: TriageLedgerUpdateRequest, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Persist accept/hold/veto tags & reason notes to the folder's local Lightroom ledger."""
        _verify_token(x_figmol_token)
        from figmol.science.batch_triage import TriageLedger

        try:
            safe_folder = validate_safe_out_dir(req.folder)
            ledger = TriageLedger(safe_folder / ".figmol_triage_ledger.json")
            entry = ledger.update(
                candidate_key=req.candidate_key,
                decision=req.decision,
                reasons=req.reasons,
                note=req.note,
                starred=req.starred,
            )
            return {"ok": True, "candidate_key": req.candidate_key, "entry": entry}
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/batch/triage-fasta")
    async def batch_triage_fasta(req: TriageFastaRequest, x_figmol_token: str | None = Header(default=None)) -> PlainTextResponse:
        """Export shortlisted candidate sequences as FASTA ready for SeqClone 96/384 batch cloning."""
        _verify_token(x_figmol_token)
        from figmol.science.batch_triage import export_shortlist_fasta_with_report, triage_folder

        target_dir = req.folder or str(Path(__file__).resolve().parents[3] / "benchmarks")
        try:
            safe_folder = validate_safe_out_dir(target_dir)
            res = triage_folder(
                safe_folder,
                store=eng.store,
                interaction_engine=eng.interactions,
                anchor_residues=req.anchor_residues,
                max_files=req.max_files,
                recursive=req.recursive,
            )
            fasta, excluded = export_shortlist_fasta_with_report(
                res,
                only_accepted_or_starred=req.only_accepted_or_starred,
                top_n=req.top_n,
                canonical_only=req.canonical_only,
            )
            return PlainTextResponse(
                fasta,
                media_type="text/plain; charset=utf-8",
                headers={
                    "X-FigMOL-Excluded-Count": str(len(excluded)),
                    "X-FigMOL-Excluded-Names": ",".join(e["name"] for e in excluded[:10]),
                },
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/interactions/diff")
    async def diff_interactions(
        req: DiffInteractionsRequest, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Compute 3D/2D Δ-Difference Interaction Diagram between active reference complex and variant."""
        _verify_token(x_figmol_token)
        try:
            return eng.compare_with_variant(req.variant_path_or_id)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/diff/overlay-3d")
    async def diff_overlay_3d(
        req: DiffInteractionsRequest, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Overlay 3D red-lost / green-gained differential contact tubes + ΔΔSASA surface heatmap onto Mol* canvas."""
        _verify_token(x_figmol_token)
        try:
            eng.apply_diff_3d_overlay(req.variant_path_or_id)
            payload = _view_payload()
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        await _broadcast_state(payload)
        return payload

    @app.post("/api/diff/clear-3d")
    async def diff_clear_3d(x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """Clear active 3D Δ-Diff overlay and restore normal visualization."""
        _verify_token(x_figmol_token)
        eng.clear_diff_3d_overlay()
        payload = _view_payload()
        await _broadcast_state(payload)
        return payload

    @app.post("/api/assembly")
    async def switch_assembly(
        req: AssemblySwitchRequest, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Toggle the loaded crystal structure between Asymmetric Unit (ASU) and Biological Assembly 1."""
        _verify_token(x_figmol_token)
        try:
            eng.switch_assembly_mode(req.mode)
            payload = _view_payload()
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        await _broadcast_state(payload)
        return payload

    @app.post("/api/export-pptx")
    async def export_pptx(
        req: ExportPptxRequest, x_figmol_token: str | None = Header(default=None)
    ) -> Response:
        """Build and download a native editable 16:9 PowerPoint (.pptx) slide deck with figure + editable Table S1."""
        import base64

        _verify_token(x_figmol_token)
        try:
            b64 = req.figure_png_base64.strip()
            if "," in b64 and b64.lower().startswith("data:"):
                b64 = b64.split(",", 1)[1]
            if len(b64) > 35_000_000:
                raise ValueError("Figure image payload exceeds 25 MB limit.")
            png_bytes = base64.b64decode(b64, validate=True)
            if len(png_bytes) > 25 * 1024 * 1024:
                raise ValueError("Figure image exceeds 25 MB limit.")
            safe_stem = validate_safe_stem(req.stem)
            pptx_bytes = eng.export_pptx_slide(png_bytes, background_override=_clean_bg_override(req.background_override))
            return Response(
                content=pptx_bytes,
                media_type="application/vnd.openxmlformats-officedocument.presentationml.presentation",
                headers={"Content-Disposition": f'attachment; filename="{safe_stem}.pptx"'},
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_error_detail(exc, "Failed to export PowerPoint deck.")) from exc

    @app.post("/api/export-pdf")
    async def export_pdf(
        req: ExportPdfRequest, x_figmol_token: str | None = Header(default=None)
    ) -> Response:
        """Compile a zero-GPL native vector Publication PDF (or A4 Manuscript Review Sheet PDF)."""
        import base64

        _verify_token(x_figmol_token)
        try:
            b64 = req.layer_3d_png_base64.strip()
            if "," in b64 and b64.lower().startswith("data:"):
                b64 = b64.split(",", 1)[1]
            if len(b64) > 35_000_000:
                raise ValueError("3D image payload exceeds 25 MB limit.")
            if len(req.svg) > 8_000_000:
                raise ValueError("SVG overlay payload exceeds 8 MB limit.")
            png_bytes = base64.b64decode(b64, validate=True)
            if len(png_bytes) > 25 * 1024 * 1024:
                raise ValueError("3D image exceeds 25 MB limit.")
            safe_stem = validate_safe_stem(req.stem)
            pdf_bytes = eng.export_publication_pdf(
                png_bytes,
                req.svg,
                include_sheet=req.include_sheet,
                transparent_bg=req.transparent_bg,
                background_override=_clean_bg_override(req.background_override),
            )
            return Response(
                content=pdf_bytes,
                media_type="application/pdf",
                headers={"Content-Disposition": f'attachment; filename="{safe_stem}.pdf"'},
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_error_detail(exc, "Failed to compile publication PDF.")) from exc

    @app.get("/api/paper/curated")
    async def paper_curated_list(x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """List curated classic structural biology paper digests for instant offline companion demo."""
        _verify_token(x_figmol_token)
        return {"papers": eng.list_curated_papers()}

    @app.post("/api/paper/curated/{paper_id}")
    async def paper_curated_open(
        paper_id: str,
        req: CuratedPaperOpenRequest,
        x_figmol_token: str | None = Header(default=None),
    ) -> dict[str, Any]:
        """Open a curated classic paper digest and optionally load its bundled CC0 benchmark complex."""
        _verify_token(x_figmol_token)
        try:
            paper = eng.open_curated_paper(paper_id, open_structure=req.open_structure)
            payload = _view_payload()
            await _broadcast_state(payload)
            return {"paper": paper, "state": payload}
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_error_detail(exc, "Failed to open curated paper.")) from exc

    @app.post("/api/paper/analyze-pdf")
    async def paper_analyze_pdf(
        request: Request,
        x_figmol_token: str | None = Header(default=None),
        x_figmol_filename: str | None = Header(default=None),
    ) -> dict[str, Any]:
        """Extract text & structural claims from an uploaded PDF strictly in memory (zero OS temp-file spooling)."""
        from email.parser import BytesParser
        from email.policy import default as email_default_policy
        from urllib.parse import unquote

        from figmol.science.paper_companion import MAX_PDF_BYTES

        _verify_token(x_figmol_token)
        ctype = request.headers.get("content-type") or ""
        ctype_low = ctype.lower()
        filename = "paper.pdf"

        # Stream ALL upload types into a bounded in-memory bytearray so even multipart >1 MiB NEVER spools to disk!
        max_envelope = MAX_PDF_BYTES + (256 * 1024 if "multipart/form-data" in ctype_low else 0)
        buf = bytearray()
        async for chunk in request.stream():
            buf.extend(chunk)
            if len(buf) > max_envelope:
                raise HTTPException(status_code=413, detail="Uploaded PDF exceeds 30 MB limit.")

        if "multipart/form-data" in ctype_low:
            mime_raw = f"Content-Type: {ctype}\r\nMIME-Version: 1.0\r\n\r\n".encode("latin-1", errors="ignore") + bytes(buf)
            msg = BytesParser(policy=email_default_policy).parsebytes(mime_raw)
            raw = b""
            if msg.is_multipart():
                for part in msg.iter_parts():
                    disp_name = part.get_param("name", header="content-disposition")
                    if disp_name == "file":
                        payload = part.get_payload(decode=True)
                        raw = bytes(payload) if isinstance(payload, (bytes, bytearray)) else b""
                        part_fn = part.get_filename()
                        if part_fn:
                            filename = Path(part_fn).name or "paper.pdf"
                        break
            if len(raw) > MAX_PDF_BYTES:
                raise HTTPException(status_code=413, detail="Uploaded PDF exceeds 30 MB limit.")
        else:
            raw = bytes(buf)
            if x_figmol_filename:
                filename = Path(unquote(x_figmol_filename)).name or "paper.pdf"
        if not raw:
            raise HTTPException(status_code=400, detail="Empty PDF upload.")
        try:
            paper = eng.analyze_paper_pdf(raw, filename=filename)
            await _broadcast_state(_view_payload())
            return paper
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_error_detail(exc, "Failed to analyze PDF.")) from exc

    @app.post("/api/paper/analyze-text")
    async def paper_analyze_text(
        req: PaperTextRequest,
        x_figmol_token: str | None = Header(default=None),
    ) -> dict[str, Any]:
        """Extract PDB IDs, residues, mutations & claimed interactions from pasted paper text and ground in 3D."""
        _verify_token(x_figmol_token)
        try:
            paper = eng.analyze_paper_text(req.text, title=req.title)
            await _broadcast_state(_view_payload())
            return paper
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_error_detail(exc, "Failed to analyze paper text.")) from exc

    @app.post("/api/paper/reground")
    async def paper_reground(x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """Re-ground the currently open paper document on the active 3D complex after structure/chain changes."""
        _verify_token(x_figmol_token)
        paper = eng.reground_active_paper()
        await _broadcast_state(_view_payload())
        return {"active": paper is not None, "paper": paper}

    @app.post("/api/layout2d-override")
    async def layout2d_override(
        req: Layout2DOverrideRequest, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Write back dragged 2D residue pill coordinates into FigureSpec JSON."""
        _verify_token(x_figmol_token)
        eng.update_layout2d_override(req.node_id, req.x, req.y)
        payload = _view_payload()
        await _broadcast_state(payload)
        return payload

    @app.post("/api/layout2d-import")
    async def layout2d_import(
        req: Layout2DImportRequest, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Import or reset 2D layout override coordinates."""
        _verify_token(x_figmol_token)
        eng.import_layout2d_overrides(req.overrides)
        payload = _view_payload()
        await _broadcast_state(payload)
        return payload

    @app.get("/api/struct/lint")
    async def struct_lint(
        clash_overlap: float = 0.40, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Run zero-GPL StructLint checkup (SARIF v2.1.0 + JSON) on active structure."""
        _verify_token(x_figmol_token)
        try:
            return eng.lint_active_structure(clash_overlap_threshold=clash_overlap)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/struct/fix")
    async def struct_fix(req: StructFixRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """Run deterministic StructFixer on active structure and emit cleaned mmCIF + diff."""
        _verify_token(x_figmol_token)
        try:
            return eng.fix_active_structure(
                out_dir=req.out_dir,
                stem=req.stem,
                strip_waters=req.strip_waters,
                strip_buffers=req.strip_buffers,
                strip_altlocs=req.strip_altlocs,
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/developability")
    async def developability(
        req: DevelopabilityRequest, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Run green-light developability drawer assessment (SAP patent US9922164B2 avoided)."""
        _verify_token(x_figmol_token)
        try:
            return eng.assess_developability(target_chain=req.target_chain)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.get("/api/peptide/monomers")
    async def peptide_monomers(
        query: str = "", limit: int = 60, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Query commercial-clean RCSB CCD (CC0-1.0) & PubChem (Public Domain) peptide monomers."""
        _verify_token(x_figmol_token)
        return {
            "clean_edition": eng.mod_catalog.is_clean_edition,
            "db_stats": eng.mod_catalog.stats(),
            "monomers": eng.mod_catalog.list_monomers(query=query, limit=limit),
        }

    @app.post("/api/peptide/compile")
    async def peptide_compile(
        req: PeptideCompileRequest, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Compile PeptideDesignSpec into Boltz-2 YAML, Protenix-v1 JSON, AF3 JSON, HELM, BILN & CRO CSV."""
        _verify_token(x_figmol_token)
        from figmol.science.peptide_cofold import PeptideDesignSpec, compile_peptide_cofold

        try:
            parsed = PeptideDesignSpec.model_validate(req.spec)
            return compile_peptide_cofold(parsed)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/peptide/audit")
    async def peptide_audit(
        req: PeptideAuditRequest, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Audit active 3D folded peptide structure for chirality flips and ring-closure bond strain."""
        _verify_token(x_figmol_token)
        from figmol.science.peptide_cofold import PeptideDesignSpec

        try:
            exp = PeptideDesignSpec.model_validate(req.expected_spec) if req.expected_spec else None
            return eng.audit_active_peptide(peptide_chain=req.peptide_chain, expected_spec=exp)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.get("/api/plugins/pockets")
    async def plugins_pockets(
        receptor_chain: str | None = None, max_pockets: int = 5, x_figmol_token: str | None = Header(default=None)
    ) -> dict[str, Any]:
        """Detect candidate binding pockets and docking boxes (fpocket/P2Rank optional + built-in fallback)."""
        _verify_token(x_figmol_token)
        try:
            return eng.detect_pockets(receptor_chain=receptor_chain, max_pockets=max_pockets)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.get("/api/plugins/ddg")
    async def plugins_ddg(max_positions: int = 12, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """Interface ΔΔG mutational sensitivity proxy (ThermoMPNN/Pythia plugin surface)."""
        _verify_token(x_figmol_token)
        try:
            return eng.scan_ddg_proxy(max_positions=max_positions)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/batch/triage-csv")
    async def batch_triage_csv(req: BatchTriageRequest, x_figmol_token: str | None = Header(default=None)) -> PlainTextResponse:
        _verify_token(x_figmol_token)
        from figmol.science.batch_triage import export_triage_csv, triage_folder

        target_dir = req.folder or str(Path(__file__).resolve().parents[3] / "benchmarks")
        try:
            safe_folder = validate_safe_out_dir(target_dir)
            res = triage_folder(
                safe_folder,
                store=eng.store,
                interaction_engine=eng.interactions,
                anchor_residues=req.anchor_residues,
                max_files=req.max_files,
                recursive=req.recursive,
                affinity_threshold_nm=req.affinity_threshold_nm,
                ec50_criterion=req.ec50_criterion,
                ambiguous_band_factor=req.ambiguous_band_factor,
            )
            return PlainTextResponse(export_triage_csv(res), media_type="text/csv")
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/selection/within")
    async def selection_within(req: WithinSelectionRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """PyMOL-style `byres all within R of partner` selection builder."""
        _verify_token(x_figmol_token)
        try:
            eng.select_residues_within(
                radius_angstrom=req.radius_angstrom,
                name=req.name,
                representation=req.representation,
                color=req.color,
                opacity=req.opacity,
            )
            payload = _view_payload()
            await _broadcast_state(payload)
            return payload
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/superpose")
    async def superpose(req: SuperposeRequest, x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """Align a second complex (path or PDB ID) onto the active structure and switch to T4 competition view."""
        _verify_token(x_figmol_token)
        try:
            eng.superpose_mobile(req.mobile_path_or_id)
            payload = _view_payload()
            await _broadcast_state(payload)
            return payload
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/superpose-upload")
    async def superpose_upload(file: UploadFile = File(...), x_figmol_token: str | None = Header(default=None)) -> dict[str, Any]:
        """Upload a second .cif/.pdb file and align it onto the active complex."""
        _verify_token(x_figmol_token)
        raw = await file.read(MAX_UPLOAD_BYTES + 1)
        if len(raw) > MAX_UPLOAD_BYTES:
            raise HTTPException(status_code=413, detail="Uploaded structure exceeds 50 MB limit.")
        safe_name = "".join(c if c.isalnum() or c in "-_." else "_" for c in (file.filename or "mobile.cif"))
        dest = eng.store.cache_dir / f"mob_{safe_name}"
        dest.write_bytes(raw)
        try:
            eng.superpose_mobile(str(dest))
            payload = _view_payload()
            await _broadcast_state(payload)
            return payload
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.get("/api/escape-hatch/{fmt}")
    async def escape_hatch_script(
        fmt: str,
        x_figmol_token: str | None = Header(default=None),
        token: str | None = Query(default=None),
    ) -> PlainTextResponse:
        """Download reproducible PyMOL (.pml) or UCSF ChimeraX (.cxc) escape-hatch script for the current scene."""
        _verify_token(x_figmol_token, token)
        if eng.active_complex is None:
            raise HTTPException(status_code=400, detail="No structure loaded yet.")
        from figmol.compiler.mvs_compiler import compile_chimerax_escape_hatch, compile_pymol_escape_hatch

        report = eng._compute_interactions(eng.spec, eng.active_complex)
        fmt_l = fmt.lower().strip()
        if fmt_l == "pml":
            text = compile_pymol_escape_hatch(eng.spec, eng.active_complex, report)
            return PlainTextResponse(text, media_type="text/plain; charset=utf-8")
        if fmt_l == "cxc":
            text = compile_chimerax_escape_hatch(eng.spec, eng.active_complex, report)
            return PlainTextResponse(text, media_type="text/plain; charset=utf-8")
        raise HTTPException(status_code=400, detail="Unsupported escape-hatch format. Use 'pml' or 'cxc'.")

    @app.post("/api/export-html")
    async def export_html(req: StandaloneHtmlRequest, x_figmol_token: str | None = Header(default=None)) -> HTMLResponse:
        """Build and return a 100% self-contained single-file offline interactive HTML share page."""
        _verify_token(x_figmol_token)
        from figmol.compiler.html_exporter import export_standalone_interactive_html

        try:
            if req.out_dir:
                safe_dir = validate_safe_out_dir(req.out_dir)
                safe_stem = validate_safe_stem(req.stem)
                out_file = export_standalone_interactive_html(eng, safe_dir / f"{safe_stem}.html")
                return HTMLResponse(out_file.read_text(encoding="utf-8"))
            import tempfile

            with tempfile.TemporaryDirectory(prefix="figmol_html_") as td:
                out_file = export_standalone_interactive_html(eng, Path(td) / "share.html")
                return HTMLResponse(out_file.read_text(encoding="utf-8"))
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.websocket("/ws")
    async def ws_endpoint(websocket: WebSocket, token_q: str | None = Query(default=None, alias="token")) -> None:
        if not _token_matches(token_q or ""):
            await websocket.close(code=4403)
            return
        await websocket.accept()
        ws_clients.add(websocket)
        try:
            await websocket.send_json({"type": "state", "payload": _view_payload()})
            while True:
                _ = await websocket.receive_text()
        except WebSocketDisconnect:
            ws_clients.discard(websocket)
        except Exception:
            ws_clients.discard(websocket)

    # Serve bundled static frontend (injecting local session token meta tag safely)
    assets_dir = STATIC_UI_DIR / "assets"
    if assets_dir.exists():
        app.mount("/assets", StaticFiles(directory=str(assets_dir)), name="assets")

    @app.get("/robots.txt", response_class=PlainTextResponse)
    async def robots_txt() -> PlainTextResponse:
        robots_file = STATIC_UI_DIR / "robots.txt"
        if not robots_file.exists():
            raise HTTPException(status_code=404, detail="robots.txt not found")
        return PlainTextResponse(robots_file.read_text(encoding="utf-8"))

    @app.get("/sitemap.xml")
    async def sitemap_xml() -> Response:
        sitemap_file = STATIC_UI_DIR / "sitemap.xml"
        if not sitemap_file.exists():
            raise HTTPException(status_code=404, detail="sitemap.xml not found")
        return Response(
            content=sitemap_file.read_text(encoding="utf-8"),
            media_type="application/xml; charset=utf-8",
        )

    @app.get("/", response_class=HTMLResponse)
    async def index() -> HTMLResponse:
        index_file = STATIC_UI_DIR / "index.html"
        if not index_file.exists():
            return HTMLResponse(
                "<html><body><h2>FigMOL frontend not built yet.</h2><p>Run <code>npm run build</code> inside <code>web/</code>.</p></body></html>",
                status_code=503,
            )
        raw_html = index_file.read_text(encoding="utf-8")
        meta = f'<meta name="figmol-token" content="{token}" />'
        injected = raw_html.replace("</head>", f"  {meta}\n  </head>", 1)
        return HTMLResponse(injected)

    return app
