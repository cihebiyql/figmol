"""Core StudioEngine: deep module coordinating T0/T1 science, FigureSpec history, MVS/SVG compilation, and exports."""

from __future__ import annotations

import json
import re
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from figmol._version import MOLSTAR_VERSION, __version__
from figmol.adapters.mod_catalog import ModificationCatalogAdapter
from figmol.compiler.mvs_compiler import (
    compile_chimerax_escape_hatch,
    compile_mvs,
    compile_pymol_escape_hatch,
    generate_methods_snippet,
)
from figmol.compiler.nl_parser import parse_natural_language_command
from figmol.compiler.svg_composer import compose_full_annotation_svg
from figmol.science.autoframer import compute_optimal_cameras
from figmol.science.interactions import InteractionEngine, InteractionReport
from figmol.science.structure import CanonicalComplex, StructureStore
from figmol.spec.models import (
    JOURNAL_PALETTES,
    CameraPose,
    FigureSpec,
    LabelOverride,
    Layout2DOverride,
    SpecHistory,
    SpecPatch,
    StructureBinding,
)
from figmol.templates.catalog import TemplateCatalog

FORBIDDEN_SYSTEM_PREFIXES = (
    Path("C:/Windows"),
    Path("C:/Program Files"),
    Path("C:/Program Files (x86)"),
    Path("/etc"),
    Path("/usr"),
    Path("/bin"),
    Path("/sbin"),
    Path("/var/log"),
    Path("/var/lib"),
    Path("/var/run"),
    Path("/var/spool"),
    Path("/System"),
    Path("/Library"),
    Path.home() / ".ssh",
    Path.home() / ".aws",
    Path.home() / ".azure",
    Path.home() / ".gnupg",
    Path.home() / ".kube",
    Path.home() / ".docker",
    Path.home() / ".config" / "gh",
    Path.home() / ".config" / "gcloud",
    Path.home() / "AppData" / "Roaming" / "Microsoft" / "Windows" / "Start Menu" / "Programs" / "Startup",
    Path("C:/ProgramData/Microsoft/Windows/Start Menu/Programs/Startup"),
)

SAFE_STEM_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")


def validate_safe_out_dir(out_dir: str | Path) -> Path:
    """Reject OS system, credential, startup, extended-device (\\\\?\\), and UNC network paths."""
    raw = str(out_dir).strip()
    if raw.startswith(("\\\\?\\", "\\\\.\\", "\\\\", "//")):
        raise ValueError(f"Refused extended device or UNC network output path: {out_dir}")
    resolved = Path(raw).expanduser().resolve()
    resolved_str = str(resolved)
    if resolved_str.startswith(("\\\\?\\", "\\\\.\\", "\\\\")):
        raise ValueError(f"Refused extended device or UNC resolved path: {resolved}")
    for bad in FORBIDDEN_SYSTEM_PREFIXES:
        try:
            bad_res = bad.expanduser().resolve()
            if resolved == bad_res or bad_res in resolved.parents:
                raise ValueError(f"Refused to write figures into protected system/credential directory: {resolved}")
        except OSError:
            continue
    return resolved


def validate_safe_stem(stem: str) -> str:
    """Ensure export filename stem cannot traverse directories or inject path separators."""
    clean = stem.strip()
    if not clean or ".." in clean or "/" in clean or "\\" in clean or not SAFE_STEM_RE.match(clean):
        raise ValueError(
            f"Invalid output stem '{stem}'. Only [A-Za-z0-9._-] starting with an alphanumeric character and no '..' is allowed."
        )
    return clean


def safe_child_path(out_dir: Path, filename: str) -> Path:
    """Verify resolved file path stays strictly inside out_dir (defense-in-depth against traversal)."""
    base = out_dir.resolve()
    candidate = (base / filename).resolve()
    if candidate.parent != base:
        raise ValueError(f"Refused path traversal outside output directory: {filename}")
    return candidate


def compute_panel_layout(spec: FigureSpec, dpi_override: int | None = None) -> tuple[int, int, dict[str, tuple[float, float, float, float]]]:
    """Compute exact (total_w, total_h, panel_boxes) for single or dual-panel publication layouts."""
    total_w, total_h = spec.pixel_dimensions(dpi_override=dpi_override)
    scale = total_w / 1400.0
    gap = max(14, int(round(spec.layout.panel_gap_px * scale)))
    pad = max(12, int(round(16 * scale)))
    top_pad = max(32, int(round(44 * scale)))  # Clean header gutter so provenance badge never touches panel border!
    bot_pad = max(28, int(round(36 * scale)))
    inner_w = total_w - 2 * pad
    inner_h = total_h - top_pad - bot_pad
    mode = spec.layout.mode

    if mode == "overview_inset":
        left_w = int(round((inner_w - gap) * 0.42))
        right_w = inner_w - gap - left_w
        return total_w, total_h, {
            "overview": (float(pad), float(top_pad), float(left_w), float(inner_h)),
            "primary": (float(pad + left_w + gap), float(top_pad), float(right_w), float(inner_h)),
        }
    if mode in ("split_3d_2d", "split_3d_pae", "superposition_compare", "cyclic_detail"):
        left_w = int(round((inner_w - gap) * 0.52))
        right_w = inner_w - gap - left_w
        return total_w, total_h, {
            "primary": (float(pad), float(top_pad), float(left_w), float(inner_h)),
            "secondary": (float(pad + left_w + gap), float(top_pad), float(right_w), float(inner_h)),
        }
    return total_w, total_h, {
        "primary": (float(pad), float(top_pad), float(inner_w), float(inner_h)),
    }


def collect_projection_anchors(cpx: CanonicalComplex, report: InteractionReport) -> dict[str, list[float]]:
    """Collect 3D world coordinates for residue anchors, bond midpoints, pocket box, and scale ruler."""
    anchors: dict[str, list[float]] = {}
    res_lookup = {(r.chain_auth, r.auth_seq_id, r.icode.strip()): r for r in cpx.residues}
    res_lookup_no_ic = {(r.chain_auth, r.auth_seq_id): r for r in cpx.residues}
    for c in report.contacts:
        for ch, aseq, ic, coord in (
            (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode.strip(), c.receptor_coord),
            (c.partner_chain, c.partner_auth_seq, c.partner_icode.strip(), c.partner_coord),
        ):
            key = f"res:{ch}:{aseq}{ic}"
            if key not in anchors:
                r = res_lookup.get((ch, aseq, ic)) or res_lookup_no_ic.get((ch, aseq))
                anchors[key] = list(r.centroid if r else coord)
            # Backward-compatible un-icoded alias when ic == ""
            if not ic and f"res:{ch}:{aseq}" not in anchors:
                anchors[f"res:{ch}:{aseq}"] = anchors[key]
        mid = [
            round(0.5 * (c.partner_coord[i] + c.receptor_coord[i]), 3)
            for i in range(3)
        ]
        anchors[f"bond:{c.id}"] = mid

    # Partner centroid & pocket bounding corners (for T1 overview inset zoom box & scale bar)
    p_coords = [c.partner_coord for c in report.contacts[:16]]
    if report.interface_partner_residues:
        p_coords.extend(r["coord"] for r in report.interface_partner_residues[:16])
    if p_coords:
        arr = np.array(p_coords, dtype=float)
        ctr = arr.mean(axis=0)
        anchors["partner_centroid"] = [round(float(x), 3) for x in ctr]
        mn = arr.min(axis=0) - 2.2
        mx = arr.max(axis=0) + 2.2
        for idx, (x, y, z) in enumerate(
            [(mn[0], mn[1], mn[2]), (mx[0], mn[1], mn[2]), (mn[0], mx[1], mn[2]), (mx[0], mx[1], mn[2]),
             (mn[0], mn[1], mx[2]), (mx[0], mn[1], mx[2]), (mn[0], mx[1], mx[2]), (mx[0], mx[1], mx[2])]
        ):
            anchors[f"pocket_corner_{idx}"] = [round(float(x), 3), round(float(y), 3), round(float(z), 3)]
        anchors["scale_a"] = [round(float(ctr[0]), 3), round(float(ctr[1]), 3), round(float(ctr[2]), 3)]
        anchors["scale_b"] = [round(float(ctr[0] + 5.0), 3), round(float(ctr[1]), 3), round(float(ctr[2]), 3)]
    elif cpx.residues:
        # Monomers / 0-contact complexes still emit a valid scale anchor at structure centroid
        ctr = np.mean([r.centroid for r in cpx.residues[:400]], axis=0)
        anchors["partner_centroid"] = [round(float(x), 3) for x in ctr]
        anchors["scale_a"] = [round(float(ctr[0]), 3), round(float(ctr[1]), 3), round(float(ctr[2]), 3)]
        anchors["scale_b"] = [round(float(ctr[0] + 5.0), 3), round(float(ctr[1]), 3), round(float(ctr[2]), 3)]
    return anchors


class StudioEngine:
    """Single-source-of-truth engine shared identically by Web UI, Python SDK, CLI, and MCP."""

    def __init__(
        self,
        cache_dir: Path | str | None = None,
        user_templates_dir: Path | str | None = None,
        mod_db_dir: Path | str | None = None,
    ) -> None:
        self.store = StructureStore(cache_dir=Path(cache_dir) if cache_dir is not None else None)
        self.interactions = InteractionEngine()
        self.templates = TemplateCatalog(user_dir=Path(user_templates_dir) if user_templates_dir is not None else None)
        self.mod_catalog = ModificationCatalogAdapter(db_dir=Path(mod_db_dir) if mod_db_dir is not None else None)
        self.history = SpecHistory(FigureSpec())
        self._active_complex: CanonicalComplex | None = None
        self._active_superposition: dict[str, Any] | None = None
        self._active_diff: dict[str, Any] | None = None
        self._active_paper_doc: dict[str, Any] | None = None
        self._paper_ground_cache: tuple[tuple[Any, ...], dict[str, Any]] | None = None

    @staticmethod
    def _normalize_bg_override(raw: str | None) -> str | None:
        """Validate & normalize hex background overrides (#RGB, #RRGGBB, #RRGGBBAA -> #RRGGBB) at engine boundary."""
        if raw is None or not str(raw).strip():
            return None
        s = str(raw).strip()
        if not s.startswith("#"):
            raise ValueError("background_override must be a hex color such as '#FFFFFF'.")
        h = s[1:]
        if len(h) == 3 and all(c in "0123456789abcdefABCDEF" for c in h):
            h = "".join(c * 2 for c in h)
        elif len(h) == 8 and all(c in "0123456789abcdefABCDEF" for c in h):
            h = h[:6]
        elif not (len(h) == 6 and all(c in "0123456789abcdefABCDEF" for c in h)):
            raise ValueError("background_override must be a valid #RGB, #RRGGBB, or #RRGGBBAA hex color.")
        return "#" + h.upper()

    @property
    def spec(self) -> FigureSpec:
        return self.history.current

    @property
    def active_complex(self) -> CanonicalComplex | None:
        return self._active_complex

    def open_structure(
        self,
        path_or_id: str,
        template_id: str | None = None,
        receptor_chain: str | None = None,
        partner_chain: str | None = None,
        partner_resname: str | None = None,
        mobile_path_or_id: str | None = None,
        assembly_mode: str = "asu",
        *,
        _keep_curated_paper: bool = False,
    ) -> dict[str, Any]:
        cpx = self.store.load(path_or_id, assembly_mode=assembly_mode)
        self._active_complex = cpx
        self._active_superposition = None
        self._active_diff = None
        # Clear any curated paper unconditionally on external open_structure() (never rely on filename stem!)
        # while keeping user-uploaded PDF / pasted text active so it immediately re-grounds on the new complex!
        if (
            not _keep_curated_paper
            and self._active_paper_doc is not None
            and self._active_paper_doc.get("source_kind") == "curated"
        ):
            self._active_paper_doc = None
            self._paper_ground_cache = None

        # Choose sensible default template if none specified
        chosen_tpl = template_id
        if not chosen_tpl:
            if mobile_path_or_id:
                chosen_tpl = "T4_epitope_superposition"
            elif cpx.source_kind == "predicted" and cpx.pae_matrix is not None:
                chosen_tpl = "T5_ai_confidence_pae"
            elif cpx.partner_kind == "cyclic_peptide":
                chosen_tpl = "T6_cyclic_modification"
            elif cpx.partner_kind == "ligand":
                chosen_tpl = "T2_pocket_2d_split"
            else:
                chosen_tpl = "T1_overview_inset"

        recipe = self.templates.get(chosen_tpl)
        bindings = [StructureBinding(id="primary", path=str(cpx.source_path), role="primary", label=cpx.source_path.stem)]
        if mobile_path_or_id:
            sup = self.store.superpose_onto_primary(cpx, mobile_path_or_id)
            self._active_superposition = sup
            bindings.append(
                StructureBinding(
                    id="mobile",
                    path=str(self.store.resolve_source(mobile_path_or_id)),
                    role="comparison",
                    label=Path(mobile_path_or_id).stem,
                    align_chain=sup["mobile_chain"],
                )
            )
            # In superposition mode, the shared aligned chain IS the receptor and the natural partner is ghosted!
            if receptor_chain is None and sup.get("reference_chain"):
                receptor_chain = sup["reference_chain"]
            if partner_chain is None and sup.get("reference_partner_chain"):
                partner_chain = sup["reference_partner_chain"]

        rec_chains_init = [receptor_chain] if receptor_chain else list(cpx.default_receptor_chains)
        par_chains_init = [partner_chain] if partner_chain else list(cpx.default_partner_chains)
        eff_par_res = partner_resname if partner_resname is not None else cpx.default_partner_resname
        eff_par_seq = cpx.default_partner_auth_seq if (eff_par_res == cpx.default_partner_resname and (partner_chain is None or partner_chain == cpx.default_partner_chain)) else None
        eff_par_ic = cpx.default_partner_icode if eff_par_seq is not None else ""

        base = FigureSpec(
            structures=bindings,
            receptor_chain=receptor_chain or cpx.default_receptor_chain,
            receptor_chains=rec_chains_init,
            partner_chain=partner_chain or cpx.default_partner_chain,
            partner_chains=par_chains_init,
            partner_resname=eff_par_res,
            partner_auth_seq=eff_par_seq,
            partner_icode=eff_par_ic,
            assembly_mode="bioassembly" if cpx.active_assembly_mode == "bioassembly" else "asu",
            diff_variant_path=None,
            numbering="auth",
        )
        new_spec = recipe.apply_to(base, preserve_camera=False)
        if cpx.partner_kind == "none" and template_id is None and new_spec.layout.mode == "overview_inset":
            new_spec.layout.mode = "single_3d"
        # Auto-frame optimal cameras
        report = self._compute_interactions(new_spec, cpx)
        inset_cam, overview_cam = compute_optimal_cameras(
            cpx,
            report,
            receptor_chain=new_spec.receptor_chain,
            partner_chain=new_spec.partner_chain,
            partner_resname=new_spec.partner_resname,
            receptor_chains=new_spec.receptor_chains or None,
            partner_chains=new_spec.partner_chains or None,
            partner_auth_seq=new_spec.partner_auth_seq,
            partner_icode=new_spec.partner_icode,
            tight_single_col=(new_spec.layout.mode == "single_3d" and new_spec.layout.width_mm <= 105.0),
        )
        new_spec.camera = inset_cam
        new_spec.overview_camera = overview_cam
        self.history.push(new_spec, f"Open {cpx.source_path.stem} ({recipe.id})")
        return self.build_view_payload()

    def apply_template(self, template_id: str, preserve_camera: bool = False) -> dict[str, Any]:
        recipe = self.templates.get(template_id)
        updated = recipe.apply_to(self.spec, preserve_camera=preserve_camera)
        if self._active_complex is not None and not preserve_camera:
            report = self._compute_interactions(updated, self._active_complex)
            inset_cam, overview_cam = compute_optimal_cameras(
                self._active_complex,
                report,
                receptor_chain=updated.receptor_chain,
                partner_chain=updated.partner_chain,
                partner_resname=updated.partner_resname,
                receptor_chains=updated.receptor_chains or None,
                partner_chains=updated.partner_chains or None,
                partner_auth_seq=updated.partner_auth_seq,
                partner_icode=updated.partner_icode,
                tight_single_col=(updated.layout.mode == "single_3d" and updated.layout.width_mm <= 105.0),
            )
            updated.camera = inset_cam
            updated.overview_camera = overview_cam
        self.history.push(updated, f"Template {recipe.id}")
        return self.build_view_payload()

    def write_template(
        self,
        recipe_id: str,
        name: str,
        description: str = "",
        base_template_id: str | None = None,
        updates: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        """Create/save a reusable YAML template from current state or a base template + updates."""
        if base_template_id:
            base_recipe = self.templates.get(base_template_id)
            spec = base_recipe.apply_to(FigureSpec())
        else:
            spec = self.spec
        if updates:
            from figmol.spec.models import deep_merge

            spec = FigureSpec.model_validate(deep_merge(spec.model_dump(mode="json"), updates))
        recipe = spec.to_recipe(recipe_id=recipe_id, name=name, description=description)
        saved_path = self.templates.save_custom(recipe)
        return {
            "saved_path": str(saved_path),
            "recipe": recipe.model_dump(mode="json"),
            "yaml": recipe.to_yaml(),
        }

    def apply_patch(self, patch: SpecPatch) -> dict[str, Any]:
        # Validate requested chain names against loaded complex without mutating caller's dict in place
        updates = dict(patch.updates)
        if self._active_complex is not None:
            valid_chains = {c.auth_asym_id for c in self._active_complex.chains}
            for field in ("receptor_chain", "partner_chain"):
                val = updates.get(field)
                if val is not None and val not in valid_chains:
                    raise ValueError(
                        f"Chain '{val}' does not exist in {self._active_complex.source_path.name}. "
                        f"Available chains: {sorted(valid_chains)}"
                    )
            for list_field in ("receptor_chains", "partner_chains"):
                lval = updates.get(list_field)
                if isinstance(lval, list):
                    bad = [c for c in lval if c not in valid_chains]
                    if bad:
                        raise ValueError(
                            f"Chain(s) {bad} do not exist in {self._active_complex.source_path.name}. "
                            f"Available chains: {sorted(valid_chains)}"
                        )
            # Keep multi-chain lists in sync when user switches receptor/partner chain in the UI
            if "receptor_chain" in updates and "receptor_chains" not in updates:
                rc = updates["receptor_chain"]
                updates["receptor_chains"] = [rc] if rc else []
            if "partner_chain" in updates and "partner_chains" not in updates:
                pc = updates["partner_chain"]
                updates["partner_chains"] = [pc] if pc else []
            if "partner_resname" in updates and "partner_auth_seq" not in updates:
                updates["partner_auth_seq"] = None
                updates["partner_icode"] = ""
        self.history.apply_patch(SpecPatch(reason=patch.reason, updates=updates))
        return self.build_view_payload()

    def apply_nl_command(self, text: str) -> dict[str, Any]:
        patch, tpl_id, explanation = parse_natural_language_command(text, self.spec)
        base_spec = self.spec
        if tpl_id:
            recipe = self.templates.get(tpl_id)
            base_spec = recipe.apply_to(base_spec, preserve_camera=True)
        if patch.updates:
            from figmol.spec.models import deep_merge

            base_spec = FigureSpec.model_validate(deep_merge(base_spec.model_dump(mode="json"), patch.updates))
        self.history.push(base_spec, patch.reason)
        payload = self.build_view_payload()
        payload["nl_explanation"] = explanation
        payload["equivalent_cli"] = self.build_equivalent_cli()
        return payload

    def update_camera(
        self,
        pose: CameraPose,
        is_overview: bool = False,
        record_history: bool = True,
        return_payload: bool = True,
    ) -> dict[str, Any]:
        """Store the live 3D camera pose.

        `record_history=False` updates the active history entry in place, which is what the Web UI
        uses while the researcher orbits the structure by hand: the manually chosen viewpoint is
        preserved for every later style/surface/selection edit, for Export and for `equivalent_cli`,
        without flooding Undo with hundreds of camera steps.
        """
        spec = self.spec
        if is_overview:
            spec.overview_camera = pose
        else:
            spec.camera = pose
        if record_history:
            self.history.push(spec, "Camera adjust")
        else:
            self.history.replace_current(spec)
        if not return_payload:
            # Live orbiting fires often: skip the full interaction + MVS recompute.
            return {"ok": True, "recorded_in_history": record_history}
        return self.build_view_payload()

    def update_label_override(self, label_id: str, dx: float, dy: float, hidden: bool = False, custom_text: str | None = None) -> dict[str, Any]:
        spec = self.spec
        spec.annotations.label_overrides[label_id] = LabelOverride(
            id=label_id, dx=dx, dy=dy, hidden=hidden, custom_text=custom_text
        )
        self.history.push(spec, f"Move label {label_id}")
        return self.build_view_payload()

    def update_layout2d_override(self, node_id: str, x: float, y: float) -> dict[str, Any]:
        """Persist dragged 2D interaction node coordinate back into reproducible FigureSpec JSON."""
        spec = self.spec
        spec.annotations.layout_2d_overrides[node_id] = Layout2DOverride(x=round(float(x), 4), y=round(float(y), 4))
        self.history.push(spec, f"Move 2D node {node_id}")
        return self.build_view_payload()

    def import_layout2d_overrides(self, overrides: dict[str, dict[str, float]]) -> dict[str, Any]:
        """Replace or clear 2D layout overrides cleanly from JSON."""
        spec = self.spec
        spec.annotations.layout_2d_overrides = {
            k: Layout2DOverride(x=round(float(v["x"]), 4), y=round(float(v["y"]), 4))
            for k, v in overrides.items()
            if isinstance(v, dict) and "x" in v and "y" in v
        }
        self.history.push(spec, "Import 2D layout JSON" if overrides else "Reset 2D layout")
        return self.build_view_payload()

    def compare_with_variant(self, variant_path_or_id: str) -> dict[str, Any]:
        """Compute 3D/2D Δ-Difference Interaction Report between active reference complex and a variant."""
        if self._active_complex is None:
            raise RuntimeError("No reference structure loaded yet. Call open_structure first.")
        from figmol.science.diff_interactions import compare_interactions, compute_kabsch_alignment

        ref_cpx = self._active_complex
        ref_rep = self._compute_interactions(self.spec, ref_cpx)
        var_cpx = self.store.load(variant_path_or_id)

        # Compute Cα Kabsch rigid-body superposition along the shared receptor chain first
        align_info = compute_kabsch_alignment(
            ref_cpx,
            var_cpx,
            ref_receptor_chain=ref_rep.receptor_chain,
            var_receptor_chain=var_cpx.default_receptor_chain,
            ref_partner_chain=ref_rep.partner_chain,
            var_partner_chain=var_cpx.default_partner_chain,
            ref_partner_resname=ref_rep.partner_resname,
            var_partner_resname=var_cpx.default_partner_resname,
        )

        # Align receptor/partner roles onto the shared homologous receptor chain when swapped (e.g. 6M0J ACE2:RBD vs 7C8V RBD:Nb)
        var_rec_ch: str | None = None
        var_par_ch: str | None = None
        if align_info.get("aligned") and not align_info.get("same_frame"):
            al_ref = align_info.get("ref_chain")
            al_var = align_info.get("var_chain")
            if (
                al_ref
                and al_ref != ref_rep.receptor_chain
                and al_ref == ref_rep.partner_chain
                and ref_cpx.partner_kind in ("protein", "nucleic")
                and ref_rep.receptor_chain
            ):
                ref_rep = self.interactions.analyze(
                    ref_cpx,
                    self.spec.interactions,
                    receptor_chain=al_ref,
                    partner_chain=ref_rep.receptor_chain,
                    numbering=self.spec.numbering,
                )
            if (
                al_var
                and al_var != var_cpx.default_receptor_chain
                and al_var == var_cpx.default_partner_chain
                and var_cpx.partner_kind in ("protein", "nucleic")
                and var_cpx.default_receptor_chain
            ):
                var_rec_ch = al_var
                var_par_ch = var_cpx.default_receptor_chain

        var_rep = self.interactions.analyze(
            var_cpx,
            self.spec.interactions,
            receptor_chain=var_rec_ch,
            partner_chain=var_par_ch,
            numbering=self.spec.numbering,
        )
        res = compare_interactions(
            ref_cpx,
            ref_rep,
            var_cpx,
            var_rep,
            numbering=self.spec.numbering,
            alignment=align_info,
        )
        res["variant_path"] = str(var_cpx.source_path)
        return res

    def apply_diff_3d_overlay(self, variant_path_or_id: str) -> dict[str, Any]:
        """Compute Δ-Diff vs variant, push to history, and activate 3D red-lost/green-gained tubes + ΔΔSASA heatmap."""
        diff_res = self.compare_with_variant(variant_path_or_id)
        self._active_diff = diff_res
        updated = self.spec.model_copy(deep=True)
        updated.diff_variant_path = str(diff_res.get("variant_path") or variant_path_or_id)
        self.history.push(updated, f"Δ-Diff 3D vs {Path(updated.diff_variant_path).stem}")
        return self.build_view_payload()

    def clear_diff_3d_overlay(self) -> dict[str, Any]:
        """Disable 3D Δ-Diff overlay cleanly in history and restore normal contact + surface coloring."""
        self._active_diff = None
        updated = self.spec.model_copy(deep=True)
        updated.diff_variant_path = None
        self.history.push(updated, "Clear Δ-Diff 3D")
        return self.build_view_payload()

    def switch_assembly_mode(self, mode: str) -> dict[str, Any]:
        """Toggle the active structure between crystallographic Asymmetric Unit (ASU) and Biological Assembly 1."""
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet. Call open_structure first.")
        target_mode = "bioassembly" if str(mode).strip().lower() in ("bioassembly", "bio", "assembly", "1") else "asu"
        src_path = str(self._active_complex.source_path)
        tpl = self.spec.template_id
        cpx = self.store.load(src_path, assembly_mode=target_mode)
        self._active_complex = cpx
        self._active_diff = None
        self._active_superposition = None
        updated = self.spec.model_copy(deep=True)
        updated.assembly_mode = "bioassembly" if cpx.active_assembly_mode == "bioassembly" else "asu"
        updated.diff_variant_path = None
        updated.receptor_chain = cpx.default_receptor_chain
        updated.receptor_chains = list(cpx.default_receptor_chains)
        updated.partner_chain = cpx.default_partner_chain
        updated.partner_chains = list(cpx.default_partner_chains)
        updated.partner_resname = cpx.default_partner_resname
        updated.partner_auth_seq = cpx.default_partner_auth_seq
        updated.partner_icode = cpx.default_partner_icode
        report = self._compute_interactions(updated, cpx)
        inset_cam, overview_cam = compute_optimal_cameras(
            cpx,
            report,
            receptor_chain=updated.receptor_chain,
            partner_chain=updated.partner_chain,
            partner_resname=updated.partner_resname,
            receptor_chains=updated.receptor_chains or None,
            partner_chains=updated.partner_chains or None,
            partner_auth_seq=updated.partner_auth_seq,
            partner_icode=updated.partner_icode,
            tight_single_col=(updated.layout.mode == "single_3d" and updated.layout.width_mm <= 105.0),
        )
        updated.camera = inset_cam
        updated.overview_camera = overview_cam
        self.history.push(updated, f"Assembly {cpx.active_assembly_mode} ({tpl})")
        return self.build_view_payload()

    def export_pptx_slide(
        self,
        figure_png_bytes: bytes,
        out_path: Path | None = None,
        *,
        background_override: str | None = None,
    ) -> bytes:
        """Compile a native editable widescreen 16:9 PowerPoint (.pptx) deck for the active figure."""
        from figmol.compiler.pptx_exporter import export_pptx_from_engine

        bg_clean = self._normalize_bg_override(background_override)
        return export_pptx_from_engine(
            self, figure_png_bytes=figure_png_bytes, out_path=out_path, background_override=bg_clean
        )

    def export_publication_pdf(
        self,
        layer_3d_png: bytes | Any,
        svg_text: str,
        *,
        include_sheet: bool = False,
        transparent_bg: bool | None = None,
        background_override: str | None = None,
        out_path: Path | None = None,
    ) -> bytes:
        """Compile a zero-GPL native vector Publication PDF (or A4 Manuscript Review Sheet PDF)."""
        from figmol.compiler.pdf_exporter import export_publication_pdf_from_engine

        bg_clean = self._normalize_bg_override(background_override)
        return export_publication_pdf_from_engine(
            self,
            layer_3d_png=layer_3d_png,
            svg_text=svg_text,
            include_sheet=include_sheet,
            transparent_bg=transparent_bg,
            background_override=bg_clean,
            out_path=out_path,
        )

    def list_curated_papers(self) -> list[dict[str, Any]]:
        """Return metadata for the 5 built-in classic structural biology paper digests."""
        from figmol.science.paper_companion import list_curated_papers_meta

        active_stem = self._active_complex.source_path.stem if self._active_complex is not None else ""
        return list_curated_papers_meta(active_stem=active_stem, cache_dir=self.store.cache_dir)

    def _ground_paper_doc(self, doc: dict[str, Any], report: InteractionReport | None = None) -> dict[str, Any]:
        from figmol.science.paper_companion import ground_paper_on_complex

        cpx = self._active_complex
        spec = self.spec
        cache_key = (
            id(doc),
            cpx.sha256 if cpx is not None else None,
            # The filename identifies the active PDB in both the paper view and claim evidence.
            str(cpx.source_path) if cpx is not None else None,
            cpx.active_assembly_mode if cpx is not None else None,
            spec.receptor_chain,
            tuple(spec.receptor_chains or ()),
            spec.partner_chain,
            tuple(spec.partner_chains or ()),
            spec.partner_resname,
            spec.partner_auth_seq,
            spec.partner_icode,
            spec.numbering,
            spec.interactions.model_dump_json(),
        )
        if self._paper_ground_cache is not None and self._paper_ground_cache[0] == cache_key:
            return self._paper_ground_cache[1]
        eff_report = report if report is not None else (self._compute_interactions(spec, cpx) if cpx is not None else None)
        grounded = ground_paper_on_complex(
            pages=doc["pages"],
            title=doc["title"],
            source_kind=doc["source_kind"],
            extraction_status=doc["extraction_status"],
            extraction_notice=doc.get("extraction_notice"),
            method_gaps=doc.get("method_gaps"),
            filename=doc.get("filename"),
            paper_id=doc.get("paper_id"),
            citation=doc.get("citation"),
            doi=doc.get("doi"),
            cpx=cpx,
            report=eff_report,
            rules=spec.interactions,
            numbering=spec.numbering,
            cache_dir=self.store.cache_dir,
        )
        self._paper_ground_cache = (cache_key, grounded)
        return grounded

    def analyze_paper_pdf(self, pdf_bytes: bytes, filename: str = "paper.pdf") -> dict[str, Any]:
        """Extract text from an uploaded PDF strictly in memory and ground entities/claims onto the active 3D complex."""
        from figmol.science.paper_companion import extract_pdf_text

        ext = extract_pdf_text(pdf_bytes, fallback_title=Path(filename).stem)
        doc = {
            "source_kind": "pdf",
            "title": ext.title,
            "filename": filename,
            "extraction_status": ext.status,
            "extraction_notice": ext.notice,
            "method_gaps": ext.method_gaps,
            "pages": ext.pages,
        }
        self._active_paper_doc = doc
        return self._ground_paper_doc(doc)

    def analyze_paper_text(self, text: str, title: str = "Paper Excerpt") -> dict[str, Any]:
        """Extract PDB IDs, residues, mutations, and interaction claims from pasted text and ground on 3D complex."""
        clean = text.strip()
        if not clean:
            raise ValueError("Paper text is empty.")
        if len(clean) > 2_000_000:
            raise ValueError("Paper text exceeds 2 MB limit.")
        doc = {
            "source_kind": "text",
            "title": title.strip() or "Paper Excerpt",
            "extraction_status": "ok",
            "pages": [clean],
        }
        self._active_paper_doc = doc
        return self._ground_paper_doc(doc)

    def open_curated_paper(self, paper_id: str, open_structure: bool = True) -> dict[str, Any]:
        """Load one of the curated classic papers and (optionally) open its bundled CC0 PDB structure."""
        from figmol.science.paper_companion import get_curated_paper

        p = get_curated_paper(paper_id)
        if open_structure:
            self.open_structure(p["pdb_id"], template_id=p.get("default_template"), _keep_curated_paper=True)
        doc = {
            "source_kind": "curated",
            "paper_id": p["paper_id"],
            "title": p["title"],
            "citation": p["citation"],
            "doi": p["doi"],
            "extraction_status": "curated",
            "pages": p["pages"],
        }
        self._active_paper_doc = doc
        return self._ground_paper_doc(doc)

    def reground_active_paper(self) -> dict[str, Any] | None:
        """Re-ground the currently open paper document against the latest active structure/chains/numbering."""
        if self._active_paper_doc is None:
            return None
        return self._ground_paper_doc(self._active_paper_doc)

    def lint_active_structure(self, clash_overlap_threshold: float = 0.40) -> dict[str, Any]:
        """Run zero-GPL StructLint checkup (SARIF + JSON) on the currently loaded structure."""
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet. Call open_structure first.")
        from figmol.science.struct_lint import lint_structure

        return lint_structure(self._active_complex, clash_overlap_threshold=clash_overlap_threshold)

    def fix_active_structure(
        self,
        out_dir: str | Path,
        stem: str = "fixed_structure",
        strip_waters: bool = False,
        strip_buffers: bool = True,
        strip_altlocs: bool = True,
    ) -> dict[str, Any]:
        """Run deterministic StructFixer on active structure and write cleaned mmCIF + diff report."""
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet. Call open_structure first.")
        from figmol.science.struct_lint import fix_structure

        safe_dir = validate_safe_out_dir(str(out_dir))
        safe_stem = validate_safe_stem(stem)
        out_file = safe_child_path(safe_dir, f"{safe_stem}.cif")
        return fix_structure(
            self._active_complex.source_path,
            out_path=out_file,
            strip_waters=strip_waters,
            strip_buffers=strip_buffers,
            strip_altlocs=strip_altlocs,
            store=self.store,
        )

    def assess_developability(self, target_chain: str | None = None) -> dict[str, Any]:
        """Run green-light developability assessment (PTM, SASA, TAP patches, 3D risk map; SAP patent US9922164B2 avoided)."""
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet. Call open_structure first.")
        from figmol.science.developability import assess_developability as _assess

        report = self._compute_interactions(self.spec, self._active_complex)
        return _assess(self._active_complex, report=report, target_chain=target_chain)

    def detect_pockets(self, receptor_chain: str | None = None, max_pockets: int = 5) -> dict[str, Any]:
        """Run green-light pocket detection & docking box estimation."""
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet.")
        from figmol.science.plugins import detect_pockets as _detect

        return _detect(self._active_complex, receptor_chain=receptor_chain or self.spec.receptor_chain, max_pockets=max_pockets)

    def scan_ddg_proxy(self, max_positions: int = 12) -> dict[str, Any]:
        """Run interface ΔΔG proxy scan (optional ThermoMPNN/Pythia plugin surface)."""
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet.")
        from figmol.science.plugins import scan_interface_ddg_proxy

        report = self._compute_interactions(self.spec, self._active_complex)
        return scan_interface_ddg_proxy(self._active_complex, report, max_positions=max_positions)

    def audit_active_peptide(self, peptide_chain: str | None = None, expected_spec: Any = None) -> dict[str, Any]:
        """Run 3D stereochemistry (L/D chirality) and cyclic ring-closure bond-length audit."""
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet.")
        from figmol.science.peptide_cofold import audit_folded_peptide

        return audit_folded_peptide(
            self._active_complex,
            peptide_chain=peptide_chain or self.spec.partner_chain,
            expected_spec=expected_spec,
        )

    def _sync_active_complex_to_spec(self) -> None:
        spec = self.spec
        if not spec.structures:
            self._active_complex = None
            self._active_diff = None
            self._active_superposition = None
            self._active_paper_doc = None
            return
        prev_path = str(self._active_complex.source_path) if self._active_complex is not None else None
        target_path = spec.structures[0].path
        target_asm = getattr(spec, "assembly_mode", "asu") or "asu"
        if (
            self._active_complex is None
            or prev_path != target_path
            or self._active_complex.active_assembly_mode != target_asm
        ):
            try:
                self._active_complex = self.store.load(target_path, assembly_mode=target_asm)
            except Exception:
                pass
            # If undo/redo switched to a different structure, clear stale curated paper bound to another PDB
            if (
                prev_path is not None
                and prev_path != target_path
                and self._active_paper_doc is not None
                and self._active_paper_doc.get("source_kind") == "curated"
            ):
                self._active_paper_doc = None
        # Sync Δ-Diff state cleanly with spec history
        diff_var = getattr(spec, "diff_variant_path", None)
        if not diff_var:
            self._active_diff = None
        elif self._active_diff is None or self._active_diff.get("variant_path") != diff_var:
            try:
                self._active_diff = self.compare_with_variant(diff_var)
            except Exception:
                self._active_diff = None
        # Sync superposition state cleanly with spec.structures (never poison cached store objects)
        mob_binding = next((b for b in spec.structures if b.role == "comparison"), None)
        if mob_binding is None:
            self._active_superposition = None
        elif self._active_complex is not None and (
            self._active_superposition is None or self._active_superposition.get("mobile_name") != Path(mob_binding.path).stem
        ):
            try:
                self._active_superposition = self.store.superpose_onto_primary(self._active_complex, mob_binding.path)
            except Exception:
                self._active_superposition = None

    def undo(self) -> dict[str, Any]:
        self.history.undo()
        self._sync_active_complex_to_spec()
        return self.build_view_payload()

    def redo(self) -> dict[str, Any]:
        self.history.redo()
        self._sync_active_complex_to_spec()
        return self.build_view_payload()

    def export_interactive_html(self, out_path: str | Path) -> Path:
        """Export standalone zero-CDN interactive offline HTML file for the currently loaded complex."""
        from figmol.compiler.html_exporter import export_standalone_interactive_html

        return export_standalone_interactive_html(self, out_path=Path(out_path))

    def query_modifications(self, chain: str, auth_seq_id: int, goal: str = "", limit: int = 8) -> dict[str, Any]:
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet. Call open_structure first.")
        report = self._compute_interactions(self.spec, self._active_complex)
        return self.mod_catalog.suggest_for_residue(
            self._active_complex, report, chain=chain, auth_seq_id=auth_seq_id, goal=goal, limit=limit
        )

    def export_boltz2_modification(
        self, chain: str, auth_seq_id: int, ccd_code: str = "AIB", ligand_smiles: str | None = None, covalent_atom: str = "NZ"
    ) -> str:
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet.")
        return self.mod_catalog.export_boltz2_yaml(
            self._active_complex, chain=chain, auth_seq_id=auth_seq_id, ccd_code=ccd_code, ligand_smiles=ligand_smiles, covalent_atom=covalent_atom
        )

    def export_contacts_table(self, fmt: str = "csv") -> str:
        """Export every detected interface contact as a publication Supplementary Table.

        Supported `fmt`: ``csv`` / ``tsv`` (Excel, Origin, Prism) and ``markdown`` (Notion, Feishu,
        GitHub, Word paste). Columns mirror the on-screen evidence exactly, so what a reviewer reads
        in Table S1 is literally what the figure drew.
        """
        fmt = fmt.lower().strip()
        if fmt not in ("csv", "tsv", "markdown", "md"):
            raise ValueError(f"Unsupported contacts table format '{fmt}'. Use csv, tsv or markdown.")
        if self._active_complex is None:
            raise RuntimeError("No structure loaded yet. Call open_structure first.")

        spec = self.spec
        cpx = self._active_complex
        report = self._compute_interactions(spec, cpx)
        headers = [
            "#",
            "Type",
            "Partner chain",
            "Partner residue",
            "Partner atom",
            "Receptor chain",
            "Receptor residue",
            "Receptor atom",
            "Distance (A)",
            "Donor angle (deg)",
            "Acceptor angle (deg)",
            "Evidence",
            "Buried dSASA (A^2)",
            "Min pLDDT",
            "Bridging water",
        ]

        def _fmt(value: Any) -> str:
            if value is None:
                return "-"
            if isinstance(value, float):
                return f"{value:.2f}" if abs(value) < 100 else f"{value:.1f}"
            return str(value)

        rows: list[list[str]] = []
        for idx, c in enumerate(report.contacts, start=1):
            d = c.to_dict(numbering=spec.numbering)
            water = d.get("via_water")
            rows.append(
                [
                    str(idx),
                    _fmt(d["kind"]),
                    _fmt(d["partner_chain"]),
                    _fmt(d["partner_label"]),
                    _fmt(d["partner_atom"]),
                    _fmt(d["receptor_chain"]),
                    _fmt(d["receptor_label"]),
                    _fmt(d["receptor_atom"]),
                    _fmt(d["distance"]),
                    _fmt(d["donor_angle_deg"]),
                    _fmt(d["acceptor_angle_deg"]),
                    _fmt(d["evidence_level"]),
                    _fmt(d["buried_sasa_a2"]),
                    _fmt(d["plddt_min"]),
                    f"{water['chain']}:{water['seq']}" if isinstance(water, dict) else "-",
                ]
            )

        if fmt in ("csv", "tsv"):
            import csv
            import io

            from figmol.science.batch_triage import sanitize_csv_cell

            buf = io.StringIO()
            writer = csv.writer(buf, delimiter="\t" if fmt == "tsv" else ",", lineterminator="\n")
            writer.writerow([sanitize_csv_cell(h) for h in headers])
            writer.writerows([[sanitize_csv_cell(cell) for cell in row] for row in rows])
            return buf.getvalue()

        md = [
            "| " + " | ".join(headers) + " |",
            "| " + " | ".join("---" for _ in headers) + " |",
        ]
        md.extend("| " + " | ".join(cell.replace("|", "\\|") for cell in row) + " |" for row in rows)
        caption = (
            f"**Table S1.** Interface contacts between partner "
            f"{report.partner_chain or '?'}:{report.partner_resname or 'polymer'} and receptor chain "
            f"{report.receptor_chain or '?'} of {cpx.source_path.name} "
            f"(FigMOL v{__version__}; buried interface area {report.buried_area_a2:.1f} Å²)."
        )
        return caption + "\n\n" + "\n".join(md) + "\n"

    def _compute_interactions(self, spec: FigureSpec, cpx: CanonicalComplex) -> InteractionReport:
        return self.interactions.analyze(
            cpx,
            spec.interactions,
            receptor_chain=spec.receptor_chain,
            partner_chain=spec.partner_chain,
            partner_resname=spec.partner_resname,
            numbering=spec.numbering,
            receptor_chains=spec.receptor_chains or None,
            partner_chains=spec.partner_chains or None,
            partner_auth_seq=spec.partner_auth_seq,
            partner_icode=spec.partner_icode,
        )

    def build_equivalent_cli(self) -> str:
        spec = self.spec
        if not spec.structures:
            return "figmol open <structure.cif>"
        src = spec.structures[0].path
        parts = [f'figmol render "{src}"', f"--template {spec.template_id}", f"--palette {spec.palette}", f"--dpi {spec.layout.dpi}"]
        if spec.numbering != "auth":
            parts.append(f"--numbering {spec.numbering}")
        if spec.receptor_chain:
            parts.append(f"--receptor {spec.receptor_chain}")
        if spec.partner_chain:
            parts.append(f"--partner {spec.partner_chain}")
        if spec.partner_resname:
            parts.append(f"--ligand {spec.partner_resname}")
        if self._active_complex is not None and self._active_complex.active_assembly_mode == "bioassembly":
            parts.append("--assembly bioassembly")
        return " ".join(parts)

    def build_view_payload(self, api_base: str = "", auth_token: str | None = None) -> dict[str, Any]:
        """Build complete deterministic payload consumed identically by UI, WebSocket, and headless renderer."""
        spec = self.spec
        templates_list = [
            {
                "id": r.id,
                "name": r.name,
                "name_zh": r.name_zh,
                "description": r.description,
                "description_en": r.description_en or r.description,
                "journal_ref": r.journal_ref,
                "category": r.category,
                "palette": r.palette,
                "layout_mode": r.layout.mode,
            }
            for r in self.templates.list_recipes()
        ]
        if self._active_complex is None:
            return {
                "loaded": False,
                "spec": spec.model_dump(mode="json"),
                "templates": templates_list,
                "palettes": {k: v["name"] for k, v in JOURNAL_PALETTES.items()},
                "history": {"can_undo": self.history.can_undo, "can_redo": self.history.can_redo, "depth": self.history.depth},
                "mod_db": self.mod_catalog.stats(),
                "paper_analysis": self._ground_paper_doc(self._active_paper_doc) if self._active_paper_doc is not None else None,
            }

        cpx = self._active_complex
        report = self._compute_interactions(spec, cpx)
        asm_q = f"asm={cpx.active_assembly_mode}"
        tok_q = f"&token={auth_token}" if auth_token else ""
        q_tok = f"?token={auth_token}" if auth_token else ""
        struct_url = f"{api_base}/api/structure/{cpx.sha256[:16]}.cif?{asm_q}{tok_q}"
        aligned_url: str | None = None
        if self._active_superposition and self._active_superposition.get("aligned_cif_path"):
            aligned_name = Path(self._active_superposition["aligned_cif_path"]).name
            aligned_url = f"{api_base}/api/aligned/{aligned_name}{q_tok}"

        mvs_primary = compile_mvs(
            spec,
            cpx,
            report,
            structure_url=struct_url,
            camera=spec.camera,
            overview_mode=False,
            aligned_mobile_url=aligned_url,
            superposition_info=self._active_superposition,
            active_diff=self._active_diff,
        )
        mvs_overview = None
        if spec.layout.mode == "overview_inset":
            mvs_overview = compile_mvs(
                spec,
                cpx,
                report,
                structure_url=struct_url,
                camera=spec.overview_camera,
                overview_mode=True,
            )

        anchors_3d = collect_projection_anchors(cpx, report)
        for meas in spec.layers.custom_measurements:
            mid = [round(0.5 * (meas.coord1[k] + meas.coord2[k]), 3) for k in range(3)]
            anchors_3d[f"meas:{meas.id}"] = mid
        methods = generate_methods_snippet(
            spec, cpx, report, superposition_info=self._active_superposition, active_diff=self._active_diff
        )
        total_w, total_h, panel_boxes = compute_panel_layout(spec)

        return {
            "loaded": True,
            "spec": spec.model_dump(mode="json"),
            "palette_colors": spec.resolved_palette(),
            "inspect": cpx.to_inspect_dict(),
            "interactions": report.to_dict(numbering=spec.numbering),
            "pae_matrix": cpx.pae_matrix,
            "superposition": self._active_superposition,
            "active_diff": (
                {
                    "summary": self._active_diff["summary"],
                    "variant_path": self._active_diff.get("variant_path"),
                    "diff_contacts": self._active_diff.get("diff_contacts", [])[:30],
                    "residue_sasa_deltas": self._active_diff.get("residue_sasa_deltas", [])[:15],
                }
                if self._active_diff
                else None
            ),
            "mvs_primary": mvs_primary,
            "mvs_overview": mvs_overview,
            "anchors_3d": anchors_3d,
            "layout_pixels": {
                "width": total_w,
                "height": total_h,
                "panels": {k: list(v) for k, v in panel_boxes.items()},
            },
            "methods_snippet": methods,
            "equivalent_cli": self.build_equivalent_cli(),
            "templates": templates_list,
            "palettes": {k: v["name"] for k, v in JOURNAL_PALETTES.items()},
            "history": {
                "can_undo": self.history.can_undo,
                "can_redo": self.history.can_redo,
                "depth": self.history.depth,
                "cursor": self.history.cursor,
                "items": self.history.summary()[-12:],
            },
            "mod_db": self.mod_catalog.stats(),
            "paper_analysis": self._ground_paper_doc(self._active_paper_doc, report=report) if self._active_paper_doc is not None else None,
        }

    def compose_svg_from_projections(
        self,
        projected_primary: dict[str, list[float]],
        projected_overview: dict[str, list[float]] | None = None,
        inset_box_px: list[float] | None = None,
        dpi_override: int | None = None,
        background_override: str | None = None,
    ) -> tuple[str, list[dict[str, Any]]]:
        """Generate exact co-registered pure editable vector SVG given Mol*-projected 2D coordinates."""
        if self._active_complex is None:
            raise RuntimeError("No structure loaded.")
        bg_clean = self._normalize_bg_override(background_override)
        spec = self.spec
        cpx = self._active_complex
        report = self._compute_interactions(spec, cpx)
        total_w, total_h, panel_boxes = compute_panel_layout(spec, dpi_override=dpi_override)
        return compose_full_annotation_svg(
            spec=spec,
            cpx=cpx,
            report=report,
            total_w=total_w,
            total_h=total_h,
            panel_boxes=panel_boxes,
            projected_primary=projected_primary,
            projected_overview=projected_overview,
            inset_box_px=inset_box_px,
            superposition_info=self._active_superposition,
            active_diff=self._active_diff,
            background_override=bg_clean,
        )

    def select_residues_within(
        self,
        radius_angstrom: float = 5.0,
        name: str = "Pocket",
        representation: str = "ball_and_stick",
        color: str = "#F59E0B",
        opacity: float = 1.0,
    ) -> dict[str, Any]:
        """PyMOL-style `byres all within R of partner` selection builder creating a named CustomSelectionSpec."""
        if self._active_complex is None or self._active_complex._gemmi_structure is None:
            raise RuntimeError("No structure loaded.")
        from scipy.spatial import cKDTree

        cpx = self._active_complex
        st = cpx._gemmi_structure
        if st is None:
            raise RuntimeError("Missing gemmi structure.")
        spec = self.spec
        rec_ch = spec.receptor_chain or cpx.default_receptor_chain
        par_ch = spec.partner_chain or cpx.default_partner_chain
        par_res = spec.partner_resname if spec.partner_resname is not None else cpx.default_partner_resname
        model = st[0]

        p_pts: list[list[float]] = []
        r_pts: list[list[float]] = []
        r_keys: list[str] = []

        for ch in model:
            poly_ids = {(r.seqid.num, r.name) for r in ch.get_polymer()}
            for r in ch:
                if r.is_water():
                    continue
                is_par = (ch.name == par_ch and ((par_res is not None and r.name == par_res) or (par_res is None and (r.seqid.num, r.name) in poly_ids)))
                is_rec = (ch.name == rec_ch and (r.seqid.num, r.name) in poly_ids and not is_par)
                if not (is_par or is_rec):
                    continue
                for a in r:
                    if a.element.name == "H":
                        continue
                    pt = [a.pos.x, a.pos.y, a.pos.z]
                    if is_par:
                        p_pts.append(pt)
                    else:
                        r_pts.append(pt)
                        r_keys.append(f"{ch.name}:{r.seqid.num}")

        if not p_pts or not r_pts:
            raise ValueError("Need both partner and receptor atoms to compute a distance selection.")

        tree = cKDTree(np.array(r_pts, dtype=float))
        hits = tree.query_ball_point(np.array(p_pts, dtype=float), r=float(max(1.5, min(15.0, radius_angstrom))))
        picked = sorted({r_keys[idx] for sub in hits for idx in sub}, key=lambda s: (s.split(":")[0], int(s.split(":")[1])))
        if not picked:
            raise ValueError(f"No receptor residues found within {radius_angstrom:.1f} Å of partner.")

        existing = [s.model_dump() for s in spec.layers.custom_selections]
        sel_id = f"sel_{len(existing) + 1}_{int(radius_angstrom * 10)}"
        existing.append(
            {
                "id": sel_id,
                "name": f"{name} ({len(picked)})",
                "residues": picked,
                "representation": representation,
                "color": color,
                "opacity": float(opacity),
                "visible": True,
            }
        )
        return self.apply_patch(SpecPatch(reason=f"Selection within {radius_angstrom:.1f} Å", updates={"layers": {"custom_selections": existing}}))

    def superpose_mobile(self, mobile_path_or_id: str) -> dict[str, Any]:
        """Superpose a second structure onto the active structure via shared receptor chain (PyMOL `align`) and switch to T4."""
        if self._active_complex is None:
            raise RuntimeError("Open a reference structure before superposing a second structure.")
        sup = self.store.superpose_onto_primary(self._active_complex, mobile_path_or_id)
        self._active_superposition = sup
        # Record comparison binding in FigureSpec (NEVER mutate cached CanonicalComplex in StructureStore!)
        mob_resolved = str(self.store.resolve_source(mobile_path_or_id))
        base = self.spec.model_copy(deep=True)
        base.structures = [b for b in base.structures if b.role != "comparison"] + [
            StructureBinding(
                id="mobile",
                path=mob_resolved,
                role="comparison",
                label=Path(mob_resolved).stem,
                align_chain=sup.get("mobile_chain"),
            )
        ]
        recipe = self.templates.get("T4_epitope_superposition")
        updated = recipe.apply_to(base, preserve_camera=False)
        report = self._compute_interactions(updated, self._active_complex)
        inset_cam, overview_cam = compute_optimal_cameras(
            self._active_complex,
            report,
            receptor_chain=updated.receptor_chain,
            partner_chain=updated.partner_chain,
            partner_resname=updated.partner_resname,
            receptor_chains=updated.receptor_chains or None,
            partner_chains=updated.partner_chains or None,
        )
        updated.camera = inset_cam
        updated.overview_camera = overview_cam
        self.history.push(updated, f"Superpose {Path(mob_resolved).stem}")
        return self.build_view_payload()

    def write_reproducibility_assets(
        self,
        out_dir: Path,
        stem: str,
        dpi_override: int | None = None,
        include_escape_hatches: bool = False,
    ) -> dict[str, str]:
        """Write recipe YAML, MVSJ, Methods snippet, provenance.json — strictly synchronized with actual export DPI!"""
        if self._active_complex is None:
            raise RuntimeError("No structure loaded.")
        safe_dir = validate_safe_out_dir(str(out_dir))
        safe_stem = validate_safe_stem(stem)
        safe_dir.mkdir(parents=True, exist_ok=True)
        cpx = self._active_complex
        effective_spec = self.spec.model_copy(deep=True)
        if dpi_override is not None:
            effective_spec.layout.dpi = int(dpi_override)
        report = self._compute_interactions(effective_spec, cpx)

        recipe_path = safe_child_path(safe_dir, f"{safe_stem}_recipe.yaml")
        recipe = effective_spec.to_recipe(recipe_id=f"{safe_stem}_recipe", name=f"Recipe from {safe_stem}")
        recipe.save(recipe_path)

        mvs_path = safe_child_path(safe_dir, f"{safe_stem}_state.mvsj")
        mvs = compile_mvs(
            effective_spec,
            cpx,
            report,
            structure_url=cpx.source_path.name,
            camera=effective_spec.camera,
            active_diff=self._active_diff,
        )
        mvs_path.write_text(json.dumps(mvs, indent=2, ensure_ascii=False), encoding="utf-8")

        methods_path = safe_child_path(safe_dir, f"{safe_stem}_methods.txt")
        methods_text = generate_methods_snippet(
            effective_spec, cpx, report, superposition_info=self._active_superposition, active_diff=self._active_diff
        )
        methods_path.write_text(methods_text + "\n", encoding="utf-8")

        import gemmi
        import rdkit

        w_px, h_px = effective_spec.pixel_dimensions()
        prov_path = safe_child_path(safe_dir, f"{safe_stem}_provenance.json")
        prov = {
            "figmol_version": __version__,
            "timestamp_utc": datetime.now(UTC).isoformat(timespec="seconds"),
            "input_file": cpx.source_path.name,
            "input_sha256": cpx.sha256,
            "source_kind": cpx.source_kind,
            "template_id": effective_spec.template_id,
            "palette": effective_spec.palette,
            "numbering": effective_spec.numbering,
            "dpi": effective_spec.layout.dpi,
            "width_px": w_px,
            "height_px": h_px,
            "summary_counts": report.summary_counts,
            "repaired_cyclic_bonds": len(cpx.repaired_cyclic_bonds),
            "pae_validation": cpx.pae_validation,
            "dependencies": {
                "gemmi": gemmi.__version__,
                "rdkit": rdkit.__version__,
                "molstar": MOLSTAR_VERSION,
            },
        }
        prov_path.write_text(json.dumps(prov, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

        paths = {
            "recipe_yaml": str(recipe_path),
            "mvsj": str(mvs_path),
            "methods_txt": str(methods_path),
            "provenance_json": str(prov_path),
        }
        if include_escape_hatches:
            pml_path = safe_child_path(safe_dir, f"{safe_stem}.pml")
            pml_path.write_text(compile_pymol_escape_hatch(effective_spec, cpx, report), encoding="utf-8")
            cxc_path = safe_child_path(safe_dir, f"{safe_stem}.cxc")
            cxc_path.write_text(compile_chimerax_escape_hatch(effective_spec, cpx, report), encoding="utf-8")
            paths["pymol_pml"] = str(pml_path)
            paths["chimerax_cxc"] = str(cxc_path)
        return paths
