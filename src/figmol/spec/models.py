"""Declarative FigureSpec IR, immutable Undo/Redo history, and YAML recipe persistence."""

from __future__ import annotations

from copy import deepcopy
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, Field, field_validator

HEX_COLOR_RE = r"^#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})$"

JOURNAL_PALETTES: dict[str, dict[str, str]] = {
    "nature_clean": {
        "name": "Nature Clean",
        "receptor_cartoon": "#B8C4D4",
        "receptor_surface": "#E8EEF5",
        "partner_cartoon": "#64748B",
        "ligand_carbon": "#0D9488",
        "peptide_carbon": "#E11D48",
        "interface_carbon": "#334155",
        "ghost_carbon": "#94A3B8",
        "clash_accent": "#DC2626",
        "hbond": "#0284C7",
        "salt_bridge": "#D97706",
        "pi_stacking": "#7C3AED",
        "cation_pi": "#9333EA",
        "halogen": "#059669",
        "hydrophobic": "#10B981",
        "covalent_bridge": "#DC2626",
        "imhb": "#EC4899",
        "water_bridge": "#38BDF8",
        "metal": "#6366F1",
        "ch_pi": "#0D9488",
        "s_pi": "#CA8A04",
        "amide_pi": "#8B5CF6",
        "glycan": "#F59E0B",
        "background": "#FFFFFF",
        "ink": "#0F172A",
        "muted_ink": "#475569",
    },
    "jmc_editorial": {
        "name": "J. Med. Chem. Editorial",
        "receptor_cartoon": "#C7CDD6",
        "receptor_surface": "#F1F5F9",
        "partner_cartoon": "#526074",
        "ligand_carbon": "#D97706",
        "peptide_carbon": "#0F766E",
        "interface_carbon": "#334155",
        "ghost_carbon": "#CBD5E1",
        "clash_accent": "#E11D48",
        "hbond": "#0369A1",
        "salt_bridge": "#C2410C",
        "pi_stacking": "#6D28D9",
        "cation_pi": "#7E22CE",
        "halogen": "#15803D",
        "hydrophobic": "#059669",
        "covalent_bridge": "#B91C1C",
        "imhb": "#DB2777",
        "water_bridge": "#0EA5E9",
        "metal": "#4F46E5",
        "ch_pi": "#0F766E",
        "s_pi": "#A16207",
        "amide_pi": "#7C3AED",
        "glycan": "#D97706",
        "background": "#FFFFFF",
        "ink": "#1E293B",
        "muted_ink": "#64748B",
    },
    "goodsell_pastel": {
        "name": "Goodsell Illustrative",
        "receptor_cartoon": "#A7C7E7",
        "receptor_surface": "#DCEBFA",
        "partner_cartoon": "#F4B6C2",
        "ligand_carbon": "#F28482",
        "peptide_carbon": "#F28482",
        "interface_carbon": "#5C7EA3",
        "ghost_carbon": "#CBD5E1",
        "clash_accent": "#D62828",
        "hbond": "#2B6CB0",
        "salt_bridge": "#DD6B20",
        "pi_stacking": "#805AD5",
        "cation_pi": "#6B46C1",
        "halogen": "#2F855A",
        "hydrophobic": "#48BB78",
        "covalent_bridge": "#C53030",
        "imhb": "#D53F8C",
        "water_bridge": "#4299E1",
        "metal": "#667EEA",
        "glycan": "#ECC94B",
        "background": "#FFFFFF",
        "ink": "#1A202C",
        "muted_ink": "#4A5568",
    },
    "okabe_ito_safe": {
        "name": "Okabe-Ito Colorblind Safe",
        "receptor_cartoon": "#CBD5E1",
        "receptor_surface": "#EEF2F6",
        "partner_cartoon": "#56B4E9",
        "ligand_carbon": "#E69F00",
        "peptide_carbon": "#D55E00",
        "interface_carbon": "#0072B2",
        "ghost_carbon": "#999999",
        "clash_accent": "#CC79A7",
        "hbond": "#0072B2",
        "salt_bridge": "#D55E00",
        "pi_stacking": "#CC79A7",
        "cation_pi": "#CC79A7",
        "halogen": "#009E73",
        "hydrophobic": "#009E73",
        "covalent_bridge": "#D55E00",
        "imhb": "#CC79A7",
        "water_bridge": "#56B4E9",
        "metal": "#E69F00",
        "glycan": "#F0E442",
        "background": "#FFFFFF",
        "ink": "#0F172A",
        "muted_ink": "#475569",
    },
}

PLDDT_BANDS: list[tuple[float, float, str, str]] = [
    (90.0, 100.01, "#0053D6", "Very high (>90)"),
    (70.0, 90.0, "#65CBF3", "Confident (70–90)"),
    (50.0, 70.0, "#FFDB13", "Low (50–70)"),
    (-1.0, 50.0, "#FF7D45", "Very low (<50)"),
]


class StructureBinding(BaseModel):
    """Reference to an input macromolecular structure."""

    id: str = "primary"
    path: str
    role: Literal["primary", "reference", "comparison"] = "primary"
    label: str = ""
    numbering: Literal["auth", "label"] = "auth"
    align_chain: str | None = None


class PostprocessingSpec(BaseModel):
    """Mol* WebGL2 lighting, projection, depth-slab clipping, and visual finishing parameters."""

    ssao_enabled: bool = True
    ssao_intensity: float = Field(default=0.75, ge=0.0, le=2.0)
    outline_enabled: bool = True
    outline_scale: float = Field(default=1.0, ge=0.0, le=4.0)
    outline_color: str = Field(default="#1E293B", pattern=HEX_COLOR_RE)
    shadow_enabled: bool = True
    goodsell_mode: bool = False
    background: str = Field(default="#FFFFFF", pattern=HEX_COLOR_RE)
    transparent_3d: bool = True
    camera_mode: Literal["perspective", "orthographic"] = "perspective"
    clip_near: float = Field(default=0.0, ge=0.0, le=85.0)
    fog_intensity: float = Field(default=18.0, ge=0.0, le=80.0)


class CustomSelectionSpec(BaseModel):
    """PyMOL-style named residue selection with independent representation, color, and visibility."""

    id: str
    name: str
    residues: list[str] = Field(default_factory=list)  # e.g. ["A:766", "A:769"]
    representation: Literal["ball_and_stick", "licorice", "surface", "cartoon", "spacefill"] = "ball_and_stick"
    color: str = Field(default="#F59E0B", pattern=HEX_COLOR_RE)
    opacity: float = Field(default=1.0, ge=0.05, le=1.0)
    visible: bool = True


class CustomMeasurementSpec(BaseModel):
    """User-picked 3D two-point free distance measurement (in Å)."""

    id: str
    label1: str
    coord1: list[float] = Field(min_length=3, max_length=3)
    label2: str
    coord2: list[float] = Field(min_length=3, max_length=3)
    distance: float
    color: str = Field(default="#E11D48", pattern=HEX_COLOR_RE)


class LayerStyleSpec(BaseModel):
    """Visual styling for receptor, partner/peptide/ligand, surfaces, per-chain overrides, selections, and measurements."""

    receptor_repr: Literal[
        "cartoon",
        "cartoon_surface",
        "surface",
        "surface_esp",
        "surface_hydrophobicity",
        "surface_interface",
        "surface_bfactor",
        "spacefill",
        "none",
    ] = "cartoon_surface"
    receptor_surface_opacity: float = Field(default=0.22, ge=0.0, le=1.0)
    surface_type: Literal["molecular", "gaussian"] = "molecular"
    partner_repr: Literal["ball_and_stick", "cartoon_sticks", "cartoon", "spacefill", "licorice"] = "ball_and_stick"
    show_interface_sidechains: bool = True
    interface_cutoff_angstrom: float = Field(default=4.5, ge=2.0, le=8.0)
    show_waters: bool = True
    show_metals: bool = True
    show_glycans: bool = True
    show_context_chains: bool = True
    color_by_plddt: bool = False
    receptor_color: str | None = Field(default=None, pattern=HEX_COLOR_RE)
    partner_color: str | None = Field(default=None, pattern=HEX_COLOR_RE)
    hidden_chains: list[str] = Field(default_factory=list)
    chain_colors: dict[str, str] = Field(default_factory=dict)

    @field_validator("chain_colors")
    @classmethod
    def _validate_chain_colors(cls, v: dict[str, str]) -> dict[str, str]:
        import re

        pat = re.compile(HEX_COLOR_RE)
        for ch, col in v.items():
            if not pat.match(col):
                raise ValueError(f"Invalid hex color '{col}' for chain '{ch}'.")
        return v
    highlight_residues: list[str] = Field(default_factory=list)
    custom_selections: list[CustomSelectionSpec] = Field(default_factory=list)
    custom_measurements: list[CustomMeasurementSpec] = Field(default_factory=list)


class InteractionRuleSpec(BaseModel):
    """Physicochemical thresholds and display toggles for non-covalent/covalent contacts."""

    enabled: bool = True
    hbond_cutoff: float = Field(default=3.5, ge=2.2, le=4.5)
    salt_bridge_cutoff: float = Field(default=4.0, ge=2.5, le=5.5)
    pi_stacking_cutoff: float = Field(default=5.5, ge=3.5, le=6.5)
    cation_pi_cutoff: float = Field(default=5.5, ge=3.5, le=6.5)
    halogen_cutoff: float = Field(default=3.7, ge=2.5, le=4.5)
    hydrophobic_cutoff: float = Field(default=4.0, ge=3.0, le=5.0)
    show_types_3d: list[str] = Field(
        default_factory=lambda: ["HBond", "SaltBridge", "PiStacking", "CationPi", "Halogen", "CovalentBridge", "WaterBridge", "Metal"]
    )
    show_types_2d: list[str] = Field(
        default_factory=lambda: [
            "HBond", "SaltBridge", "PiStacking", "CationPi", "Halogen", "Hydrophobic",
            "CovalentBridge", "IMHB", "WaterBridge", "Metal", "CHPi", "SPi", "AmidePi",
        ]
    )
    show_imhb: bool = False
    protonate_his: bool = False
    include_weak_pi: bool = True
    max_3d_contacts: int = Field(default=18, ge=1, le=60)
    dash_radius: float = Field(default=0.055, ge=0.02, le=0.2)
    dash_length: float = Field(default=0.20, ge=0.05, le=0.6)


class CameraPose(BaseModel):
    """Explicit 3D camera state (deterministic and serializable)."""

    position: list[float] = Field(min_length=3, max_length=3)
    target: list[float] = Field(min_length=3, max_length=3)
    up: list[float] = Field(default_factory=lambda: [0.0, 1.0, 0.0], min_length=3, max_length=3)
    mode: Literal["perspective", "orthographic"] = "perspective"
    fov: float = Field(default=36.0, ge=15.0, le=75.0)
    auto_framed: bool = True


class SavedScene(BaseModel):
    """Named 3D camera viewpoint bookmark (PyMOL `scene F1/F2/F3` equivalent), persisted in YAML."""

    id: str
    name: str
    camera: CameraPose
    note: str = ""
    thumbnail: str = ""


class LabelOverride(BaseModel):
    """Per-label user drag offset or visibility override (normalized [0..1] canvas coords)."""

    id: str
    dx: float = 0.0
    dy: float = 0.0
    hidden: bool = False
    custom_text: str | None = None


class Layout2DOverride(BaseModel):
    """Per-node dragged 2D interaction diagram coordinates written back to reproducible FigureSpec JSON."""

    x: float
    y: float


class AnnotationSpec(BaseModel):
    """Vector SVG annotation controls."""

    show_residue_labels: bool = True
    show_distance_badges: bool = True
    show_scale_bar: bool = True
    show_legend: bool = True
    show_panel_letters: bool = True
    show_source_badge: bool = True
    max_labels: int = Field(default=12, ge=0, le=30)
    font_family: str = "Arial, Helvetica, sans-serif"
    font_size_pt: float = Field(default=8.0, ge=5.0, le=16.0)
    label_overrides: dict[str, LabelOverride] = Field(default_factory=dict)
    layout_2d_overrides: dict[str, Layout2DOverride] = Field(default_factory=dict)


class LayoutSpec(BaseModel):
    """Publication panel arrangement and journal column sizing."""

    mode: Literal[
        "single_3d",
        "overview_inset",
        "split_3d_2d",
        "split_3d_pae",
        "superposition_compare",
        "cyclic_detail",
    ] = "overview_inset"
    journal_preset: Literal["nature_single", "nature_double", "jmc_double", "presentation_16_9", "custom"] = "nature_double"
    width_mm: float = Field(default=175.0, ge=40.0, le=400.0)
    height_mm: float = Field(default=98.0, ge=30.0, le=300.0)
    dpi: int = Field(default=300, ge=72, le=1200)
    panel_gap_px: int = Field(default=28, ge=0, le=120)
    title: str = ""
    subtitle: str = ""


class FigureSpec(BaseModel):
    """Single source of truth for the entire FigMOL visualization & export state."""

    version: str = "1.0"
    template_id: str = "T1_overview_inset"
    palette: str = "nature_clean"
    structures: list[StructureBinding] = Field(default_factory=list)
    receptor_chain: str | None = None
    receptor_chains: list[str] = Field(default_factory=list)
    partner_chain: str | None = None
    partner_chains: list[str] = Field(default_factory=list)
    partner_resname: str | None = None
    partner_auth_seq: int | None = None
    partner_icode: str = ""
    assembly_mode: Literal["asu", "bioassembly"] = "asu"
    diff_variant_path: str | None = None
    numbering: Literal["auth", "label"] = "auth"
    postprocessing: PostprocessingSpec = Field(default_factory=PostprocessingSpec)
    layers: LayerStyleSpec = Field(default_factory=LayerStyleSpec)
    interactions: InteractionRuleSpec = Field(default_factory=InteractionRuleSpec)
    annotations: AnnotationSpec = Field(default_factory=AnnotationSpec)
    layout: LayoutSpec = Field(default_factory=LayoutSpec)
    camera: CameraPose | None = None
    overview_camera: CameraPose | None = None
    saved_scenes: list[SavedScene] = Field(default_factory=list)
    notes: str = ""

    def pixel_dimensions(self, dpi_override: int | None = None) -> tuple[int, int]:
        """Convert physical journal dimensions (mm) and DPI into exact pixel size."""
        dpi = dpi_override or self.layout.dpi
        width_px = int(round(self.layout.width_mm / 25.4 * dpi))
        height_px = int(round(self.layout.height_mm / 25.4 * dpi))
        return max(320, width_px), max(240, height_px)

    def resolved_palette(self) -> dict[str, str]:
        return dict(JOURNAL_PALETTES.get(self.palette, JOURNAL_PALETTES["nature_clean"]))

    def to_recipe(self, recipe_id: str, name: str, description: str = "", category: str = "custom") -> TemplateRecipe:
        """Strip structure bindings and camera to save a reusable publication template."""
        return TemplateRecipe(
            id=recipe_id,
            name=name,
            name_zh=name,
            description=description or f"Saved from {self.template_id}",
            category=category,
            palette=self.palette,
            postprocessing=self.postprocessing.model_copy(deep=True),
            layers=self.layers.model_copy(deep=True),
            interactions=self.interactions.model_copy(deep=True),
            annotations=AnnotationSpec(
                show_residue_labels=self.annotations.show_residue_labels,
                show_distance_badges=self.annotations.show_distance_badges,
                show_scale_bar=self.annotations.show_scale_bar,
                show_legend=self.annotations.show_legend,
                show_panel_letters=self.annotations.show_panel_letters,
                show_source_badge=self.annotations.show_source_badge,
                max_labels=self.annotations.max_labels,
                font_family=self.annotations.font_family,
                font_size_pt=self.annotations.font_size_pt,
            ),
            layout=self.layout.model_copy(deep=True),
            saved_scenes=[s.model_copy(deep=True) for s in self.saved_scenes],
        )


class TemplateRecipe(BaseModel):
    """Reusable declarative publication template (YAML/JSON) decoupled from specific PDB files."""

    id: str
    name: str
    name_zh: str
    description: str = ""
    description_en: str = ""
    journal_ref: str = ""
    category: str = "interaction"
    palette: str = "nature_clean"
    postprocessing: PostprocessingSpec = Field(default_factory=PostprocessingSpec)
    layers: LayerStyleSpec = Field(default_factory=LayerStyleSpec)
    interactions: InteractionRuleSpec = Field(default_factory=InteractionRuleSpec)
    annotations: AnnotationSpec = Field(default_factory=AnnotationSpec)
    layout: LayoutSpec = Field(default_factory=LayoutSpec)
    saved_scenes: list[SavedScene] = Field(default_factory=list)

    def apply_to(self, spec: FigureSpec, preserve_camera: bool = False) -> FigureSpec:
        """Apply this recipe cleanly onto a FigureSpec while preserving loaded structures."""
        updated = spec.model_copy(deep=True)
        updated.template_id = self.id
        updated.palette = self.palette
        updated.postprocessing = self.postprocessing.model_copy(deep=True)
        updated.layers = self.layers.model_copy(deep=True)
        updated.interactions = self.interactions.model_copy(deep=True)
        overrides = deepcopy(spec.annotations.label_overrides)
        updated.annotations = self.annotations.model_copy(deep=True)
        if preserve_camera:
            updated.annotations.label_overrides = overrides
        else:
            updated.camera = None
            updated.overview_camera = None
        # Scene bookmarks belong to the working session: keep the user's own saved viewpoints
        # unless the template itself ships curated scenes.
        updated.saved_scenes = [
            s.model_copy(deep=True) for s in (self.saved_scenes if self.saved_scenes else spec.saved_scenes)
        ]
        updated.layout = self.layout.model_copy(deep=True)
        if spec.layout.title:
            updated.layout.title = spec.layout.title
        return updated

    def to_yaml(self) -> str:
        return yaml.safe_dump(self.model_dump(mode="json"), sort_keys=False, allow_unicode=True)

    @classmethod
    def from_yaml(cls, text: str) -> TemplateRecipe:
        data = yaml.safe_load(text)
        return cls.model_validate(data)

    def save(self, path: Path) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(self.to_yaml(), encoding="utf-8")
        return path


class SpecPatch(BaseModel):
    """Validated atomic mutation to FigureSpec."""

    reason: str = "update"
    updates: dict[str, Any] = Field(default_factory=dict)


def deep_merge(base: dict[str, Any], patch: dict[str, Any]) -> dict[str, Any]:
    out = deepcopy(base)
    for k, v in patch.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = deepcopy(v)
    return out


class SpecHistory:
    """Immutable O(1) Undo/Redo history stack over FigureSpec."""

    def __init__(self, initial: FigureSpec | None = None, max_depth: int = 200) -> None:
        self._stack: list[tuple[FigureSpec, str, str]] = []
        self._cursor: int = -1
        self._max_depth = max_depth
        self.push(initial or FigureSpec(), "init")

    @property
    def current(self) -> FigureSpec:
        return self._stack[self._cursor][0].model_copy(deep=True)

    @property
    def can_undo(self) -> bool:
        return self._cursor > 0

    @property
    def can_redo(self) -> bool:
        return self._cursor < len(self._stack) - 1

    @property
    def depth(self) -> int:
        return len(self._stack)

    @property
    def cursor(self) -> int:
        return self._cursor

    def push(self, spec: FigureSpec, reason: str = "update") -> FigureSpec:
        validated = FigureSpec.model_validate(spec.model_dump(mode="json"))
        ts = datetime.now(UTC).isoformat(timespec="seconds")
        # Truncate redo branch
        self._stack = self._stack[: self._cursor + 1]
        self._stack.append((validated, reason, ts))
        if len(self._stack) > self._max_depth:
            self._stack.pop(0)
        self._cursor = len(self._stack) - 1
        return validated.model_copy(deep=True)

    def replace_current(self, spec: FigureSpec, reason: str | None = None) -> FigureSpec:
        """Update the active entry in place WITHOUT growing the undo stack.

        Used for continuous live interactions (e.g. manual 3D camera orbiting) so that a single
        drag does not bury the user's real edits under hundreds of undo steps.
        """
        validated = FigureSpec.model_validate(spec.model_dump(mode="json"))
        _, old_reason, ts = self._stack[self._cursor]
        self._stack[self._cursor] = (validated, reason or old_reason, ts)
        return validated.model_copy(deep=True)

    def apply_patch(self, patch: SpecPatch) -> FigureSpec:
        merged = deep_merge(self.current.model_dump(mode="json"), patch.updates)
        validated = FigureSpec.model_validate(merged)
        return self.push(validated, patch.reason)

    def undo(self) -> FigureSpec:
        if self.can_undo:
            self._cursor -= 1
        return self.current

    def redo(self) -> FigureSpec:
        if self.can_redo:
            self._cursor += 1
        return self.current

    def summary(self) -> list[dict[str, Any]]:
        return [
            {"index": i, "reason": reason, "timestamp": ts, "active": i == self._cursor}
            for i, (_, reason, ts) in enumerate(self._stack)
        ]
