"""Heterogeneous Multi-Model Batch Pose Triage, Lightroom Clustering/Pareto/Veto Ledger & IFP Heatmap generator.

Supports zero-config directory ingestion across Boltz-2, BoltzGen, Foundry (RFD3), BindCraft, Chai-1, Protenix-v1
(Apache-2.0 only), AlphaFold 3, and experimental PDB/mmCIF complexes.
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
import unicodedata
from collections import Counter
from collections.abc import Callable, Sequence
from datetime import UTC, datetime
from pathlib import Path, PurePosixPath
from typing import Any, NamedTuple
from xml.sax.saxutils import escape

import numpy as np

from figmol.science.clustering import (
    cluster_epitopes_by_ifp,
    cluster_sequences,
    compute_pareto_frontier,
)
from figmol.science.interactions import InteractionEngine, format_res_label
from figmol.science.structure import CanonicalComplex, StructureStore
from figmol.spec.models import InteractionRuleSpec

IFP_COLORS = {
    "SaltBridge": "#D97706",
    "Metal": "#6366F1",
    "HBond": "#0284C7",
    "PiStacking": "#7C3AED",
    "CationPi": "#9333EA",
    "Halogen": "#059669",
    "WaterBridge": "#38BDF8",
    "CHPi": "#0D9488",
    "SPi": "#CA8A04",
    "AmidePi": "#8B5CF6",
    "Hydrophobic": "#94A3B8",
}

IFP_PRIORITY = [
    "SaltBridge", "Metal", "HBond", "PiStacking", "CationPi",
    "Halogen", "WaterBridge", "CHPi", "SPi", "AmidePi", "Hydrophobic",
]

VETO_REASON_PRESETS = [
    "steric_clash",
    "wrong_epitope",
    "poor_packing",
    "low_plddt",
    "exposed_nh",
    "developability_risk",
    "chirality_or_ring_error",
    "other",
]


def _safe_float(val: Any) -> float | None:
    if val is None or val == "" or isinstance(val, bool):
        return None
    try:
        f = float(val)
        return None if (np.isnan(f) or np.isinf(f)) else f
    except Exception:
        return None


def _safe_str_list(val: Any, max_items: int = 32) -> list[str]:
    """Safely coerce a list/tuple/set of tags deterministically without splitting a bare string into characters."""
    if val is None:
        return []
    if isinstance(val, str):
        s = val.strip()
        return [s] if s else []
    if isinstance(val, (list, tuple, set, frozenset)):
        items_iter: list[Any] = (
            sorted(val, key=lambda x: str(x))
            if isinstance(val, (set, frozenset))
            else list(val)
        )
        out: list[str] = []
        for item in items_iter:
            if len(out) >= max_items:
                break
            if isinstance(item, (str, int, float)) and not isinstance(item, bool):
                if isinstance(item, float) and (np.isnan(item) or np.isinf(item)):
                    continue
                s = str(item).strip()
                if s:
                    out.append(s)
        return out
    return []


_FORMULA_CHARS = frozenset({"=", "+", "-", "@", "|", "\t", "\r", "\n"})
_PURE_NUM_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")


def _strip_leading_ctrl_ws(s: str) -> str:
    idx = 0
    n = len(s)
    while idx < n:
        ch = s[idx]
        cat = unicodedata.category(ch)
        if ch in (" ", "\t", "\r", "\n", "\x0b", "\x0c", "\ufeff") or cat in ("Cc", "Cf", "Zs"):
            idx += 1
        else:
            break
    return s[idx:]


def _is_dangerous_line_start(seg: str) -> bool:
    if not seg:
        return False
    lead_orig = _strip_leading_ctrl_ws(seg)
    lead_nfkc = _strip_leading_ctrl_ws(unicodedata.normalize("NFKC", seg))
    if lead_orig and lead_orig[0] in _FORMULA_CHARS:
        return True
    return bool(lead_nfkc and lead_nfkc[0] in _FORMULA_CHARS)


def sanitize_csv_cell(val: Any) -> Any:
    """Neutralize Excel/LibreOffice/Sheets CSV formula injection (incl. BOM/control/NFKC/pipe/multiline) while preserving genuine finite numbers."""
    if val is None:
        return ""
    if isinstance(val, bool):
        return str(val)
    if isinstance(val, (int, float)):
        return "" if (isinstance(val, float) and (np.isnan(val) or np.isinf(val))) else val
    s = str(val)
    if not s:
        return ""
    # Preserve pure finite numeric strings (e.g. "-9.84", "+1.5") with NO control characters or line breaks
    if not any(ord(ch) < 0x20 or unicodedata.category(ch) in ("Cc", "Cf") for ch in s):
        s_num = s.strip(" ")
        if _PURE_NUM_RE.fullmatch(s_num):
            try:
                if math.isfinite(float(s_num)):
                    return s
            except ValueError:
                pass
    # Neutralize embedded formula-prefixed continuation lines in multiline cells
    if "\n" in s or "\r" in s:
        parts = re.split(r"(\r\n|\r|\n)", s)
        for idx in range(2, len(parts), 2):
            if _is_dangerous_line_start(parts[idx]):
                parts[idx] = "'" + parts[idx]
        s = "".join(parts)
    ch0 = s[0]
    cat0 = unicodedata.category(ch0)
    if ch0 in _FORMULA_CHARS or ch0 == "\ufeff" or cat0 in ("Cc", "Cf") or _is_dangerous_line_start(s):
        return "'" + s
    return s


def _safe_bool(val: Any, default: bool | None = None) -> bool | None:
    """Safely parse booleans without treating string `'false'`, `'0'`, `NaN`, or `Inf` as True."""
    if isinstance(val, bool):
        return val
    if isinstance(val, (int, float)) and not isinstance(val, bool):
        f = float(val)
        if not math.isfinite(f):
            return default
        if f == 1.0:
            return True
        if f == 0.0:
            return False
        return default
    if isinstance(val, str):
        low = val.strip().lower()
        if low in ("true", "1", "yes", "pass", "passed"):
            return True
        if low in ("false", "0", "no", "fail", "failed"):
            return False
    return default


_AMBIGUOUS_SIDECAR: dict[str, Any] = {"__figmol_ambiguous__": True}

_QC_FAIL_ALIASES = frozenset({
    "FAIL", "FAILED", "REJECT", "REJECTED", "INVALID", "QC_FAIL",
    "ERROR", "ABORT", "ARTIFACT", "CONTAMINATED", "BAD", "INACTIVE_FAIL",
})
_QC_WARN_ALIASES = frozenset({
    "WARN", "WARNING", "BORDERLINE", "WEAK", "PARTIAL", "CENSORED", "AMBIGUOUS",
})
_QC_PASS_ALIASES = frozenset({
    "PASS", "PASSED", "OK", "VALID", "HIT", "CONFIRMED_HIT", "CONFIRMED", "ACTIVE",
})
_QC_SEVERITY = {"FAIL": 3, "WARN": 2, "PASS": 1}


def _classify_qc_token(raw: Any) -> str | None:
    if not isinstance(raw, str):
        return None
    tok = raw.strip().upper().replace("-", "_").replace(" ", "_")
    if not tok:
        return None
    if tok in _QC_FAIL_ALIASES or "FAIL" in tok or "REJECT" in tok or "INVALID" in tok:
        return "FAIL"
    if tok in _QC_WARN_ALIASES or "WARN" in tok:
        return "WARN"
    if tok in _QC_PASS_ALIASES:
        return "PASS"
    return None


def _normalize_safe_sidecar_id(
    raw_id: str,
    src_parent: Path,
    base: Path,
) -> tuple[str | None, str | None, str | None, str | None]:
    """Validate and normalize a sidecar candidate identifier without path traversal (`..` / absolute paths).

    Returns `(scoped_rel_posix, parent_rel, stem, rejection_reason)`.
    """
    s = raw_id.strip()
    if not s:
        return None, None, None, None
    if "\x00" in s or re.match(r"^[A-Za-z]:", s):
        return None, None, None, f"rejected absolute/unsafe sidecar id '{s[:64]}'"
    norm = s.replace("\\", "/")
    if norm.startswith("/"):
        return None, None, None, f"rejected absolute sidecar id '{s[:64]}'"
    raw_parts = [p for p in norm.split("/") if p != ""]
    if any(p == ".." for p in raw_parts):
        return None, None, None, f"rejected traversal sidecar id '{s[:64]}'"
    clean_parts = [p for p in raw_parts if p != "."]
    if not clean_parts:
        return None, None, None, None
    rel_clean = PurePosixPath(*clean_parts).as_posix()
    try:
        parent_rel = src_parent.resolve().relative_to(base).as_posix()
        if parent_rel == ".":
            parent_rel = ""
    except Exception:
        parent_rel = ""
    if parent_rel and not (rel_clean == parent_rel or rel_clean.startswith(parent_rel + "/")):
        scoped_rel = f"{parent_rel}/{rel_clean}"
    else:
        scoped_rel = rel_clean
    stem = PurePosixPath(rel_clean).stem
    return scoped_rel, parent_rel, stem or None, None


_SIDECAR_WARNING_CAP = 24


class _SidecarWarningLog(list[dict[str, str]]):
    """Self-capping warning list that still counts everything it had to drop.

    The cap and the tally live here, in one place, so no caller can emit a warning that vanishes from
    both the list and the count. `total_count` is the honest number; `truncated` says the list is partial.
    """

    def __init__(self, cap: int = _SIDECAR_WARNING_CAP) -> None:
        super().__init__()
        self.cap = cap
        self.total_count = 0

    def append(self, object: dict[str, str], /) -> None:  # noqa: A002 - matches `list.append`
        self.total_count += 1
        if len(self) < self.cap:
            super().append(object)

    @property
    def truncated(self) -> bool:
        return self.total_count > len(self)


def _rel_posix_or_name(fpath: Path, base: Path) -> str:
    """Stable human-readable candidate identifier (`base`-relative POSIX path, falling back to the bare filename)."""
    try:
        return fpath.resolve().relative_to(base).as_posix()
    except Exception:
        return fpath.name


def _canonical_rec_signature(rec: dict[str, Any]) -> str:
    """Canonical NaN-safe record signature so identical sidecar rows containing NaN/Inf never falsely conflict."""

    def _norm(v: Any) -> Any:
        if isinstance(v, float) and not math.isfinite(v):
            return None
        if isinstance(v, dict):
            return {str(k): _norm(val) for k, val in sorted(v.items(), key=lambda kv: str(kv[0]))}
        if isinstance(v, (list, tuple)):
            return [_norm(item) for item in v]
        if isinstance(v, (set, frozenset)):
            return sorted((_norm(item) for item in v), key=lambda x: str(x))
        return v

    return json.dumps(_norm(rec), sort_keys=True, default=str, separators=(",", ":"))


# Explicit sidecar match-strength tiers, mirroring the resolution ladder in `_SidecarLayerIndex.lookup`.
# Higher == more specific == more trustworthy. A weaker match must NEVER override a stronger one.
_MATCH_NONE = 0
_MATCH_BARE_STEM = 1  # last-resort filename-stem fallback (fuzzy: ignores the candidate's directory entirely)
_MATCH_DIR_SCOPED = 2  # same-directory filename stem
_MATCH_REL_NOEXT = 3  # full relative path, extension-insensitive
_MATCH_REL_PATH = 4  # exact relative path

_MATCH_TIER_NAMES: dict[int, str | None] = {
    _MATCH_NONE: None,
    _MATCH_BARE_STEM: "bare_stem",
    _MATCH_DIR_SCOPED: "dir_scoped",
    _MATCH_REL_NOEXT: "rel_path_noext",
    _MATCH_REL_PATH: "rel_path",
}


class _SidecarMatch(NamedTuple):
    """A sidecar lookup result together with *how* it matched and which file it came from."""

    rec: dict[str, Any] | None
    strength: int
    src_label: str | None
    # Records dropped as a collision. Supplied to the gate so their FAIL readings survive.
    colliding_recs: tuple[dict[str, Any], ...] = ()
    # Set when a record for this candidate exists but was refused because only bare-stem evidence
    # could reach it. Carried on the match so the ROW can say so, not just the capped warning list.
    rejected_bare_stem_src: str | None = None


class _SidecarLayerIndex:
    """Collision-safe single-layer sidecar index (never silently overwrites conflicting duplicate records)."""

    def __init__(
        self,
        layer_name: str,
        warnings_out: list[dict[str, str]],
        *,
        allow_bare_stem_fallback: bool = True,
    ) -> None:
        self.layer_name = layer_name
        self.warnings_out = warnings_out
        # Wet-lab layers set this False: a measured Kd may never be attached to a pose on filename-stem
        # evidence alone (a unique stem proves no collision *in this folder*, not shared identity).
        self.allow_bare_stem_fallback = allow_bare_stem_fallback
        self.rel_map: dict[str, dict[str, Any]] = {}
        self.dir_map: dict[tuple[str, str], dict[str, Any]] = {}
        self.stem_map: dict[str, dict[str, Any]] = {}
        self.rel_src: dict[str, str] = {}
        self.dir_src: dict[tuple[str, str], str] = {}
        self.stem_src: dict[str, str] = {}
        self.ambiguous_rel: set[str] = set()
        self.ambiguous_dir: set[tuple[str, str]] = set()
        self.ambiguous_stem: set[str] = set()
        # Colliding records are dropped as a source of VALUES (we cannot tell which belongs here) but
        # kept as a source of GATE READINGS: a FAIL in either of them is still a FAIL, and losing it
        # with the collision made the gate disappear rather than merely be relaxed.
        self.colliding_recs: dict[str, list[dict[str, Any]]] = {}

    def _warn(self, src_label: str, msg: str) -> None:
        # Capping & tallying live in `_SidecarWarningLog`; never re-guard here or the drop goes uncounted.
        self.warnings_out.append({"file": src_label, "error": msg})

    def _keep_colliding(self, key: str, *recs: dict[str, Any]) -> None:
        """Retain colliding records for gate evaluation only (bounded; values are never read from them)."""
        bucket = self.colliding_recs.setdefault(key, [])
        for r in recs:
            if len(bucket) < 8 and r is not None:
                bucket.append(r)

    def _put_rel(self, key: str, rec: dict[str, Any], src_label: str) -> None:
        if key in self.ambiguous_rel:
            return
        prev = self.rel_map.get(key)
        if prev is not None and _canonical_rec_signature(prev) != _canonical_rec_signature(rec):
            self.ambiguous_rel.add(key)
            self._keep_colliding(key, prev, rec)
            self.rel_map.pop(key, None)
            self._warn(src_label, f"{self.layer_name}: ambiguous duplicate record for '{key}' (skipped)")
            return
        self.rel_map[key] = rec
        self.rel_src[key] = src_label

    def _put_dir(self, key: tuple[str, str], rec: dict[str, Any], src_label: str) -> None:
        if key in self.ambiguous_dir:
            return
        prev = self.dir_map.get(key)
        if prev is not None and _canonical_rec_signature(prev) != _canonical_rec_signature(rec):
            self.ambiguous_dir.add(key)
            self._keep_colliding(f"dir::{key[0]}::{key[1]}", prev, rec)
            self.dir_map.pop(key, None)
            self._warn(src_label, f"{self.layer_name}: ambiguous duplicate stem '{key[1]}' in '{key[0] or '.'}' (skipped)")
            return
        self.dir_map[key] = rec
        self.dir_src[key] = src_label

    def _put_stem(self, stem: str, rec: dict[str, Any], src_label: str) -> None:
        if stem in self.ambiguous_stem:
            return
        prev = self.stem_map.get(stem)
        if prev is not None and _canonical_rec_signature(prev) != _canonical_rec_signature(rec):
            self.ambiguous_stem.add(stem)
            self.stem_map.pop(stem, None)
            return
        self.stem_map[stem] = rec
        self.stem_src[stem] = src_label

    def add_record(self, raw_id: str, rec: dict[str, Any], src_parent: Path, base: Path, src_label: str) -> None:
        scoped_rel, parent_rel, stem, err = _normalize_safe_sidecar_id(raw_id, src_parent, base)
        if err:
            self._warn(src_label, err)
            return
        if not scoped_rel:
            return
        self._put_rel(scoped_rel, rec, src_label)
        no_ext = PurePosixPath(scoped_rel).with_suffix("").as_posix()
        if no_ext != scoped_rel:
            self._put_rel(no_ext, rec, src_label)
        if stem:
            self._put_dir((parent_rel or "", stem), rec, src_label)
            # A record whose own id names a directory has already stated where it belongs; letting it also
            # match a same-stem candidate in an unrelated directory contradicts the record itself.
            id_named_a_dir = "/" in raw_id.strip().replace("\\", "/").strip("/")
            if not id_named_a_dir:
                # Populated even when the fallback is off, so a rejection can be REPORTED rather than
                # being indistinguishable from "no such record" (`rejected_stem_hits` is the trace).
                self._put_stem(stem, rec, src_label)

    def lookup(self, fpath: Path, base: Path, *, allow_bare_stem: bool = True) -> dict[str, Any] | None:
        return self.lookup_match(fpath, base, allow_bare_stem=allow_bare_stem).rec

    def lookup_match(self, fpath: Path, base: Path, *, allow_bare_stem: bool = True) -> _SidecarMatch:
        """Resolve a candidate against this layer, reporting the match-strength tier and source file."""
        try:
            rel_p = fpath.resolve().relative_to(base).as_posix()
            parent_rel = fpath.parent.resolve().relative_to(base).as_posix()
            if parent_rel == ".":
                parent_rel = ""
        except Exception:
            rel_p, parent_rel = fpath.name, ""
        no_ext = PurePosixPath(rel_p).with_suffix("").as_posix()
        if rel_p in self.ambiguous_rel or no_ext in self.ambiguous_rel or (parent_rel, fpath.stem) in self.ambiguous_dir:
            # Hand the colliding records to the caller: their VALUES are unusable, but the gate must
            # still see any FAIL they carry, or a collision silently deletes the gate itself.
            dropped: list[dict[str, Any]] = []
            for k in (rel_p, no_ext, f"dir::{parent_rel}::{fpath.stem}"):
                dropped.extend(self.colliding_recs.get(k, ()))
            return _SidecarMatch(_AMBIGUOUS_SIDECAR, _MATCH_NONE, None, tuple(dropped[:8]))
        dir_key = (parent_rel, fpath.stem)
        # Strongest tier first; the tier that produced the hit is the match strength.
        for hit, strength, src in (
            (self.rel_map.get(rel_p), _MATCH_REL_PATH, self.rel_src.get(rel_p)),
            (self.rel_map.get(no_ext), _MATCH_REL_NOEXT, self.rel_src.get(no_ext)),
            (self.dir_map.get(dir_key), _MATCH_DIR_SCOPED, self.dir_src.get(dir_key)),
        ):
            if hit:  # truthiness mirrors the original `a or b or c` ladder (an empty record is not a hit)
                return _SidecarMatch(hit, strength, src)
        if not self.allow_bare_stem_fallback and fpath.stem in self.stem_map:
            # A record for this stem exists but may only be reached by bare-stem evidence, which this
            # layer refuses. Say so: otherwise "rejected" looks exactly like "never existed".
            self._warn(
                self.stem_src.get(fpath.stem, "assay sidecar"),
                f"{ASSAY_BARE_STEM_REJECTED}: record '{fpath.stem}' would only match "
                f"'{_rel_posix_or_name(fpath, base)}' by bare filename stem; wet-lab measurements require "
                f"an exact relative-path or same-directory match, so it was NOT attached",
            )
            return _SidecarMatch(
                None, _MATCH_NONE, None, rejected_bare_stem_src=self.stem_src.get(fpath.stem)
            )
        if not (allow_bare_stem and self.allow_bare_stem_fallback) or fpath.stem in self.ambiguous_stem:
            return _SidecarMatch(None, _MATCH_NONE, None)
        stem_hit = self.stem_map.get(fpath.stem)
        if stem_hit is None:
            return _SidecarMatch(None, _MATCH_NONE, None)
        return _SidecarMatch(stem_hit, _MATCH_BARE_STEM, self.stem_src.get(fpath.stem))


def _is_present(v: Any) -> bool:
    """A sidecar field actually carries information (mirrors the original `not None / "" / []` guard)."""
    return v is not None and v != "" and v != []


# ---------------------------------------------------------------------------------------------
# Assay layer merge vocabulary.
#
# Two invariants, both expressed as general rules rather than per-field patches:
#
#   (1) STRICTNESS FLOOR -- `_resolve_assay_gate` is the SINGLE EXIT for every pass/fail judgement.
#       It is handed the raw layer records (every one that matched, including records whose values
#       were suppressed and including the surviving layer when the other collided), scans every
#       alias of every gate field in every layer regardless of value type, and returns an immutable
#       verdict. Nothing downstream re-derives a verdict from the merged record, so there is no
#       second place a FAIL can be relaxed, renamed past, or dropped.
#
#   (2) IDENTITY AMBIGUITY -- when two equally-strong records contradict each other on a scientific
#       field, the system does not know which measurement belongs to this construct. Mirroring
#       `_put_rel`/`_put_dir`, the field is DROPPED rather than tie-broken, and the ambiguity is
#       reported in-row (not only in the bounded global warning list). No conclusion may depend on
#       which file happened to be the "base" layer or on traversal order.
# ---------------------------------------------------------------------------------------------

# Pure bookkeeping/provenance: differing here is not a scientific contradiction and nothing downstream
# reads it as a claim (notes, who ran it, when, which schema version).
_NON_SCIENTIFIC_ASSAY_FIELDS = frozenset({
    "assay_note", "note", "notes", "comment", "comments", "remark", "remarks", "description",
    "operator", "analyst", "author", "owner", "experimenter", "submitted_by", "reviewer", "lab",
    "timestamp", "date", "datetime", "created_at", "updated_at", "run_date", "measured_at", "run_id",
    "schema", "schema_version", "version", "source", "generator", "instrument", "batch",
    "candidate_id", "construct_id", "name", "stem", "filename", "design", "pose_id", "rel_path",
    "ligand_id", "complex_cif",
})

# Identity fields: they say WHICH physical sample/well the measurement refers to. A difference is not
# a scientific contradiction, but a weaker source silently rewriting one changes what the number means,
# so strength governs and every divergence leaves a trace. Compared as exact strings only -- numeric
# normalisation would make well 'A01' and 'A1', or plate '01' and '1', look identical.
_IDENTITY_ASSAY_FIELDS = frozenset({
    "plate", "well", "barcode", "sample_id", "specimen_id", "tube", "position", "location",
})

# Gate fields. Every alias of each is scanned, in every layer, by `_resolve_assay_gate` only.
# Adding a synonym here is the ONLY way to extend the gate -- renaming a field cannot route past it.
_GATE_BOOL_ALIASES: dict[str, tuple[str, ...]] = {
    "fdr_pass": ("fdr_pass", "fdr_passed", "fdr_ok", "passes_fdr", "fdr"),
    "k_off_identifiable": ("k_off_identifiable", "koff_identifiable", "k_off_ok", "koff_ok"),
}
# QC verdict fields are one logical gate: a FAIL under ANY of these names is the floor, so swapping
# `assay_status` for `status` or `overall_qc` cannot smuggle a pass past it.
_GATE_QC_ALIASES: tuple[str, ...] = (
    "assay_status", "status", "overall_qc", "qc_status", "qc", "assay_qc", "overall_status", "qc_verdict",
)

# Concentration-scale readouts where a sub-2x spread is within ordinary assay reproducibility: two
# reports of the same measurement rather than two different measurements. Never silently averaged --
# averaging across unknown experimental conditions is itself an assumption.
_REPLICATE_FOLD_FIELDS = frozenset({
    "kd_nm", "ki_nm", "ic50_nm", "ec50_nm", "xc50_nm", "kd_nm_upper_bound",
})
_REPLICATE_TOLERANCE_FOLD = 2.0
# The potency cut the dry/wet concordance label turns on. Named, not duplicated, so "do the two
# replicates fall on opposite sides of a decision?" is asked against the real decision boundary.
_WET_STRONG_AFFINITY_NM = 100.0

ASSAY_IDENTITY_AMBIGUOUS = "ambiguous_assay_identity"
ASSAY_REPLICATE_DISAGREEMENT = "replicate_disagreement"
ASSAY_WEAK_MATCH_SUPPRESSED = "weak_match_suppressed"
ASSAY_IDENTITY_FIELD_DIVERGENCE = "identity_field_divergence"
ASSAY_KEY_ALIAS_NORMALIZED = "assay_key_alias_normalized"
ASSAY_KEY_UNRECOGNIZED = "assay_key_unrecognized"
ASSAY_AFFINITY_SELF_CONTRADICTORY = "affinity_point_exceeds_its_own_upper_bound"
ASSAY_BARE_STEM_REJECTED = "wetlab_bare_stem_match_rejected"

# ---------------------------------------------------------------------------------------------
# Three fields, three disciplines:
#   what the lab SAID   -> never fabricated   (`qc_status` is the lab's property; we never forge one)
#   what was MEASURED   -> never deleted      (a number we decline to use is still reported verbatim)
#   what the tool INFERS -> unknown by default (`wet_strength_call` collapses to unknown, not to false)
# Uncertainty must collapse the CONCLUSION to unknown, never the EVIDENCE to non-existent.
# ---------------------------------------------------------------------------------------------

# Why the dissociation rate could not be resolved. The three failure modes mean physically different
# things, and one of them is the single most valuable fact in the record.
K_OFF_RESOLVED = "resolved"
#   below_limit: k_off is under the instrument's resolvable limit for this dissociation window. This
#   failure IS evidence of tight binding, not of a bad measurement: the fitted k_off is an UPPER bound,
#   so the kinetic Kd is an upper bound on the true Kd. The molecule is at least this tight, maybe
#   tighter. Direction known -> censor, do not discard.
K_OFF_BELOW_LIMIT = "below_limit"
#   drift: baseline drift. Downward drift inflates k_off, upward drift deflates it or drives it
#   negative. Direction UNKNOWN, so it cannot be rescued into a bound.
K_OFF_DRIFT = "drift"
#   no_convergence: the fit did not converge, which usually means the 1:1 model is wrong (avidity,
#   mass transport, surface heterogeneity). Not "this number is imprecise" but "this quantity does
#   not exist as modelled".
K_OFF_NO_CONVERGENCE = "no_convergence"
#   unreported: identifiability was denied without a reason -- the legacy boolean's only meaning.
K_OFF_UNREPORTED = "unreported"
_K_OFF_DIRECTIONLESS = frozenset({K_OFF_DRIFT, K_OFF_NO_CONVERGENCE, K_OFF_UNREPORTED})
_K_OFF_STATUS_SYNONYMS: dict[str, str] = {
    "resolved": K_OFF_RESOLVED, "ok": K_OFF_RESOLVED, "identifiable": K_OFF_RESOLVED,
    "below_limit": K_OFF_BELOW_LIMIT, "below_resolvable_limit": K_OFF_BELOW_LIMIT,
    "slow_dissociation": K_OFF_BELOW_LIMIT, "too_slow": K_OFF_BELOW_LIMIT, "limit": K_OFF_BELOW_LIMIT,
    "drift": K_OFF_DRIFT, "baseline_drift": K_OFF_DRIFT, "baseline": K_OFF_DRIFT,
    "no_convergence": K_OFF_NO_CONVERGENCE, "not_converged": K_OFF_NO_CONVERGENCE,
    "fit_failed": K_OFF_NO_CONVERGENCE, "nonconvergence": K_OFF_NO_CONVERGENCE,
    "unreported": K_OFF_UNREPORTED, "unknown": K_OFF_UNREPORTED, "unspecified": K_OFF_UNREPORTED,
}

# How the reported Kd was determined. SPR/BLI have two INDEPENDENT routes to a Kd, and an
# unresolvable off-rate invalidates only the first:
#   kinetic      = k_off / k_on, depends on the dissociation-phase fit;
#   steady_state = Langmuir fit of plateau response vs concentration -- never touches k_off at all.
# With slow dissociation the steady-state route is in fact the method of choice, so an analyst who
# could not fit k_off has very likely reported a steady-state Kd precisely for that reason.
KD_METHOD_KINETIC = "kinetic"
KD_METHOD_STEADY_STATE = "steady_state"
KD_METHOD_EQUILIBRIUM = "equilibrium"
KD_METHOD_UNREPORTED = "unreported"
# `unreported` is treated as kinetic: conservative, since kinetic is the default SPR/BLI readout.
_KD_METHOD_DEPENDS_ON_K_OFF = frozenset({KD_METHOD_KINETIC, KD_METHOD_UNREPORTED})
_KD_METHOD_SYNONYMS: dict[str, str] = {
    "kinetic": KD_METHOD_KINETIC, "kinetics": KD_METHOD_KINETIC, "kd_kinetic": KD_METHOD_KINETIC,
    "steady_state": KD_METHOD_STEADY_STATE, "steadystate": KD_METHOD_STEADY_STATE,
    "ss": KD_METHOD_STEADY_STATE, "plateau": KD_METHOD_STEADY_STATE,
    "equilibrium": KD_METHOD_EQUILIBRIUM, "eq": KD_METHOD_EQUILIBRIUM,
    "langmuir": KD_METHOD_EQUILIBRIUM, "isotherm": KD_METHOD_EQUILIBRIUM,
    "affinity": KD_METHOD_EQUILIBRIUM, "titration": KD_METHOD_EQUILIBRIUM,
    "unreported": KD_METHOD_UNREPORTED, "unknown": KD_METHOD_UNREPORTED,
}

CENSOR_REASON_K_OFF_LIMIT = "k_off below resolvable limit"
ASSAY_AFFINITY_UNAVAILABLE_KINETIC = "affinity_unavailable_kinetic"

# What the TOOL concluded about potency. Deliberately four-valued: `unknown` is a first-class answer,
# and `strong_censored` is kept apart from `strong` so a censored call never inflates the headline rate.
WET_STRENGTH_STRONG = "strong"
WET_STRENGTH_STRONG_CENSORED = "strong_censored"
WET_STRENGTH_WEAK = "weak"
WET_STRENGTH_UNKNOWN = "unknown"

# Grey band around the potency cut, as a multiplicative half-width. The general rule is that the band
# is applied to the whole published INTERVAL, not to a point; 1.0 means "no soft zone beyond the cut
# itself". The width proper belongs to the affinity-threshold branch -- this only provides the hook.
_WET_STRONG_SOFT_FOLD = 1.0


def _normalize_enum_token(raw: Any, synonyms: dict[str, str]) -> str | None:
    """Map a free-text sidecar token onto a controlled vocabulary (case/separator insensitive)."""
    if isinstance(raw, bool) or raw is None:
        return None
    tok = str(raw).strip().casefold().replace("-", "_").replace(" ", "_").strip("_")
    if not tok:
        return None
    return synonyms.get(tok)


# Every field name the pipeline actually reasons about. The registry below is derived from this, so a
# field is recognised under ANY spelling without anyone maintaining a per-field alias list.
_ASSAY_KNOWN_FIELDS: frozenset[str] = frozenset(
    {
        *_GATE_QC_ALIASES,
        *(a for aliases in _GATE_BOOL_ALIASES.values() for a in aliases),
        *_GATE_BOOL_ALIASES.keys(),
        *_NON_SCIENTIFIC_ASSAY_FIELDS,
        *_IDENTITY_ASSAY_FIELDS,
        *_REPLICATE_FOLD_FIELDS,
        # Off-rate / Kd provenance.
        "k_off_status", "koff_status", "k_off_identifiability", "kd_method", "kd_determination",
        "k_off_1_per_s", "k_on_1_per_ms",
        # Measurements and reporting fields read by the summary.
        "kd_nm", "kd_nm_upper_bound", "ic50_nm", "ec50_nm", "ki_nm", "xc50_nm", "xc50_metric",
        "tm_c", "monomer_pct", "spr_model", "spr_recommended_model", "qc_alarms", "sequence",
    }
)


def _squash_key(key: Any) -> str:
    """Reduce a field name to letters and digits only: the one form every spelling collapses onto.

    Collapsing rather than guessing boundaries is deliberate. Splitting camelCase into underscores
    would turn `Kd_nM` into `kd_n_m` and break the very alias it is supposed to unify; squashing makes
    `qc_status`, `qc-status`, `qcStatus`, `QC STATUS`, `qc\u3000status` and `qc\xa0status` the same key
    without having to decide where a word begins.
    """
    return "".join(ch for ch in unicodedata.normalize("NFKC", str(key)).casefold() if ch.isalnum())


# squashed spelling -> the canonical underscore name the rest of the module reads.
_ASSAY_KEY_REGISTRY: dict[str, str] = {}
for _name in sorted(_ASSAY_KNOWN_FIELDS):
    _ASSAY_KEY_REGISTRY.setdefault(_squash_key(_name), _name)
# Derived keys the merge writes back onto a canonicalised record.
for _name in sorted(_REPLICATE_FOLD_FIELDS):
    for _suffix in ("_range", "_replicate_n"):
        _ASSAY_KEY_REGISTRY.setdefault(_squash_key(_name + _suffix), _name + _suffix)
_ASSAY_KEY_REGISTRY.setdefault(_squash_key("assay_identity_status"), "assay_identity_status")
_ASSAY_KEY_REGISTRY.setdefault(_squash_key("assay_conflicts"), "assay_conflicts")
_ASSAY_KEY_REGISTRY.setdefault(_squash_key("assay_key_normalizations"), "assay_key_normalizations")


def _canonical_assay_key(key: Any) -> tuple[str, bool]:
    """Fold a sidecar field name onto the canonical spelling. Returns `(canonical, recognised)`.

    Folds case, every kind of whitespace (ASCII, NBSP `\xa0`, ideographic `\u3000`, tabs), hyphen vs
    underscore, and camelCase boundaries -- all via `_squash_key`, so no per-field alias list exists to
    fall out of date. A spelling that squashes onto a field the pipeline knows comes back as that
    field's canonical name, which is what makes the fold take EFFECT rather than merely be reported.
    """
    squashed = _squash_key(key)
    known = _ASSAY_KEY_REGISTRY.get(squashed)
    if known is not None:
        return known, True
    # Not in the vocabulary: normalise conservatively (no invented word boundaries) and say so.
    fallback = "_".join(str(key).strip().casefold().replace("-", "_").split())
    return fallback or squashed, False


def _canonical_gate_readings(rec: dict[str, Any]) -> dict[str, list[Any]]:
    """Every (canonical key -> ALL values) pair in a record, with nothing deduplicated or nulled.

    `_canonicalize_assay_record` nulls a field quoted twice under different aliases with different
    values, which is right for VALUES -- we cannot pick one. It is wrong for GATE READINGS: it would
    let `assay_status: PASS` plus `assayStatus: FAIL` cancel into silence, destroying the FAIL during
    normalisation. Same principle as retaining colliding records: values unusable, readings intact.
    """
    out: dict[str, list[Any]] = {}
    for raw_key, v in rec.items():
        canon, _recognized = _canonical_assay_key(raw_key)
        out.setdefault(canon, []).append(v)
    return out


def _key_normalization_alarms(trace: Sequence[dict[str, Any]]) -> list[str]:
    """Alarms for a canonicalisation trace: a fold that LANDED, versus one we could not place.

    Reporting `assay_key_alias_normalized` for a key that still never reaches the gate is more
    misleading than reporting nothing, so the two outcomes get different tokens.
    """
    tokens: list[str] = []
    if any(t.get("recognized") for t in trace):
        tokens.append(ASSAY_KEY_ALIAS_NORMALIZED)
    tokens.extend(
        f"{ASSAY_KEY_UNRECOGNIZED}:{str(t.get('raw_key'))[:32]}"
        for t in trace
        if not t.get("recognized")
    )
    return tokens


def _canonicalize_assay_record(rec: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Return the record keyed canonically, plus a trace of every alias folded, unrecognised or collided.

    Invariant: a reported normalisation has always taken effect. "Reported but ineffective" -- the
    state where a key raised `assay_key_alias_normalized` yet still never reached the gate -- is worse
    than silence, so a fold the vocabulary cannot place is reported as unrecognised instead.
    """
    out: dict[str, Any] = {}
    trace: list[dict[str, Any]] = []
    for raw_key, v in rec.items():
        canon, recognized = _canonical_assay_key(raw_key)
        if canon != str(raw_key):
            trace.append({
                "raw_key": str(raw_key)[:48],
                "canonical_key": canon[:48],
                "recognized": recognized,
                "collision": canon in out,
            })
        if canon in out and _is_present(out[canon]) and _is_present(v) and out[canon] != v:
            # Same quantity quoted twice under different aliases inside ONE record: not resolvable here.
            trace.append({
                "raw_key": str(raw_key)[:48],
                "canonical_key": canon[:48],
                "recognized": recognized,
                "collision": True,
            })
            out[canon] = None
            continue
        if canon not in out or _is_present(v):
            out[canon] = v
    return out, trace


class _WetAffinity(NamedTuple):
    """Evidence (never deleted) and conclusion (unknown by default) for one candidate's potency."""

    kd_nm: float | None  # usable point estimate
    kd_nm_upper_bound: float | None  # censored bound, e.g. from an unresolvable slow off-rate
    affinity_censored: bool
    censor_reason: str | None
    affinity_unavailable_kinetic: bool
    # The lab's own number, kept verbatim even when we decline to USE it. Deleting it would be
    # indistinguishable from "never assayed", which is the failure mode this whole line started with.
    reported_kinetic_kd_nm: float | None
    unavailable_reason: str | None
    alarms: tuple[str, ...]
    # Set when the record contradicts itself, e.g. a point estimate larger than its own upper bound.
    # Both numbers are still reported; what is withheld is any conclusion drawn from either.
    self_contradiction: str | None = None


def _resolve_wet_affinity(
    raw_kd: float | None,
    explicit_upper_bound: float | None,
    *,
    k_off_status: str | None,
    kd_method: str,
) -> _WetAffinity:
    """Apply the off-rate ruling table to a reported Kd. Never fabricates, never deletes, never guesses.

    An unresolvable off-rate invalidates only the KINETIC route to a Kd. A steady-state or equilibrium
    Kd is fitted from plateau response versus concentration and never touches k_off, so it stands --
    and with slow dissociation it is the method of choice, which is exactly when it will be reported.
    """
    alarms: list[str] = []
    bound = explicit_upper_bound
    if raw_kd is not None and raw_kd <= 0:
        raw_kd = None

    # A point estimate ABOVE its own upper bound cannot both be true. Silently taking either one
    # (previously: the point estimate, which then read as a clean `weak` call) picks a conclusion out
    # of contradictory data. Keep both numbers, publish no call, and say what is wrong.
    if raw_kd is not None and bound is not None and raw_kd > bound:
        return _WetAffinity(
            kd_nm=None,
            kd_nm_upper_bound=bound,
            affinity_censored=True,
            censor_reason=None,
            affinity_unavailable_kinetic=False,
            reported_kinetic_kd_nm=raw_kd,
            unavailable_reason=(
                f"reported Kd {raw_kd} nM exceeds its own stated upper bound {bound} nM"
            ),
            alarms=(ASSAY_AFFINITY_SELF_CONTRADICTORY,),
            self_contradiction=ASSAY_AFFINITY_SELF_CONTRADICTORY,
        )

    # The Kd did not come through the dissociation fit, so the off-rate has no bearing on it.
    if kd_method not in _KD_METHOD_DEPENDS_ON_K_OFF:
        return _WetAffinity(raw_kd, bound, bound is not None and raw_kd is None, None, False, None, None, ())

    if k_off_status is None or k_off_status == K_OFF_RESOLVED:
        return _WetAffinity(raw_kd, bound, bound is not None and raw_kd is None, None, False, None, None, ())

    if k_off_status == K_OFF_BELOW_LIMIT:
        # Direction is KNOWN: the fitted k_off is an upper bound, hence so is the kinetic Kd. This is
        # the most informative fact in the record -- a binder too good to measure -- so censor, not drop.
        if raw_kd is not None and (bound is None or raw_kd < bound):
            bound = raw_kd
        alarms.append(f"k_off_{K_OFF_BELOW_LIMIT}")
        return _WetAffinity(
            kd_nm=None,
            kd_nm_upper_bound=bound,
            affinity_censored=bound is not None,
            censor_reason=CENSOR_REASON_K_OFF_LIMIT if bound is not None else None,
            affinity_unavailable_kinetic=False,
            reported_kinetic_kd_nm=raw_kd,
            unavailable_reason=None,
            alarms=tuple(alarms),
        )

    # Direction UNKNOWN (drift / no convergence / unreported): the error on this number has no known
    # bound, so it cannot support a strength call and cannot be rescued into a censored bound either.
    # It is still reported, verbatim, as `reported_kinetic_kd_nm`.
    alarms.append(ASSAY_AFFINITY_UNAVAILABLE_KINETIC)
    return _WetAffinity(
        kd_nm=None,
        kd_nm_upper_bound=bound,
        affinity_censored=bound is not None,
        censor_reason=None,
        affinity_unavailable_kinetic=raw_kd is not None,
        reported_kinetic_kd_nm=raw_kd,
        unavailable_reason=f"kinetic Kd unusable: k_off {k_off_status} (error direction unknown)",
        alarms=tuple(alarms),
    )


def _replicate_range_of(rec: dict[str, Any], field: str) -> list[float] | None:
    """Read a published replicate interval `[min, max]` for one affinity field, if the merge recorded one."""
    rng = rec.get(f"{field}_range")
    if isinstance(rng, list) and len(rng) == 2:
        lo, hi = _safe_float(rng[0]), _safe_float(rng[1])
        if lo is not None and hi is not None and lo > 0 and hi > 0:
            return [min(lo, hi), max(lo, hi)]
    return None


def _geometric_mean(values: Sequence[float]) -> float | None:
    """Kd spans orders of magnitude, so the natural centre is on the log scale.

    Equivalent to the arithmetic mean of pKd. An arithmetic mean over-weights the weaker replicate and
    an extremum is a result-dependent selection rule; neither is acceptable here.
    """
    pos = [float(v) for v in values if v is not None and float(v) > 0.0 and math.isfinite(float(v))]
    if not pos:
        return None
    return float(math.exp(sum(math.log(v) for v in pos) / len(pos)))


def _classify_wet_strength(
    *,
    point_nm: float | None,
    low_nm: float | None,
    high_nm: float | None,
    censored_bound_nm: float | None,
    threshold_nm: float = _WET_STRONG_AFFINITY_NM,
) -> str:
    """THE general potency call: the grey band is applied to the whole interval, never to a bare point.

    `strong` requires the entire published interval to sit on the potent side of the cut; `weak`
    requires all of it on the other side; anything that crosses the cut (or reaches into the soft band
    around it) is `unknown`. The old "a replicate pair straddling 100 nM publishes nothing" rule was a
    hard-coded special case of this; with the general rule, the data is published and only the
    CONCLUSION collapses to unknown.
    """
    strong_edge = threshold_nm / _WET_STRONG_SOFT_FOLD
    weak_edge = threshold_nm * _WET_STRONG_SOFT_FOLD
    if low_nm is not None and high_nm is not None:
        if high_nm <= strong_edge:
            return WET_STRENGTH_STRONG
        if low_nm > weak_edge:
            return WET_STRENGTH_WEAK
        return WET_STRENGTH_UNKNOWN
    if point_nm is not None:
        if point_nm <= strong_edge:
            return WET_STRENGTH_STRONG
        if point_nm > weak_edge:
            return WET_STRENGTH_WEAK
        return WET_STRENGTH_UNKNOWN
    if censored_bound_nm is not None:
        # `Kd <= 50` with a cut at 100 genuinely carries information: at least this tight, maybe
        # tighter. A bound ABOVE the cut says nothing either way, so it stays unknown.
        if censored_bound_nm <= strong_edge:
            return WET_STRENGTH_STRONG_CENSORED
        return WET_STRENGTH_UNKNOWN
    return WET_STRENGTH_UNKNOWN


def _final_wet_strength_call(raw_call: str, gate: _AssayGate, wet_aff: _WetAffinity) -> str:
    """THE one place a potency call can be withheld. Evidence is untouched; only the conclusion moves.

    Keeping the measured number on a QC-failed row is right -- deleting it makes "a measurement we
    declined to use" indistinguishable from "an experiment never run". But the tool must not go on to
    conclude *strong binder* from a row the lab failed. Those are two different fields and two
    different disciplines, and this function is the single seam between them: it keys on the gate's
    aggregate verdict, so no field, alias or value type needs its own patch here.
    """
    if gate.qc_pass is False:
        return WET_STRENGTH_UNKNOWN
    if gate.unreadable_status_tokens:
        # The lab passed a judgement the tool cannot read; we will not conclude over the top of it.
        return WET_STRENGTH_UNKNOWN
    if ASSAY_IDENTITY_AMBIGUOUS in gate.alarms:
        return WET_STRENGTH_UNKNOWN
    if wet_aff.self_contradiction is not None:
        return WET_STRENGTH_UNKNOWN
    if wet_aff.affinity_unavailable_kinetic and raw_call == WET_STRENGTH_STRONG:
        return WET_STRENGTH_UNKNOWN
    return raw_call


def _classify_assay_disagreement(key: str, ov_v: Any, bs_v: Any) -> str:
    """Classify two present values of one field as `same`, `replicate` or `conflict` (scientific, not byte-wise)."""
    if ov_v == bs_v:
        return "same"
    if key in _NON_SCIENTIFIC_ASSAY_FIELDS:
        return "same"
    if isinstance(ov_v, str) and isinstance(bs_v, str) and ov_v.strip().casefold() == bs_v.strip().casefold():
        return "same"
    if key in _IDENTITY_ASSAY_FIELDS:
        # Exact-string only: '01' and '1', or 'A01' and 'A1', are different wells, not the same number.
        return "identity_divergence"
    f_ov, f_bs = _safe_float(ov_v), _safe_float(bs_v)
    if f_ov is not None and f_bs is not None:
        if f_ov == f_bs:
            return "same"
        if (
            key in _REPLICATE_FOLD_FIELDS
            and f_ov > 0.0
            and f_bs > 0.0
            and max(f_ov, f_bs) / min(f_ov, f_bs) <= _REPLICATE_TOLERANCE_FOLD
        ):
            # Within reproducibility. Whether the pair straddles the potency cut is NOT decided here:
            # the published interval carries both values and `_classify_wet_strength` applies the grey
            # band to that interval. Withholding the data for a conclusion we cannot draw renders as
            # "never assayed", which is the very failure this line of work started from.
            return "replicate"
    return "conflict"


def _replicate_consensus(key: str, a: Any, b: Any) -> Any:
    """Single-value slot for two replicates: the GEOMETRIC mean, never a pick and never an extremum.

    Selecting the weaker value was a systematic bias dressed up as caution: it shifts affinities toward
    weak, inflating `dry_false_positive` and deflating the apparent concordance rate -- for a method
    whose central claim IS dry/wet concordance, a bias pointing at its own conclusion. It was also a
    result-dependent selection rule, and it breaks outright once either replicate is censored, since a
    bound and a point estimate are not comparable magnitudes. The published contract is the INTERVAL
    (`<key>_range`); this value exists only because some consumers need one number in the slot.
    """
    f_a, f_b = _safe_float(a), _safe_float(b)
    if f_a is None or f_b is None:
        return a if f_b is None else b
    if key in _REPLICATE_FOLD_FIELDS:
        gm = _geometric_mean((f_a, f_b))
        if gm is not None:
            return gm
    return a if f_a >= f_b else b


class _AssayGate(NamedTuple):
    """Immutable output of the single strictness-floor exit. Nothing downstream may re-derive these."""

    qc_status: str | None
    qc_pass: bool | None
    status_token: str | None
    fdr_pass: bool | None
    k_off_identifiable: bool | None
    # Refined failure mode. The legacy boolean stays the compatibility entrance; `False` with no
    # reason given becomes `unreported`, i.e. the most conservative, direction-less reading.
    k_off_status: str | None
    alarms: tuple[str, ...]
    floor_sources: tuple[str, ...]
    # Verdict words the lab gave that the tool could not classify. Preserved verbatim, never dropped.
    unreadable_status_tokens: tuple[str, ...] = ()


# Display labels and verdicts share ONE total order of favourability, so "the label may never be more
# favourable than the verdict behind it" is a single comparison rather than a rule per situation.
# `INDETERMINATE` sits strictly below WARN: "we cannot tell" must never look like "passed with a caveat".
QC_LABEL_INDETERMINATE = "INDETERMINATE"
_QC_LABEL_FAVOURABILITY: dict[str, int] = {"FAIL": 0, QC_LABEL_INDETERMINATE: 1, "WARN": 2, "PASS": 3}


def _label_favourability(label: Any) -> int:
    """How favourable a human-readable status label LOOKS to a reader.

    A word the tool cannot classify claims nothing, so it reads as indeterminate -- never as a pass.
    """
    tok = _classify_qc_token(label)
    if tok is not None:
        return _QC_LABEL_FAVOURABILITY[tok]
    return _QC_LABEL_FAVOURABILITY[QC_LABEL_INDETERMINATE]


def _verdict_favourability(qc_pass: bool | None, qc_status: str | None) -> int:
    """How favourable the VERDICT actually is. `qc_pass is None` means unknown: strictly below WARN."""
    if qc_pass is False:
        return _QC_LABEL_FAVOURABILITY["FAIL"]
    if qc_pass is None:
        return _QC_LABEL_FAVOURABILITY[QC_LABEL_INDETERMINATE]
    return _QC_LABEL_FAVOURABILITY.get(qc_status or "PASS", _QC_LABEL_FAVOURABILITY["PASS"])


def _cap_status_label(
    label: Any,
    qc_pass: bool | None,
    qc_status: str | None,
    unreadable_texts: Sequence[str] = (),
) -> str | None:
    """THE rule: a displayed label is never more favourable than the verdict it is displaying.

    Twice now the label has drifted above the verdict -- first chosen before an FDR failure settled the
    verdict, then chosen from only the word the tool could read while the word it could not read was
    what forced the verdict to unknown. Both were the same defect, so this is a ceiling rather than
    another patch: whatever produced the label, it is clamped to what the verdict supports, and an
    indeterminate verdict says so in words, carrying the text that made it indeterminate.
    """
    ceiling = _verdict_favourability(qc_pass, qc_status)
    if _label_favourability(label) <= ceiling:
        return str(label)[:48] if label is not None else None
    if ceiling == _QC_LABEL_FAVOURABILITY["FAIL"]:
        return "FAIL"
    if ceiling == _QC_LABEL_FAVOURABILITY[QC_LABEL_INDETERMINATE]:
        unique = list(dict.fromkeys(t for t in unreadable_texts if t))
        if unique:
            return f"{QC_LABEL_INDETERMINATE} ({'; '.join(unique)})"[:48]
        return QC_LABEL_INDETERMINATE
    return "WARN"


def _gate_verdict_tokens(value: Any) -> str | None:
    """Read a QC verdict out of a field whatever its type: token string, boolean, or 0/1."""
    tok = _classify_qc_token(value)
    if tok is not None:
        return tok
    as_bool = _safe_bool(value, None)
    if as_bool is True:
        return "PASS"
    if as_bool is False:
        return "FAIL"
    return None


def _resolve_assay_gate(layers: Sequence[dict[str, Any] | None], *, extra_alarms: Sequence[str] = ()) -> _AssayGate:
    """THE single exit for every assay pass/fail judgement. Call once, per candidate, over ALL layers.

    Every gate alias is read from every supplied layer, regardless of value type, and the strictest
    verdict seen anywhere wins. Because it consumes the raw layer records rather than the merged
    record, no merge decision -- suppression, conflict drop, ambiguity, or single-layer shortcut --
    can hide a FAIL from it. `_AssayGate` is a NamedTuple so the verdict cannot be edited afterwards.

    Key names are canonicalised HERE, before any matching, and never borrowed from a downstream merge:
    taking the raw records is what keeps a merge from swallowing a FAIL, but raw records also carry raw
    spellings, so `QC_STATUS`, `Overall_QC`, ` fdr_pass ` and friends must be folded inside the gate or
    the gate simply does not see them. That was a real bypass: an ignored `QC_STATUS: FAIL` next to any
    PASS elsewhere produced a green badge with the Kd still published.
    """
    real_layers: list[dict[str, list[Any]]] = []
    for layer in layers:
        if not isinstance(layer, dict) or layer is _AMBIGUOUS_SIDECAR:
            continue
        real_layers.append(_canonical_gate_readings(layer))

    qc_seen: list[tuple[str, str, Any]] = []  # (verdict, field, verbatim value)
    unreadable: list[tuple[str, str]] = []  # (field, verbatim text we could not classify)
    for layer in real_layers:
        for field in _GATE_QC_ALIASES:
            for raw in layer.get(field, ()):
                verdict = _gate_verdict_tokens(raw)
                if verdict is not None:
                    qc_seen.append((verdict, field, raw))
                    continue
                if _is_present(raw):
                    # The lab said something the tool cannot read ('INACTIVE', 'NO BINDING',
                    # 'TOXIC', 'OOS', 'INCONCLUSIVE'). Never discard it, never treat silence as
                    # consent, and never let it pass as PASS: keep the words, alarm, conclude nothing.
                    unreadable.append((field, str(raw).strip()[:48]))

    qc_status: str | None = None
    floor_sources: list[str] = []
    if qc_seen:
        qc_status = max((v for v, _f, _raw in qc_seen), key=lambda t: _QC_SEVERITY[t])

    bools: dict[str, bool | None] = {}
    for canon, aliases in _GATE_BOOL_ALIASES.items():
        observed: list[bool] = []
        for layer in real_layers:
            for field in aliases:
                for raw in layer.get(field, ()):
                    parsed = _safe_bool(raw, None)
                    if parsed is None:
                        # A gate field holding a verdict token ('REJECT') is still a gate reading.
                        tok = _classify_qc_token(raw)
                        parsed = False if tok == "FAIL" else (True if tok == "PASS" else None)
                    if parsed is not None:
                        observed.append(parsed)
                        if parsed is False:
                            floor_sources.append(f"bool:{field}")
        bools[canon] = all(observed) if observed else None

    alarms = sorted(set(extra_alarms) | {
        a
        for layer in real_layers
        for raw in layer.get("qc_alarms", ())
        for a in _safe_str_list(raw)
    })
    if unreadable:
        alarms = sorted({*alarms, *(f"unrecognized_qc_token:{field}={text}" for field, text in unreadable)})
        floor_sources.extend(f"unreadable:{field}" for field, _t in unreadable)
    fdr_pass = bools.get("fdr_pass")
    if fdr_pass is False and "fdr_failed" not in alarms:
        alarms = sorted({*alarms, "fdr_failed"})
    # An unidentifiable off-rate is a value suppression, not a QC failure of the assay -- so it does NOT
    # force FAIL (fabricating a verdict the lab never gave is the one thing we must not do). What it DOES
    # do is stop the number from reaching the strength call -- see `_resolve_wet_affinity`.
    k_off_status: str | None = None
    for layer in real_layers:
        for field in ("k_off_status", "koff_status", "k_off_identifiability"):
            for raw in layer.get(field, ()):
                tok = _normalize_enum_token(raw, _K_OFF_STATUS_SYNONYMS)
                if tok is None:
                    continue
                # Strictest reading wins, as everywhere else: a resolved claim never overrules a failure.
                if k_off_status is None or (k_off_status == K_OFF_RESOLVED and tok != K_OFF_RESOLVED):
                    k_off_status = tok
    legacy_identifiable = bools.get("k_off_identifiable")
    if legacy_identifiable is False and k_off_status in (None, K_OFF_RESOLVED):
        k_off_status = K_OFF_UNREPORTED
    elif legacy_identifiable is True and k_off_status is None:
        k_off_status = K_OFF_RESOLVED
    if k_off_status is not None and k_off_status != K_OFF_RESOLVED:
        alarms = sorted({*alarms, f"k_off_{k_off_status}"})
    # An FDR failure is a QC failure; the floor is the strictest reading across every gate.
    if fdr_pass is False:
        qc_status = "FAIL"
    qc_pass: bool | None = (
        False if qc_status == "FAIL" else (True if qc_status in ("PASS", "WARN") else None)
    )
    # Any unresolved identity is unresolved uncertainty: it may never read as a pass.
    if ASSAY_IDENTITY_AMBIGUOUS in alarms and qc_pass is not False:
        qc_pass = None
    # An unreadable verdict is the lab having spoken in words we do not understand. Forging a FAIL
    # would fabricate a judgement; reading it as PASS would be the bypass. So: unknown.
    if unreadable and qc_pass is not False:
        qc_pass = None

    # Pick the displayed token only AFTER the final verdict is settled, so the human-readable status can
    # never read 'PASS' on a row the gate failed (an FDR failure, for instance, overrides a PASS token).
    token_s: str | None = None
    for verdict, field, raw in qc_seen:
        if verdict == qc_status:
            floor_sources.append(f"qc:{field}")
            if isinstance(raw, str) and raw.strip():
                token_s = raw.strip()[:48]
            break
    if token_s is None and unreadable:
        # No classifiable verdict, but the lab did say something: show its words rather than a blank.
        token_s = unreadable[0][1]
    if token_s is None:
        token_s = qc_status
    # Same verbatim text repeated by a colliding record and its survivor is ONE problem, not three.
    # Values are deliberately not deduplicated (that would cancel a FAIL); this display list is.
    unreadable_display = tuple(dict.fromkeys(f"{field}={text}" for field, text in unreadable))
    # Clamp the label to the verdict. This is the only place `status_token` is produced.
    token_s = _cap_status_label(token_s, qc_pass, qc_status, [text for _f, text in unreadable])

    return _AssayGate(
        qc_status=qc_status,
        qc_pass=qc_pass,
        status_token=token_s or qc_status,
        fdr_pass=fdr_pass,
        k_off_identifiable=bools.get("k_off_identifiable"),
        k_off_status=k_off_status,
        alarms=tuple(alarms),
        floor_sources=tuple(sorted(set(floor_sources))),
        unreadable_status_tokens=unreadable_display,
    )


def _format_assay_conflicts(conflicts: Any) -> str:
    """One-cell rendering of in-row assay conflicts, so a CSV reader sees both candidate values too."""
    if not isinstance(conflicts, list):
        return ""
    out: list[str] = []
    for c in conflicts:
        if not isinstance(c, dict):
            continue
        out.append(
            f"{c.get('kind')}:{c.get('field')}="
            f"{c.get('overlay_value')!r}@{c.get('overlay_source') or '?'}"
            f"|{c.get('base_value')!r}@{c.get('base_source') or '?'}"
        )
    return ";".join(out)


def _conflict_value(v: Any) -> Any:
    """Render a conflicting value for in-row display: JSON-safe, bounded, never a raw nested blob."""
    if isinstance(v, bool) or v is None or isinstance(v, int):
        return v
    if isinstance(v, float):
        return v if math.isfinite(v) else repr(v)
    if isinstance(v, str):
        return v[:64]
    return repr(v)[:64]


def _merge_assay_layers(
    overlay: dict[str, Any] | None,
    base_rec: dict[str, Any] | None,
    *,
    overlay_strength: int = _MATCH_NONE,
    base_strength: int = _MATCH_NONE,
    candidate_id: str = "",
    overlay_src: str | None = None,
    base_src: str | None = None,
    warn: Callable[[str, str], None] | None = None,
) -> dict[str, Any] | None:
    """Field-level merge of the AssayLink overlay and base layers. Merges VALUES only -- never verdicts.

    Every pass/fail judgement is left to `_resolve_assay_gate`, the single strictness-floor exit, which
    the caller runs over the raw layer records. That split is the point: no path through this function
    -- suppression, conflict drop, collision, or single-layer shortcut -- can reach the verdict.

    Value rules, in order of precedence:
      * a field resolved by a weaker (fuzzier) identity match never overrides one resolved by a stronger
        match -- and the discarded weak value is reported, not dropped in silence;
      * at EQUAL strength a genuine scientific contradiction yields NO value for that field plus an
        explicit `ambiguous_assay_identity` status, mirroring how `_put_rel`/`_put_dir` drop colliding
        records instead of tie-breaking them;
      * a sub-2x spread on a concentration readout is a replicate: the more conservative (weaker) of the
        two values stands -- chosen by magnitude, never by which file was the base layer -- and is
        flagged. If the pair straddles the potency cut the value feeds, picking either one would pick the
        conclusion, so it degrades to a contradiction and yields no value;
      * identity fields (plate/well/barcode) are compared as exact strings and obey match strength, so a
        weaker source cannot quietly rewrite which sample the number refers to.
    """
    ov_ambiguous = overlay is _AMBIGUOUS_SIDECAR
    bs_ambiguous = base_rec is _AMBIGUOUS_SIDECAR
    if overlay is None and base_rec is None:
        return None

    alias_trace: list[dict[str, Any]] = []
    if ov_ambiguous or bs_ambiguous:
        # A colliding record in one layer claimed this candidate: its contents were dropped at index
        # level, so no value here is trustworthy. Return a VALUE-EMPTY record rather than None -- the
        # caller still runs the gate over the surviving layer, so a FAIL there cannot disappear.
        return {
            "assay_identity_status": ASSAY_IDENTITY_AMBIGUOUS,
            "qc_alarms": [ASSAY_IDENTITY_AMBIGUOUS],
            "assay_conflicts": [{
                "field": "*",
                "kind": ASSAY_IDENTITY_AMBIGUOUS,
                "kept": None,
                "overlay_value": "<colliding records>" if ov_ambiguous else None,
                "overlay_source": overlay_src,
                "overlay_match_tier": _MATCH_TIER_NAMES.get(overlay_strength),
                "base_value": "<colliding records>" if bs_ambiguous else None,
                "base_source": base_src,
                "base_match_tier": _MATCH_TIER_NAMES.get(base_strength),
            }],
        }

    if overlay is None or base_rec is None:
        single = overlay if base_rec is None else base_rec
        assert single is not None
        merged_single, trace = _canonicalize_assay_record(single)
        if trace:
            merged_single["assay_key_normalizations"] = trace[:6]
            merged_single["qc_alarms"] = sorted(
                set(_safe_str_list(merged_single.get("qc_alarms")) + _key_normalization_alarms(trace))
            )
        return merged_single

    overlay_c, ov_trace = _canonicalize_assay_record(overlay)
    base_c, bs_trace = _canonicalize_assay_record(base_rec)
    alias_trace = ov_trace + bs_trace

    # Start from overlay, then layer present base fields on top -- but only where base is not the weaker match.
    merged: dict[str, Any] = dict(overlay_c)
    conflicts: list[dict[str, Any]] = []
    for key, v in base_c.items():
        if not _is_present(v):
            continue
        ov_v = overlay_c.get(key)
        if not _is_present(ov_v):
            merged[key] = v
            continue
        verdict = _classify_assay_disagreement(key, ov_v, v)
        if verdict == "same":
            merged[key] = v
            continue
        # Gate fields never get a value tie-break here; `_resolve_assay_gate` settles them from the
        # raw layers. Leaving them untouched means a rename or a type change cannot route past it.
        if key in _GATE_QC_ALIASES or any(key in aliases for aliases in _GATE_BOOL_ALIASES.values()):
            continue
        entry: dict[str, Any] = {
            "field": key[:48],
            "overlay_value": _conflict_value(ov_v),
            "overlay_source": overlay_src,
            "overlay_match_tier": _MATCH_TIER_NAMES.get(overlay_strength),
            "base_value": _conflict_value(v),
            "base_source": base_src,
            "base_match_tier": _MATCH_TIER_NAMES.get(base_strength),
        }
        if base_strength != overlay_strength:
            # Identity specificity decides, but the suppressed value stays visible to the reader.
            stronger_is_base = base_strength > overlay_strength
            if stronger_is_base:
                merged[key] = v
            entry["kind"] = ASSAY_WEAK_MATCH_SUPPRESSED
            entry["kept"] = "base" if stronger_is_base else "overlay"
            entry["suppressed"] = "overlay" if stronger_is_base else "base"
            conflicts.append(entry)
            continue
        if verdict == "identity_divergence":
            # Equal strength, and we cannot tell which sample is meant. Drop it rather than assert a well.
            merged.pop(key, None)
            entry["kind"] = ASSAY_IDENTITY_FIELD_DIVERGENCE
            entry["kept"] = None
            conflicts.append(entry)
            continue
        if verdict == "replicate":
            kept_value = _replicate_consensus(key, ov_v, v)
            merged[key] = kept_value
            # Publish the RANGE, not a selection. Both measurements are real; what we do not know is
            # which single number to call the answer, so we hand over both and let the grey band decide.
            f_lo, f_hi = sorted((_safe_float(ov_v) or 0.0, _safe_float(v) or 0.0))
            if f_lo > 0.0:
                merged[f"{key}_range"] = [f_lo, f_hi]
                merged[f"{key}_replicate_n"] = 2
            entry["kind"] = ASSAY_REPLICATE_DISAGREEMENT
            entry["kept"] = "geometric_mean"
            entry["kept_value"] = _conflict_value(kept_value)
            entry["range"] = [f_lo, f_hi] if f_lo > 0.0 else None
            conflicts.append(entry)
            continue
        # Equal strength + genuine contradiction: the system does not know which measurement is this
        # construct's. Publish no value -- a wrong-but-plausible number is worse than an honest gap.
        merged.pop(key, None)
        entry["kind"] = ASSAY_IDENTITY_AMBIGUOUS
        entry["kept"] = None
        conflicts.append(entry)

    alarm_tokens: list[str] = []
    if alias_trace:
        merged["assay_key_normalizations"] = alias_trace[:6]
        alarm_tokens.extend(_key_normalization_alarms(alias_trace))
    if conflicts:
        conflicts.sort(key=lambda c: (str(c["kind"]), str(c["field"])))
        merged["assay_conflicts"] = conflicts[:6]
        kinds = {str(c["kind"]) for c in conflicts}
        alarm_tokens.extend(sorted(kinds))
        if ASSAY_IDENTITY_AMBIGUOUS in kinds:
            # Note: a diverging plate/well is NOT escalated to full identity ambiguity. We decline to
            # assert one well over the other, and we leave a trace, but the measurements still stand.
            merged["assay_identity_status"] = ASSAY_IDENTITY_AMBIGUOUS
    if alarm_tokens:
        merged["qc_alarms"] = sorted(set(_safe_str_list(merged.get("qc_alarms")) + alarm_tokens))
    if conflicts and warn is not None:
        warn(
            base_src or overlay_src or "assay sidecar",
            f"assay identity/merge issue for candidate '{candidate_id}': "
            + "; ".join(
                f"{c['kind']} on {c['field']} -- {c['overlay_value']!r} "
                f"(overlay '{c['overlay_source'] or '?'}', {c['overlay_match_tier']}) vs "
                f"{c['base_value']!r} (base '{c['base_source'] or '?'}', {c['base_match_tier']})"
                for c in conflicts[:4]
            ),
        )

    # Merge notes if distinct
    notes = [
        str(x).strip()
        for x in (base_c.get("assay_note") or base_c.get("note"), overlay_c.get("assay_note") or overlay_c.get("note"))
        if isinstance(x, str) and x.strip()
    ]
    if notes:
        merged["assay_note"] = " | ".join(dict.fromkeys(notes))
    return merged


def _load_bundle_and_assay_sidecars(
    base: Path,
    sidecar_warnings: list[dict[str, str]],
) -> tuple[_SidecarLayerIndex, _SidecarLayerIndex, _SidecarLayerIndex]:
    """Resiliently load FigDock bundles & AssayLink base/overlay sidecars with collision & traversal protection."""
    # Dry-side metadata (docking scores, PB checks) keeps the bare-stem fallback: sidecar and structure come
    # out of the same pipeline and the same directory tree, and a mis-pairing usually shows up numerically.
    bundle_idx = _SidecarLayerIndex("figdock", sidecar_warnings)
    # Wet-side measurements do NOT: they come from another lab, another file and often another naming
    # scheme, where a mis-pairing asserts a real measured Kd of a molecule that was never assayed.
    assay_overlay_idx = _SidecarLayerIndex("assay_overlay", sidecar_warnings, allow_bare_stem_fallback=False)
    assay_base_idx = _SidecarLayerIndex("assay_base", sidecar_warnings, allow_bare_stem_fallback=False)

    def _extract_items(raw: Any, list_keys: tuple[str, ...], src_label: str) -> list[dict[str, Any]]:
        out_items: list[dict[str, Any]] = []
        if isinstance(raw, list):
            return [x for x in raw if isinstance(x, dict)]
        if not isinstance(raw, dict):
            return []

        # Support FigDock `figdock_triage_bundle.v2` (`figdock_scores.json`):
        # handles BOTH top-level `ranked_poses` + `complexes` AND nested `complexes[].ranked_poses[]`
        if raw.get("schema") == "figdock_triage_bundle.v2":
            raw_cpx = raw.get("complexes")
            complexes: list[Any] = raw_cpx if isinstance(raw_cpx, list) else []
            # Shape A: nested `complexes[i].ranked_poses`
            nested_found = False
            for cx in complexes:
                if isinstance(cx, dict) and isinstance(cx.get("ranked_poses"), list) and isinstance(cx.get("complex_cif"), str):
                    nested_found = True
                    # Take rank-1 pose (or first pose) for that complex CIF
                    valid_poses = [p for p in cx["ranked_poses"] if isinstance(p, dict)]
                    if valid_poses:
                        valid_poses.sort(key=lambda p: (_safe_float(p.get("pose_rank")) or 9999.0))
                        rec = dict(valid_poses[0])
                        rec["rel_path"] = cx["complex_cif"]
                        rec.setdefault("generator", f"figdock:{rec.get('engine') or 'vina'}")
                        out_items.append(rec)
            if nested_found:
                return out_items

            # Shape B: top-level `ranked_poses` paired with `complexes` by UNIQUE `ligand_id` (NO unsafe positional fallback!)
            if isinstance(raw.get("ranked_poses"), list):
                cpx_by_lid: dict[str, list[str]] = {}
                for cx in complexes:
                    if isinstance(cx, dict) and isinstance(cx.get("ligand_id"), str) and isinstance(cx.get("complex_cif"), str):
                        cpx_by_lid.setdefault(cx["ligand_id"], []).append(cx["complex_cif"])
                dup_lids = {lid for lid, cifs in cpx_by_lid.items() if len(set(cifs)) > 1}
                for dl in sorted(dup_lids):
                    sidecar_warnings.append(
                        {"file": src_label, "error": f"figdock: duplicate ligand_id '{dl}' across multiple complex_cif entries (skipped)"}
                    )
                for pose in raw["ranked_poses"]:
                    if not isinstance(pose, dict):
                        continue
                    rec = dict(pose)
                    rec.setdefault("generator", f"figdock:{pose.get('engine') or 'vina'}")
                    lid = pose.get("ligand_id")
                    if isinstance(lid, str) and lid in dup_lids:
                        continue
                    if isinstance(lid, str) and lid in cpx_by_lid:
                        rec.setdefault("rel_path", cpx_by_lid[lid][0])
                    out_items.append(rec)
                return out_items

        matched_list = False
        for lk in list_keys:
            if isinstance(raw.get(lk), list):
                out_items = [x for x in raw[lk] if isinstance(x, dict)]
                matched_list = True
                break
        if not matched_list:
            if any(k in raw for k in ("candidate_id", "construct_id", "name", "stem", "filename", "design", "pose_id", "rel_path", "ligand_id")):
                out_items = [raw]
            else:
                for k, v in sorted(raw.items(), key=lambda kv: str(kv[0])):
                    if isinstance(v, dict):
                        rec = dict(v)
                        rec.setdefault("name", str(k))
                        out_items.append(rec)
        return out_items

    def _ingest_file(path: Path, target_idx: _SidecarLayerIndex, list_keys: tuple[str, ...]) -> None:
        try:
            src_label = path.resolve().relative_to(base).as_posix()
        except Exception:
            src_label = path.name
        try:
            raw = json.loads(path.read_text(encoding="utf-8", errors="replace"))
        except Exception as exc:
            sidecar_warnings.append({"file": src_label, "error": f"malformed sidecar JSON: {exc}"})
            return
        for item in _extract_items(raw, list_keys, src_label):
            raw_id = (
                item.get("rel_path")
                or item.get("complex_cif")
                or item.get("candidate_id")
                or item.get("construct_id")
                or item.get("name")
                or item.get("stem")
                or item.get("filename")
                or item.get("design")
                or item.get("pose_id")
                or item.get("ligand_id")
            )
            if not isinstance(raw_id, str) or not raw_id.strip():
                continue
            target_idx.add_record(raw_id, item, path.parent, base, src_label)
            lid_extra = item.get("ligand_id")
            if isinstance(lid_extra, str) and lid_extra.strip() and lid_extra.strip() != raw_id.strip():
                # Only register bare ligand_id alias when safe & non-colliding
                s_rel, p_rel, l_stem, _ = _normalize_safe_sidecar_id(lid_extra, path.parent, base)
                if l_stem and l_stem != PurePosixPath(raw_id.strip().replace("\\", "/")).stem:
                    target_idx._put_dir((p_rel or "", l_stem), item, src_label)

    for bname in ("triage_bundle.json", "figdock_bundle.json", "figdock_triage_bundle.json", "figdock_scores.json"):
        for bp in sorted(base.rglob(bname), key=lambda p: p.as_posix()):
            _ingest_file(bp, bundle_idx, ("candidates", "poses", "ranked_poses", "items", "results"))

    overlay_files: list[Path] = []
    for opat in ("*_wetlab_overlay.json", "wetlab_overlay.json"):
        overlay_files.extend(sorted(base.rglob(opat), key=lambda p: p.as_posix()))
    for op in dict.fromkeys(overlay_files):
        _ingest_file(op, assay_overlay_idx, ("constructs", "assays", "records", "results", "entries", "items"))

    base_assay_files: list[Path] = []
    for apat in ("assay_results.json", "wetlab_assays.json", "assay_link.json"):
        base_assay_files.extend(sorted(base.rglob(apat), key=lambda p: p.as_posix()))
    for ap in dict.fromkeys(base_assay_files):
        _ingest_file(ap, assay_base_idx, ("assays", "constructs", "records", "results", "entries", "items"))

    return bundle_idx, assay_overlay_idx, assay_base_idx


def _pick_first_float(*vals: Any) -> float | None:
    """Return the first non-None valid float without swallowing legitimate 0.0 values."""
    for v in vals:
        f = _safe_float(v)
        if f is not None:
            return f
    return None


def _load_bindcraft_tables(
    base: Path,
    sidecar_warnings: list[dict[str, str]],
) -> _SidecarLayerIndex:
    """Deterministically index BindCraft CSV design stats with sorted traversal and collision protection."""
    idx = _SidecarLayerIndex("bindcraft", sidecar_warnings)
    for csv_name in ("final_design_stats.csv", "mpnn_design_stats.csv", "trajectory_stats.csv"):
        for csv_path in sorted(base.rglob(csv_name), key=lambda p: p.as_posix()):
            try:
                src_label = csv_path.resolve().relative_to(base).as_posix()
            except Exception:
                src_label = csv_path.name
            try:
                with csv_path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
                    reader = csv.DictReader(fh)
                    for row in reader:
                        design_key = (row.get("Design") or row.get("design_name") or row.get("name") or "").strip()
                        if not design_key:
                            continue
                        rec = {
                            "model_family": "bindcraft",
                            "iptm": _safe_float(row.get("Average_i_pTM") or row.get("i_pTM") or row.get("iptm")),
                            "ptm": _safe_float(row.get("Average_pTM") or row.get("pTM") or row.get("ptm")),
                            "plddt": _safe_float(row.get("Average_pLDDT") or row.get("pLDDT") or row.get("plddt")),
                            "ipae": _safe_float(row.get("Average_i_pAE") or row.get("i_pAE")),
                            "dg": _safe_float(row.get("Average_dG") or row.get("dG")),
                            "shape_complementarity": _safe_float(
                                row.get("Average_ShapeComplementarity") or row.get("ShapeComplementarity")
                            ),
                            "sequence": (row.get("Sequence") or row.get("sequence") or "").strip() or None,
                        }
                        idx.add_record(design_key, rec, csv_path.parent, base, src_label)
            except Exception as exc:
                sidecar_warnings.append({"file": src_label, "error": f"malformed BindCraft CSV: {exc}"})
    return idx


def detect_model_provenance_and_metrics(
    fpath: Path,
    cpx: CanonicalComplex,
    bindcraft_index: _SidecarLayerIndex | None = None,
    base: Path | None = None,
    allow_bare_stem: bool = True,
) -> dict[str, Any]:
    """Identify upstream generative model (Boltz-2 / BoltzGen / Foundry RFD3 / BindCraft / Chai-1 / Protenix-v1 / AF3) & sidecar scores."""
    stem = fpath.stem
    parent = fpath.parent
    low_path = str(fpath).lower()
    meta: dict[str, Any] = {
        "model_family": "experimental" if cpx.source_kind == "experimental" else "ai_generic",
        "iptm": _safe_float(cpx.confidence_metrics.get("iptm")),
        "ptm": _safe_float(cpx.confidence_metrics.get("ptm")),
        "confidence_score": _pick_first_float(
            cpx.confidence_metrics.get("ranking_score"), cpx.confidence_metrics.get("confidence_score")
        ),
        "affinity_pred_value": None,
        "affinity_probability_binary": None,
        "sc_rmsd": None,
        "shape_complementarity": None,
        "compliance_warning": None,
        "vina_kcal_mol": None,
        "vinardo_kcal_mol": None,
        "pb_valid": None,
        "pb_status": None,
        "pb_pass_ratio": None,
        "pb_failed_checks": [],
        "figdock_consensus_rank_score": None,
        "dual_paradigm_consensus": False,
    }

    # 1. BindCraft CSV table match (scoped & collision-safe)
    if bindcraft_index is not None:
        bc = bindcraft_index.lookup(fpath, base or fpath.parent, allow_bare_stem=allow_bare_stem)
        if bc is not None and bc is not _AMBIGUOUS_SIDECAR:
            meta["model_family"] = "bindcraft"
            if bc.get("iptm") is not None:
                meta["iptm"] = bc["iptm"]
            if bc.get("ptm") is not None:
                meta["ptm"] = bc["ptm"]
            if bc.get("shape_complementarity") is not None:
                meta["shape_complementarity"] = bc["shape_complementarity"]
            return meta

    # 2. Boltz-2 / BoltzGen sidecar JSONs (`confidence_<stem>.json`, `affinity_<stem>.json`, `<stem>_metrics.json`)
    boltz_candidates = [
        parent / f"confidence_{stem}.json",
        parent / f"{stem}_confidence.json",
        parent / f"{stem}_metrics.json",
    ]
    for cand in boltz_candidates:
        if cand.exists():
            try:
                data = json.loads(cand.read_text(encoding="utf-8", errors="replace"))
                if not isinstance(data, dict):
                    continue
                if str(data.get("generator") or "").lower().startswith("figdock:") or data.get("schema") == "figdock.triage_sidecar.v1":
                    meta["model_family"] = "figdock"
                    meta["vina_kcal_mol"] = _pick_first_float(data.get("vina_kcal_mol"), meta["vina_kcal_mol"])
                    meta["vinardo_kcal_mol"] = _pick_first_float(data.get("vinardo_kcal_mol"), meta["vinardo_kcal_mol"])
                    meta["affinity_pred_value"] = _pick_first_float(data.get("affinity_pred_value"), meta["affinity_pred_value"])
                    meta["affinity_probability_binary"] = _pick_first_float(data.get("affinity_probability_binary"), meta["affinity_probability_binary"])
                    meta["pb_valid"] = _safe_bool(data.get("pb_valid"), None)
                    meta["pb_status"] = str(data.get("pb_status"))[:64] if isinstance(data.get("pb_status"), str) else None
                    meta["pb_pass_ratio"] = _pick_first_float(data.get("pb_pass_ratio"), meta["pb_pass_ratio"])
                    meta["pb_failed_checks"] = _safe_str_list(data.get("pb_failed_checks"))
                    meta["figdock_consensus_rank_score"] = _pick_first_float(
                        data.get("figdock_consensus_rank_score"), meta["figdock_consensus_rank_score"]
                    )
                    meta["dual_paradigm_consensus"] = bool(_safe_bool(data.get("dual_paradigm_consensus"), False))
                elif "complex_plddt" in data or "pair_chains_iptm" in data or "boltz" in low_path:
                    meta["model_family"] = "boltzgen" if ("boltzgen" in low_path or "design_score" in data) else "boltz2"
                elif "design_score" in data or "boltzgen" in str(data.get("model", "")).lower():
                    meta["model_family"] = "boltzgen"
                elif "sc_rmsd" in data or "rfd3" in low_path or "foundry" in low_path:
                    meta["model_family"] = "foundry_rfd3"
                meta["iptm"] = _pick_first_float(data.get("iptm"), meta["iptm"])
                meta["ptm"] = _pick_first_float(data.get("ptm"), meta["ptm"])
                meta["confidence_score"] = _pick_first_float(
                    data.get("confidence_score"), data.get("design_score"), data.get("ranking_score"), meta["confidence_score"]
                )
                meta["sc_rmsd"] = _pick_first_float(data.get("sc_rmsd"), data.get("rmsd"), meta["sc_rmsd"])
            except Exception:
                pass

    # Boltz-2 affinity sidecar (`affinity_<stem>.json` or `affinity_<base>.json`)
    aff_candidates = [parent / f"affinity_{stem}.json"]
    if "_model_" in stem:
        aff_candidates.append(parent / f"affinity_{stem.split('_model_')[0]}.json")
    for aff in aff_candidates:
        if aff.exists():
            try:
                adata = json.loads(aff.read_text(encoding="utf-8"))
                if meta["model_family"] != "figdock":
                    meta["model_family"] = "boltz2"
                meta["affinity_pred_value"] = _safe_float(adata.get("affinity_pred_value"))
                meta["affinity_probability_binary"] = _safe_float(adata.get("affinity_probability_binary"))
            except Exception:
                pass

    # 3. Chai-1 scores (`scores.model_idx_X.npz` / `scores.model_idx_X.json`)
    chai_stem = stem.replace("pred.", "scores.")
    for chai_cand in (parent / f"{chai_stem}.json", parent / f"{chai_stem}.npz"):
        if chai_cand.exists():
            meta["model_family"] = "chai1"
            try:
                if chai_cand.suffix == ".json":
                    cdata = json.loads(chai_cand.read_text(encoding="utf-8"))
                    meta["iptm"] = _pick_first_float(cdata.get("iptm"), meta["iptm"])
                    meta["ptm"] = _pick_first_float(cdata.get("ptm"), meta["ptm"])
                    meta["confidence_score"] = _pick_first_float(cdata.get("aggregate_score"), meta["confidence_score"])
                else:
                    with np.load(chai_cand) as npz:
                        if "iptm" in npz:
                            meta["iptm"] = _safe_float(float(np.asarray(npz["iptm"]).flat[0]))
                        if "ptm" in npz:
                            meta["ptm"] = _safe_float(float(np.asarray(npz["ptm"]).flat[0]))
                        if "aggregate_score" in npz:
                            meta["confidence_score"] = _safe_float(float(np.asarray(npz["aggregate_score"]).flat[0]))
            except Exception:
                pass

    # 4. Protenix-v1 summary confidence JSON (open weights only; reject closed v2 weights)
    for p_cand in (
        parent / f"{stem}_summary_confidence.json",
        parent / f"{stem.replace('_sample_', '_summary_confidence_sample_')}.json",
    ):
        if p_cand.exists():
            try:
                pdata = json.loads(p_cand.read_text(encoding="utf-8"))
                model_ver = str(pdata.get("model_version") or pdata.get("version") or "").lower()
                if "v2" in model_ver or "protenix_v2" in low_path:  # compliance-allow: WEIGHTS-PROTENIX-V2
                    meta["model_family"] = "protenix_blocked_v2"
                    meta["compliance_warning"] = (
                        "WEIGHTS-PROTENIX-V2 guard: proprietary closed weights detected; use Apache-2.0 Protenix-v1 or MIT Boltz-2."  # compliance-allow: WEIGHTS-PROTENIX-V2
                    )
                else:
                    meta["model_family"] = "protenix_v1"
                meta["iptm"] = _pick_first_float(pdata.get("iptm"), meta["iptm"])
                meta["ptm"] = _pick_first_float(pdata.get("ptm"), meta["ptm"])
                meta["confidence_score"] = _pick_first_float(pdata.get("ranking_score"), meta["confidence_score"])
            except Exception:
                pass

    # 5. Foundry / RFD3 summary JSON fallback
    for rfd_cand in (parent / f"{stem}_summary.json", parent / "metrics.json"):
        if rfd_cand.exists() and meta["model_family"] == "ai_generic":
            try:
                rdata = json.loads(rfd_cand.read_text(encoding="utf-8"))
                if isinstance(rdata, dict) and ("rfd3" in low_path or "foundry" in low_path or "sc_rmsd" in rdata or "rfd" in str(rdata.get("generator", "")).lower()):
                    meta["model_family"] = "foundry_rfd3"
                    meta["iptm"] = _pick_first_float(rdata.get("iptm"), meta["iptm"])
                    meta["ptm"] = _pick_first_float(rdata.get("ptm"), meta["ptm"])
                    meta["sc_rmsd"] = _pick_first_float(rdata.get("sc_rmsd"), meta["sc_rmsd"])
            except Exception:
                pass

    # Path-name heuristics if still generic predicted
    if meta["model_family"] == "ai_generic":
        if "boltzgen" in low_path:
            meta["model_family"] = "boltzgen"
        elif "boltz" in low_path:
            meta["model_family"] = "boltz2"
        elif "rfd3" in low_path or "foundry" in low_path or "rfdiffusion" in low_path:
            meta["model_family"] = "foundry_rfd3"
        elif "bindcraft" in low_path:
            meta["model_family"] = "bindcraft"
        elif "chai" in low_path:
            meta["model_family"] = "chai1"
        elif "protenix" in low_path:
            meta["model_family"] = "protenix_v1"
        elif "af3" in low_path or "alphafold" in low_path:
            meta["model_family"] = "alphafold3"

    return meta


def _composite_triage_score(row: dict[str, Any], anchor_total: int = 0) -> float:
    """Compute a transparent, deterministic, finite-safe multi-factor triage score.

    Prefers stricter `ipsae` over `iptm` when both exist (never `max(ipsae, iptm)` which defeats ipSAE).
    """
    ipsae_val = _safe_float(row.get("ipsae"))
    iptm_val = _safe_float(row.get("iptm"))
    conf_primary = ipsae_val if ipsae_val is not None else iptm_val
    plddt = (_safe_float(row.get("mean_plddt")) or 0.0) / 100.0
    buried = min(max(0.0, _safe_float(row.get("buried_area_a2")) or 0.0), 1200.0) / 1200.0
    hb = max(0, int(_safe_float(row.get("hbonds")) or 0))
    sb = max(0, int(_safe_float(row.get("salt_bridges")) or 0))
    pi = max(0, int(_safe_float(row.get("pi_stacking")) or 0))
    clashes = max(0, int(_safe_float(row.get("steric_clashes")) or 0))
    ahits = max(0, int(_safe_float(row.get("anchor_hits")) or 0))
    polar = min(hb + 2 * sb + pi, 14) / 14.0
    clash_pen = min(clashes, 10) * 0.08
    anchor_frac = (ahits / float(anchor_total)) if anchor_total > 0 else 0.0
    if conf_primary is not None:
        base = 0.35 * conf_primary + 0.20 * plddt + 0.25 * buried + 0.20 * polar
    else:
        base = 0.50 * buried + 0.50 * polar
    score = (0.75 * base + 0.25 * anchor_frac) if anchor_total > 0 else base
    return round(max(0.0, score - clash_pen), 3)


def _extract_partner_sequence(cpx: CanonicalComplex, partner_chain: str | None) -> str:
    if not partner_chain:
        return ""
    for ch in cpx.chains:
        if ch.auth_asym_id == partner_chain and ch.polymer_length > 0:
            return ch.sequence
    return ""


class TriageLedger:
    """Persistent JSON decision & veto ledger for Lightroom candidate selection."""

    def __init__(self, ledger_path: Path) -> None:
        self.path = ledger_path

    def load(self) -> dict[str, dict[str, Any]]:
        if not self.path.exists():
            return {}
        try:
            data = json.loads(self.path.read_text(encoding="utf-8", errors="replace"))
            entries = data.get("entries", data) if isinstance(data, dict) else {}
            if not isinstance(entries, dict):
                return {}
            # Filter out corrupt non-dict entries safely
            return {str(k): v for k, v in entries.items() if isinstance(v, dict)}
        except Exception:
            return {}

    def save(self, entries: dict[str, dict[str, Any]]) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "schema_version": "1.0",
            "updated_at": datetime.now(UTC).isoformat(timespec="seconds"),
            "entries": entries,
        }
        self.path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    def update(
        self,
        candidate_key: str,
        decision: str,
        reasons: list[str] | None = None,
        note: str = "",
        starred: bool | None = None,
    ) -> dict[str, Any]:
        if decision not in ("accept", "hold", "veto", "unreviewed"):
            raise ValueError(f"Invalid triage decision '{decision}'. Use accept | hold | veto | unreviewed.")
        entries = self.load()
        prev = entries.get(candidate_key, {})
        rec = {
            "decision": decision,
            "starred": bool(starred) if starred is not None else (decision == "accept" or bool(prev.get("starred", False))),
            "reasons": [r.strip() for r in (reasons or []) if r.strip()],
            "note": note.strip(),
            "updated_at": datetime.now(UTC).isoformat(timespec="seconds"),
        }
        entries[candidate_key] = rec
        self.save(entries)
        return rec


def triage_folder(
    folder: str | Path,
    store: StructureStore | None = None,
    interaction_engine: InteractionEngine | None = None,
    anchor_residues: list[str] | None = None,
    max_files: int = 200,
    recursive: bool = True,
    seq_cluster_identity: float = 0.70,
    epitope_jaccard_threshold: float = 0.45,
    ledger_path: Path | None = None,
) -> dict[str, Any]:
    """Scan a heterogeneous folder of Boltz-2/BoltzGen/RFD3/BindCraft/Chai-1/Protenix-v1/AF3/PDB complexes."""
    base = Path(folder).expanduser().resolve()
    if not base.exists() or not base.is_dir():
        raise FileNotFoundError(f"Triage folder does not exist: {base}")

    s_store = store or StructureStore()
    ix_eng = interaction_engine or InteractionEngine()
    rules = InteractionRuleSpec(show_imhb=True)
    sidecar_warnings = _SidecarWarningLog()

    def _append_sidecar_warning(src_label: str, msg: str) -> None:
        sidecar_warnings.append({"file": src_label, "error": msg})

    bindcraft_index = _load_bindcraft_tables(base, sidecar_warnings)
    bundle_index, assay_overlay_index, assay_base_index = _load_bundle_and_assay_sidecars(base, sidecar_warnings)

    patterns = ("*.cif", "*.mmcif", "*.pdb")
    found: list[Path] = []
    for pat in patterns:
        it = base.rglob(pat) if recursive else base.glob(pat)
        found.extend(it)
    found.sort(key=lambda p: p.resolve().as_posix())
    raw_max = _safe_float(max_files)
    eff_max = int(raw_max) if raw_max is not None else 200
    discovered_files = list(dict.fromkeys(found))
    scan_limit = max(1, min(eff_max, 500))
    unique_files = discovered_files[:scan_limit]
    files_truncated = len(discovered_files) > len(unique_files)
    if files_truncated:
        # Otherwise `scanned_count` reads as "this is everything in the folder".
        _append_sidecar_warning(
            str(base.name) or ".",
            f"scan truncated: {len(discovered_files)} structures found, only the first {len(unique_files)} "
            f"scanned (max_files={eff_max}, hard cap 500); assay/sidecar records for the remaining "
            f"{len(discovered_files) - len(unique_files)} were not evaluated",
        )
    stem_counts = Counter(p.stem for p in unique_files)
    eff_seq_id = _safe_float(seq_cluster_identity)
    seq_cluster_identity = min(1.0, max(0.0, eff_seq_id if eff_seq_id is not None else 0.70))
    eff_epi_j = _safe_float(epitope_jaccard_threshold)
    epitope_jaccard_threshold = min(1.0, max(0.0, eff_epi_j if eff_epi_j is not None else 0.45))

    anchor_norm = {
        str(a).strip().upper()
        for a in (anchor_residues or [])
        if isinstance(a, str) and a.strip()
    }
    rows: list[dict[str, Any]] = []
    hotspot_freq: dict[str, int] = {}
    model_family_counts: dict[str, int] = {}
    errors: list[dict[str, str]] = []

    active_ledger_path = ledger_path or (base / ".figmol_triage_ledger.json")
    ledger_entries = TriageLedger(active_ledger_path).load()

    for fpath in unique_files:
        try:
            cpx = s_store.load(str(fpath))
            rep = ix_eng.analyze(cpx, rules)
        except Exception as exc:
            errors.append({"file": fpath.name, "error": str(exc)})
            continue

        allow_bare = stem_counts.get(fpath.stem, 0) == 1
        prov = detect_model_provenance_and_metrics(
            fpath, cpx, bindcraft_index=bindcraft_index, base=base, allow_bare_stem=allow_bare
        )
        # Merge optional FigDock triage_bundle.json metadata safely (path/dir-scoped, zero duplicate-stem collisions!)
        b_meta = bundle_index.lookup(fpath, base, allow_bare_stem=allow_bare)
        if isinstance(b_meta, dict) and b_meta is not _AMBIGUOUS_SIDECAR:
            if prov["model_family"] in ("experimental", "ai_generic") and str(b_meta.get("generator") or b_meta.get("source") or "").lower().startswith("figdock"):
                prov["model_family"] = "figdock"
            prov["vina_kcal_mol"] = _pick_first_float(prov.get("vina_kcal_mol"), b_meta.get("vina_kcal_mol"))
            prov["vinardo_kcal_mol"] = _pick_first_float(prov.get("vinardo_kcal_mol"), b_meta.get("vinardo_kcal_mol"))
            prov["figdock_consensus_rank_score"] = _pick_first_float(
                prov.get("figdock_consensus_rank_score"),
                b_meta.get("figdock_consensus_rank_score"),
                b_meta.get("dual_consensus_score"),
                b_meta.get("consensus_score"),
            )
            if prov.get("pb_valid") is None:
                prov["pb_valid"] = _safe_bool(b_meta.get("pb_valid"), None)
            if prov.get("pb_status") is None and isinstance(b_meta.get("pb_status"), str):
                prov["pb_status"] = str(b_meta["pb_status"])[:64]
            elif prov.get("pb_status") is None and prov.get("pb_valid") is not None:
                prov["pb_status"] = "PASS" if prov["pb_valid"] else "FAIL"
            if prov.get("pb_pass_ratio") is None:
                prov["pb_pass_ratio"] = _safe_float(b_meta.get("pb_pass_ratio"))
            if not prov.get("pb_failed_checks"):
                prov["pb_failed_checks"] = _safe_str_list(b_meta.get("pb_failed_checks"))
            if not prov.get("dual_paradigm_consensus"):
                prov["dual_paradigm_consensus"] = bool(_safe_bool(b_meta.get("dual_paradigm_consensus"), False))

        # Merge optional AssayLink v0.2.0 (`*_wetlab_overlay.json` + `assay_link.json`) at field level!
        # Strictly preserves native physical modalities, QC/FDR gating & censored bounds (never fabricates point Kd!)
        ov_match = assay_overlay_index.lookup_match(fpath, base, allow_bare_stem=allow_bare)
        bs_match = assay_base_index.lookup_match(fpath, base, allow_bare_stem=allow_bare)
        a_meta = _merge_assay_layers(
            ov_match.rec,
            bs_match.rec,
            overlay_strength=ov_match.strength,
            base_strength=bs_match.strength,
            candidate_id=_rel_posix_or_name(fpath, base),
            overlay_src=ov_match.src_label,
            base_src=bs_match.src_label,
            warn=_append_sidecar_warning,
        )
        assay_summary: dict[str, Any] | None = None
        if isinstance(a_meta, dict):
            identity_status = a_meta.get("assay_identity_status")
            a_conflicts = a_meta.get("assay_conflicts")
            a_conflicts = a_conflicts if isinstance(a_conflicts, list) else []
            a_key_norms = a_meta.get("assay_key_normalizations")
            a_key_norms = a_key_norms if isinstance(a_key_norms, list) else []

            # ---- THE single strictness-floor exit. Called once, over the RAW layer records (so a
            # suppressed, dropped or collided value cannot hide a FAIL) plus the merge's own alarms.
            # Everything below reads `gate.*`; no verdict is re-derived from `a_meta` anywhere.
            gate = _resolve_assay_gate(
                # Colliding records included: a FAIL in a record we refused to read VALUES from is
                # still a FAIL, and dropping it with the collision deleted the gate rather than
                # relaxing it. This is the one place that reads them at all.
                (ov_match.rec, bs_match.rec, *ov_match.colliding_recs, *bs_match.colliding_recs),
                extra_alarms=_safe_str_list(a_meta.get("qc_alarms")),
            )
            fdr_ok = gate.fdr_pass
            alarms = list(gate.alarms)
            qc_status = gate.qc_status
            qc_pass = gate.qc_pass
            a_status = gate.status_token

            # Keys arrive canonicalised by `_canonicalize_assay_record`, so `Kd_nM`-style aliases are
            # already folded (and a cross-alias collision already reported) -- no alias fallback here.
            raw_kd = _safe_float(a_meta.get("kd_nm"))
            kd_ub_in = _safe_float(a_meta.get("kd_nm_upper_bound"))
            if kd_ub_in is not None and kd_ub_in <= 0:
                kd_ub_in = None
            kd_method = (
                _normalize_enum_token(a_meta.get("kd_method"), _KD_METHOD_SYNONYMS)
                or _normalize_enum_token(a_meta.get("kd_determination"), _KD_METHOD_SYNONYMS)
                or KD_METHOD_UNREPORTED
            )
            # The off-rate ruling table. Only the KINETIC route to a Kd depends on k_off.
            wet_aff = _resolve_wet_affinity(
                raw_kd, kd_ub_in, k_off_status=gate.k_off_status, kd_method=kd_method
            )
            kd_nm = wet_aff.kd_nm
            kd_ub = wet_aff.kd_nm_upper_bound
            alarms.extend(wet_aff.alarms)
            if wet_aff.self_contradiction is not None:
                # Both numbers side by side, in the row, through the same renderer as every other
                # conflict -- the reader can see the contradiction without opening the sidecar.
                a_conflicts = [
                    *a_conflicts,
                    {
                        "field": "kd_nm",
                        "kind": wet_aff.self_contradiction,
                        "kept": None,
                        "overlay_value": wet_aff.reported_kinetic_kd_nm,
                        "overlay_source": "reported kd_nm (point estimate)",
                        "overlay_match_tier": None,
                        "base_value": kd_ub,
                        "base_source": "reported kd_nm_upper_bound",
                        "base_match_tier": None,
                    },
                ]
            raw_ic50 = _safe_float(a_meta.get("ic50_nm"))
            raw_ec50 = _safe_float(a_meta.get("ec50_nm"))
            raw_ki = _safe_float(a_meta.get("ki_nm"))

            if a_meta.get("xc50_nm") is not None:
                xc_val = _safe_float(a_meta.get("xc50_nm"))
                if xc_val is not None and xc_val > 0:
                    xm_raw = str(a_meta.get("xc50_metric") or "").strip().upper()
                    if xm_raw == "IC50" and raw_ic50 is None:
                        raw_ic50 = xc_val
                    elif xm_raw == "EC50" and raw_ec50 is None:
                        raw_ec50 = xc_val
                    elif xm_raw == "KD" and kd_nm is None and gate.k_off_status in (None, K_OFF_RESOLVED):
                        kd_nm = xc_val
                    elif xm_raw == "KI" and raw_ki is None:
                        raw_ki = xc_val
                    elif xm_raw and xm_raw not in ("IC50", "EC50", "KD", "KI"):
                        alarms.append(f"unknown_xc50_metric:{xm_raw[:24]}")
                    elif not xm_raw and raw_ic50 is None:
                        alarms.append("unspecified_xc50_metric")

            # Gate ALL potency values on FDR pass: if `fdr_pass is False`, suppress potency calls from hit metrics
            if fdr_ok is False:
                kd_nm = None
                kd_ub = None
                raw_ic50 = None
                raw_ec50 = None
                raw_ki = None

            ic50_nm = raw_ic50 if (raw_ic50 is not None and raw_ic50 > 0) else None
            ec50_nm = raw_ec50 if (raw_ec50 is not None and raw_ec50 > 0) else None
            ki_nm = raw_ki if (raw_ki is not None and raw_ki > 0) else None
            tm_c = _safe_float(a_meta.get("tm_c"))
            monomer_pct = _safe_float(a_meta.get("monomer_pct"))

            affinity_metric: str | None = None
            affinity_censored = False
            if kd_nm is not None:
                affinity_metric = "Kd"
            elif ki_nm is not None:
                affinity_metric = "Ki"
            elif ic50_nm is not None:
                affinity_metric = "IC50"
            elif ec50_nm is not None:
                affinity_metric = "EC50"
            elif kd_ub is not None:
                affinity_metric = "Kd"
                affinity_censored = True
            if wet_aff.affinity_censored and kd_ub is not None:
                affinity_censored = True

            # Replicate intervals, published rather than collapsed into a pick.
            kd_range = _replicate_range_of(a_meta, "kd_nm")
            ic50_range = _replicate_range_of(a_meta, "ic50_nm")
            ec50_range = _replicate_range_of(a_meta, "ec50_nm")
            ki_range = _replicate_range_of(a_meta, "ki_nm")
            replicate_n = max(
                (
                    int(x)
                    for x in (
                        _safe_float(a_meta.get(f"{f}_replicate_n"))
                        for f in ("kd_nm", "ic50_nm", "ec50_nm", "ki_nm")
                    )
                    if x is not None
                ),
                default=1,
            )
            replicate_disagreement = any(
                str(c.get("kind")) == ASSAY_REPLICATE_DISAGREEMENT for c in a_conflicts
            )
            affinity_range = {
                "Kd": kd_range, "IC50": ic50_range, "EC50": ec50_range, "Ki": ki_range,
            }.get(affinity_metric or "")
            if fdr_ok is False:
                kd_range = ic50_range = ec50_range = ki_range = affinity_range = None

            # ---- THE conclusion. Four-valued on purpose: `unknown` is an answer, not a fallback to
            # `weak`. The grey band is applied to the published interval, not to a bare point.
            chosen_point = {
                "Kd": kd_nm, "Ki": ki_nm, "IC50": ic50_nm, "EC50": ec50_nm,
            }.get(affinity_metric or "")
            wet_strength_call = _final_wet_strength_call(
                _classify_wet_strength(
                    point_nm=chosen_point,
                    low_nm=affinity_range[0] if affinity_range else None,
                    high_nm=affinity_range[1] if affinity_range else None,
                    censored_bound_nm=kd_ub if chosen_point is None else None,
                ),
                gate,
                wet_aff,
            )

            alarms = sorted(dict.fromkeys(alarms))
            raw_note = str(a_meta.get("assay_note") or a_meta.get("note") or "").strip()
            a_note = (raw_note or "; ".join(alarms))[:240] or None
            plate_s = str(a_meta.get("plate") or "").strip()[:48] or None
            well_s = str(a_meta.get("well") or "").strip()[:16] or None
            spr_m = str(a_meta.get("spr_model") or a_meta.get("spr_recommended_model") or "").strip()[:32] or None
            if (
                any(x is not None for x in (kd_nm, kd_ub, ic50_nm, ec50_nm, ki_nm, tm_c, monomer_pct, a_status))
                or alarms
                or a_conflicts
            ):
                assay_summary = {
                    "kd_nm": kd_nm,
                    "kd_nm_upper_bound": kd_ub,
                    "ic50_nm": ic50_nm,
                    "ec50_nm": ec50_nm,
                    "ki_nm": ki_nm,
                    "affinity_metric": affinity_metric,
                    "affinity_censored": affinity_censored,
                    "censor_reason": wet_aff.censor_reason,
                    # Provenance of the Kd and of the off-rate fit. An unresolvable off-rate invalidates
                    # the kinetic route only; a steady-state Kd never passes through k_off.
                    "kd_method": kd_method,
                    "k_off_status": gate.k_off_status,
                    # Evidence is never deleted: the lab's own number survives even when unusable.
                    "reported_kinetic_kd_nm": wet_aff.reported_kinetic_kd_nm,
                    "affinity_unavailable_kinetic": wet_aff.affinity_unavailable_kinetic,
                    "affinity_unavailable_reason": wet_aff.unavailable_reason,
                    "affinity_self_contradiction": wet_aff.self_contradiction,
                    # Replicate intervals: both measurements, no selection.
                    "kd_nm_range": kd_range,
                    "ic50_nm_range": ic50_range,
                    "ec50_nm_range": ec50_range,
                    "ki_nm_range": ki_range,
                    "affinity_range_nm": affinity_range,
                    "replicate_n": replicate_n,
                    "replicate_disagreement": replicate_disagreement,
                    # The tool's own conclusion, kept separate from the lab's verdict.
                    "wet_strength_call": wet_strength_call,
                    "unreadable_status_tokens": list(gate.unreadable_status_tokens),
                    "tm_c": tm_c,
                    "monomer_pct": monomer_pct,
                    "plate": plate_s,
                    "well": well_s,
                    "spr_model": spr_m,
                    "assay_status": a_status,
                    "qc_status": qc_status,
                    "qc_pass": qc_pass,
                    "fdr_pass": fdr_ok,
                    "qc_alarms": alarms,
                    "assay_note": a_note,
                    # How this pose/measurement pairing was established, and anything unresolved about it.
                    # Carried in-row on purpose: the bounded `sidecar_warnings` list is a different channel
                    # that silently truncates, and leaderboard/CSV readers never see it.
                    "match_tier": _MATCH_TIER_NAMES.get(max(ov_match.strength, bs_match.strength)),
                    "overlay_match_tier": _MATCH_TIER_NAMES.get(ov_match.strength),
                    "base_match_tier": _MATCH_TIER_NAMES.get(bs_match.strength),
                    "overlay_source": ov_match.src_label,
                    "base_source": bs_match.src_label,
                    "assay_identity_status": identity_status if isinstance(identity_status, str) else None,
                    "assay_conflicts": a_conflicts,
                    # Which raw field names were folded, and which gate reading set the floor.
                    "assay_key_normalizations": a_key_norms,
                    "qc_floor_sources": list(gate.floor_sources),
                }
        mfam = prov["model_family"]
        model_family_counts[mfam] = model_family_counts.get(mfam, 0) + 1

        ifp: dict[str, list[str]] = {}
        for c in rep.contacts:
            if c.kind in ("IMHB", "CovalentBridge"):
                continue
            r_lbl = format_res_label(c.receptor_resname, c.receptor_auth_seq, c.receptor_icode)
            kinds = ifp.setdefault(r_lbl, [])
            if c.kind not in kinds:
                kinds.append(c.kind)
        for r_lbl in ifp:
            hotspot_freq[r_lbl] = hotspot_freq.get(r_lbl, 0) + 1

        # Match anchor hotspots flexibly: 'Met769', 'MET769', 'A:769', or bare '769'
        if anchor_norm:
            hit_keys: set[str] = set()
            for c in rep.contacts:
                if c.kind in ("IMHB", "CovalentBridge"):
                    continue
                r_lbl = format_res_label(c.receptor_resname, c.receptor_auth_seq, c.receptor_icode).upper()
                seq_s = f"{c.receptor_auth_seq}{c.receptor_icode.strip()}".upper()
                ch_seq = f"{c.receptor_chain}:{seq_s}".upper()
                if r_lbl in anchor_norm or seq_s in anchor_norm or ch_seq in anchor_norm:
                    hit_keys.add(r_lbl)
            anchor_hits = len(hit_keys)
        else:
            anchor_hits = 0

        conf = cpx.confidence_metrics or {}
        poly_chains = [c for c in cpx.chains if c.polymer_length > 0]
        mean_plddt = None
        if cpx.plddt_detected and poly_chains:
            scale = 1.0 if cpx.plddt_scale_100 else 100.0
            tot_len = sum(c.polymer_length for c in poly_chains)
            weighted_bf = sum(c.mean_bfactor * c.polymer_length for c in poly_chains) / max(1, tot_len)
            mean_plddt = round(float(weighted_bf) * scale, 1)

        partner_seq = _extract_partner_sequence(cpx, rep.partner_chain)
        ledger_rec = ledger_entries.get(str(fpath)) or ledger_entries.get(fpath.name) or {}

        row: dict[str, Any] = {
            "name": fpath.stem,
            "filename": fpath.name,
            "path": str(fpath),
            "source_kind": cpx.source_kind,
            "model_family": mfam,
            "compliance_warning": prov.get("compliance_warning"),
            "partner_kind": cpx.partner_kind,
            "receptor_chain": rep.receptor_chain,
            "partner": rep.partner_resname or rep.partner_chain or "-",
            "partner_sequence": partner_seq,
            "iptm": prov.get("iptm") if prov.get("iptm") is not None else conf.get("iptm"),
            "ptm": prov.get("ptm") if prov.get("ptm") is not None else conf.get("ptm"),
            "confidence_score": prov.get("confidence_score"),
            "affinity_pred_value": prov.get("affinity_pred_value"),
            "affinity_probability_binary": prov.get("affinity_probability_binary"),
            "sc_rmsd": prov.get("sc_rmsd"),
            "shape_complementarity": prov.get("shape_complementarity"),
            "vina_kcal_mol": prov.get("vina_kcal_mol"),
            "vinardo_kcal_mol": prov.get("vinardo_kcal_mol"),
            "pb_valid": prov.get("pb_valid"),
            "pb_status": prov.get("pb_status"),
            "pb_pass_ratio": prov.get("pb_pass_ratio"),
            "pb_failed_checks": prov.get("pb_failed_checks", []),
            "figdock_consensus_rank_score": prov.get("figdock_consensus_rank_score"),
            "dual_paradigm_consensus": prov.get("dual_paradigm_consensus", False),
            "ipsae": conf.get("ipsae_computed") if conf.get("ipsae_computed") is not None else conf.get("ipsae"),
            "pdockq2": conf.get("pdockq2"),
            "lis": conf.get("lis"),
            "mean_plddt": mean_plddt,
            "buried_area_a2": rep.buried_area_a2,
            "apolar_buried_a2": rep.apolar_buried_area_a2,
            "hbonds": rep.summary_counts.get("HBond", 0),
            "salt_bridges": rep.summary_counts.get("SaltBridge", 0),
            "pi_stacking": rep.summary_counts.get("PiStacking", 0) + rep.summary_counts.get("CationPi", 0),
            "water_bridges": rep.summary_counts.get("WaterBridge", 0),
            "hydrophobic": rep.summary_counts.get("Hydrophobic", 0),
            "steric_clashes": len(rep.steric_clashes),
            "exposed_nh": rep.permeability_radar.get("exposed_nh_count") if rep.permeability_radar.get("applicable") else None,
            "anchor_hits": anchor_hits,
            "ifp": {
                k: sorted(v, key=lambda x: (IFP_PRIORITY.index(x) if x in IFP_PRIORITY else 99, x))
                for k, v in sorted(ifp.items())
            },
            "decision": str(ledger_rec.get("decision") or "unreviewed") if ledger_rec.get("decision") in ("accept", "hold", "veto", "unreviewed") else "unreviewed",
            "starred": bool(ledger_rec.get("starred", False)),
            "veto_reasons": _safe_str_list(ledger_rec.get("reasons")),
            "note": str(ledger_rec.get("note", ""))[:400],
            "assay_feedback": assay_summary,
            # A wet-lab record existed for this stem but was refused for want of path evidence. Without
            # this the row is indistinguishable from one that simply has no measurement.
            "assay_identity_rejected": (
                ASSAY_BARE_STEM_REJECTED
                if (ov_match.rejected_bare_stem_src or bs_match.rejected_bare_stem_src)
                else None
            ),
            "assay_identity_rejected_source": (
                ov_match.rejected_bare_stem_src or bs_match.rejected_bare_stem_src
            ),
        }
        row["composite_score"] = _composite_triage_score(row, anchor_total=len(anchor_norm))
        row["scoring_scale"] = (
            "ai_confidence_plus_interface"
            if (row["ipsae"] is not None or row["iptm"] is not None)
            else "interface_geometry"
        )
        # Honest dry-wet concordance label (strictly gates on QC/FDR AND PoseBusters validity; never fabricates!)
        concordance = "unpaired"
        if assay_summary is not None:
            qc_pass_flag = assay_summary.get("qc_pass")
            fdr_pass_flag = assay_summary.get("fdr_pass")
            # The strength call is made once, in `_classify_wet_strength`, over the published interval.
            # It is NOT re-derived from a point here -- that is how the grey band stays a general rule.
            strength_call = str(assay_summary.get("wet_strength_call") or WET_STRENGTH_UNKNOWN)
            if qc_pass_flag is False or fdr_pass_flag is False:
                concordance = "assay_qc_fail"
            elif assay_summary.get("assay_identity_status") == ASSAY_IDENTITY_AMBIGUOUS:
                # We do not know that this measurement is this molecule's: no concordance claim is available.
                concordance = "assay_identity_ambiguous"
            elif row.get("pb_valid") is False:
                concordance = "dry_pose_fail"
            elif strength_call != WET_STRENGTH_UNKNOWN:
                wet_strong = strength_call in (WET_STRENGTH_STRONG, WET_STRENGTH_STRONG_CENSORED)
                vina_v = _safe_float(row.get("vina_kcal_mol"))
                ipsae_v = _safe_float(row.get("ipsae"))
                iptm_v = _safe_float(row.get("iptm"))
                if vina_v is not None:
                    dry_strong = vina_v <= -7.5
                elif ipsae_v is not None:
                    dry_strong = ipsae_v >= 0.55
                elif iptm_v is not None:
                    dry_strong = iptm_v >= 0.65
                else:
                    dry_strong = float(row["composite_score"]) >= 0.55
                # A call resting on a censored bound is a tier of its own: real, but it must not be
                # folded into the headline concordance rate alongside point-estimate agreement.
                suffix = "_censored" if strength_call == WET_STRENGTH_STRONG_CENSORED else ""
                if dry_strong and wet_strong:
                    concordance = f"concordant_hit{suffix}"
                elif dry_strong and not wet_strong:
                    concordance = "dry_false_positive"
                elif not dry_strong and wet_strong:
                    concordance = f"wet_surprise{suffix}"
                else:
                    concordance = "concordant_inactive"
            else:
                # Measured, but the tool declines to conclude. Distinct from `unpaired` (never assayed)
                # and from `assay_qc_fail` (the lab failed it): here the data exists and is published.
                concordance = "wet_potency_ambiguous"
        row["dry_wet_concordance"] = concordance
        row["wet_strength_call"] = (
            str(assay_summary.get("wet_strength_call")) if assay_summary is not None else None
        )
        rows.append(row)

    # Deterministic multi-key sort with filename + path tie-breakers (100% invariant across PYTHONHASHSEED!)
    rows.sort(
        key=lambda r: (
            0 if r["scoring_scale"] == "ai_confidence_plus_interface" else 1,
            -r["composite_score"],
            -r["buried_area_a2"],
            r["steric_clashes"],
            r["filename"],
            r["path"],
        )
    )
    scale_counters: dict[str, int] = {}
    for rank_i, r in enumerate(rows, start=1):
        r["rank"] = rank_i
        sc = r["scoring_scale"]
        scale_counters[sc] = scale_counters.get(sc, 0) + 1
        r["scale_rank"] = scale_counters[sc]

    # Sequence clustering (MMseqs2 MIT if present, else deterministic k-mer identity)
    seq_clusters = cluster_sequences(
        [(r["path"], r["partner_sequence"]) for r in rows if r["partner_sequence"]],
        min_seq_id=seq_cluster_identity,
    )
    # Epitope IFP clustering
    epi_clusters = cluster_epitopes_by_ifp(rows, jaccard_threshold=epitope_jaccard_threshold)
    # Pareto frontier (preserve exact deterministic sorted list — NEVER iterate an unordered set!)
    pareto_ordered = compute_pareto_frontier(rows)
    pareto_paths = set(pareto_ordered)

    for r in rows:
        r["seq_cluster_id"] = seq_clusters["assignments"].get(r["path"], "S0")
        r["epitope_cluster_id"] = epi_clusters["assignments"].get(r["path"], "E0")
        r["is_pareto_optimal"] = r["path"] in pareto_paths

    hotspots = [k for k, _ in sorted(hotspot_freq.items(), key=lambda kv: (-kv[1], kv[0]))[:18]]
    heatmap_svg = render_ifp_heatmap_svg(rows[:20], hotspots)

    return {
        "folder": str(base),
        "scanned_count": len(unique_files),
        "discovered_count": len(discovered_files),
        "files_truncated": files_truncated,
        "succeeded_count": len(rows),
        "error_count": len(errors),
        "errors": errors[:10],
        "sidecar_warning_count": len(sidecar_warnings),
        "sidecar_warning_total": sidecar_warnings.total_count,
        "sidecar_warnings_truncated": sidecar_warnings.truncated,
        "sidecar_warnings": list(sidecar_warnings),
        "model_families": dict(sorted(model_family_counts.items())),
        "sequence_clustering": {
            "method": seq_clusters["method"],
            "min_seq_id": seq_clusters["min_seq_id"],
            "cluster_count": seq_clusters["cluster_count"],
            "clusters": seq_clusters["clusters"][:30],
        },
        "epitope_clustering": {
            "method": epi_clusters["method"],
            "threshold": epi_clusters["threshold"],
            "cluster_count": epi_clusters["cluster_count"],
            "clusters": epi_clusters["clusters"][:30],
        },
        "pareto_frontier_paths": pareto_ordered,
        "veto_reason_presets": VETO_REASON_PRESETS,
        "hotspots": hotspots,
        "candidates": rows,
        "ifp_heatmap_svg": heatmap_svg,
    }


def export_shortlist_fasta_with_report(
    triage_result: dict[str, Any],
    only_accepted_or_starred: bool = False,
    top_n: int = 96,
    canonical_only: bool = True,
) -> tuple[str, list[dict[str, str]]]:
    """Export top or shortlisted binder sequences as FASTA and explicitly report any excluded non-canonical entries.

    When `canonical_only=True`, entries containing non-canonical monomers (`X`, e.g. MSE or AIB/MLE modified peptides)
    are excluded from ribosomal cloning FASTA AND returned in `excluded` (never silently dropped!).
    """
    canonical_aa = set("ACDEFGHIKLMNPQRSTVWY")
    cands = triage_result.get("candidates", [])
    if only_accepted_or_starred:
        picked = [c for c in cands if c.get("decision") == "accept" or c.get("starred")]
    else:
        picked = [c for c in cands if c.get("decision") != "veto"]
    lines: list[str] = []
    excluded: list[dict[str, str]] = []
    for c in picked[:top_n]:
        seq = (c.get("partner_sequence") or "").strip().upper()
        if not seq:
            excluded.append({"name": str(c["name"]), "reason": "no_polymer_partner_sequence"})
            continue
        if canonical_only and any(ch not in canonical_aa for ch in seq):
            bad_chars = sorted({ch for ch in seq if ch not in canonical_aa})
            excluded.append({"name": str(c["name"]), "reason": f"non_canonical_residues:{''.join(bad_chars)}"})
            continue
        clean_name = "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in str(c["name"]))
        iptm = c.get("iptm")
        iptm_s = f"|iptm={iptm:.2f}" if iptm is not None else ""
        header = (
            f">{clean_name}|rank={c['rank']}|model={c.get('model_family', 'unknown')}"
            f"|score={c['composite_score']:.3f}{iptm_s}|sasa={c['buried_area_a2']:.0f}"
            f"|seq_clu={c.get('seq_cluster_id', 'S0')}|epi_clu={c.get('epitope_cluster_id', 'E0')}"
        )
        lines.append(header)
        for i in range(0, len(seq), 80):
            lines.append(seq[i : i + 80])
    header_comment = (
        f"; excluded_noncanonical={len(excluded)} ({', '.join(e['name'] for e in excluded[:10])})\n"
        if excluded
        else ""
    )
    fasta_text = header_comment + ("\n".join(lines) + "\n" if lines else "")
    return fasta_text, excluded


def export_shortlist_fasta(
    triage_result: dict[str, Any],
    only_accepted_or_starred: bool = False,
    top_n: int = 96,
    canonical_only: bool = True,
) -> str:
    """Backward-compatible wrapper returning FASTA string (with explicit `; excluded_noncanonical=N` disclosure header if any skipped)."""
    fasta_text, _ = export_shortlist_fasta_with_report(
        triage_result,
        only_accepted_or_starred=only_accepted_or_starred,
        top_n=top_n,
        canonical_only=canonical_only,
    )
    return fasta_text


def render_ifp_heatmap_svg(rows: list[dict[str, Any]], hotspots: list[str]) -> str:
    """Render a crisp publication-grade pure vector 2D Interaction Fingerprint (IFP) Heatmap SVG."""
    if not rows or not hotspots:
        return (
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 600 120">'
            '<rect width="600" height="120" fill="#FFFFFF"/>'
            '<text x="300" y="64" text-anchor="middle" font-family="Arial, sans-serif" font-size="12" fill="#64748B">'
            "No interface interactions detected across candidates.</text></svg>"
        )

    left_pad = 156
    top_pad = 72
    cell_w = 30
    cell_h = 24
    right_metrics_w = 178
    bottom_pad = 44

    w = left_pad + len(hotspots) * cell_w + right_metrics_w + 18
    h = top_pad + len(rows) * cell_h + bottom_pad

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#FFFFFF"/>',
        '<text x="16" y="24" font-family="Arial, Helvetica, sans-serif" font-size="13" font-weight="700" fill="#0F172A">'
        "Interaction Fingerprint (IFP) Matrix &amp; Interface Triage</text>",
    ]

    for ci, hs in enumerate(hotspots):
        cx = left_pad + ci * cell_w + cell_w * 0.5
        cy = top_pad - 8
        parts.append(
            f'<text x="{cx:.1f}" y="{cy:.1f}" transform="rotate(-42 {cx:.1f} {cy:.1f})" '
            f'font-family="Arial, Helvetica, sans-serif" font-size="9.5" font-weight="600" fill="#334155">{escape(hs)}</text>'
        )

    mx0 = left_pad + len(hotspots) * cell_w + 14
    parts.append(
        f'<text x="{mx0}" y="{top_pad - 10}" font-family="Arial, Helvetica, sans-serif" font-size="9.5" font-weight="700" fill="#475569">ΔSASA (Å²)</text>'
    )
    parts.append(
        f'<text x="{mx0 + 78}" y="{top_pad - 10}" font-family="Arial, Helvetica, sans-serif" font-size="9.5" font-weight="700" fill="#475569">Score / Clashes</text>'
    )

    max_sasa = max([float(r.get("buried_area_a2") or 1.0) for r in rows] + [400.0])

    for ri, row in enumerate(rows):
        ry = top_pad + ri * cell_h
        if ri % 2 == 1:
            parts.append(f'<rect x="8" y="{ry}" width="{w - 16}" height="{cell_h}" fill="#F8FAFC"/>')
        name_lbl = f"#{row['rank']} {row['name'][:17]}"
        parts.append(
            f'<text x="{left_pad - 10}" y="{ry + 15.5:.1f}" text-anchor="end" '
            f'font-family="Arial, Helvetica, sans-serif" font-size="10" font-weight="600" fill="#0F172A">{escape(name_lbl)}</text>'
        )

        ifp = row.get("ifp") or {}
        for ci, hs in enumerate(hotspots):
            cx = left_pad + ci * cell_w
            kinds = ifp.get(hs) or []
            parts.append(
                f'<rect x="{cx + 2}" y="{ry + 2}" width="{cell_w - 4}" height="{cell_h - 4}" rx="4" '
                f'fill="{"#F1F5F9" if not kinds else "#FFFFFF"}" stroke="#E2E8F0" stroke-width="0.8"/>'
            )
            if kinds:
                ordered = sorted(kinds, key=lambda k: IFP_PRIORITY.index(k) if k in IFP_PRIORITY else 99)
                primary_col = IFP_COLORS.get(ordered[0], "#64748B")
                parts.append(
                    f'<rect x="{cx + 3}" y="{ry + 3}" width="{cell_w - 6}" height="{cell_h - 6}" rx="3.5" '
                    f'fill="{primary_col}" fill-opacity="0.88"/>'
                )
                if len(ordered) >= 2:
                    sec_col = IFP_COLORS.get(ordered[1], "#0F172A")
                    parts.append(
                        f'<circle cx="{cx + cell_w - 7.5:.1f}" cy="{ry + 7.5:.1f}" r="3.2" fill="{sec_col}" stroke="#FFFFFF" stroke-width="1"/>'
                    )

        sasa_v = float(row.get("buried_area_a2") or 0.0)
        bar_w = max(2.0, min(62.0, (sasa_v / max_sasa) * 62.0))
        parts.append(f'<rect x="{mx0}" y="{ry + 6}" width="62" height="12" rx="3" fill="#E2E8F0"/>')
        parts.append(f'<rect x="{mx0}" y="{ry + 6}" width="{bar_w:.1f}" height="12" rx="3" fill="#0EA5E9"/>')
        parts.append(
            f'<text x="{mx0 + 31}" y="{ry + 15:.1f}" text-anchor="middle" font-family="Arial, sans-serif" '
            f'font-size="8.5" font-weight="700" fill="#0F172A">{int(round(sasa_v))}</text>'
        )

        ipsae = row.get("ipsae")
        sc_txt = f"ipSAE {ipsae:.2f}" if ipsae is not None else f"S {row['composite_score']:.2f}"
        clash_n = int(row.get("steric_clashes") or 0)
        clash_col = "#DC2626" if clash_n > 0 else "#059669"
        parts.append(
            f'<text x="{mx0 + 78}" y="{ry + 15:.1f}" font-family="Arial, sans-serif" font-size="9.5" font-weight="600" fill="#334155">{escape(sc_txt)}</text>'
        )
        parts.append(
            f'<text x="{mx0 + 148}" y="{ry + 15:.1f}" font-family="Arial, sans-serif" font-size="9" font-weight="700" fill="{clash_col}">{"⚠" + str(clash_n) if clash_n > 0 else "✓0"}</text>'
        )

    ly = h - 18
    lx = 16
    for kind, lbl in (
        ("SaltBridge", "Salt bridge"),
        ("HBond", "H-bond"),
        ("PiStacking", "π-stacking"),
        ("WaterBridge", "Water bridge"),
        ("CHPi", "CH–π"),
        ("Hydrophobic", "Hydrophobic"),
    ):
        col = IFP_COLORS[kind]
        parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="10" rx="2" fill="{col}"/>')
        parts.append(
            f'<text x="{lx + 14}" y="{ly}" font-family="Arial, sans-serif" font-size="9.5" fill="#475569">{lbl}</text>'
        )
        lx += 88

    parts.append("</svg>")
    return "\n".join(parts)


def export_triage_csv(triage_result: dict[str, Any]) -> str:
    """Serialize triage leaderboard to formula-injection-safe RFC 4180 CSV (including FigDock PoseBusters & AssayLink wet-lab columns)."""
    buf = io.StringIO()
    cols = [
        "rank", "name", "filename", "source_kind", "model_family", "partner_kind", "receptor_chain", "partner",
        "composite_score", "is_pareto_optimal", "seq_cluster_id", "epitope_cluster_id", "decision", "starred",
        "dry_wet_concordance",
        "ipsae", "pdockq2", "lis", "iptm", "ptm", "confidence_score", "vina_kcal_mol", "vinardo_kcal_mol",
        "pb_valid", "pb_status", "pb_pass_ratio", "pb_failed_checks", "figdock_consensus_rank_score", "dual_paradigm_consensus",
        "affinity_pred_value",
        "assay_plate", "assay_well", "assay_affinity_metric", "assay_affinity_censored",
        "assay_kd_nm", "assay_kd_upper_bound_nm", "assay_ic50_nm", "assay_ec50_nm",
        "assay_ki_nm", "assay_tm_c", "assay_monomer_pct", "assay_qc_status", "assay_qc_pass", "assay_fdr_pass",
        "assay_status", "assay_note",
        "assay_match_tier", "assay_identity_status", "assay_conflicts",
        "assay_kd_method", "assay_k_off_status", "assay_censor_reason",
        "assay_reported_kinetic_kd_nm", "assay_affinity_unavailable_kinetic",
        "assay_kd_range_nm", "assay_replicate_n", "assay_replicate_disagreement",
        "assay_wet_strength_call", "assay_unreadable_status_tokens",
        "mean_plddt",
        "buried_area_a2", "apolar_buried_a2", "hbonds", "salt_bridges", "pi_stacking",
        "water_bridges", "hydrophobic", "steric_clashes", "exposed_nh", "anchor_hits", "veto_reasons", "note", "partner_sequence",
    ]
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow([sanitize_csv_cell(c) for c in cols])
    for row in triage_result.get("candidates", []):
        out_r = dict(row)
        out_r["pb_failed_checks"] = ";".join(_safe_str_list(row.get("pb_failed_checks")))
        out_r["veto_reasons"] = ";".join(_safe_str_list(row.get("veto_reasons")))
        af = row.get("assay_feedback")
        if isinstance(af, dict):
            out_r["assay_plate"] = af.get("plate")
            out_r["assay_well"] = af.get("well")
            out_r["assay_affinity_metric"] = af.get("affinity_metric")
            out_r["assay_affinity_censored"] = af.get("affinity_censored")
            out_r["assay_kd_nm"] = af.get("kd_nm")
            out_r["assay_kd_upper_bound_nm"] = af.get("kd_nm_upper_bound")
            out_r["assay_ic50_nm"] = af.get("ic50_nm")
            out_r["assay_ec50_nm"] = af.get("ec50_nm")
            out_r["assay_ki_nm"] = af.get("ki_nm")
            out_r["assay_tm_c"] = af.get("tm_c")
            out_r["assay_monomer_pct"] = af.get("monomer_pct")
            out_r["assay_qc_status"] = af.get("qc_status")
            out_r["assay_qc_pass"] = af.get("qc_pass")
            out_r["assay_fdr_pass"] = af.get("fdr_pass")
            out_r["assay_status"] = af.get("assay_status")
            out_r["assay_note"] = af.get("assay_note")
            out_r["assay_match_tier"] = af.get("match_tier")
            out_r["assay_identity_status"] = af.get("assay_identity_status")
            out_r["assay_conflicts"] = _format_assay_conflicts(af.get("assay_conflicts"))
            out_r["assay_kd_method"] = af.get("kd_method")
            out_r["assay_k_off_status"] = af.get("k_off_status")
            out_r["assay_censor_reason"] = af.get("censor_reason")
            # Reported-but-unused measurements are exported too: deleting the evidence would make a
            # declined number indistinguishable from an experiment that was never run.
            out_r["assay_reported_kinetic_kd_nm"] = af.get("reported_kinetic_kd_nm")
            out_r["assay_affinity_unavailable_kinetic"] = af.get("affinity_unavailable_kinetic")
            rng = af.get("kd_nm_range")
            out_r["assay_kd_range_nm"] = (
                f"{rng[0]}-{rng[1]}" if isinstance(rng, list) and len(rng) == 2 else None
            )
            out_r["assay_replicate_n"] = af.get("replicate_n")
            out_r["assay_replicate_disagreement"] = af.get("replicate_disagreement")
            out_r["assay_wet_strength_call"] = af.get("wet_strength_call")
            out_r["assay_unreadable_status_tokens"] = ";".join(
                _safe_str_list(af.get("unreadable_status_tokens"))
            )
        writer.writerow([sanitize_csv_cell(out_r.get(col)) for col in cols])
    return buf.getvalue()
