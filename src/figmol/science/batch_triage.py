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
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path, PurePosixPath
from typing import Any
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


# ---------------------------------------------------------------------------
# Wet-lab potency policy
# ---------------------------------------------------------------------------
# There is exactly ONE numeric threshold in FigMOL, and it acts ONLY on directly comparable
# equilibrium constants (Kd / Ki). Assay dependence is NOT modelled by a per-assay lookup table --
# a table of {SPR: 50, FP: 200, ...} would just relocate the guesswork into configuration. Instead
# each record carries its own experimental context and that context enters an explicit conversion
# (see `cheng_prusoff_ki_nm`), so "which experiment this depended on" is written in the data.
AFFINITY_METRICS: tuple[str, ...] = ("Kd", "Ki")
FUNCTIONAL_METRICS: tuple[str, ...] = ("EC50",)

# `AFFINITY_THRESHOLD_DEFAULT_NM` is NOT a scientific constant. It is a declared, overridable project
# convention, chosen for small-molecule lead-like series and de novo mini-binder campaigns, where
# 100 nM is a reasonable hit/lead gate. It is deliberately WRONG for other modalities FigMOL serves:
# therapeutic antibodies are routinely sub-nanomolar, so 100 nM is weak there; for macrocyclic
# peptides it is a decent hit. Override it per project or per batch via
# `triage_folder(affinity_threshold_nm=...)`; every row records which line was used in
# `wet_potency_threshold_nm` + `wet_potency_threshold_source`.
AFFINITY_THRESHOLD_DEFAULT_NM = 100.0
AFFINITY_THRESHOLD_BASIS = "small-molecule lead-like / de novo mini-binder hit gate"

# Measured Kd reproducibility across batches and labs is typically 2-3x, so 95 nM and 105 nM are
# experimentally indistinguishable and a single hard cut manufactures a distinction the data cannot
# support. Calls therefore use a band: <= threshold is strong, >= threshold * AMBIGUOUS_BAND_FACTOR
# is weak, and anything in between is `ambiguous` -- explicitly not discriminable.
AMBIGUOUS_BAND_FACTOR = 10.0

# EC50 is permanently excluded from the affinity channel and has NO conversion to affinity: receptor
# reserve, signal amplification, intrinsic activity and permeability all sit in between and each is
# an unknown. A functional-potency gate for EC50 exists only when a project explicitly declares one
# via `triage_folder(functional_threshold_nm=...)`, and EC50 is NEVER pooled with Kd/Ki in any
# dry-wet concordance statistic.
FUNCTIONAL_THRESHOLD_DEFAULT_NM: float | None = None

# Back-compat view for callers that only need the resolved affinity cut per metric.
WET_POTENCY_THRESHOLD_NM: dict[str, float] = {m: AFFINITY_THRESHOLD_DEFAULT_NM for m in AFFINITY_METRICS}

CHENG_PRUSOFF_DERIVATION = "IC50 via Cheng-Prusoff"


@dataclass(frozen=True)
class WetPotencyPolicy:
    """Resolved, self-describing potency policy for one triage run.

    `affinity_threshold_nm` gates Kd / Ki (and Ki derived from IC50). `functional_threshold_nm`
    gates EC50 and is `None` unless the project declared one, in which case EC50 is reported with
    its value and an explicit "no functional criterion declared" status.
    """

    affinity_threshold_nm: float = AFFINITY_THRESHOLD_DEFAULT_NM
    affinity_threshold_source: str = "default"
    affinity_threshold_basis: str = AFFINITY_THRESHOLD_BASIS
    functional_threshold_nm: float | None = None
    functional_threshold_source: str = "undeclared"
    ambiguous_band_factor: float = AMBIGUOUS_BAND_FACTOR

    @classmethod
    def resolve(
        cls,
        affinity_threshold_nm: float | None = None,
        functional_threshold_nm: float | None = None,
        ambiguous_band_factor: float | None = None,
    ) -> WetPotencyPolicy:
        """Build a policy, marking every threshold as `default` / `user` / `undeclared`."""
        aff = _safe_float(affinity_threshold_nm)
        if aff is not None and aff <= 0:
            raise ValueError(f"affinity_threshold_nm must be > 0, got {affinity_threshold_nm!r}")
        fun = _safe_float(functional_threshold_nm)
        if fun is not None and fun <= 0:
            raise ValueError(f"functional_threshold_nm must be > 0, got {functional_threshold_nm!r}")
        band = _safe_float(ambiguous_band_factor)
        if band is not None and band < 1.0:
            raise ValueError(f"ambiguous_band_factor must be >= 1, got {ambiguous_band_factor!r}")
        return cls(
            affinity_threshold_nm=aff if aff is not None else AFFINITY_THRESHOLD_DEFAULT_NM,
            affinity_threshold_source="user" if aff is not None else "default",
            functional_threshold_nm=fun,
            functional_threshold_source="user" if fun is not None else "undeclared",
            ambiguous_band_factor=band if band is not None else AMBIGUOUS_BAND_FACTOR,
        )

    def threshold_for(self, metric: str) -> tuple[float | None, str]:
        """Return `(threshold_nm, threshold_source)` for a metric; `(None, 'undeclared')` if ungated."""
        if metric in AFFINITY_METRICS:
            return self.affinity_threshold_nm, self.affinity_threshold_source
        if metric in FUNCTIONAL_METRICS:
            return self.functional_threshold_nm, self.functional_threshold_source
        return None, "undeclared"

    def as_dict(self) -> dict[str, Any]:
        """Serializable policy record, written back into every triage result."""
        return {
            "affinity_threshold_nm": self.affinity_threshold_nm,
            "affinity_threshold_source": self.affinity_threshold_source,
            "affinity_threshold_basis": self.affinity_threshold_basis,
            "affinity_threshold_applies_to": list(AFFINITY_METRICS),
            "functional_threshold_nm": self.functional_threshold_nm,
            "functional_threshold_source": self.functional_threshold_source,
            "functional_threshold_applies_to": list(FUNCTIONAL_METRICS),
            "ambiguous_band_factor": self.ambiguous_band_factor,
            "ic50_conversion": CHENG_PRUSOFF_DERIVATION,
        }


def _fmt_nm(value: float) -> str:
    """Format a nanomolar concentration compactly without unit conversion (keeps every label in nM)."""
    return f"{value:g}"


def cheng_prusoff_ki_nm(assay: dict[str, Any]) -> dict[str, Any] | None:
    """Convert a reported IC50 to Ki via Cheng-Prusoff when the record carries its assay context.

    IC50 is not a property of the molecule: it is a joint product of the molecule and the assay
    design. The shift factor in the bracket is set by the tracer / substrate concentration the
    experimenter picked, and in practice ranges from ~1x to >100x, so one honest molecule can report
    IC50 values spanning two orders of magnitude. No fixed IC50 threshold can absorb that; the only
    sound fix is at the data layer.

    Supported contexts (both in the units named by the field, never guessed):
      * enzyme inhibition      `substrate_conc_uM` + `km_uM`   -> Ki = IC50 / (1 + [S]/Km)
      * competition binding    `tracer_conc_nM` + `tracer_kd_nM` -> Ki = IC50 / (1 + [L*]/Kd*)

    Returns `None` when the IC50 or the full context of either mode is missing -- in that case the
    caller must keep reporting the IC50 verbatim and make no call. The returned Ki is tagged with
    `derived_from` and is NEVER written into the measured `ki_nm` field.
    """
    ic50 = _safe_float(assay.get("ic50_nm"))
    if ic50 is None or ic50 <= 0:
        return None

    sub_um = _safe_float(assay.get("substrate_conc_uM") if "substrate_conc_uM" in assay else assay.get("substrate_conc_um"))
    km_um = _safe_float(assay.get("km_uM") if "km_uM" in assay else assay.get("km_um"))
    tracer_nm = _safe_float(assay.get("tracer_conc_nM") if "tracer_conc_nM" in assay else assay.get("tracer_conc_nm"))
    tracer_kd_nm = _safe_float(assay.get("tracer_kd_nM") if "tracer_kd_nM" in assay else assay.get("tracer_kd_nm"))

    mode: str | None = None
    shift: float | None = None
    context: dict[str, float] = {}
    # Enzyme inhibition is checked first: when both contexts are supplied the substrate form is the
    # one that matches an IC50 measured in a turnover assay.
    if sub_um is not None and km_um is not None and sub_um >= 0 and km_um > 0:
        mode = "enzyme_inhibition"
        shift = 1.0 + (sub_um / km_um)
        context = {"substrate_conc_uM": sub_um, "km_uM": km_um}
    elif tracer_nm is not None and tracer_kd_nm is not None and tracer_nm >= 0 and tracer_kd_nm > 0:
        mode = "competition_binding"
        shift = 1.0 + (tracer_nm / tracer_kd_nm)
        context = {"tracer_conc_nM": tracer_nm, "tracer_kd_nM": tracer_kd_nm}

    if mode is None or shift is None or shift <= 0 or not math.isfinite(shift):
        return None
    ki = ic50 / shift
    if not math.isfinite(ki) or ki <= 0:
        return None
    return {
        "ki_nm": ki,
        "shift_factor": shift,
        "mode": mode,
        "derived_from": CHENG_PRUSOFF_DERIVATION,
        "source_metric": "IC50",
        "source_value_nm": ic50,
        "context": context,
    }


def _band_call(value_nm: float, threshold_nm: float, band_factor: float) -> str:
    """Three-way banded call: `strong` / `ambiguous` / `weak` (never a single hard cut)."""
    if value_nm <= threshold_nm:
        return "strong"
    if value_nm >= threshold_nm * band_factor:
        return "weak"
    return "ambiguous"


def _wet_potency_readout(
    assay: dict[str, Any] | None,
    policy: WetPotencyPolicy | None = None,
) -> dict[str, Any] | None:
    """Resolve the wet-lab readout, keeping metric identity bound to the number and the threshold.

    Returns `None` when no usable value is present. Otherwise a dict with:
      `metric`            metric actually judged (`Kd` / `Ki` / `EC50`, or `Ki` derived from IC50);
      `reported_metric`   the metric as reported by the lab -- NEVER dropped;
      `value_nm`          the value that was judged;
      `reported_value_nm` the value as reported (differs from `value_nm` after a conversion);
      `censored`          whether the value is an upper bound rather than a point estimate;
      `label`             metric-qualified label, never a bare number;
      `call`              `strong` / `ambiguous` / `weak`, or `None` when nothing can be judged;
      `status`            `assessed` / `ambiguous_band` / `threshold_undeclared` / `context_incomplete`;
      `detail`            actionable sentence naming the MISSING INPUT, never a verdict on the candidate;
      `threshold_nm`, `threshold_source`, `derived_from`, `conversion`.
    """
    if not isinstance(assay, dict):
        return None
    pol = policy or WetPotencyPolicy()
    reported = assay.get("affinity_metric")
    if not isinstance(reported, str) or not reported:
        return None
    censored = bool(assay.get("affinity_censored"))
    field = {"Kd": "kd_nm", "Ki": "ki_nm", "IC50": "ic50_nm", "EC50": "ec50_nm"}.get(reported)
    reported_value = _safe_float(assay.get("kd_nm_upper_bound")) if censored else (
        _safe_float(assay.get(field)) if field else None
    )
    if reported_value is None or reported_value <= 0:
        return None

    metric = reported
    value = reported_value
    derived_from: str | None = None
    conversion: dict[str, Any] | None = None
    detail: str | None = None

    if reported == "IC50":
        cp = cheng_prusoff_ki_nm(assay)
        if cp is not None:
            # Judged on the converted Ki, but the label and `reported_metric` keep the IC50 identity
            # so nothing downstream can mistake this for a measured Ki.
            metric = "Ki"
            value = cp["ki_nm"]
            derived_from = cp["derived_from"]
            conversion = {
                "mode": cp["mode"],
                "shift_factor": cp["shift_factor"],
                "context": cp["context"],
                "source_metric": cp["source_metric"],
                "source_value_nm": cp["source_value_nm"],
            }
        else:
            detail = "Add [S] and Km (substrate_conc_uM + km_uM), or tracer and tracer Kd (tracer_conc_nM + tracer_kd_nM), to convert to Ki via Cheng-Prusoff"

    threshold, threshold_source = pol.threshold_for(metric)
    rel = "<=" if censored else "="
    if derived_from is not None and conversion is not None:
        label = (
            f"IC50{rel}{_fmt_nm(float(conversion['source_value_nm']))} nM"
            f" -> Ki~{_fmt_nm(value)} nM (Cheng-Prusoff, {_fmt_nm(float(conversion['shift_factor']))}x)"
        )
    else:
        label = f"{reported}{rel}{_fmt_nm(reported_value)} nM"

    if threshold is None:
        call = None
        if metric in FUNCTIONAL_METRICS:
            status = "threshold_undeclared"
            detail = detail or f"No functional-potency criterion declared for {metric}; declare one to enable a call"
        elif reported == "IC50":
            status = "context_incomplete"
        else:
            status = "threshold_undeclared"
            detail = detail or f"No threshold declared for {metric}"
    elif censored and value > threshold:
        # An upper bound ABOVE the line says nothing: `Kd <= 1000 nM` is equally consistent with
        # 0.1 nM. Calling it `weak` -- and propagating that into `dry_false_positive` -- would freeze
        # a conclusion the data does not support, so neither is emitted.
        call = "indeterminate"
        status = "censored_above_threshold"
        detail = (
            f"Only an upper bound is known ({reported}<={_fmt_nm(reported_value)} nM), above the"
            f" {_fmt_nm(threshold)} nM line; the true value may be far stronger. Report a point estimate to decide"
        )
    else:
        call = _band_call(value, threshold, pol.ambiguous_band_factor)
        if call == "ambiguous":
            status = "ambiguous_band"
            detail = (
                f"{_fmt_nm(value)} nM sits between the {_fmt_nm(threshold)} nM line and"
                f" {_fmt_nm(threshold * pol.ambiguous_band_factor)} nM; measured affinity repeats to only 2-3x,"
                " so strong and weak are not distinguishable here"
            )
        elif metric in FUNCTIONAL_METRICS:
            # A declared functional criterion yields a functional call, tracked under its own status
            # so it is structurally impossible to pool EC50 into an affinity concordance rate.
            status = "assessed_functional"
            detail = f"Judged against the declared {metric} functional criterion; excluded from dry-wet concordance"
        else:
            status = "assessed"

    return {
        "metric": metric,
        "reported_metric": reported,
        "value_nm": value,
        "reported_value_nm": reported_value,
        "censored": censored,
        "label": label,
        "call": call,
        "status": status,
        "detail": detail,
        "threshold_nm": threshold,
        "threshold_source": threshold_source,
        "derived_from": derived_from,
        "conversion": conversion,
        "is_functional": metric in FUNCTIONAL_METRICS,
    }


# Statuses that are NOT statements about the candidate: they say FigMOL lacked an input.
NOT_ASSESSED_STATUSES: tuple[str, ...] = (
    "ambiguous_band",
    "censored_above_threshold",
    "context_incomplete",
    "threshold_undeclared",
)


def _summarize_wet_assessment(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Count assessment outcomes so nobody computes a concordance rate on a quietly shrunken denominator."""
    counts = Counter(str(r.get("wet_assessment_status") or "unmeasured") for r in rows)
    not_assessed = sum(counts[s] for s in NOT_ASSESSED_STATUSES)
    assessed = counts.get("assessed", 0)
    return {
        "total_candidates": len(rows),
        "by_status": dict(sorted(counts.items())),
        # EC50 judged against a declared functional criterion is reported separately and is NEVER
        # pooled with Kd/Ki, so it is excluded from the concordance denominator by construction.
        "concordance_denominator": assessed,
        "functional_only_count": counts.get("assessed_functional", 0),
        "not_assessed_count": not_assessed,
        "gated_count": counts.get("gated", 0),
        "unmeasured_count": counts.get("unmeasured", 0),
        "disclosure": (
            f"{not_assessed} candidate(s) were not assessed for lack of a declared threshold or assay context; "
            f"dry-wet concordance rates must use a denominator of {assessed}, not {len(rows)}."
        ),
    }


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


class _SidecarLayerIndex:
    """Collision-safe single-layer sidecar index (never silently overwrites conflicting duplicate records)."""

    def __init__(self, layer_name: str, warnings_out: list[dict[str, str]]) -> None:
        self.layer_name = layer_name
        self.warnings_out = warnings_out
        self.rel_map: dict[str, dict[str, Any]] = {}
        self.dir_map: dict[tuple[str, str], dict[str, Any]] = {}
        self.stem_map: dict[str, dict[str, Any]] = {}
        self.ambiguous_rel: set[str] = set()
        self.ambiguous_dir: set[tuple[str, str]] = set()
        self.ambiguous_stem: set[str] = set()

    def _warn(self, src_label: str, msg: str) -> None:
        if len(self.warnings_out) < 24:
            self.warnings_out.append({"file": src_label, "error": msg})

    def _put_rel(self, key: str, rec: dict[str, Any], src_label: str) -> None:
        if key in self.ambiguous_rel:
            return
        prev = self.rel_map.get(key)
        if prev is not None and _canonical_rec_signature(prev) != _canonical_rec_signature(rec):
            self.ambiguous_rel.add(key)
            self.rel_map.pop(key, None)
            self._warn(src_label, f"{self.layer_name}: ambiguous duplicate record for '{key}' (skipped)")
            return
        self.rel_map[key] = rec

    def _put_dir(self, key: tuple[str, str], rec: dict[str, Any], src_label: str) -> None:
        if key in self.ambiguous_dir:
            return
        prev = self.dir_map.get(key)
        if prev is not None and _canonical_rec_signature(prev) != _canonical_rec_signature(rec):
            self.ambiguous_dir.add(key)
            self.dir_map.pop(key, None)
            self._warn(src_label, f"{self.layer_name}: ambiguous duplicate stem '{key[1]}' in '{key[0] or '.'}' (skipped)")
            return
        self.dir_map[key] = rec

    def _put_stem(self, stem: str, rec: dict[str, Any]) -> None:
        if stem in self.ambiguous_stem:
            return
        prev = self.stem_map.get(stem)
        if prev is not None and _canonical_rec_signature(prev) != _canonical_rec_signature(rec):
            self.ambiguous_stem.add(stem)
            self.stem_map.pop(stem, None)
            return
        self.stem_map[stem] = rec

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
            self._put_stem(stem, rec)

    def lookup(self, fpath: Path, base: Path, *, allow_bare_stem: bool = True) -> dict[str, Any] | None:
        try:
            rel_p = fpath.resolve().relative_to(base).as_posix()
            parent_rel = fpath.parent.resolve().relative_to(base).as_posix()
            if parent_rel == ".":
                parent_rel = ""
        except Exception:
            rel_p, parent_rel = fpath.name, ""
        no_ext = PurePosixPath(rel_p).with_suffix("").as_posix()
        if rel_p in self.ambiguous_rel or no_ext in self.ambiguous_rel or (parent_rel, fpath.stem) in self.ambiguous_dir:
            return _AMBIGUOUS_SIDECAR
        hit = self.rel_map.get(rel_p) or self.rel_map.get(no_ext) or self.dir_map.get((parent_rel, fpath.stem))
        if hit is not None:
            return hit
        if not allow_bare_stem or fpath.stem in self.ambiguous_stem:
            return None
        return self.stem_map.get(fpath.stem)


def _merge_assay_layers(overlay: dict[str, Any] | None, base_rec: dict[str, Any] | None) -> dict[str, Any] | None:
    """Field-level merge of AssayLink `*_wetlab_overlay.json` and `assay_link.json` without losing complementary fields."""
    if overlay is _AMBIGUOUS_SIDECAR or base_rec is _AMBIGUOUS_SIDECAR:
        return None
    if overlay is None and base_rec is None:
        return None
    if overlay is None:
        return dict(base_rec) if base_rec is not None else None
    if base_rec is None:
        return dict(overlay)

    # Start from overlay, then layer non-null base fields on top (preserving complementary fields from both!)
    merged: dict[str, Any] = dict(overlay)
    for k, v in base_rec.items():
        if v is not None and v != "" and v != []:
            merged[k] = v

    # Merge alarms deterministically (union sorted)
    alarms = sorted(set(_safe_str_list(overlay.get("qc_alarms")) + _safe_str_list(base_rec.get("qc_alarms"))))
    if alarms:
        merged["qc_alarms"] = alarms

    # Strict boolean safety: False in EITHER layer propagates!
    fdr_o = _safe_bool(overlay.get("fdr_pass"), None)
    fdr_b = _safe_bool(base_rec.get("fdr_pass"), None)
    if fdr_o is False or fdr_b is False:
        merged["fdr_pass"] = False
    elif fdr_b is not None:
        merged["fdr_pass"] = fdr_b
    elif fdr_o is not None:
        merged["fdr_pass"] = fdr_o

    koff_o = _safe_bool(overlay.get("k_off_identifiable"), None)
    koff_b = _safe_bool(base_rec.get("k_off_identifiable"), None)
    if koff_o is False or koff_b is False:
        merged["k_off_identifiable"] = False
    elif koff_b is not None:
        merged["k_off_identifiable"] = koff_b
    elif koff_o is not None:
        merged["k_off_identifiable"] = koff_o

    # Preserve both `overall_qc` and `assay_status` so stricter QC failure always wins downstream
    if overlay.get("overall_qc") is not None and base_rec.get("overall_qc") is None:
        merged["overall_qc"] = overlay["overall_qc"]
    if base_rec.get("assay_status") is not None:
        merged["assay_status"] = base_rec["assay_status"]
    elif overlay.get("assay_status") is not None:
        merged["assay_status"] = overlay["assay_status"]

    # Merge notes if distinct
    notes = [
        str(x).strip()
        for x in (base_rec.get("assay_note") or base_rec.get("note"), overlay.get("assay_note") or overlay.get("note"))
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
    bundle_idx = _SidecarLayerIndex("figdock", sidecar_warnings)
    assay_overlay_idx = _SidecarLayerIndex("assay_overlay", sidecar_warnings)
    assay_base_idx = _SidecarLayerIndex("assay_base", sidecar_warnings)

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
                    if len(sidecar_warnings) < 24:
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
            if len(sidecar_warnings) < 24:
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


def _assay_number(meta: dict[str, Any], *preferred_keys: str) -> float | None:
    """Read a numeric assay field, tolerating AssayLink key-casing variants (`ic50_nm`, `IC50_nM`, `ic50_nM`).

    Explicit `preferred_keys` win in the order given; only then is a case-insensitive match tried,
    scanning in sorted key order so the result stays deterministic when a file carries two spellings.
    """
    for key in preferred_keys:
        if key in meta:
            val = _safe_float(meta.get(key))
            if val is not None:
                return val
    wanted = {k.casefold() for k in preferred_keys}
    for key in sorted(meta):
        if key.casefold() in wanted:
            val = _safe_float(meta.get(key))
            if val is not None:
                return val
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
                if len(sidecar_warnings) < 24:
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
    affinity_threshold_nm: float | None = None,
    functional_threshold_nm: float | None = None,
    ambiguous_band_factor: float | None = None,
) -> dict[str, Any]:
    """Scan a heterogeneous folder of Boltz-2/BoltzGen/RFD3/BindCraft/Chai-1/Protenix-v1/AF3/PDB complexes.

    `affinity_threshold_nm` overrides the declared project convention for Kd / Ki (and for Ki derived
    from IC50) for this project or batch; `functional_threshold_nm` declares an EC50 criterion, which
    is absent by default. Both are written back into every row and into `result["wet_potency_policy"]`
    so any downstream figure can state which line it used.
    """
    policy = WetPotencyPolicy.resolve(
        affinity_threshold_nm=affinity_threshold_nm,
        functional_threshold_nm=functional_threshold_nm,
        ambiguous_band_factor=ambiguous_band_factor,
    )
    base = Path(folder).expanduser().resolve()
    if not base.exists() or not base.is_dir():
        raise FileNotFoundError(f"Triage folder does not exist: {base}")

    s_store = store or StructureStore()
    ix_eng = interaction_engine or InteractionEngine()
    rules = InteractionRuleSpec(show_imhb=True)
    sidecar_warnings: list[dict[str, str]] = []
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
    unique_files = list(dict.fromkeys(found))[: max(1, min(eff_max, 500))]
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
        ov_meta = assay_overlay_index.lookup(fpath, base, allow_bare_stem=allow_bare)
        bs_meta = assay_base_index.lookup(fpath, base, allow_bare_stem=allow_bare)
        a_meta = _merge_assay_layers(ov_meta, bs_meta)
        assay_summary: dict[str, Any] | None = None
        if isinstance(a_meta, dict):
            k_off_ok = _safe_bool(a_meta.get("k_off_identifiable"), True)
            fdr_ok = _safe_bool(a_meta.get("fdr_pass"), None)
            alarms = _safe_str_list(a_meta.get("qc_alarms"))
            if fdr_ok is False and "fdr_failed" not in alarms:
                alarms.append("fdr_failed")

            raw_status_s = str(a_meta.get("assay_status") or a_meta.get("status") or "").strip()[:48] or None
            raw_ov_qc_s = str(a_meta.get("overall_qc") or "").strip()[:48] or None
            qc_cls_1 = _classify_qc_token(raw_status_s)
            qc_cls_2 = _classify_qc_token(raw_ov_qc_s)
            qc_candidates = [c for c in (qc_cls_1, qc_cls_2) if c is not None]
            qc_status = max(qc_candidates, key=lambda c: _QC_SEVERITY[c]) if qc_candidates else None
            if fdr_ok is False:
                qc_status = "FAIL"
            qc_pass: bool | None = (
                False if qc_status == "FAIL" else (True if qc_status in ("PASS", "WARN") else None)
            )
            a_status = raw_status_s or qc_status or raw_ov_qc_s

            raw_kd = _assay_number(a_meta, "kd_nm", "Kd_nM")
            kd_nm = raw_kd if (k_off_ok is not False and raw_kd is not None and raw_kd > 0) else None
            kd_ub = _assay_number(a_meta, "kd_nm_upper_bound")
            if kd_ub is not None and kd_ub <= 0:
                kd_ub = None
            raw_ic50 = _assay_number(a_meta, "ic50_nm", "IC50_nM")
            raw_ec50 = _assay_number(a_meta, "ec50_nm", "EC50_nM")
            raw_ki = _assay_number(a_meta, "ki_nm", "Ki_nM")

            if a_meta.get("xc50_nm") is not None:
                xc_val = _safe_float(a_meta.get("xc50_nm"))
                if xc_val is not None and xc_val > 0:
                    xm_raw = str(a_meta.get("xc50_metric") or "").strip().upper()
                    if xm_raw == "IC50" and raw_ic50 is None:
                        raw_ic50 = xc_val
                    elif xm_raw == "EC50" and raw_ec50 is None:
                        raw_ec50 = xc_val
                    elif xm_raw == "KD" and kd_nm is None and k_off_ok is not False:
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

            # Cheng-Prusoff assay context, carried per record so the experiment dependence of an
            # IC50 enters the conversion explicitly rather than hiding in a per-assay config table.
            # Accepted in either camelCase-unit or lowercase spelling; never unit-guessed.
            cp_ctx = {
                "substrate_conc_uM": _pick_first_float(
                    a_meta.get("substrate_conc_uM"), a_meta.get("substrate_conc_um")
                ),
                "km_uM": _pick_first_float(a_meta.get("km_uM"), a_meta.get("km_um")),
                "tracer_conc_nM": _pick_first_float(
                    a_meta.get("tracer_conc_nM"), a_meta.get("tracer_conc_nm")
                ),
                "tracer_kd_nM": _pick_first_float(a_meta.get("tracer_kd_nM"), a_meta.get("tracer_kd_nm")),
            }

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

            alarms = sorted(dict.fromkeys(alarms))
            raw_note = str(a_meta.get("assay_note") or a_meta.get("note") or "").strip()
            a_note = (raw_note or "; ".join(alarms))[:240] or None
            plate_s = str(a_meta.get("plate") or "").strip()[:48] or None
            well_s = str(a_meta.get("well") or "").strip()[:16] or None
            spr_m = str(a_meta.get("spr_model") or a_meta.get("spr_recommended_model") or "").strip()[:32] or None
            if any(x is not None for x in (kd_nm, kd_ub, ic50_nm, ec50_nm, ki_nm, tm_c, monomer_pct, a_status)) or alarms:
                assay_summary = {
                    "kd_nm": kd_nm,
                    "kd_nm_upper_bound": kd_ub,
                    "ic50_nm": ic50_nm,
                    "ec50_nm": ec50_nm,
                    "ki_nm": ki_nm,
                    "affinity_metric": affinity_metric,
                    "affinity_censored": affinity_censored,
                    **cp_ctx,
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
        }
        row["composite_score"] = _composite_triage_score(row, anchor_total=len(anchor_norm))
        row["scoring_scale"] = (
            "ai_confidence_plus_interface"
            if (row["ipsae"] is not None or row["iptm"] is not None)
            else "interface_geometry"
        )
        # ---------------------------------------------------------------
        # Dry-side strength: computed unconditionally so candidates whose only wet readout is an
        # unassessable IC50 / EC50 still expose their dry evidence instead of silently losing it.
        vina_v = _safe_float(row.get("vina_kcal_mol"))
        ipsae_v = _safe_float(row.get("ipsae"))
        iptm_v = _safe_float(row.get("iptm"))
        if vina_v is not None:
            dry_strong = vina_v <= -7.5
            dry_basis = "vina_kcal_mol"
        elif ipsae_v is not None:
            dry_strong = ipsae_v >= 0.55
            dry_basis = "ipsae"
        elif iptm_v is not None:
            dry_strong = iptm_v >= 0.65
            dry_basis = "iptm"
        else:
            dry_strong = float(row["composite_score"]) >= 0.55
            dry_basis = "composite_score"
        row["dry_strong"] = dry_strong
        row["dry_strength_basis"] = dry_basis

        # ---------------------------------------------------------------
        # Wet readout. One threshold, acting only on comparable equilibrium constants; IC50 reaches
        # that channel only through an explicit Cheng-Prusoff conversion driven by the record's own
        # context; EC50 never reaches it at all.
        wet_readout = _wet_potency_readout(assay_summary, policy)
        row["wet_affinity_metric"] = wet_readout["metric"] if wet_readout else None
        row["wet_affinity_reported_metric"] = wet_readout["reported_metric"] if wet_readout else None
        row["wet_affinity_value_nm"] = wet_readout["value_nm"] if wet_readout else None
        row["wet_affinity_reported_value_nm"] = wet_readout["reported_value_nm"] if wet_readout else None
        row["wet_affinity_censored"] = wet_readout["censored"] if wet_readout else None
        row["wet_affinity_label"] = wet_readout["label"] if wet_readout else None
        # The affinity column stays strictly Kd/Ki (incl. Ki derived from IC50). A functional EC50
        # call is reported in `functional_potency_call` and nowhere else, so no downstream consumer
        # can read it as an affinity verdict.
        row["wet_potency_call"] = (
            wet_readout["call"] if (wet_readout and not wet_readout["is_functional"]) else None
        )
        row["wet_potency_threshold_nm"] = wet_readout["threshold_nm"] if wet_readout else None
        row["wet_potency_threshold_source"] = wet_readout["threshold_source"] if wet_readout else None
        row["wet_affinity_derived_from"] = wet_readout["derived_from"] if wet_readout else None
        row["wet_affinity_conversion"] = wet_readout["conversion"] if wet_readout else None
        row["functional_potency_call"] = None

        # `dry_wet_concordance` carries ONLY statements about the candidate. Anything FigMOL cannot
        # judge goes to the separate, neutral `wet_assessment_status` channel with a `detail` that
        # names the missing INPUT -- never a verdict dressed up as one of the concordance values.
        concordance: str | None = "unpaired"
        assessment_status = "unmeasured"
        assessment_detail: str | None = None
        if assay_summary is not None:
            qc_pass_flag = assay_summary.get("qc_pass")
            fdr_pass_flag = assay_summary.get("fdr_pass")
            if qc_pass_flag is False or fdr_pass_flag is False:
                concordance = "assay_qc_fail"
                assessment_status = "gated"
                assessment_detail = "Assay QC/FDR gate failed; no dry-wet comparison is attempted"
            elif row.get("pb_valid") is False:
                concordance = "dry_pose_fail"
                assessment_status = "gated"
                assessment_detail = "PoseBusters validity gate failed; no dry-wet comparison is attempted"
            elif wet_readout is None:
                assessment_detail = "No affinity or potency value reported for this candidate"
            elif wet_readout["is_functional"]:
                # EC50 is permanently out of the affinity channel: no conversion to affinity exists.
                # A declared functional criterion yields a functional call only, and that call is
                # NEVER pooled into any dry-wet concordance statistic.
                concordance = None
                row["functional_potency_call"] = wet_readout["call"]
                assessment_status = wet_readout["status"]
                assessment_detail = wet_readout["detail"]
            elif wet_readout["call"] in ("strong", "weak"):
                assessment_status = "assessed"
                wet_strong = wet_readout["call"] == "strong"
                if dry_strong and wet_strong:
                    concordance = "concordant_hit"
                elif dry_strong and not wet_strong:
                    concordance = "dry_false_positive"
                elif not dry_strong and wet_strong:
                    concordance = "wet_surprise"
                else:
                    concordance = "concordant_inactive"
            else:
                # `ambiguous`, `indeterminate` (censored above the line) or no threshold at all:
                # not a conclusion about the candidate, so it must not occupy the concordance column.
                concordance = None
                assessment_status = wet_readout["status"]
                assessment_detail = wet_readout["detail"]
        row["dry_wet_concordance"] = concordance
        row["wet_assessment_status"] = assessment_status
        row["wet_assessment_detail"] = assessment_detail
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
    wet_summary = _summarize_wet_assessment(rows)

    return {
        "folder": str(base),
        "wet_potency_policy": policy.as_dict(),
        "wet_assessment_summary": wet_summary,
        "scanned_count": len(unique_files),
        "succeeded_count": len(rows),
        "error_count": len(errors),
        "errors": errors[:10],
        "sidecar_warning_count": len(sidecar_warnings),
        "sidecar_warnings": sidecar_warnings[:24],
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
        "wet_assessment_status", "wet_assessment_detail", "dry_strong", "dry_strength_basis",
        "assay_plate", "assay_well", "assay_affinity_metric", "assay_affinity_censored",
        "wet_affinity_metric", "wet_affinity_reported_metric", "wet_affinity_value_nm",
        "wet_affinity_reported_value_nm", "wet_affinity_label", "wet_affinity_derived_from",
        "wet_potency_call", "functional_potency_call",
        "wet_potency_threshold_nm", "wet_potency_threshold_source",
        "assay_substrate_conc_uM", "assay_km_uM", "assay_tracer_conc_nM", "assay_tracer_kd_nM",
        "assay_kd_nm", "assay_kd_upper_bound_nm", "assay_ic50_nm", "assay_ec50_nm",
        "assay_ki_nm", "assay_tm_c", "assay_monomer_pct", "assay_qc_status", "assay_qc_pass", "assay_fdr_pass",
        "assay_status", "assay_note",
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
            out_r["assay_substrate_conc_uM"] = af.get("substrate_conc_uM")
            out_r["assay_km_uM"] = af.get("km_uM")
            out_r["assay_tracer_conc_nM"] = af.get("tracer_conc_nM")
            out_r["assay_tracer_kd_nM"] = af.get("tracer_kd_nM")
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
        writer.writerow([sanitize_csv_cell(out_r.get(col)) for col in cols])
    return buf.getvalue()
