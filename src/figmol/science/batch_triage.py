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
import warnings
from collections import Counter
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from decimal import ROUND_HALF_UP, Decimal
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
_QC_SEVERITY = {"FAIL": 4, "UNRECOGNIZED": 3, "WARN": 2, "PASS": 1}
# AssayLink and table-export placeholders. ND can mean "not detected" and must stay unreadable.
_QC_UNSET_TOKENS = frozenset({
    "", "UNMEASURED", "UNSPECIFIED", "UNTESTED", "NOT_TESTED", "NA", "N/A", "NAN", "NONE", "NULL",
})


def _has_nonempty_value(raw: Any) -> bool:
    """Distinguish a supplied gate reading from a missing or explicitly unmeasured value."""
    if raw is None or (isinstance(raw, float) and not math.isfinite(raw)):
        return False
    if isinstance(raw, str):
        token = unicodedata.normalize("NFKC", raw).strip().upper()
        return token != "-" and re.sub(r"[\s-]+", "_", token) not in _QC_UNSET_TOKENS
    return True


def _classify_bool_gate_value(raw: Any) -> bool | None:
    """Classify a boolean safety gate (`fdr_pass`, `k_off_identifiable`) on the same QC vocabulary.

    Explicit failure tokens (`False`, `0`, `"false"`, `"no"`, `"fail"`, `"invalid"`, `"reject"`, ...)
    return `False`; explicit pass tokens (`True`, `1`, `"true"`, `"yes"`, `"pass"`, `"valid"`, ...)
    return `True`. Anything else — unset/blank OR an unrecognized non-empty value — returns `None`,
    so callers can distinguish silence from an unrecognized token and emit an alarm for the latter.
    """
    cls = _classify_qc_value(raw)
    if cls == "FAIL":
        return False
    if cls == "PASS":
        return True
    return None


def _classify_qc_value(raw: Any) -> str | None:
    """Classify a QC verdict in ANY of the shapes labs actually send it.

    Booleans and 0/1 are a real spelling of a QC verdict (`overall_qc: false`), and used to be
    dropped entirely: `str(value or "")` turns `False` and `0` into the empty string, so a boolean
    FAIL was simply not a failure route. Strings and booleans now share one decision path.
    """
    if isinstance(raw, bool):
        return "PASS" if raw else "FAIL"
    if isinstance(raw, (int, float)) and not isinstance(raw, bool):
        if isinstance(raw, float) and not math.isfinite(raw):
            return None
        if raw in (0, 1):
            return "PASS" if raw == 1 else "FAIL"
        return None
    if isinstance(raw, str):
        tok = raw.strip().lower()
        if tok in ("false", "no", "0"):
            return "FAIL"
        if tok in ("true", "yes", "1"):
            return "PASS"
    return _classify_qc_token(raw)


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


_SIDECAR_WARNING_LIMIT = 24


class _SidecarWarnings:
    """Bounded sidecar warning sink with exactly two ways in.

    Deliberately NOT a list. The retained entries are private and there is no `append`, so the
    mistake this class exists to prevent cannot be written: adding an explanation of an existing
    finding as a SEPARATE warning, which the retention cap can then drop on its own, leaving the
    finding stated but unexplained. The only operations are `warn()` (state a new finding) and
    `amend()` (say more about a finding already stated, via the handle `warn` returned), so a
    caller wanting to elaborate has nothing else to reach for.

    Capping the retained entries keeps the payload (and the UI tooltip) from being flooded, but a
    cap that silently discarded the overflow would make a user believe `total` problems are all the
    problems there are. `total` keeps counting past the cap, and stays truthful even when the entry
    the cap drops is an important one.
    """

    def __init__(self) -> None:
        self._items: list[dict[str, str]] = []
        self.total = 0

    def warn(self, file: str, error: str) -> dict[str, str] | None:
        """State a finding. Returns the retained entry, or None if the cap dropped it.

        The return value is the ONLY handle for saying more about this finding later.
        """
        self.total += 1
        # One slot is RESERVED for the "N more not shown" notice, so the notice lives inside the
        # cap and can never be the thing a consumer's own cap cuts off.
        if len(self._items) < _SIDECAR_WARNING_LIMIT - 1:
            item = {"file": file, "error": error}
            self._items.append(item)
            return item
        return None

    @staticmethod
    def amend(entry: dict[str, str] | None, extra: str) -> None:
        """Say more about a finding already stated, so the cap cannot separate the two.

        A None handle means the cap dropped the finding; its explanation goes with it, which is
        correct -- there is nothing left for the explanation to attach to, and `total` still counts
        the finding so the user knows something is hidden.
        """
        if entry is not None:
            entry["error"] += extra

    def __len__(self) -> int:
        return len(self._items)

    def __iter__(self) -> Iterator[dict[str, str]]:
        return iter(self._items)

    @property
    def suppressed(self) -> int:
        return max(0, self.total - len(self._items))

    def entries(self) -> list[dict[str, str]]:
        """Retained warnings, with the truncation notice as the guaranteed last entry.

        Never longer than `_SIDECAR_WARNING_LIMIT`, so applying that cap again is a no-op.
        """
        out = list(self._items)
        if self.suppressed:
            out.append(
                {
                    "file": "(sidecar warning cap)",
                    "error": (
                        f"{self.suppressed} more sidecar warning(s) not shown "
                        f"({self.total} total, showing first {len(self._items)})"
                    ),
                }
            )
        return out


def _warning_total(warnings_out: _SidecarWarnings) -> int:
    """True problem count, including entries dropped by the retention cap."""
    return warnings_out.total


# Identifier fields, highest precedence first. `rel_path` / `complex_cif` / `filename` are *path-like*
# by contract and must be strings; the rest are opaque names that real exporters legitimately emit as
# JSON/CSV numbers (`"candidate_id": 123`).
_SIDECAR_PATH_ID_KEYS: frozenset[str] = frozenset({"rel_path", "complex_cif", "filename"})
_SIDECAR_ID_KEYS: tuple[str, ...] = (
    "rel_path",
    "complex_cif",
    "candidate_id",
    "construct_id",
    "name",
    "stem",
    "filename",
    "design",
    "pose_id",
    "ligand_id",
)


def _coerce_sidecar_raw_id(value: Any, *, path_like: bool = False) -> tuple[str | None, str | None]:
    """Coerce a sidecar identifier field to the string form the index expects.

    Sidecar ids are path-like strings by contract (see `_normalize_safe_sidecar_id`), but real
    AssayLink/FigDock exports frequently emit a purely numeric `candidate_id` as a JSON/CSV number
    (`123` instead of `"123"`). An integral scalar has exactly one unambiguous string spelling, so it
    is normalized; anything else (non-integral float, bool, list, dict, ...) is *rejected with a
    reason* rather than blanket-stringified, which would mask genuinely malformed records.

    `path_like=True` marks a field that must be a real relative path (`rel_path`, `complex_cif`,
    `filename`). A bare number is never a valid path, so coercing one there would mint a bogus id
    (`0` -> `"0"`) that shadows a perfectly good `candidate_id` further down the precedence chain.
    Such a value is rejected with a reason instead, letting the chain continue.

    Returns `(normalized_id, rejection_reason)`; `(None, None)` means "field absent/empty, keep
    looking" and is not an error.
    """
    if value is None:
        return None, None
    if isinstance(value, str):
        s = value.strip()
        return (s, None) if s else (None, None)
    if isinstance(value, bool):
        return None, f"non-identifier boolean id {value!r}"
    if isinstance(value, (int, float)):
        if path_like:
            return None, f"numeric value {value!r} where a relative path was expected"
        if isinstance(value, float):
            if not (math.isfinite(value) and value.is_integer()):
                return None, f"non-integral numeric id {value!r}"
            return str(int(value)), None
        return str(value), None
    return None, f"unsupported id type {type(value).__name__}"


# ---------------------------------------------------------------------------
# Wet-lab potency policy
# ---------------------------------------------------------------------------
# There is exactly ONE numeric threshold in FigMOL, and it acts on directly comparable equilibrium
# constants (Kd / Ki). Assay dependence is NOT modelled by a per-assay lookup table -- a table of
# {SPR: 50, FP: 200, ...} would just relocate the guesswork into configuration. Instead each record
# carries its own experimental context and that context enters either an explicit conversion
# (`cheng_prusoff_ki_nm`) or an explicit gate (`classify_inhibition_mode`).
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

# Kd and Ki share this one line, and that is CORRECT rather than an approximation. For a competitive
# inhibitor, Ki IS the dissociation constant of the inhibitor-target complex: the inhibitor binds at
# the substrate site, and its Ki for the free enzyme is by definition the Kd of that inhibitor.
# Giving Ki a different number would assert that "strong binding" means something different for Ki
# than for Kd, which is false.
#
# What genuinely differs is the ERROR BUDGET, not the central quantity: a Ki arrives by a dirtier
# route (the inhibition mode must be correctly identified, Km must be accurate, and a Cheng-Prusoff
# conversion drags in the errors of [S] and Km as well), so its confidence interval is wider while
# its centre is unchanged. "Wider interval" is expressed by the ambiguous band and by the direct vs
# derived split in the concordance summary -- never by moving the threshold.
#
# The real gate for Ki is the INHIBITION MODE, which is an admission question, not a threshold
# question: see `classify_inhibition_mode`. `WetPotencyPolicy.ki_threshold_nm` exists as a
# deliberately EMPTY configuration slot -- see the docstring there before filling it in.

# Soft-zone width for the ambiguous band. 10x is a judgement call, not a derived quantity; 3x is the
# defensible floor (the commonly cited order of magnitude for cross-platform / cross-lab Kd
# reproducibility) for projects that want to be more decisive. What matters is that this floor
# exists, is named, is overridable and is written back into the output -- exactly the requirements
# placed on the threshold itself.
AMBIGUOUS_BAND_FACTOR = 10.0
AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR = 3.0

# EC50 is permanently excluded from the affinity channel and has NO conversion to affinity: receptor
# reserve, signal amplification, intrinsic activity and permeability all sit in between and each is
# an unknown. A functional gate exists ONLY when a project declares a scoped `Ec50Criterion`; there
# is deliberately NO default value of any kind. See `Ec50Criterion`.
FUNCTIONAL_THRESHOLD_DEFAULT_NM: None = None

# Back-compat view for callers that only need the resolved affinity cut per metric.
WET_POTENCY_THRESHOLD_NM: dict[str, float] = {m: AFFINITY_THRESHOLD_DEFAULT_NM for m in AFFINITY_METRICS}

CHENG_PRUSOFF_DERIVATION = "IC50 via Cheng-Prusoff"

# Only a competitive inhibitor's Ki is the dissociation constant of the inhibitor-target complex.
COMPETITIVE_MODE = "competitive"
# For these modes the reported "Ki" may be the constant of the ES complex (Ki' / alpha*Ki) rather
# than a dissociation constant for the free target. It is not comparable to Kd and its error is not
# quantifiable, so it is refused admission to the affinity channel outright.
NON_COMPARABLE_INHIBITION_MODES: tuple[str, ...] = ("non_competitive", "uncompetitive", "mixed")

_INHIBITION_MODE_ALIASES: dict[str, str] = {
    "competitive": COMPETITIVE_MODE,
    "comp": COMPETITIVE_MODE,
    "atp_competitive": COMPETITIVE_MODE,
    "substrate_competitive": COMPETITIVE_MODE,
    "non_competitive": "non_competitive",
    "noncompetitive": "non_competitive",
    "allosteric": "non_competitive",
    "uncompetitive": "uncompetitive",
    "mixed": "mixed",
    "mixed_type": "mixed",
}


def classify_inhibition_mode(raw: Any) -> tuple[str | None, bool]:
    """Normalize a reported inhibition mode to `(mode, recognized)`.

    `(None, True)` means nothing was reported -- the caller then proceeds under an explicit
    `assumed_competitive` flag. `(raw_token, False)` means something was reported that cannot be
    verified as competitive, which is NOT the same as unreported and must not be assumed away.
    """
    if raw is None:
        return None, True
    tok = str(raw).strip().lower().replace("-", "_").replace(" ", "_")
    while "__" in tok:
        tok = tok.replace("__", "_")
    if not tok:
        return None, True
    canon = _INHIBITION_MODE_ALIASES.get(tok)
    if canon is not None:
        return canon, True
    return tok[:32], False


def _require_override(name: str, raw: Any) -> float | None:
    """`None` means "not supplied". Anything else MUST parse to a finite number, or this raises.

    Silently falling back to the default on `nan` / `"abc"` / `""` loses the user's input twice: the
    value never takes effect, and the output then claims `source="default"`, so there is no way to
    discover that the override failed.
    """
    if raw is None:
        return None
    val = _safe_float(raw)
    if val is None or not math.isfinite(val):
        raise ValueError(
            f"{name} was supplied as {raw!r}, which is not a finite number. "
            f"Pass a positive number, or omit {name} entirely to use the declared default."
        )
    return val


@dataclass(frozen=True)
class Ec50Criterion:
    """A declared EC50 functional criterion. Every field is REQUIRED -- the scope is the point.

    This whole review round started because an unsourced `100` was inherited across three releases.
    Shipping a default EC50 value would simply manufacture the next inherited constant, so there is
    none. But requiring a declaration creates friction, and friction tempts people to type any
    number just to stop the UI saying "not assessed". The answer is not to relax the requirement but
    to make a declaration carry its own scope: a bare number is rejected, and `readout` plus
    `cell_system` must say which functional readout and which cell system the number applies to.
    That both discourages careless reuse and makes figure captions self-describing.

    Explicitly forbidden: any "soft default", e.g. flagging EC50 > 10 uM as "probably inactive in
    most functional contexts". That is still an undeclared criterion, only reworded.
    """

    value_nm: float
    readout: str
    cell_system: str

    @classmethod
    def parse(cls, raw: Any) -> Ec50Criterion | None:
        """Build from a mapping; `None` passes through. A bare number is rejected, with the reason."""
        if raw is None:
            return None
        if isinstance(raw, Ec50Criterion):
            return raw
        if isinstance(raw, (int, float)) and not isinstance(raw, bool):
            raise ValueError(
                "ec50_criterion must declare its scope, not just a number: pass "
                "{'value_nm': <nM>, 'readout': <which functional readout>, 'cell_system': <which cells>}"
            )
        if not isinstance(raw, dict):
            raise TypeError(f"ec50_criterion must be a mapping with value_nm/readout/cell_system, got {type(raw).__name__}")
        value = _safe_float(raw.get("value_nm"))
        readout = str(raw.get("readout") or "").strip()
        cell_system = str(raw.get("cell_system") or "").strip()
        missing = [
            name
            for name, ok in (("value_nm", value is not None and value > 0), ("readout", bool(readout)), ("cell_system", bool(cell_system)))
            if not ok
        ]
        if missing:
            raise ValueError(
                f"ec50_criterion is missing required scope field(s): {', '.join(missing)}. "
                "An EC50 criterion only means something together with the readout and cell system it was set for."
            )
        assert value is not None  # narrowed by the `missing` check above
        return cls(value_nm=value, readout=readout[:120], cell_system=cell_system[:120])

    def as_dict(self) -> dict[str, Any]:
        return {"value_nm": self.value_nm, "readout": self.readout, "cell_system": self.cell_system}

    def scope_label(self) -> str:
        return f"{_fmt_nm(self.value_nm)} nM ({self.readout}, {self.cell_system})"


@dataclass(frozen=True)
class WetPotencyPolicy:
    """Resolved, self-describing potency policy for one triage run."""

    affinity_threshold_nm: float = AFFINITY_THRESHOLD_DEFAULT_NM
    affinity_threshold_source: str = "default"
    affinity_threshold_basis: str = AFFINITY_THRESHOLD_BASIS
    ec50_criterion: Ec50Criterion | None = None
    ambiguous_band_factor: float = AMBIGUOUS_BAND_FACTOR
    ambiguous_band_source: str = "default"
    #: Set when the caller chose a width below `AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR`; surfaced in
    #: `as_dict()` so the weakened band is visible in the output, not only at call time.
    ambiguous_band_below_floor_warning: str | None = None
    # DELIBERATELY EMPTY -- do not fill this in.
    #
    # This slot is kept so the question stays answered rather than re-opened, and its emptiness is
    # the answer. A competitive inhibitor's Ki is the same thermodynamic quantity as Kd, so Kd and Ki
    # share `affinity_threshold_nm` and that is correct, not an approximation. What differs is the
    # error budget, which belongs to the ambiguous band and to the direct/derived concordance split.
    # The admission question for Ki is the inhibition mode, handled by `classify_inhibition_mode`.
    #
    # One project-level exception, which this slot is still NOT the right tool for: when the design
    # goal is occupancy in the presence of a physiological competitor, the practical meanings of Kd
    # and Ki diverge. ATP-competitive kinase inhibitors are the standard case -- intracellular [ATP]
    # of 1-5 mM is far above Km_ATP, so a 100 nM Ki corresponds to much weaker apparent cellular
    # potency. That is a project-level consideration and is handled by overriding the one
    # `affinity_threshold_nm`, never by globally splitting Ki from Kd.
    ki_threshold_nm: None = None

    @classmethod
    def resolve(
        cls,
        affinity_threshold_nm: float | None = None,
        ec50_criterion: Any = None,
        ambiguous_band_factor: float | None = None,
    ) -> WetPotencyPolicy:
        """Build a policy, marking every threshold as `default` / `user` / `undeclared`."""
        # An override that was SUPPLIED but cannot be parsed (nan, "abc", "") must never be swallowed
        # and must never be reported back as `default` -- that would tell the user the project
        # convention was applied when in fact their value was dropped on the floor.
        aff = _require_override("affinity_threshold_nm", affinity_threshold_nm)
        if aff is not None and aff <= 0:
            raise ValueError(f"affinity_threshold_nm must be > 0, got {affinity_threshold_nm!r}")
        band = _require_override("ambiguous_band_factor", ambiguous_band_factor)
        band_warning: str | None = None
        if band is not None:
            if band <= 1.0:
                # A factor of 1 collapses the soft zone to nothing, which silently switches the
                # convention-softness half of the ambiguous band off entirely. Disabling a safeguard
                # must not be reachable by passing an innocuous-looking number.
                raise ValueError(
                    f"ambiguous_band_factor must be > 1, got {ambiguous_band_factor!r}: a factor of"
                    f" {band:g} removes the soft zone altogether and disables the convention-softness"
                    f" half of the ambiguous band. The default is {AMBIGUOUS_BAND_FACTOR:g}x and"
                    f" {AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR:g}x is the defensible floor."
                )
            if band < AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR:
                # Allowed, but never silently: the documented floor has to bite somewhere.
                band_warning = (
                    f"ambiguous_band_factor={band:g}x is below the documented defensible floor of"
                    f" {AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR:g}x (the commonly cited order of magnitude for"
                    " cross-platform Kd reproducibility). Calls near the threshold will be more decisive"
                    " than the measurements support."
                )
                warnings.warn(band_warning, UserWarning, stacklevel=2)
        return cls(
            affinity_threshold_nm=aff if aff is not None else AFFINITY_THRESHOLD_DEFAULT_NM,
            affinity_threshold_source="user" if aff is not None else "default",
            ec50_criterion=Ec50Criterion.parse(ec50_criterion),
            ambiguous_band_factor=band if band is not None else AMBIGUOUS_BAND_FACTOR,
            ambiguous_band_source="user" if band is not None else "default",
            ambiguous_band_below_floor_warning=band_warning,
        )

    @property
    def functional_threshold_nm(self) -> float | None:
        """The declared EC50 value, or `None`. There is deliberately no default."""
        return self.ec50_criterion.value_nm if self.ec50_criterion else None

    @property
    def functional_threshold_source(self) -> str:
        return "user" if self.ec50_criterion else "undeclared"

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
            # Intentionally null; see the field comment on `WetPotencyPolicy.ki_threshold_nm`.
            "ki_threshold_nm": None,
            "ki_threshold_note": (
                "Intentionally empty: a competitive inhibitor's Ki is the same thermodynamic quantity as Kd, "
                "so both use affinity_threshold_nm. Ki is gated by inhibition mode, not by a separate number."
            ),
            "ec50_criterion": self.ec50_criterion.as_dict() if self.ec50_criterion else None,
            "functional_threshold_nm": self.functional_threshold_nm,
            "functional_threshold_source": self.functional_threshold_source,
            "functional_threshold_applies_to": list(FUNCTIONAL_METRICS),
            "ambiguous_band_factor": self.ambiguous_band_factor,
            "ambiguous_band_source": self.ambiguous_band_source,
            "ambiguous_band_defensible_floor": AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR,
            "ambiguous_band_below_floor": self.ambiguous_band_factor < AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR,
            "ambiguous_band_warning": self.ambiguous_band_below_floor_warning,
            "ambiguous_band_rule": "union: reported CI crosses the threshold OR value inside the soft zone",
            "ic50_conversion": CHENG_PRUSOFF_DERIVATION,
        }


def _fmt_nm(value: float) -> str:
    """Format a nanomolar concentration compactly without unit conversion (keeps every label in nM)."""
    return f"{value:g}"


# Plausibility envelopes for Cheng-Prusoff inputs. These are not precision limits -- they are
# absurdity filters. A `km_uM` of 1e-9 (one femtomolar Km) produced a Ki of 1.25e-8 nM that sailed
# through as `strong`; a conversion that cannot be sanity-checked must not be performed at all.
# The default direction is deliberate: when in doubt, DO NOT convert.
_PLAUSIBLE_CONC_UM = (1e-3, 1e5)      # 1 nM .. 100 mM, as uM
_PLAUSIBLE_CONC_NM = (1e-3, 1e8)      # 1 fM .. 100 mM, as nM
# [S]/Km and [L*]/Kd* run from ~1x to >100x in practice; 1e4 is already far outside any real design.
_PLAUSIBLE_SHIFT_FACTOR = 1e4


def _implausible(name: str, value: float, bounds: tuple[float, float], unit: str) -> str | None:
    """Return a human-readable reason if `value` is outside its plausibility envelope."""
    lo, hi = bounds
    if value <= 0:
        return f"{name} must be > 0, got {value:g} {unit}"
    if value < lo:
        return f"{name}={value:g} {unit} is implausibly small (below {lo:g} {unit}); check the units"
    if value > hi:
        return f"{name}={value:g} {unit} is implausibly large (above {hi:g} {unit}); check the units"
    return None


def cheng_prusoff_ki_nm(assay: dict[str, Any]) -> dict[str, Any] | None:
    """Convert a reported IC50 to Ki via Cheng-Prusoff when the record carries a SANE assay context.

    IC50 is not a property of the molecule: it is a joint product of the molecule and the assay
    design. The shift factor in the bracket is set by the tracer / substrate concentration the
    experimenter picked, and in practice ranges from ~1x to >100x, so one honest molecule can report
    IC50 values spanning two orders of magnitude. No fixed IC50 threshold can absorb that; the only
    sound fix is at the data layer.

    Supported contexts (both in the units named by the field, never guessed):
      * enzyme inhibition      `substrate_conc_uM` + `km_uM`   -> Ki = IC50 / (1 + [S]/Km)
      * competition binding    `tracer_conc_nM` + `tracer_kd_nM` -> Ki = IC50 / (1 + [L*]/Kd*)

    Both forms assume COMPETITIVE inhibition; the caller gates on that separately.

    Returns `None` when there is no usable context at all. When a context is present but cannot be
    trusted, returns `{"refused": True, "reason": ..., "code": ...}` so the caller can state WHY
    nothing was converted instead of silently reporting the raw IC50:

      * `implausible_context` -- a parameter is outside its plausibility envelope, or the resulting
        shift factor is absurd. Converting anyway would produce a confidently wrong number.
      * `conversion_context_conflict` -- BOTH contexts are supplied. A record carrying enzyme AND
        competition-binding parameters is itself evidence of a data problem (mis-entered, or two
        experiments merged), so FigMOL refuses to pick one silently and reports what each would give.

    The returned Ki is tagged with `derived_from` and is NEVER written into the measured `ki_nm`.
    """
    ic50 = _safe_float(assay.get("ic50_nm"))
    if ic50 is None or ic50 <= 0:
        return None

    sub_um = _pick_first_float(assay.get("substrate_conc_uM"), assay.get("substrate_conc_um"))
    km_um = _pick_first_float(assay.get("km_uM"), assay.get("km_um"))
    tracer_nm = _pick_first_float(assay.get("tracer_conc_nM"), assay.get("tracer_conc_nm"))
    tracer_kd_nm = _pick_first_float(assay.get("tracer_kd_nM"), assay.get("tracer_kd_nm"))

    has_enzyme = sub_um is not None and km_um is not None
    has_binding = tracer_nm is not None and tracer_kd_nm is not None
    if not has_enzyme and not has_binding:
        return None

    def _build(mode: str, numer: float, denom: float, context: dict[str, float]) -> dict[str, Any] | str:
        checks = (
            _implausible(*(("substrate_conc_uM", numer, _PLAUSIBLE_CONC_UM, "uM") if mode == "enzyme_inhibition" else ("tracer_conc_nM", numer, _PLAUSIBLE_CONC_NM, "nM"))),
            _implausible(*(("km_uM", denom, _PLAUSIBLE_CONC_UM, "uM") if mode == "enzyme_inhibition" else ("tracer_kd_nM", denom, _PLAUSIBLE_CONC_NM, "nM"))),
        )
        bad = [c for c in checks if c]
        if bad:
            return "; ".join(bad)
        shift = 1.0 + (numer / denom)
        if not math.isfinite(shift) or shift <= 0 or shift > _PLAUSIBLE_SHIFT_FACTOR:
            return (
                f"the resulting Cheng-Prusoff shift factor {shift:g}x is implausible"
                f" (above {_PLAUSIBLE_SHIFT_FACTOR:g}x); check that the two values share a consistent scale"
            )
        ki = ic50 / shift
        if not math.isfinite(ki) or ki <= 0:
            return f"the converted Ki ({ki:g} nM) is not a usable number"
        return {
            "ki_nm": ki,
            "shift_factor": shift,
            "mode": mode,
            "derived_from": CHENG_PRUSOFF_DERIVATION,
            "source_metric": "IC50",
            "source_value_nm": ic50,
            "context": context,
        }

    enzyme: dict[str, Any] | str | None = None
    if sub_um is not None and km_um is not None:
        enzyme = _build("enzyme_inhibition", sub_um, km_um, {"substrate_conc_uM": sub_um, "km_uM": km_um})
    binding: dict[str, Any] | str | None = None
    if tracer_nm is not None and tracer_kd_nm is not None:
        binding = _build("competition_binding", tracer_nm, tracer_kd_nm, {"tracer_conc_nM": tracer_nm, "tracer_kd_nM": tracer_kd_nm})

    # Both contexts present: never choose silently -- say what each would give and let a human decide.
    if has_enzyme and has_binding:
        def _describe(res: dict[str, Any] | str | None, label: str) -> str:
            if isinstance(res, dict):
                return f"{label} would give Ki~{_fmt_nm(res['ki_nm'])} nM ({_fmt_nm(res['shift_factor'])}x)"
            return f"{label} is unusable ({res})"

        return {
            "refused": True,
            "code": "conversion_context_conflict",
            "reason": (
                "This record carries BOTH an enzyme-inhibition context (substrate_conc_uM + km_uM) and a"
                " competition-binding context (tracer_conc_nM + tracer_kd_nM), which usually means the"
                f" fields were mis-entered or two experiments were merged. {_describe(enzyme, 'Enzyme inhibition')};"
                f" {_describe(binding, 'competition binding')}. Remove the context that does not apply."
            ),
            "candidates": {
                "enzyme_inhibition": enzyme if isinstance(enzyme, dict) else None,
                "competition_binding": binding if isinstance(binding, dict) else None,
            },
        }

    result = enzyme if has_enzyme else binding
    if isinstance(result, dict):
        return result
    return {"refused": True, "code": "implausible_context", "reason": f"Cheng-Prusoff conversion refused: {result}"}


def reported_interval_nm(assay: dict[str, Any]) -> tuple[float, float] | None:
    """Read a reported confidence interval and/or replicate range in nM, taking the outer union."""
    lo = _pick_first_float(assay.get("ci_low_nm"), assay.get("ci_low_nM"), assay.get("value_ci_low_nm"))
    hi = _pick_first_float(assay.get("ci_high_nm"), assay.get("ci_high_nM"), assay.get("value_ci_high_nm"))
    ci: tuple[float, float] | None = None
    if lo is not None and hi is not None and lo > 0 and hi > 0:
        ci = (lo, hi) if lo <= hi else (hi, lo)
    rep_rng = assay.get("affinity_range_nm")
    rep: tuple[float, float] | None = None
    if isinstance(rep_rng, (list, tuple)) and len(rep_rng) == 2:
        rlo, rhi = _safe_float(rep_rng[0]), _safe_float(rep_rng[1])
        if rlo is not None and rhi is not None and rlo > 0 and rhi > 0:
            rep = (rlo, rhi) if rlo <= rhi else (rhi, rlo)
    if ci is not None and rep is not None:
        return (min(ci[0], rep[0]), max(ci[1], rep[1]))
    return ci or rep


def _band_call(
    value_nm: float,
    threshold_nm: float,
    band_factor: float,
    interval_nm: tuple[float, float] | None = None,
) -> tuple[str, str | None]:
    """Banded call as a UNION of two independent questions. Returns `(call, ambiguous_reason)`.

    Two things get conflated and must not be:

    1. **Measurement uncertainty** -- "is this value distinguishable from the threshold?" That is
       answered by the error the experiment actually reported, and the correct phrasing is "does the
       confidence interval cross the threshold?".
    2. **Softness of the threshold itself** -- "does a 2x difference in Kd mean anything for which
       design to push forward?" This has nothing to do with measurement error. The threshold is a
       convention, not a physical boundary, so even a perfectly measured 105 nM against 95 nM is not
       a meaningful distinction at a 100 nM convention line.

    So the rule is a UNION, never a fallback:
        ambiguous  iff  the reported interval crosses the threshold  OR  the value is in the soft
        zone -- whichever is wider.

    A fallback rule ("use the interval if reported, otherwise fall back to the soft zone") would
    give labs that report no error the WIDER ambiguous band and penalise labs that report error
    carefully with a narrower one: the sloppier the report, the harder it becomes to call a
    candidate weak. The union removes that inversion -- reporting an interval can only ever widen
    the ambiguous zone, never narrow it.
    """
    soft_high = threshold_nm * band_factor
    ci_crosses = interval_nm is not None and interval_nm[0] <= threshold_nm <= interval_nm[1]
    in_soft_zone = threshold_nm < value_nm < soft_high
    if ci_crosses and in_soft_zone:
        return "ambiguous", "ci_and_soft_zone"
    if ci_crosses:
        return "ambiguous", "reported_ci_crosses_threshold"
    if in_soft_zone:
        return "ambiguous", "soft_zone"
    return ("strong" if value_nm <= threshold_nm else "weak"), None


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
      `call`              `strong` / `ambiguous` / `weak` / `indeterminate`, or `None`;
      `status`            see `NOT_ASSESSED_STATUSES` plus `assessed` / `assessed_functional`;
      `detail`            actionable sentence naming the MISSING INPUT, never a verdict on the candidate;
      `inhibition_mode`, `assumed_competitive`, `interval_nm`, `ambiguous_reason`,
      `threshold_nm`, `threshold_source`, `derived_from`, `conversion`, `is_derived`.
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
    interval = reported_interval_nm(assay)

    conversion_refusal: dict[str, Any] | None = None
    unparseable_fields: list[str] = []
    if reported == "IC50":
        cp = cheng_prusoff_ki_nm(assay)
        if isinstance(cp, dict) and cp.get("refused"):
            # A context was supplied but cannot be trusted. Reporting the raw IC50 with a bare
            # "add [S] and Km" message would be misleading, since those fields ARE present.
            conversion_refusal = cp
            cp = None
            detail = str(cp_reason) if (cp_reason := conversion_refusal.get("reason")) else None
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
            # Cheng-Prusoff divides by a constant, so a reported IC50 interval scales with it.
            if interval is not None:
                shift = float(cp["shift_factor"])
                interval = (interval[0] / shift, interval[1] / shift)
        elif conversion_refusal is None:
            # "You did not fill this in" and "you filled it in with something unreadable" are
            # different problems. Telling someone to add Km when they already typed km_uM="abc"
            # sends them hunting for the wrong thing.
            bad_ctx = assay.get("unparseable_context_fields")
            if isinstance(bad_ctx, dict) and bad_ctx:
                spelled = ", ".join(f"{k}={v!r}" for k, v in sorted(bad_ctx.items()))
                unparseable_fields = sorted(bad_ctx)
                detail = (
                    f"Cheng-Prusoff context was supplied but could not be parsed as a number: {spelled}."
                    " Correct the value (plain decimal, in the unit named by the field) rather than adding the field again"
                )
            else:
                detail = "Add [S] and Km (substrate_conc_uM + km_uM), or tracer and tracer Kd (tracer_conc_nM + tracer_kd_nM), to convert to Ki via Cheng-Prusoff"

    # Inhibition-mode gate. This is an ADMISSION question, not a threshold question: only a
    # competitive inhibitor's Ki is the dissociation constant of the inhibitor-target complex and
    # therefore the same quantity as Kd. Applies to reported Ki and to Ki derived from an IC50,
    # since Cheng-Prusoff assumes competition too.
    mode_reported_empty = bool(assay.get("inhibition_mode_reported_empty"))
    inhibition_mode, mode_recognized = classify_inhibition_mode(
        assay.get("inhibition_mode") if "inhibition_mode" in assay else assay.get("inhibition_type")
    )
    assumed_competitive = False
    mode_blocks_affinity = False
    if metric == "Ki":
        if mode_reported_empty:
            # The field was present and blank. That is a defect in the record, not an absence, so
            # it must not take the benign `assumed_competitive` path.
            mode_blocks_affinity = True
            inhibition_mode = None
        elif inhibition_mode is None:
            # Unreported: proceed as competitive, but flag it so it can be peeled out of any
            # statistic separately rather than silently inflating the denominator.
            assumed_competitive = True
            inhibition_mode = COMPETITIVE_MODE
        elif not mode_recognized or inhibition_mode in NON_COMPARABLE_INHIBITION_MODES:
            mode_blocks_affinity = True

    threshold, threshold_source = pol.threshold_for(metric)
    rel = "<=" if censored else "="
    if derived_from is not None and conversion is not None:
        label = (
            f"IC50{rel}{_fmt_nm(float(conversion['source_value_nm']))} nM"
            f" -> Ki~{_fmt_nm(value)} nM (Cheng-Prusoff, {_fmt_nm(float(conversion['shift_factor']))}x)"
        )
    else:
        label = f"{reported}{rel}{_fmt_nm(reported_value)} nM"

    call: str | None = None
    ambiguous_reason: str | None = None
    if mode_blocks_affinity:
        status = "inhibition_mode_not_comparable"
        if mode_reported_empty:
            detail = (
                "inhibition_mode was reported but left empty, so competition cannot be verified."
                " An empty value is a defect in the record, not an absence, and is not treated as"
                f" unreported. Report one of: {COMPETITIVE_MODE}, {', '.join(NON_COMPARABLE_INHIBITION_MODES)}"
            )
        elif mode_recognized:
            detail = (
                f"Reported inhibition mode is {inhibition_mode}; the quoted Ki may be the constant of the"
                " ES complex (Ki' / alpha*Ki) rather than a dissociation constant for the free target,"
                " so it is not comparable to Kd and its error is not quantifiable"
            )
        else:
            detail = (
                f"Inhibition mode {inhibition_mode!r} is not recognized, so competition cannot be"
                f" verified. Report one of: {COMPETITIVE_MODE}, {', '.join(NON_COMPARABLE_INHIBITION_MODES)}"
            )
    elif threshold is None:
        if metric in FUNCTIONAL_METRICS:
            status = "threshold_undeclared"
            detail = detail or (
                f"No functional-potency criterion declared for {metric}; declare an ec50_criterion"
                " with value_nm, readout and cell_system to enable a call"
            )
        elif reported == "IC50":
            if conversion_refusal:
                status = str(conversion_refusal["code"])
            else:
                status = "context_unparseable" if unparseable_fields else "context_incomplete"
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
        call, ambiguous_reason = _band_call(value, threshold, pol.ambiguous_band_factor, interval)
        if call == "ambiguous":
            status = "ambiguous_band"
            soft_high = threshold * pol.ambiguous_band_factor
            if ambiguous_reason == "soft_zone":
                detail = (
                    f"{_fmt_nm(value)} nM sits inside the soft zone between the {_fmt_nm(threshold)} nM"
                    f" convention line and {_fmt_nm(soft_high)} nM; that line is a convention, not a physical"
                    " boundary, so this is not a meaningful distinction"
                )
            elif interval is not None:
                detail = (
                    f"The reported interval {_fmt_nm(interval[0])}-{_fmt_nm(interval[1])} nM crosses the"
                    f" {_fmt_nm(threshold)} nM line, so this value is not distinguishable from the threshold"
                )
                if ambiguous_reason == "ci_and_soft_zone":
                    detail += f", and it also sits inside the soft zone up to {_fmt_nm(soft_high)} nM"
        elif metric in FUNCTIONAL_METRICS:
            # A declared functional criterion yields a functional call, tracked under its own status
            # so it is structurally impossible to pool EC50 into an affinity concordance rate.
            status = "assessed_functional"
            scope = pol.ec50_criterion.scope_label() if pol.ec50_criterion else f"{_fmt_nm(threshold)} nM"
            detail = f"Judged against the declared {metric} criterion {scope}; excluded from dry-wet concordance"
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
        "is_derived": derived_from is not None,
        "inhibition_mode": inhibition_mode if metric == "Ki" else None,
        "assumed_competitive": assumed_competitive,
        "interval_nm": list(interval) if interval else None,
        "ambiguous_reason": ambiguous_reason,
        "conversion_refusal": conversion_refusal,
        "unparseable_context_fields": unparseable_fields or None,
        "is_functional": metric in FUNCTIONAL_METRICS,
    }


# These statuses allow no point-estimate call, even when all inputs were provided.
NOT_ASSESSED_STATUSES: tuple[str, ...] = (
    "missing_dry_evidence",
    "ambiguous_band",
    "censored_above_threshold",
    "context_incomplete",
    "context_unparseable",
    "conversion_context_conflict",
    "implausible_context",
    "inhibition_mode_not_comparable",
    "threshold_undeclared",
)

# A dry-wet pair agrees when dry and wet point the same way.
_CONCORDANT_VALUES = ("concordant_hit", "concordant_inactive")
_DISCORDANT_VALUES = ("dry_false_positive", "wet_surprise")

# Dry-side evidence types: physical docking energies, PAE interface confidence, global interface
# TM confidence, and geometry-only heuristic composite scores are NOT interchangeable scoring
# modalities. Pooling them into one dry-wet concordance denominator violates denominator homogeneity
# just as pooling direct Kd with Cheng-Prusoff derived Ki does on the wet side.
DRY_EVIDENCE_TYPE_ORDER: tuple[str, ...] = ("vina", "ipsae", "iptm", "composite")

DRY_STRENGTH_BASIS_TO_EVIDENCE_TYPE: dict[str, str] = {
    "vina_kcal_mol": "vina",
    "vina": "vina",
    "ipsae": "ipsae",
    "iptm": "iptm",
    "composite_score": "composite",
    "composite": "composite",
}

DRY_EVIDENCE_TYPE_METADATA: dict[str, dict[str, str]] = {
    "vina": {
        "basis": "vina_kcal_mol",
        "label": "Vina (docking energy)",
        "criterion": "vina_kcal_mol <= -7.5 kcal/mol",
        "category": "physics_docking_energy",
    },
    "ipsae": {
        "basis": "ipsae",
        "label": "ipSAE (PAE interface confidence)",
        "criterion": "ipsae >= 0.55",
        "category": "interface_pae_confidence",
    },
    "iptm": {
        "basis": "iptm",
        "label": "ipTM (structure interface confidence)",
        "criterion": "iptm >= 0.65",
        "category": "structure_confidence",
    },
    "composite": {
        "basis": "composite_score",
        "label": "Composite (interface geometry score)",
        "criterion": "composite_score >= 0.55",
        "category": "interface_geometry_composite",
    },
}


def _resolve_dry_evidence_type(row: dict[str, Any]) -> str:
    """Map a candidate row's dry-side strength basis to its canonical dry evidence type."""
    raw = row.get("dry_evidence_type")
    if raw is None or str(raw).strip() == "":
        raw = row.get("dry_strength_basis")
    if raw is None:
        return "unknown"
    tok = str(raw).strip().lower()
    if not tok:
        return "unknown"
    return DRY_STRENGTH_BASIS_TO_EVIDENCE_TYPE.get(tok, "unknown")


def _dry_evidence_sort_key(dtype: str) -> tuple[int, str]:
    idx = DRY_EVIDENCE_TYPE_ORDER.index(dtype) if dtype in DRY_EVIDENCE_TYPE_ORDER else len(DRY_EVIDENCE_TYPE_ORDER)
    return (idx, dtype)


def format_concordance_pct(rate: float | None, *, concordant: int | None = None, n: int | None = None) -> str:
    """Round half up from integer counts, or from the decimal rate for older callers."""
    if rate is None or not math.isfinite(rate):
        return "n/a"
    if concordant is not None and n is not None:
        return f"{(200 * concordant + n) // (2 * n)}%" if n > 0 else "n/a"
    return f"{(Decimal(str(rate)) * 100).to_integral_value(rounding=ROUND_HALF_UP)}%"


def _concordance_rate(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Agreement rate over an explicitly listed set of rows, always carrying its own `n`."""
    agree = sum(1 for r in rows if r.get("dry_wet_concordance") in _CONCORDANT_VALUES)
    disagree = sum(1 for r in rows if r.get("dry_wet_concordance") in _DISCORDANT_VALUES)
    n = agree + disagree
    return {
        "n": n,
        "concordant": agree,
        "discordant": disagree,
        "rate": (agree / n) if n else None,
    }


def _assumed_competitive_counts(direct: list[dict[str, Any]], derived: list[dict[str, Any]]) -> dict[str, int]:
    """Count only the rows admitted to these two disjoint wet tiers."""
    direct_flags = sum(1 for row in direct if row.get("wet_assumed_competitive"))
    derived_flags = sum(1 for row in derived if row.get("wet_assumed_competitive"))
    return {"direct": direct_flags, "derived": derived_flags, "including_derived": direct_flags + derived_flags}


def _concordance_scope_note(summary: dict[str, Any]) -> str:
    """Use the same denominators in the CLI, summary and exported caption."""
    flags = summary.get("assumed_competitive_counts")
    if flags is None:
        return ""
    head = summary["headline_concordance"]
    missing = summary["missing_dry_evidence_count"]
    exclusions = f" Excluded for missing dry evidence ({missing})." if missing else ""
    return (
        f"Assumed competitive inhibition by cohort (flagged of total) — "
        f"direct {flags['direct']} of {summary['direct_count']}, "
        f"derived {flags['derived']} of {summary['derived_count']}, "
        f"including derived {flags['including_derived']} of {summary['concordance_denominator']}, "
        f"headline {head['assumed_competitive_count']} of {head['n']}. "
        f"Separate count across all candidates {summary['assumed_competitive_count']} of "
        f"{summary['total_candidates']} (includes exclusions).{exclusions}"
    )


def _summarize_wet_assessment(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Count assessment outcomes and report concordance stratified on BOTH wet and dry evidence.

    A concordance rate is a headline number, so its denominator must be HOMOGENEOUS in evidence
    quality on both sides:

    1. **Wet side**: A Ki derived via Cheng-Prusoff carries the IC50 measurement error, the Km
       measurement error, the accuracy of [S], AND the assumption that inhibition is competitive.
       Worse, the conversion produces a SYSTEMATIC SHIFT rather than just extra noise. Both tiers
       are therefore reported, each with its own `n`:
         * `concordance_rate_direct`            -- directly measured Kd/Ki.
         * `concordance_rate_including_derived` -- plus Cheng-Prusoff derived Ki.
    2. **Dry side**: Vina docking energy (kcal/mol), Dunbrack ipSAE (PAE interface confidence),
       structure ipTM, and geometry-only composite fallback are distinct physical/statistical
       scoring modalities with non-comparable scales and error profiles. `by_dry_evidence_type`
       stratifies every assessed candidate into its exact dry evidence stratum so stratum counts
       strictly reconcile to the total denominator (`sum(stratum.direct.n) == direct.n` and
       `sum(stratum.including_derived.n) == concordance_denominator`).

    Headline policy (`headline_concordance`):
      * When dry-side evidence in the concordance denominator is homogeneous (`len == 1`),
        `dry_evidence_homogeneous=True`, `headline_rate_key="concordance_rate_direct"`, and the
        headline names that single dry evidence type over directly measured Kd/Ki.
      * When multiple dry-side evidence types coexist (`dry_evidence_homogeneous=False`),
        `headline_rate_key="by_dry_evidence_type"` so pooled rates are never mistaken for a
        homogeneous headline; `headline_concordance` reports the uniquely largest homogeneous
        direct stratum (`scope="largest_homogeneous_stratum"`) or declines to emit a single rate
        on ties / empty direct tiers (`scope="mixed_unpooled"`), while keeping the legacy
        `concordance_rate_direct` and `concordance_rate_including_derived` keys intact.
    """
    counts = Counter(str(r.get("wet_assessment_status") or "unmeasured") for r in rows)
    not_assessed = sum(counts[s] for s in NOT_ASSESSED_STATUSES)
    assessed_rows = [r for r in rows if r.get("wet_assessment_status") == "assessed"]
    direct_rows = [r for r in assessed_rows if not r.get("wet_affinity_is_derived")]
    derived_rows = [r for r in assessed_rows if r.get("wet_affinity_is_derived")]
    direct = _concordance_rate(direct_rows)
    including = _concordance_rate(assessed_rows)
    assumed_competitive_all = sum(1 for r in rows if r.get("wet_assumed_competitive"))
    censored_strong = counts.get("assessed_censored", 0)

    # Dry-side stratification across all candidates and across the assessed concordance denominator.
    all_dry_counts = Counter(_resolve_dry_evidence_type(r) for r in rows)
    dry_evidence_counts_all = {
        k: all_dry_counts[k] for k in sorted(all_dry_counts.keys(), key=_dry_evidence_sort_key)
    }
    assessed_by_dry: dict[str, list[dict[str, Any]]] = {}
    for r in assessed_rows:
        dtype = _resolve_dry_evidence_type(r)
        assessed_by_dry.setdefault(dtype, []).append(r)

    dry_evidence_types = sorted(assessed_by_dry.keys(), key=_dry_evidence_sort_key)
    by_dry_evidence_type: dict[str, dict[str, Any]] = {}
    for dtype in dry_evidence_types:
        d_assessed = assessed_by_dry[dtype]
        d_direct = [r for r in d_assessed if not r.get("wet_affinity_is_derived")]
        d_derived = [r for r in d_assessed if r.get("wet_affinity_is_derived")]
        meta = DRY_EVIDENCE_TYPE_METADATA.get(
            dtype,
            {
                "basis": dtype,
                "label": dtype,
                "criterion": "",
                "category": "unknown",
            },
        )
        by_dry_evidence_type[dtype] = {
            "dry_evidence_type": dtype,
            "dry_strength_basis": meta["basis"],
            "label": meta["label"],
            "criterion": meta["criterion"],
            "category": meta["category"],
            "candidate_count": all_dry_counts.get(dtype, len(d_assessed)),
            "direct_count": len(d_direct),
            "derived_count": len(d_derived),
            "assumed_competitive_counts": _assumed_competitive_counts(d_direct, d_derived),
            "direct": _concordance_rate(d_direct),
            "including_derived": _concordance_rate(d_assessed),
        }

    dry_evidence_homogeneous = len(dry_evidence_types) <= 1

    if len(dry_evidence_types) == 0:
        headline_rate_key = "concordance_rate_direct"
        headline_concordance: dict[str, Any] = {
            "scope": "empty",
            "dry_evidence_homogeneous": True,
            "dry_evidence_type": None,
            "dry_strength_basis": None,
            "wet_tier": "direct",
            "n": 0,
            "concordant": 0,
            "discordant": 0,
            "rate": None,
            "pooled_warning": None,
            "note": "No point-estimate assessed candidates available for dry-wet concordance.",
        }
        headline_disclosure = (
            "No single headline concordance rate is emitted for this batch because the directly measured "
            f"Kd/Ki denominator is 0 (batch-wide direct count=0, including Cheng-Prusoff derived Ki count={including['n']}, "
            f"{len(derived_rows)} derived). "
            "No dry-side concordance strata populated."
        )
    elif len(dry_evidence_types) == 1:
        sole_type = dry_evidence_types[0]
        sole_entry = by_dry_evidence_type[sole_type]
        headline_rate_key = "concordance_rate_direct"
        headline_concordance = {
            "scope": "homogeneous_batch",
            "dry_evidence_homogeneous": True,
            "dry_evidence_type": sole_type,
            "dry_strength_basis": sole_entry["dry_strength_basis"],
            "wet_tier": "direct",
            "n": direct["n"],
            "concordant": direct["concordant"],
            "discordant": direct["discordant"],
            "rate": direct["rate"],
            "pooled_warning": None,
            "note": (
                f"Homogeneous dry-side evidence ({sole_type}). Headline reports directly measured Kd/Ki "
                f"concordance (n={direct['n']})."
                if direct["n"]
                else f"No single headline concordance rate is available for {sole_type} because "
                "the directly measured Kd/Ki denominator is 0."
            ),
        }
        if direct["n"] > 0:
            headline_disclosure = (
                f"Dry-side evidence is homogeneous ({sole_type}). "
                f"Headline dry-wet concordance uses directly measured Kd/Ki only within {sole_type} (n={direct['n']}); "
                f"including Cheng-Prusoff derived Ki gives n={including['n']} "
                f"({len(derived_rows)} derived)."
            )
        else:
            headline_disclosure = (
                f"Dry-side evidence is homogeneous ({sole_type}), but no single headline concordance rate is emitted "
                f"because the directly measured Kd/Ki denominator is 0 (n=0); including Cheng-Prusoff derived Ki "
                f"gives n={including['n']} ({len(derived_rows)} derived)."
            )
    else:
        headline_rate_key = "by_dry_evidence_type"
        direct_strata = sorted(
            (t for t in dry_evidence_types if by_dry_evidence_type[t]["direct"]["n"] > 0),
            key=lambda t: (-by_dry_evidence_type[t]["direct"]["n"], _dry_evidence_sort_key(t)),
        )
        has_unique_largest = bool(direct_strata) and (
            len(direct_strata) == 1
            or by_dry_evidence_type[direct_strata[0]]["direct"]["n"]
            > by_dry_evidence_type[direct_strata[1]]["direct"]["n"]
        )
        strata_desc = ", ".join(
            f"{t} (direct n={by_dry_evidence_type[t]['direct']['n']}, incl. derived n={by_dry_evidence_type[t]['including_derived']['n']})"
            for t in dry_evidence_types
        )
        if has_unique_largest:
            top_type = direct_strata[0]
            top_entry = by_dry_evidence_type[top_type]
            top_direct = top_entry["direct"]
            other_types = [t for t in dry_evidence_types if t != top_type]
            headline_concordance = {
                "scope": "largest_homogeneous_stratum",
                "dry_evidence_homogeneous": False,
                "dry_evidence_type": top_type,
                "dry_strength_basis": top_entry["dry_strength_basis"],
                "wet_tier": "direct",
                "n": top_direct["n"],
                "concordant": top_direct["concordant"],
                "discordant": top_direct["discordant"],
                "rate": top_direct["rate"],
                "excluded_dry_evidence_types": other_types,
                "excluded_direct_n": direct["n"] - top_direct["n"],
                "pooled_warning": (
                    "Mixed dry-side evidence types cannot be pooled into one concordance rate; "
                    f"headline reports the largest homogeneous direct stratum ({top_type}, n={top_direct['n']}) only."
                ),
                "note": (
                    f"Mixed dry-side evidence ({', '.join(dry_evidence_types)}); do not pool across scoring modalities. "
                    f"Headline shows largest homogeneous direct stratum: {top_type} (n={top_direct['n']})."
                ),
            }
            headline_disclosure = (
                f"Dry-side evidence is HETEROGENEOUS ({strata_desc}); do not pool Vina/ipSAE/ipTM/composite "
                "into a single rate. Headline dry-wet concordance reports ONLY the largest homogeneous direct "
                f"Kd/Ki stratum: {top_type} (n={top_direct['n']}). Batch-wide totals (unpooled count reference only, "
                f"not a pooled headline rate): {direct['n']} directly measured Kd/Ki across all dry types, "
                f"{including['n']} including Cheng-Prusoff derived Ki ({len(derived_rows)} derived)."
            )
        else:
            max_direct_n = by_dry_evidence_type[direct_strata[0]]["direct"]["n"] if direct_strata else 0
            tied_types = (
                [t for t in dry_evidence_types if by_dry_evidence_type[t]["direct"]["n"] == max_direct_n]
                if max_direct_n > 0
                else []
            )
            headline_concordance = {
                "scope": "mixed_unpooled",
                "dry_evidence_homogeneous": False,
                "dry_evidence_type": None,
                "dry_strength_basis": None,
                "wet_tier": "direct",
                "n": 0,
                "concordant": 0,
                "discordant": 0,
                "rate": None,
                "tied_dry_evidence_types": tied_types,
                "pooled_warning": (
                    "Mixed dry-side evidence types cannot be pooled into one concordance rate "
                    f"and no single direct stratum is uniquely largest ({strata_desc}); "
                    "report each dry_evidence_type stratum separately."
                ),
                "note": (
                    f"Mixed dry-side evidence ({', '.join(dry_evidence_types)}); no single pooled headline emitted. "
                    "Inspect `by_dry_evidence_type` per stratum."
                ),
            }
            headline_disclosure = (
                f"Dry-side evidence is HETEROGENEOUS ({strata_desc}); do not pool Vina/ipSAE/ipTM/composite "
                "into a single rate. No single headline concordance rate is emitted for this batch because "
                "dry-side strata are tied or lack a uniquely largest direct Kd/Ki stratum; report each stratum in "
                "`by_dry_evidence_type` separately. Batch-wide totals (unpooled count reference only, not a pooled "
                f"headline rate): {direct['n']} directly measured Kd/Ki across all dry types, {including['n']} "
                f"including Cheng-Prusoff derived Ki ({len(derived_rows)} derived)."
            )

    headline_type = headline_concordance["dry_evidence_type"]
    headline_concordance["assumed_competitive_count"] = (
        by_dry_evidence_type[headline_type]["assumed_competitive_counts"]["direct"] if headline_concordance["n"] else 0
    )
    pending_note = ""
    other_pending = not_assessed - counts["missing_dry_evidence"]
    if other_pending:
        reasons = ", ".join(
            f"{'grey-band' if status == 'ambiguous_band' else status.replace('_', ' ')} ({counts[status]})"
            for status in NOT_ASSESSED_STATUSES
            if counts[status] and status != "missing_dry_evidence"
        )
        subject = "1 candidate was" if other_pending == 1 else f"{other_pending} candidates were"
        pending_note = f"{subject} not assessed due to {reasons}. "
    censored_note = (
        f" {censored_strong} censored-bound strong call(s) are tracked separately (`assessed_censored`) "
        "so upper bounds never inflate point-estimate concordance."
        if censored_strong
        else ""
    )
    summary = {
        "total_candidates": len(rows),
        "by_status": dict(sorted(counts.items())),
        # EC50 judged against a declared functional criterion is reported separately and is NEVER
        # pooled with Kd/Ki, so it is excluded from the concordance denominator by construction.
        # Censored-bound strong calls (`assessed_censored`) are also kept outside the point-estimate
        # concordance denominator so `concordance_denominator == direct["n"] + derived["n"]`.
        "concordance_denominator": len(assessed_rows),
        "concordance_rate_direct": direct,
        "concordance_rate_including_derived": including,
        "headline_rate_key": headline_rate_key,
        "dry_evidence_homogeneous": dry_evidence_homogeneous,
        "dry_evidence_types": dry_evidence_types,
        "dry_evidence_counts_all": dry_evidence_counts_all,
        "by_dry_evidence_type": by_dry_evidence_type,
        "headline_concordance": headline_concordance,
        "direct_count": len(direct_rows),
        "derived_count": len(derived_rows),
        "censored_strong_count": censored_strong,
        "assumed_competitive_count": assumed_competitive_all,
        "assumed_competitive_count_scope": "all_candidates",
        "assumed_competitive_counts": _assumed_competitive_counts(direct_rows, derived_rows),
        "missing_dry_evidence_count": counts["missing_dry_evidence"],
        "functional_only_count": counts.get("assessed_functional", 0),
        "not_assessed_count": not_assessed,
        "mode_blocked_count": counts.get("inhibition_mode_not_comparable", 0),
        "gated_count": counts.get("gated", 0),
        "unmeasured_count": counts.get("unmeasured", 0),
    }
    summary["disclosure"] = (
        f"{pending_note}{headline_disclosure}{censored_note} {_concordance_scope_note(summary)} "
        "Any figure or caption showing these must state the split (wet direct vs derived and dry evidence type)."
    )
    return summary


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


def _resolve_sidecar_path(raw_id: str, src_parent: Path, base: Path) -> tuple[str, list[str]]:
    """Resolve a path-like sidecar id against the folder, case-exactly.

    Returns `(status, candidates)` where status is `"unique"` (exactly one file), `"ambiguous"`
    (a stem-only id that several files answer to, e.g. `x.cif` and `x.pdb`) or `"none"`.

    Name comparison is done against a directory listing rather than by `Path.exists()` so that a
    case-insensitive filesystem (Windows, macOS) reaches the SAME verdict as a case-sensitive one
    (Linux): `Erlotinib.cif` must not quietly resolve to `erlotinib.cif` on one platform only.
    """
    scoped_rel, _parent_rel, stem, err = _normalize_safe_sidecar_id(raw_id, src_parent, base)
    if err or not scoped_rel:
        return "none", []
    cand = base / scoped_rel
    try:
        if not cand.parent.is_dir():
            return "none", []
        entries = [e for e in cand.parent.iterdir() if e.is_file()]
    except OSError:
        return "none", []
    scoped_parent = PurePosixPath(scoped_rel).parent
    # 1. The path exactly as written.
    if any(e.name == cand.name for e in entries):
        return "unique", [scoped_rel]
    # 2. A stem-only id ("rank01") answered by "rank01.<ext>"; several extensions == ambiguous.
    if stem:
        hits = sorted((scoped_parent / e.name).as_posix() for e in entries if e.stem == cand.name)
        if len(hits) == 1:
            return "unique", hits
        if len(hits) > 1:
            return "ambiguous", hits
    return "none", []


class _ScannedStructures:
    """The structures actually scanned this run -- the only things a sidecar identifier may denote.

    Every identifier, path-shaped or not, is resolved through `resolve()`. Uniqueness is therefore
    enforced once, here, instead of at the path-parsing step only: a bare stem that several scanned
    structures answer to is just as undecided as an ambiguous path, and a declared file that was
    never scanned is never quietly swapped for a same-named one that was.
    """

    @staticmethod
    def _build(keys: list[str]) -> dict[str, Any]:
        """Four lookup tables: {folder-wide, within-one-directory} x {by stem, by full filename}.

        Two independent questions need two independent axes. SCOPE (which directories may answer)
        is set by whether the identifier contains a path separator; STRICTNESS (whether the
        extension must match too) is set by whether the identifier carries one.
        """
        idx: dict[str, Any] = {
            "keys": set(keys),
            "dir_by_stem": {},
            "dir_by_filename": {},
            "any_by_stem": {},
            "any_by_filename": {},
        }
        for k in sorted(set(keys)):
            pp = PurePosixPath(k)
            parent = "" if pp.parent.as_posix() == "." else pp.parent.as_posix()
            idx["dir_by_stem"].setdefault((parent, pp.stem), []).append(k)
            idx["dir_by_filename"].setdefault((parent, pp.name), []).append(k)
            idx["any_by_stem"].setdefault(pp.stem, []).append(k)
            idx["any_by_filename"].setdefault(pp.name, []).append(k)
        return idx

    def __init__(
        self,
        base: Path,
        keys: list[str],
        truncation: str | None,
        all_keys: list[str] | None = None,
    ) -> None:
        self.base = base
        self.truncation = truncation
        self.keys = set(keys)
        self._scanned = _ScannedStructures._build(keys)
        # The FULL discovered list, before `max_files` cut it down. Ambiguity is judged against this
        # so that truncating the scan can only ever lower certainty, never raise it.
        self._full = _ScannedStructures._build(list(all_keys) if all_keys is not None else list(keys))
        # (warning entry to amend or None if the cap dropped it, candidate keys)
        self.ambiguous_verdicts: list[tuple[dict[str, str] | None, list[str]]] = []

    @staticmethod
    def key_for(fpath: Path, base: Path) -> str:
        """The single key a scanned file is known by. `lookup` MUST use this same function.

        The as-walked path is tried before the fully resolved one: inside a symlinked or junctioned
        subdirectory the resolved path escapes `base`, and falling straight back to the bare filename
        would make the scan key ("ext.cif") disagree with the declared identifier ("linked/ext.cif"),
        costing a correctly declared record its value.
        """
        for cand in (fpath, fpath.resolve()):
            try:
                return cand.relative_to(base).as_posix()
            except Exception:
                continue
        return fpath.name

    @staticmethod
    def match_rule(scoped_rel: str, declared_dir: bool) -> tuple[str, str]:
        """The explicit (scope, strictness) decision for an identifier.

        These two are ORTHOGONAL -- the extension never changes WHERE we look, only HOW we match:

          * scope      - `directory` when the identifier contains a path separator: it named a
                         directory, so only that directory may answer (round 6). Otherwise
                         `directory+folder`: the identifier is first read as naming something in the
                         sidecar's own directory, and failing that may be completed folder-wide.
          * strictness - `filename` when the identifier carries an extension (the extension must
                         match too); otherwise `stem` (any extension may answer). Applied
                         identically at both scope tiers.

        Conflating them made `cyc57.cif` searchable only in its own directory while plain `cyc57`
        searched the whole folder, so the same file matched or not depending on four extra
        characters -- and the failure was then blamed on an extension that did in fact match.
        """
        pp = PurePosixPath(scoped_rel)
        return (
            "directory" if declared_dir else "directory+folder",
            "filename" if pp.suffix else "stem",
        )

    @staticmethod
    def _candidates(idx: dict[str, Any], scoped_rel: str, declared_dir: bool) -> list[str]:
        """Structures an identifier could denote inside `idx`, per `match_rule`.

        `scoped_rel` already carries the sidecar's own directory (see `_normalize_safe_sidecar_id`),
        which is what lets per-directory sidecars -- `a/assay_link.json` naming `pose.cif` -- bind to
        `a/pose.cif` rather than competing with `b/pose.cif`.
        """
        pp = PurePosixPath(scoped_rel)
        parent = "" if pp.parent.as_posix() == "." else pp.parent.as_posix()
        scope, strictness = _ScannedStructures.match_rule(scoped_rel, declared_dir)
        needle = pp.name if strictness == "filename" else PurePosixPath(pp.name).stem
        # Tier 1: the directory the identifier names (the sidecar's own, or the declared one).
        local = list(idx["dir_by_filename" if strictness == "filename" else "dir_by_stem"].get((parent, needle), []))
        if local or scope == "directory":
            return local
        # Tier 2: folder-wide completion, available only to an identifier with no separator.
        return list(idx["any_by_filename" if strictness == "filename" else "any_by_stem"].get(needle, []))

    def resolve(self, scoped_rel: str, declared_dir: bool = False) -> tuple[str, list[str], str]:
        """Resolve an identifier to exactly one scanned structure.

        Returns `(status, candidates, detail)` with status `unique`, `ambiguous`, `unscanned` or
        `none`. Only `unique` may ever produce a value, and `detail` always states the actual
        reason for anything else.
        """
        pp = PurePosixPath(scoped_rel)
        parent = "" if pp.parent.as_posix() == "." else pp.parent.as_posix()
        # WHICH structure an identifier denotes is decided on the full discovered list ALONE, so the
        # answer cannot depend on `max_files`. The scanned set is consulted for one thing only:
        # whether that structure was actually read. Truncation can therefore turn `unique` into
        # `unscanned`, but it can never point the same identifier at a DIFFERENT structure.
        full = self._candidates(self._full, scoped_rel, declared_dir)
        scanned = [c for c in full if c in self.keys]

        if len(full) > 1:
            if len(scanned) <= 1 and self.truncation:
                return (
                    "ambiguous",
                    full,
                    f"matches {len(full)} structure files ({', '.join(full[:4])}); only "
                    f"{len(scanned)} of them survived the truncated scan ({self.truncation}), so the "
                    f"ambiguity cannot be resolved",
                )
            return "ambiguous", full, f"matches {len(full)} scanned structures ({', '.join(full[:4])})"
        if len(full) == 1:
            if scanned:
                return "unique", scanned, ""
            why = self.truncation or "it is outside the scanned set"
            return (
                "unscanned",
                [],
                f"resolves to '{full[0]}', which exists but was never scanned ({why}); a different "
                f"same-named structure is NOT substituted for it",
            )

        # Nothing matched. Say which of the several possible reasons it actually was.
        if _resolve_sidecar_path(scoped_rel, self.base, self.base)[0] == "unique":
            why = self.truncation or "it is outside the scanned set"
            return "unscanned", [], f"names a file that exists but was never scanned ({why})"
        if declared_dir:
            dir_has_scan = any(k == parent or k.startswith(parent + "/") for k in self.keys)
            if not dir_has_scan:
                # The most common cause by far is an export written relative to a different root,
                # so say that outright: "directory not in the scanned set" otherwise reads as
                # "the file is missing" and sends people looking for the wrong thing.
                trunc_note = (
                    f" (the scan was truncated at {self.truncation}, which may be why nothing under "
                    f"'{parent}' was scanned)"
                    if self.truncation
                    else ""
                )
                return (
                    "none",
                    [],
                    f"declared directory '{parent}' is not in the scanned set{trunc_note}; a "
                    f"same-named file elsewhere in the folder is NOT substituted -- if every record "
                    f"looks like this, the export's root directory probably differs from the "
                    f"scanned folder",
                )
            return "none", [], f"matches no scanned structure inside the declared directory '{parent}'"
        if pp.suffix:
            # Only blame the extension for files that really DO share the stem but not the
            # filename. Blaming an extension that in fact matches sends people to the wrong place.
            same_stem = self._scanned["any_by_stem"].get(PurePosixPath(pp.name).stem, [])
            other_ext = [k for k in same_stem if PurePosixPath(k).name != pp.name]
            if other_ext:
                return (
                    "none",
                    [],
                    f"declared extension '{pp.suffix}' does not match the scanned file(s) with that "
                    f"name ({', '.join(other_ext[:4])})",
                )
        return "none", [], "matches no scanned structure"


_SIDECAR_WARNING_CAP = 24


class _SidecarWarningLog(list[dict[str, str]]):
    """Self-capping warning list that still counts everything it had to drop.

    Kept as a compatibility helper for unit tests; live triage runs use the closed
    `_SidecarWarnings` sink so explanations can never be detached from findings.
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
        warnings_out: _SidecarWarnings,
        scan: _ScannedStructures,
        *,
        allow_bare_stem_fallback: bool = True,
    ) -> None:
        self.layer_name = layer_name
        self.warnings_out = warnings_out
        self.scan = scan
        # Wet-lab layers set this False: a measured Kd may never be attached across directories on
        # bare filename-stem evidence alone.
        self.allow_bare_stem_fallback = allow_bare_stem_fallback
        # ONE map, keyed by the resolved structure. The former `dir_map`/`stem_map` are DELETED,
        # not merely unused: resolving a bare name at INGEST time (against the full file list,
        # uniqueness-checked) replaces matching it loosely at LOOKUP time, which is what let one
        # record attach to several structures.
        self.rel_map: dict[str, dict[str, Any]] = {}
        self.rel_strength: dict[str, int] = {}
        self.rel_src: dict[str, str] = {}
        self.ambiguous_rel: set[str] = set()
        # Colliding records are dropped as a source of VALUES (we cannot tell which belongs here) but
        # kept as a source of GATE READINGS: a FAIL in either of them is still a FAIL, and losing it
        # with the collision made the gate disappear rather than merely be relaxed.
        self.colliding_recs: dict[str, list[dict[str, Any]]] = {}
        self._rejected_bare_stem: dict[str, str] = {}
        # Invariant 1 is enforced here, once, for every ingest path: each accepted record is
        # registered, `lookup` marks the ones it hands out, and `report_unmatched` warns about the
        # rest. Reporting the *fact* of a non-match centrally is what keeps a newly added ingest
        # shortcut from inventing another silent drop.
        # Keyed by (source file, canonical content signature) rather than object identity: two
        # byte-identical rows are the SAME datum stated twice, not two records one of which went
        # unused, so they must collapse into one entry instead of manufacturing a false warning.
        self._registry: dict[tuple[str, str], dict[str, Any]] = {}

    def _register(self, rec: dict[str, Any], src_label: str, id_desc: str, key: str = "") -> None:
        self._registry.setdefault(
            (src_label, _canonical_rec_signature(rec)),
            {"src_label": src_label, "id_desc": id_desc, "matched": False, "key": key},
        )

    def _mark_matched(self, rec: dict[str, Any] | None) -> None:
        if rec is None or rec is _AMBIGUOUS_SIDECAR:
            return
        sig = _canonical_rec_signature(rec)
        for (_src, entry_sig), entry in self._registry.items():
            if entry_sig == sig:
                entry["matched"] = True

    def report_unmatched(
        self, truncation: str | None = None, unparsable: frozenset[str] = frozenset()
    ) -> None:
        """Warn for every accepted record that no structure in the folder ever claimed.

        When the file scan was cut short by `max_files`, an unmatched row does NOT mean the row has
        no structure -- its structure may simply never have been scanned. Saying otherwise would be
        misleading, so in that case the rows are reported as one aggregate note that names the
        truncation instead of N claims that each row matched nothing.
        """
        unmatched = [e for e in self._registry.values() if not e["matched"]]
        if not unmatched:
            return
        if truncation:
            by_file: dict[str, list[str]] = {}
            for entry in unmatched:
                by_file.setdefault(entry["src_label"], []).append(entry["id_desc"])
            for src_label, ids in sorted(by_file.items()):
                shown = ", ".join(sorted(ids)[:4]) + (", ..." if len(ids) > 4 else "")
                self._warn(
                    src_label,
                    f"{self.layer_name}: {len(ids)} row(s) unmatched because the scan was truncated at "
                    f"{truncation}; these rows may belong to files that were never scanned ({shown})",
                )
            return
        for entry in unmatched:
            if entry.get("key") and entry["key"] in unparsable:
                # The file IS there; it could not be read. "Matched no structure" would send the
                # reader looking for a missing file instead of a broken one. This is the
                # single-candidate half of the note already given for ambiguous candidates.
                self._warn(
                    entry["src_label"],
                    f"{self.layer_name}: record {entry['id_desc']} resolved to '{entry['key']}', which "
                    f"could not be parsed as a structure, so the record has nothing to attach to "
                    f"(the file exists; it is unreadable, not missing)",
                )
                continue
            self._warn(
                entry["src_label"],
                f"{self.layer_name}: record {entry['id_desc']} matched no structure in the scanned folder (data unused)",
            )

    def _warn(self, src_label: str, msg: str) -> dict[str, str] | None:
        """State a finding and return the retained entry, or None if the cap dropped it.

        The handle is how a caller says MORE about this same finding later
        (`_SidecarWarnings.amend`), instead of a second warning the cap could separate from it.
        """
        return self.warnings_out.warn(src_label, msg)

    def _keep_colliding(self, key: str, *recs: dict[str, Any]) -> None:
        """Retain colliding records for gate evaluation only (bounded; values are never read from them)."""
        bucket = self.colliding_recs.setdefault(key, [])
        for r in recs:
            if len(bucket) < 8 and r is not None:
                bucket.append(r)

    def _put_rel(self, key: str, rec: dict[str, Any], src_label: str, strength: int = _MATCH_REL_PATH) -> None:
        if key in self.ambiguous_rel:
            self._keep_colliding(key, rec)
            self._mark_matched(rec)
            return
        prev = self.rel_map.get(key)
        if prev is not None and _canonical_rec_signature(prev) != _canonical_rec_signature(rec):
            self.ambiguous_rel.add(key)
            self._keep_colliding(key, prev, rec)
            self.rel_map.pop(key, None)
            self.rel_strength.pop(key, None)
            self.rel_src.pop(key, None)
            self._warn(src_label, f"{self.layer_name}: ambiguous duplicate record for '{key}' (skipped)")
            # Both sides were dropped BY this conflict, which is already stated; re-reporting them
            # as "matched no structure" would name the wrong reason.
            for victim in (prev, rec):
                entry = self._registry.get((src_label, _canonical_rec_signature(victim)))
                if entry is not None:
                    entry["matched"] = True
            for (_src, sig), entry in self._registry.items():
                if sig in {_canonical_rec_signature(prev), _canonical_rec_signature(rec)}:
                    entry["matched"] = True
            return
        self.rel_map[key] = rec
        if strength >= self.rel_strength.get(key, 0):
            self.rel_strength[key] = strength
            self.rel_src[key] = src_label

    def add_record(
        self,
        raw_id: str,
        rec: dict[str, Any],
        src_parent: Path,
        base: Path,
        src_label: str,
        *,
        id_key: str = "id",
        aliases: Sequence[tuple[str, str]] = (),
        record_label: str = "record",
    ) -> bool:
        """Index `rec` against the ONE structure `raw_id` denotes, or report an undecided identity.

        This is the single uniqueness gate. Every caller goes through it, and an identifier that
        cannot pin exactly one scanned structure -- whether it is path-shaped or a bare name --
        yields no value at all rather than a guess.
        """
        scoped_rel, parent_rel, _stem, err = _normalize_safe_sidecar_id(raw_id, src_parent, base)
        if err:
            self._warn(src_label, err)
            return False
        if not scoped_rel:
            # Invariant 2: normalizing away to nothing (e.g. `"."` / `"  "`) is a skip, not a no-op.
            self._warn(
                src_label,
                f"{self.layer_name}: identifier '{raw_id[:64]}' normalized to an empty path (record skipped)",
            )
            return False
        # Whether the identifier ITSELF named a directory (as written), not whether scoping under
        # the sidecar's own folder produced one.
        declared_dir = "/" in raw_id.strip().replace("\\", "/").strip("/")
        status, candidates, detail = self.scan.resolve(scoped_rel, declared_dir)
        # EVERY other identifier field is inspected, not just `ligand_id`: saying "no alternative
        # identifier on this record" while a perfectly good `candidate_id` sits there is simply
        # untrue, and the whole point of this note is to tell the reader what else was available.
        resolved_aliases: list[str] = []
        unresolved_aliases: list[str] = []
        for a_key, a_val in aliases:
            if not a_val or a_val == raw_id:
                continue
            a_scoped, _ap, _as_, a_err = _normalize_safe_sidecar_id(a_val, src_parent, base)
            if not a_scoped or a_err:
                unresolved_aliases.append(f"{a_key}='{a_val[:32]}'")
                continue
            a_declared_dir = "/" in a_val.strip().replace("\\", "/").strip("/")
            a_status, a_cands, _a_detail = self.scan.resolve(a_scoped, a_declared_dir)
            if a_status == "unique":
                resolved_aliases.append(f"{a_key}='{a_val[:32]}' -> {a_cands[0]}")
            else:
                unresolved_aliases.append(f"{a_key}='{a_val[:32]}' ({a_status})")
        if resolved_aliases:
            alias_note = (
                f"; other identifiers on this record resolve ({'; '.join(resolved_aliases[:3])})"
                f" and were NOT used as substitutes"
            )
        elif unresolved_aliases:
            alias_note = (
                f"; other identifiers on this record resolve to nothing either"
                f" ({'; '.join(unresolved_aliases[:3])})"
            )
        else:
            alias_note = "; no alternative identifier on this record"
        if status != "unique":
            entry = self._warn(
                src_label,
                f"{self.layer_name}: {record_label} identity undecided: {id_key}='{raw_id[:64]}' "
                f"{detail}{alias_note}; no value applied, verify manually",
            )
            if status == "ambiguous":
                # Whether a candidate turns out to be unparsable is only known after the structures
                # are read, so the note is folded back into THIS entry rather than appended as a
                # separate warning that the retention cap could drop on its own.
                self.scan.ambiguous_verdicts.append((entry, list(candidates)))
            return False

        cand_key = candidates[0]
        cand_parent_p = PurePosixPath(cand_key).parent.as_posix()
        cand_parent = "" if cand_parent_p == "." else cand_parent_p
        sidecar_parent = parent_rel or ""
        if declared_dir or cand_parent == sidecar_parent:
            strength = _MATCH_REL_PATH if scoped_rel == cand_key else _MATCH_REL_NOEXT
        else:
            # Folder-wide cross-directory bare completion: dry-side layers keep it; wet-lab layers
            # refuse it outright so a root-level bare stem never attaches to a nested pose.
            strength = _MATCH_BARE_STEM
            if not self.allow_bare_stem_fallback:
                self._rejected_bare_stem.setdefault(cand_key, src_label)
                self._warn(
                    src_label,
                    f"{ASSAY_BARE_STEM_REJECTED}: record '{raw_id[:64]}' would only match "
                    f"'{cand_key}' by bare filename stem; wet-lab measurements require "
                    f"an exact relative-path or same-directory match, so it was NOT attached",
                )
                return False

        # NOTE: when the winning identifier resolves, it is authoritative and the alias is simply
        # ignored. Treating a differing alias as a conflict here was wrong: a FigDock pose's
        # `ligand_id` names a LIGAND, and a folder may legitimately hold a structure stem-named
        # after it, so flagging that coincidence withheld correctly-paired docking scores.
        self._register(rec, src_label, f"'{cand_key}'", cand_key)
        self._put_rel(cand_key, rec, src_label, strength)
        return True

    def lookup(self, fpath: Path, base: Path) -> dict[str, Any] | None:
        return self.lookup_match(fpath, base).rec

    def lookup_match(self, fpath: Path, base: Path) -> _SidecarMatch:
        """Resolve a candidate against this layer, reporting match-strength tier and source file."""
        rel_p = _ScannedStructures.key_for(fpath, base)
        if rel_p in self.ambiguous_rel:
            return _SidecarMatch(
                _AMBIGUOUS_SIDECAR,
                _MATCH_NONE,
                None,
                tuple(self.colliding_recs.get(rel_p, ())[:8]),
            )
        hit = self.rel_map.get(rel_p)
        if hit is not None:
            self._mark_matched(hit)
            return _SidecarMatch(
                hit,
                self.rel_strength.get(rel_p, _MATCH_REL_PATH),
                self.rel_src.get(rel_p),
            )
        if rel_p in self._rejected_bare_stem:
            return _SidecarMatch(
                None, _MATCH_NONE, None, rejected_bare_stem_src=self._rejected_bare_stem[rel_p]
            )
        return _SidecarMatch(None, _MATCH_NONE, None)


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
    "assay_status", "status", "overall_qc", "qc_status", "qc_pass", "qc", "assay_qc", "overall_status", "qc_verdict",
)

# Assay context and auxiliary biophysical fields where the overlay layer is explicitly authored to
# correct or supplement the base export at equal match tier (without silently overriding conflicting
# concentration measurements or sample-identity plate/well fields).
_OVERLAY_CONTEXT_CORRECTABLE_FIELDS: frozenset[str] = frozenset({
    "substrate_conc_uM", "km_uM", "tracer_conc_nM", "tracer_kd_nM",
    "ci_low_nm", "ci_high_nm", "value_ci_low_nm", "value_ci_high_nm",
    "tm_c", "monomer_pct", "spr_model", "spr_recommended_model",
    "xc50_metric", "kd_method", "kd_determination",
})

# Concentration-scale readouts where a sub-2x spread is within ordinary assay reproducibility: two
# reports of the same measurement rather than two different measurements. Never silently averaged --
# averaging across unknown experimental conditions is itself an assumption.
_REPLICATE_FOLD_FIELDS = frozenset({
    "kd_nm", "ki_nm", "ic50_nm", "ec50_nm", "xc50_nm", "kd_nm_upper_bound",
})
_REPLICATE_TOLERANCE_FOLD = 2.0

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
_ASSAY_CANONICAL_PREFERRED: tuple[str, ...] = (
    "kd_nm", "kd_nm_upper_bound", "ic50_nm", "ec50_nm", "ki_nm", "xc50_nm", "xc50_metric",
    "substrate_conc_uM", "km_uM", "tracer_conc_nM", "tracer_kd_nM",
    "ci_low_nm", "ci_high_nm",
    "inhibition_mode",
    "kd_method", "k_off_status",
    "tm_c", "monomer_pct", "spr_model", "qc_alarms", "assay_note", "note",
)
# Cross-root value/context synonyms that must collapse onto ONE canonical key before layer merge so
# a weaker/base layer can never leave a stale sibling spelling behind to shadow a stronger/overlay
# correction (e.g. `kd_method` vs `kd_determination`, `ci_high_nm` vs `value_ci_high_nm`).
_ASSAY_CROSS_ROOT_SYNONYMS: dict[str, str] = {
    "kd_determination": "kd_method",
    "koff_status": "k_off_status",
    "k_off_identifiability": "k_off_status",
    "value_ci_low_nm": "ci_low_nm",
    "value_ci_high_nm": "ci_high_nm",
    "spr_recommended_model": "spr_model",
    "inhibition_type": "inhibition_mode",
}
_ASSAY_KNOWN_FIELDS: frozenset[str] = frozenset(
    {
        *_GATE_QC_ALIASES,
        *(a for aliases in _GATE_BOOL_ALIASES.values() for a in aliases),
        *_GATE_BOOL_ALIASES.keys(),
        *_NON_SCIENTIFIC_ASSAY_FIELDS,
        *_IDENTITY_ASSAY_FIELDS,
        *_REPLICATE_FOLD_FIELDS,
        *_ASSAY_CANONICAL_PREFERRED,
        *_ASSAY_CROSS_ROOT_SYNONYMS.keys(),
        # Off-rate / Kd provenance.
        "k_off_1_per_s", "k_on_1_per_ms",
        "sequence",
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


# squashed spelling -> the canonical name the rest of the module reads. Register preferred canonical
# spellings (e.g. `km_uM`, `kd_nm`, `ci_low_nm`) and cross-root synonyms first so standard fields
# never emit spurious alias alarms and cross-root aliases always fold onto one canonical key.
_ASSAY_KEY_REGISTRY: dict[str, str] = {}
for _name in _ASSAY_CANONICAL_PREFERRED:
    _ASSAY_KEY_REGISTRY.setdefault(_squash_key(_name), _name)
for _alias, _target in _ASSAY_CROSS_ROOT_SYNONYMS.items():
    _ASSAY_KEY_REGISTRY[_squash_key(_alias)] = _target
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
    if raw_kd is not None:
        alarms.append("k_off_unidentifiable_kd_suppressed")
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
            # the published interval carries both values and `_wet_potency_readout` applies the
            # policy's grey band to that interval. Withholding the data for a conclusion we cannot
            # draw renders as "never assayed", which is the failure this line of work started from.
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
    return _classify_qc_value(value)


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
                if not _has_nonempty_value(raw):
                    continue
                verdict = _gate_verdict_tokens(raw)
                if verdict is not None:
                    qc_seen.append((verdict, field, raw))
                    continue
                unreadable.append((field, str(raw).strip()[:48]))

    qc_status: str | None = None
    floor_sources: list[str] = []
    if qc_seen:
        qc_status = max((v for v, _f, _raw in qc_seen), key=lambda t: _QC_SEVERITY[t])

    bools: dict[str, bool | None] = {}
    unrecognized_bool_alarms: list[str] = []
    for canon, aliases in _GATE_BOOL_ALIASES.items():
        observed: list[bool] = []
        unknown_fdr = False
        for layer in real_layers:
            for field in aliases:
                for raw in layer.get(field, ()):
                    if not _has_nonempty_value(raw):
                        continue
                    parsed = _classify_bool_gate_value(raw)
                    if parsed is not None:
                        observed.append(parsed)
                        if parsed is False:
                            floor_sources.append(f"bool:{field}")
                    else:
                        unrecognized_bool_alarms.append(f"unrecognized_{canon}:{str(raw).strip()[:24]}")
                        # Only FDR is an assay verdict. Off-rate uncertainty concerns kinetic Kd alone.
                        if canon == "fdr_pass":
                            unknown_fdr = True
                            unreadable.append((field, str(raw).strip()[:48]))
        bools[canon] = all(observed) if observed else None
        if unknown_fdr and bools[canon] is not False:
            bools[canon] = None

    alarms = sorted(set(extra_alarms) | set(unrecognized_bool_alarms) | {
        a
        for layer in real_layers
        for raw in layer.get("qc_alarms", ())
        for a in _safe_str_list(raw)
    })
    if unreadable:
        alarms = sorted({
            *alarms,
            *(f"unrecognized_qc_token:{field}={text}" for field, text in unreadable),
            *(f"unrecognized_{canonical_assay_field(field)}:{text[:24]}" for field, text in unreadable),
        })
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
                # Strictest reading wins: directionless > below_limit > resolved.
                if (
                    k_off_status is None
                    or (k_off_status == K_OFF_RESOLVED and tok != K_OFF_RESOLVED)
                    or (k_off_status == K_OFF_BELOW_LIMIT and tok in _K_OFF_DIRECTIONLESS)
                ):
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
        # Collect unioned fields across ALL spellings in the single layer so an empty canonical
        # key cannot shadow a non-canonical alias (e.g. `qc_alarms: []` + `QC_ALARMS: ['x']`).
        alarm_items = _layer_matching_items(single, "qc_alarms")
        unioned_alarms = sorted({a for _, raw in alarm_items for a in _safe_str_list(raw)})
        if trace:
            merged_single["assay_key_normalizations"] = trace[:6]
            unioned_alarms = sorted(set(unioned_alarms + _key_normalization_alarms(trace)))
        if unioned_alarms:
            _write_identity(merged_single, "qc_alarms", unioned_alarms)
        elif alarm_items:
            _pop_identity(merged_single, "qc_alarms")

        note_items = _layer_matching_items(single, "assay_note")
        unioned_notes = list(
            dict.fromkeys(raw.strip() for _, raw in note_items if isinstance(raw, str) and raw.strip())
        )
        if unioned_notes:
            _write_identity(merged_single, "assay_note", " | ".join(unioned_notes))
        elif note_items:
            _pop_identity(merged_single, "assay_note")

        im_present, im_val, _im_rank = _pick_layer_strictest(single, "inhibition_mode")
        if im_present:
            _write_identity(merged_single, "inhibition_mode", im_val)
        return merged_single

    overlay_c, ov_trace = _canonicalize_assay_record(overlay)
    base_c, bs_trace = _canonicalize_assay_record(base_rec)
    alias_trace = ov_trace + bs_trace

    # Start from overlay, then layer present base fields on top -- respecting match strength,
    # B4 conflict/replicate rules for concentration measurements and sample identity, and B2
    # overlay-corrects-base for assay context fields.
    merged: dict[str, Any] = dict(overlay_c)
    conflicts: list[dict[str, Any]] = []
    for key, v in base_c.items():
        if not _is_present(v):
            continue
        # Unioned & strictest-wins protected fields are resolved cleanly across ALL raw spellings
        # below (never tie-broken or shadowed by empty canonical keys).
        canon_id = canonical_assay_field(key)
        if (
            key in _GATE_QC_ALIASES
            or any(key in aliases for aliases in _GATE_BOOL_ALIASES.values())
            or key in ("k_off_status", "koff_status", "k_off_identifiability")
            or canon_id in ("inhibition_mode", "qc_alarms", "assay_note")
        ):
            continue
        ov_v = overlay_c.get(key)
        if not _is_present(ov_v):
            merged[key] = v
            continue
        verdict = _classify_assay_disagreement(key, ov_v, v)
        if verdict == "same":
            merged[key] = v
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
        # At equal match strength, assay context & auxiliary biophysical metadata allow the
        # overlay layer to correct base (B2), while concentration measurements & plate/well
        # identity obey B4's conflict/replicate rules so conflicting lab measurements are never
        # silently erased.
        if key in _OVERLAY_CONTEXT_CORRECTABLE_FIELDS:
            merged[key] = ov_v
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

    # Strictest-wins inhibition mode across ALL spellings in both raw layers (B2 anti-laundering).
    ov_im_present, ov_im_val, ov_im_rank = _pick_layer_strictest(overlay, "inhibition_mode")
    ba_im_present, ba_im_val, ba_im_rank = _pick_layer_strictest(base_rec, "inhibition_mode")
    if ov_im_present or ba_im_present:
        if ov_im_present and (not ba_im_present or ov_im_rank > ba_im_rank):
            _write_identity(merged, "inhibition_mode", ov_im_val)
        else:
            _write_identity(merged, "inhibition_mode", ba_im_val)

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

    # Unioned qc_alarms across ALL spellings in both raw layers + merge/normalization alarms.
    alarm_items = _layer_matching_items(base_rec, "qc_alarms") + _layer_matching_items(overlay, "qc_alarms")
    unioned_alarms = sorted(
        {a for _, raw in alarm_items for a in _safe_str_list(raw)} | set(alarm_tokens)
    )
    if unioned_alarms:
        _write_identity(merged, "qc_alarms", unioned_alarms)
    elif alarm_items:
        _pop_identity(merged, "qc_alarms")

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

    # Merge notes across ALL spellings (`assay_note`, `note`, `ASSAY_NOTE`, `NOTE`, `assay-note`, ...)
    note_items = _layer_matching_items(base_rec, "assay_note") + _layer_matching_items(overlay, "assay_note")
    notes = list(
        dict.fromkeys(raw.strip() for _, raw in note_items if isinstance(raw, str) and raw.strip())
    )
    if notes:
        _write_identity(merged, "assay_note", " | ".join(notes))
    elif note_items:
        _pop_identity(merged, "assay_note")
    return merged


# ---------------------------------------------------------------------------
# Field identity: protection hangs on WHAT a field is, not on how it is spelled
# ---------------------------------------------------------------------------
# Hanging the overlay allow/deny lists on literal spellings left an alias-shaped hole: `status` sat
# in the correctable list while its synonym `assay_status` sat in the protected one, so an overlay
# could launder a base `status="INVALID"` into a PASS without tripping the anti-laundering test,
# which only exercised the `assay_status` spelling. Every list decision now resolves the spelling to
# a canonical identity first, and aliases are declared in one table so synonyms cannot land on
# opposite sides.


# Canonical identity -> every spelling the triage reader actually accepts for it. This table is the
# single source of truth for alias relationships; it mirrors the lookups in `triage_folder` and
# `_wet_potency_readout`, and `test_alias_table_matches_the_reader` pins it to them.
ASSAY_FIELD_ALIASES: dict[str, tuple[str, ...]] = {
    # --- QC verdicts and gates (strictest wins, from either layer) ---
    "assay_status": ("assay_status", "status"),
    "overall_qc": ("overall_qc",),
    "qc_status": ("qc_status",),
    "qc_pass": ("qc_pass",),
    "fdr_pass": ("fdr_pass",),
    "k_off_identifiable": ("k_off_identifiable",),
    "k_off_status": ("k_off_status", "koff_status", "k_off_identifiability"),
    "inhibition_mode": ("inhibition_mode", "inhibition_type"),
    # --- Accumulated, never replaced ---
    "qc_alarms": ("qc_alarms",),
    "assay_note": ("assay_note", "note"),
    # --- Measurements and context (overlay corrects base) ---
    "kd_nm": ("kd_nm", "Kd_nM"),
    "kd_nm_upper_bound": ("kd_nm_upper_bound",),
    "kd_method": ("kd_method", "kd_determination"),
    "ic50_nm": ("ic50_nm", "IC50_nM"),
    "ec50_nm": ("ec50_nm", "EC50_nM"),
    "ki_nm": ("ki_nm", "Ki_nM"),
    "xc50_nm": ("xc50_nm",),
    "xc50_metric": ("xc50_metric",),
    "tm_c": ("tm_c",),
    "monomer_pct": ("monomer_pct",),
    "substrate_conc_uM": ("substrate_conc_uM", "substrate_conc_um"),
    "km_uM": ("km_uM", "km_um"),
    "tracer_conc_nM": ("tracer_conc_nM", "tracer_conc_nm"),
    "tracer_kd_nM": ("tracer_kd_nM", "tracer_kd_nm"),
    "ci_low_nm": ("ci_low_nm", "ci_low_nM", "value_ci_low_nm"),
    "ci_high_nm": ("ci_high_nm", "ci_high_nM", "value_ci_high_nm"),
    "plate": ("plate",),
    "well": ("well",),
    "spr_model": ("spr_model", "spr_recommended_model"),
}

_IDENTITY_BY_SQUASHED: dict[str, str] = {
    _squash_key(spelling): canonical
    for canonical, spellings in ASSAY_FIELD_ALIASES.items()
    for spelling in spellings
}


def canonical_assay_field(name: Any) -> str:
    """Resolve any spelling (or alias) of an assay field to its canonical identity."""
    squashed = _squash_key(name)
    return _IDENTITY_BY_SQUASHED.get(squashed, squashed)


# Strictest value from EITHER layer wins. A correction layer must be able to tighten a verdict, and
# must never be able to loosen one, so these are resolved by comparing severity rather than by
# picking a layer.
OVERLAY_STRICTEST_WINS_IDENTITIES: frozenset[str] = frozenset({
    "assay_status", "overall_qc", "qc_status", "qc_pass",
    "fdr_pass", "k_off_identifiable", "k_off_status",
    # The inhibition-mode gate is only as strong as this field: letting an overlay flip
    # `non_competitive` back to `competitive` would re-open the affinity channel it exists to close.
    "inhibition_mode",
})

# Accumulated across layers; neither layer may erase the other.
OVERLAY_UNIONED_IDENTITIES: frozenset[str] = frozenset({"qc_alarms", "assay_note"})

# Neither freely overridable nor silently droppable.
OVERLAY_PROTECTED_IDENTITIES: frozenset[str] = OVERLAY_STRICTEST_WINS_IDENTITIES | OVERLAY_UNIONED_IDENTITIES

# Plain data: the overlay exists to correct these, so the overlay wins outright.
OVERLAY_CORRECTABLE_IDENTITIES: frozenset[str] = (
    frozenset(ASSAY_FIELD_ALIASES) - OVERLAY_PROTECTED_IDENTITIES
)


def _spellings_of(identities: frozenset[str]) -> tuple[str, ...]:
    return tuple(
        sorted({sp for ident in identities for sp in ASSAY_FIELD_ALIASES.get(ident, (ident,))})
    )


# Spelling-level views, kept so every known alias is enumerable by callers and by the tests.
OVERLAY_CORRECTABLE_FIELDS: tuple[str, ...] = _spellings_of(OVERLAY_CORRECTABLE_IDENTITIES)
OVERLAY_NON_CORRECTABLE_FIELDS: tuple[str, ...] = _spellings_of(OVERLAY_PROTECTED_IDENTITIES)


def _qc_severity_of(raw: Any) -> int:
    """Severity of any QC-shaped value: string token, boolean, or 0/1.

    Order: FAIL (4) > UNRECOGNIZED (3) > WARN (2) > PASS (1) > UNSET (0).
    An unrecognized non-empty value outranks PASS (and WARN) so an overlay saying PASS can never
    silently launder an unknown lab verdict and erase its `unrecognized_*` alarm; an explicit FAIL
    from either layer still outranks everything.
    """
    cls = _classify_qc_value(raw)
    if cls is not None:
        return _QC_SEVERITY[cls]
    if _has_nonempty_value(raw):
        return _QC_SEVERITY["UNRECOGNIZED"]
    return 0


def _bool_gate_strictness(raw: Any) -> int:
    """Rank a boolean safety gate (`fdr_pass`, `k_off_identifiable`) for strictest-wins resolution.

    Order: FAIL (3) > UNRECOGNIZED (2) > PASS (1) > UNSET (0).
    """
    parsed = _classify_bool_gate_value(raw)
    if parsed is False:
        return 3
    if parsed is True:
        return 1
    if _has_nonempty_value(raw):
        return 2
    return 0


def _inhibition_strictness(raw: Any, present: bool) -> int:
    """Rank an inhibition-mode value so the stricter of two layers can be chosen.

    2 = blocks the affinity channel (non-comparable mode, unrecognized token, or reported-but-empty),
    1 = competitive, 0 = not reported at all.
    """
    if not present:
        return 0
    if raw is None or not str(raw).strip():
        return 2  # reported empty: a data problem, stricter than silence
    mode, recognized = classify_inhibition_mode(raw)
    if not recognized or mode in NON_COMPARABLE_INHIBITION_MODES:
        return 2
    return 1


def _layer_matching_items(layer: dict[str, Any], identity: str) -> list[tuple[str, Any]]:
    """Return every `(key, value)` in `layer` resolving to `identity` via `canonical_assay_field`."""
    spellings = ASSAY_FIELD_ALIASES.get(identity, (identity,))
    seen: set[str] = set()
    items: list[tuple[str, Any]] = []
    for sp in spellings:
        if sp in layer and sp not in seen:
            seen.add(sp)
            items.append((sp, layer[sp]))
    for key in sorted(layer):
        if key not in seen and canonical_assay_field(key) == identity:
            seen.add(key)
            items.append((key, layer[key]))
    return items


def _layer_lookup(layer: dict[str, Any], identity: str) -> tuple[bool, Any]:
    """Find `identity` in a layer under any of its spellings. Returns `(present, value)`."""
    items = _layer_matching_items(layer, identity)
    if not items:
        return False, None
    return True, items[0][1]


def _pick_layer_strictest(layer: dict[str, Any] | None, identity: str) -> tuple[bool, Any, int]:
    """Pick the strictest value for a `strictest-wins` identity across all spellings in one layer."""
    if not isinstance(layer, dict):
        return False, None, 0
    items = _layer_matching_items(layer, identity)
    if not items:
        return False, None, 0
    best_val = items[0][1]
    best_rank = -1
    for _, val in items:
        if identity == "inhibition_mode":
            rank = _inhibition_strictness(val, True)
        elif identity in ("fdr_pass", "k_off_identifiable"):
            rank = _bool_gate_strictness(val)
        else:
            rank = _qc_severity_of(val)
        if rank > best_rank:
            best_rank = rank
            best_val = val
    return True, best_val, best_rank


def _pop_identity(merged: dict[str, Any], identity: str) -> None:
    """Remove every key in `merged` whose canonical identity is `identity`."""
    for key in [k for k in merged if canonical_assay_field(k) == identity]:
        merged.pop(key, None)


def _write_identity(merged: dict[str, Any], identity: str, value: Any) -> None:
    """Write `value` under the canonical spelling and drop every sibling alias.

    Without the drop, a stale base value left under a different spelling could still be picked up
    by a reader that happens to try that alias first.
    """
    canonical_key = ASSAY_FIELD_ALIASES.get(identity, (identity,))[0]
    for key in [k for k in merged if k != canonical_key and canonical_assay_field(k) == identity]:
        merged.pop(key, None)
    merged[canonical_key] = value


def _inhibition_mode_raw(meta: dict[str, Any]) -> tuple[str | None, bool]:
    """Return `(mode_text, reported_empty)` for the inhibition mode.

    `reported_empty` is True when the key IS present but carries nothing usable (`""`, whitespace,
    `None`). That is a defect in the upstream record, distinct from never reporting the field, and
    the two must not collapse into the same downstream treatment.
    """
    present, raw = _layer_lookup(meta, "inhibition_mode")
    if not present:
        return None, False
    if raw is None:
        return None, True
    text = str(raw).strip()[:32]
    if not text:
        return None, True
    return text, False


def _load_bundle_and_assay_sidecars(
    base: Path,
    sidecar_warnings: _SidecarWarnings,
    scan: _ScannedStructures,
) -> tuple[_SidecarLayerIndex, _SidecarLayerIndex, _SidecarLayerIndex]:
    """Resiliently load FigDock bundles & AssayLink base/overlay sidecars with collision & traversal protection."""
    # Dry-side metadata (docking scores, PB checks) keeps folder-wide bare-stem completion;
    # wet-lab measurements require an exact relative-path or same-directory match.
    bundle_idx = _SidecarLayerIndex("figdock", sidecar_warnings, scan, allow_bare_stem_fallback=True)
    assay_overlay_idx = _SidecarLayerIndex(
        "assay_overlay", sidecar_warnings, scan, allow_bare_stem_fallback=False
    )
    assay_base_idx = _SidecarLayerIndex(
        "assay_base", sidecar_warnings, scan, allow_bare_stem_fallback=False
    )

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
            nested_skips: list[str] = []
            for cx_pos, cx in enumerate(complexes):
                if not isinstance(cx, dict):
                    nested_skips.append(f"complexes[{cx_pos}] is {type(cx).__name__}, not an object")
                    continue
                if not isinstance(cx.get("ranked_poses"), list):
                    # Not a Shape A complex; Shape B below decides what to do with it.
                    continue
                # `complex_cif` is path-like: a non-string there cannot name a structure, so this
                # complex is dropped -- which must be said out loud (invariant 2), not swallowed.
                cif = cx.get("complex_cif")
                if not isinstance(cif, str) or not cif.strip():
                    nested_skips.append(
                        f"complexes[{cx_pos}] (ligand_id={cx.get('ligand_id')!r}) has unusable "
                        f"complex_cif {cif!r}; its {len(cx['ranked_poses'])} pose(s) are dropped"
                    )
                    continue
                nested_found = True
                # Take rank-1 pose (or first pose) for that complex CIF
                valid_poses = [p for p in cx["ranked_poses"] if isinstance(p, dict)]
                dropped_poses = len(cx["ranked_poses"]) - len(valid_poses)
                if dropped_poses:
                    nested_skips.append(f"complexes[{cx_pos}] ('{cif}') has {dropped_poses} non-object pose(s) (skipped)")
                if valid_poses:
                    valid_poses.sort(key=lambda p: (_safe_float(p.get("pose_rank")) or 9999.0))
                    rec = dict(valid_poses[0])
                    rec["rel_path"] = cif
                    rec.setdefault("generator", f"figdock:{rec.get('engine') or 'vina'}")
                    out_items.append(rec)
                else:
                    nested_skips.append(f"complexes[{cx_pos}] ('{cif}') has no usable pose objects")
            if nested_found:
                for msg in nested_skips:
                    sidecar_warnings.warn(src_label, f"figdock: {msg}")
                return out_items

            # Shape B: top-level `ranked_poses` paired with `complexes` by UNIQUE `ligand_id` (NO unsafe positional fallback!)
            if isinstance(raw.get("ranked_poses"), list):
                cpx_by_lid: dict[str, list[str]] = {}
                for cx_pos, cx in enumerate(complexes):
                    if not isinstance(cx, dict):
                        sidecar_warnings.warn(
                            src_label, f"figdock: complexes[{cx_pos}] is {type(cx).__name__}, not an object (skipped)"
                        )
                        continue
                    if not isinstance(cx.get("complex_cif"), str) or not cx["complex_cif"].strip():
                        sidecar_warnings.warn(
                            src_label,
                            f"figdock: complexes[{cx_pos}] (ligand_id={cx.get('ligand_id')!r}) has unusable "
                            f"complex_cif {cx.get('complex_cif')!r} (no structure pairing available)",
                        )
                        continue
                    # An integral `ligand_id` must take part in pairing AND in the duplicate guard
                    # below: excluding it used to both lose the real complex_cif pairing and let the
                    # pose fall back to a bare-stem match on an unrelated structure.
                    cx_lid, cx_lid_reason = _coerce_sidecar_raw_id(cx.get("ligand_id"))
                    if not cx_lid:
                        # Absent and malformed are both "this complex cannot be paired"; neither may
                        # pass unreported just because one of them leaves `reason` empty.
                        detail = cx_lid_reason or f"missing ligand_id (got {cx.get('ligand_id')!r})"
                        sidecar_warnings.warn(
                            src_label, f"figdock: complex '{cx['complex_cif']}' cannot be paired: {detail}"
                        )
                        continue
                    cpx_by_lid.setdefault(cx_lid, []).append(cx["complex_cif"])
                dup_lids = {lid for lid, cifs in cpx_by_lid.items() if len(set(cifs)) > 1}
                for dl in sorted(dup_lids):
                    sidecar_warnings.warn(
                        src_label, f"figdock: duplicate ligand_id '{dl}' across multiple complex_cif entries (skipped)"
                    )
                for pose_pos, pose in enumerate(raw["ranked_poses"]):
                    if not isinstance(pose, dict):
                        sidecar_warnings.warn(
                            src_label, f"figdock: ranked_poses[{pose_pos}] is {type(pose).__name__}, not an object (skipped)"
                        )
                        continue
                    rec = dict(pose)
                    rec.setdefault("generator", f"figdock:{pose.get('engine') or 'vina'}")
                    lid, lid_reason = _coerce_sidecar_raw_id(pose.get("ligand_id"))
                    if lid and lid in dup_lids:
                        continue
                    if lid:
                        # Normalize in place so the pose can never be bare-stem matched under a
                        # different spelling than the one used for pairing.
                        rec["ligand_id"] = lid
                        if lid in cpx_by_lid:
                            rec.setdefault("rel_path", cpx_by_lid[lid][0])
                        else:
                            # Invariant 3: whether to warn depends on whether this pose actually has
                            # a usable path of its own, NOT on whether some key happens to exist --
                            # `rel_path: 0` and `rel_path: ""` are keys that carry no path at all.
                            own_path = next(
                                (
                                    p
                                    for p in (
                                        _coerce_sidecar_raw_id(rec.get(k), path_like=True)[0]
                                        for k in ("rel_path", "complex_cif")
                                    )
                                    if p
                                ),
                                None,
                            )
                            if not own_path:
                                sidecar_warnings.warn(
                                    src_label,
                                    f"figdock: pose ligand_id '{lid}' matches no complex_cif entry (no structure pairing)",
                                )
                    elif lid_reason:
                        sidecar_warnings.warn(src_label, f"figdock: pose has unusable ligand_id ({lid_reason})")
                    out_items.append(rec)
                return out_items

            # Declared a FigDock bundle but neither shape produced anything: report the Shape A
            # skips we held back, so a bundle can never evaporate between the two shapes.
            for msg in nested_skips:
                sidecar_warnings.warn(src_label, f"figdock: {msg}")

        matched_list = False
        for lk in list_keys:
            if isinstance(raw.get(lk), list):
                out_items = [x for x in raw[lk] if isinstance(x, dict)]
                dropped = len(raw[lk]) - len(out_items)
                if dropped:
                    sidecar_warnings.warn(src_label, f"{dropped} non-object entr(ies) in '{lk}' (skipped)")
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
            sidecar_warnings.warn(src_label, f"malformed sidecar JSON: {exc}")
            return
        for pos, item in enumerate(_extract_items(raw, list_keys, src_label)):
            # Take the first *usable* identifier; a present-but-unusable one is reported, never
            # silently dropped (a whole assay file quietly vanishing is worse than a loud warning).
            raw_id: str | None = None
            raw_id_key: str | None = None
            id_rejections: list[str] = []
            # Every identifier field is inspected, not just those ahead of the winner: a junk
            # `filename` outranked by a good `candidate_id` is still a malformed field and must be
            # reported, and "present but empty" must not be described as "absent".
            empty_keys: list[str] = []
            for id_key in _SIDECAR_ID_KEYS:
                if id_key not in item:
                    continue
                coerced, reason = _coerce_sidecar_raw_id(item[id_key], path_like=id_key in _SIDECAR_PATH_ID_KEYS)
                if coerced:
                    if raw_id is None:
                        raw_id, raw_id_key = coerced, id_key
                    continue
                if reason:
                    id_rejections.append(f"{id_key}: {reason}")
                else:
                    empty_keys.append(id_key)
            if not raw_id:
                if id_rejections:
                    detail = "; ".join(id_rejections)
                elif empty_keys:
                    detail = f"{', '.join(empty_keys)} present but empty"
                else:
                    detail = "no candidate id field present"
                sidecar_warnings.warn(src_label, f"skipped record #{pos} with unusable identifier ({detail})")
                continue
            if id_rejections or empty_keys:
                # The record was usable via some key, but another identifier field was junk or
                # empty -- say so rather than papering over it.
                parts = list(id_rejections) + ([f"{', '.join(empty_keys)} present but empty"] if empty_keys else [])
                sidecar_warnings.warn(
                    src_label, f"record #{pos} identified by {raw_id_key}='{raw_id[:48]}' ({'; '.join(parts)})"
                )
            # The identity decision (including the alias) belongs to the one uniqueness gate in
            # `_SidecarLayerIndex.add_record`; there is no second place that can produce a value.
            record_aliases: list[tuple[str, str]] = []
            for a_key in _SIDECAR_ID_KEYS:
                if a_key == raw_id_key or a_key not in item:
                    continue
                a_coerced, _a_reason = _coerce_sidecar_raw_id(
                    item[a_key], path_like=a_key in _SIDECAR_PATH_ID_KEYS
                )
                if a_coerced:
                    record_aliases.append((a_key, a_coerced))
            target_idx.add_record(
                raw_id,
                item,
                path.parent,
                base,
                src_label,
                id_key=raw_id_key or "id",
                aliases=record_aliases,
                record_label=f"record #{pos}",
            )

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


def _assay_number_or_bad(meta: dict[str, Any], *preferred_keys: str) -> tuple[float | None, str | None]:
    """Like `_assay_number`, but distinguishes "absent" from "supplied and unparseable".

    Returns `(value, bad_raw)`. A `bad_raw` of `None` with a `None` value means the field was simply
    not provided. A non-`None` `bad_raw` means the user DID fill the field and it could not be
    parsed -- those two cases must never produce the same message, because telling someone to
    "add Km" when they already typed `km_uM="abc"` sends them looking for the wrong problem.
    """
    present_raw: Any = None
    wanted = {k.casefold() for k in preferred_keys}
    for key in (*preferred_keys, *sorted(k for k in meta if k.casefold() in wanted)):
        if key not in meta:
            continue
        raw = meta.get(key)
        if raw is None:
            continue
        val = _safe_float(raw)
        if val is not None:
            return val, None
        if present_raw is None:
            present_raw = raw
    if present_raw is None:
        return None, None
    return None, str(present_raw)[:48]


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
    sidecar_warnings: _SidecarWarnings,
    scan: _ScannedStructures,
) -> _SidecarLayerIndex:
    """Deterministically index BindCraft CSV design stats with sorted traversal and collision protection."""
    idx = _SidecarLayerIndex("bindcraft", sidecar_warnings, scan)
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
                        idx.add_record(design_key, rec, csv_path.parent, base, src_label, id_key="Design")
            except Exception as exc:
                sidecar_warnings.warn(src_label, f"malformed BindCraft CSV: {exc}")
    return idx


def detect_model_provenance_and_metrics(
    fpath: Path,
    cpx: CanonicalComplex,
    bindcraft_index: _SidecarLayerIndex | None = None,
    base: Path | None = None,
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
        bc = bindcraft_index.lookup(fpath, base or fpath.parent)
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
    ec50_criterion: dict[str, Any] | None = None,
    ambiguous_band_factor: float | None = None,
) -> dict[str, Any]:
    """Scan a heterogeneous folder of Boltz-2/BoltzGen/RFD3/BindCraft/Chai-1/Protenix-v1/AF3/PDB complexes.

    The dry ranking retains every parsed candidate. Before computing the frontier, exclude
    failed assays (`assay_qc_fail`) and unknown QC/FDR verdicts (`assay_qc_unrecognized`).
    The row records `pareto_excluded_reason`. WARN and unmeasured rows remain eligible.

    `affinity_threshold_nm` overrides the one declared convention for Kd / Ki (and for Ki derived from
    IC50) for this project or batch. `ec50_criterion` declares a SCOPED EC50 criterion
    (`{"value_nm": ..., "readout": ..., "cell_system": ...}`); there is deliberately no default, and a
    bare number is rejected. `ambiguous_band_factor` sets the soft-zone width (default 10x; 3x is the
    defensible floor). All three are written back into every row and into
    `result["wet_potency_policy"]` so any downstream figure can state which lines it used.
    """
    policy = WetPotencyPolicy.resolve(
        affinity_threshold_nm=affinity_threshold_nm,
        ec50_criterion=ec50_criterion,
        ambiguous_band_factor=ambiguous_band_factor,
    )
    base = Path(folder).expanduser().resolve()
    if not base.exists() or not base.is_dir():
        raise FileNotFoundError(f"Triage folder does not exist: {base}")

    s_store = store or StructureStore()
    ix_eng = interaction_engine or InteractionEngine()
    rules = InteractionRuleSpec(show_imhb=True)
    sidecar_warnings = _SidecarWarnings()

    def _warn_sidecar(src_label: str, msg: str) -> None:
        sidecar_warnings.warn(src_label, msg)

    patterns = ("*.cif", "*.mmcif", "*.pdb")
    found: list[Path] = []
    for pat in patterns:
        it = base.rglob(pat) if recursive else base.glob(pat)
        found.extend(it)
    found.sort(key=lambda p: p.resolve().as_posix())
    raw_max = _safe_float(max_files)
    eff_max = int(raw_max) if raw_max is not None else 200
    discovered_files = list(dict.fromkeys(found))
    _scan_cap = max(1, min(eff_max, 500))
    unique_files = discovered_files[:_scan_cap]
    files_truncated = len(discovered_files) > len(unique_files)
    scan_truncation = (
        f"max_files={_scan_cap} (scanned {len(unique_files)} of {len(discovered_files)} structure files found)"
        if files_truncated
        else None
    )
    if files_truncated:
        # Otherwise `scanned_count` reads as "this is everything in the folder".
        _warn_sidecar(
            str(base.name) or ".",
            f"scan truncated: {len(discovered_files)} structures found, only the first {len(unique_files)} "
            f"scanned (max_files={eff_max}, hard cap 500); assay/sidecar records for the remaining "
            f"{len(discovered_files) - len(unique_files)} were not evaluated",
        )
    # Sidecars are loaded AFTER the scan so every identifier can be resolved against the structures
    # that were actually scanned -- the only set a sidecar row may legitimately denote.
    scan_ctx = _ScannedStructures(
        base,
        [_ScannedStructures.key_for(p, base) for p in unique_files],
        scan_truncation,
        all_keys=[_ScannedStructures.key_for(p, base) for p in discovered_files],
    )
    bindcraft_index = _load_bindcraft_tables(base, sidecar_warnings, scan_ctx)
    bundle_index, assay_overlay_index, assay_base_index = _load_bundle_and_assay_sidecars(
        base, sidecar_warnings, scan_ctx
    )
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
    unparsable_keys: set[str] = set()

    active_ledger_path = ledger_path or (base / ".figmol_triage_ledger.json")
    ledger_entries = TriageLedger(active_ledger_path).load()

    for fpath in unique_files:
        try:
            cpx = s_store.load(str(fpath))
            rep = ix_eng.analyze(cpx, rules)
        except Exception as exc:
            errors.append({"file": fpath.name, "error": str(exc)})
            unparsable_keys.add(_ScannedStructures.key_for(fpath, base))
            continue

        prov = detect_model_provenance_and_metrics(
            fpath, cpx, bindcraft_index=bindcraft_index, base=base
        )
        # Merge optional FigDock triage_bundle.json metadata safely (path/dir-scoped, zero duplicate-stem collisions!)
        b_meta = bundle_index.lookup(fpath, base)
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
        ov_match = assay_overlay_index.lookup_match(fpath, base)
        bs_match = assay_base_index.lookup_match(fpath, base)
        a_meta = _merge_assay_layers(
            ov_match.rec,
            bs_match.rec,
            overlay_strength=ov_match.strength,
            base_strength=bs_match.strength,
            candidate_id=_rel_posix_or_name(fpath, base),
            overlay_src=ov_match.src_label,
            base_src=bs_match.src_label,
            warn=_warn_sidecar,
        )
        assay_summary: dict[str, Any] | None = None
        pareto_excluded_reason: str | None = None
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
            # Pose or identity gates can take precedence in concordance without clearing this exclusion.
            if qc_pass is False or fdr_ok is False:
                pareto_excluded_reason = "assay_qc_fail"
            elif gate.unreadable_status_tokens:
                pareto_excluded_reason = "assay_qc_unrecognized"

            # Keys arrive canonicalised by `_canonicalize_assay_record`, so `Kd_nM` and cross-root
            # aliases (`kd_determination`, `value_ci_*`, `spr_recommended_model`) are already folded.
            raw_kd = _safe_float(a_meta.get("kd_nm"))
            kd_ub_in = _safe_float(a_meta.get("kd_nm_upper_bound"))
            if kd_ub_in is not None and kd_ub_in <= 0:
                kd_ub_in = None
            raw_ic50 = _safe_float(a_meta.get("ic50_nm"))
            raw_ec50 = _safe_float(a_meta.get("ec50_nm"))
            raw_ki = _safe_float(a_meta.get("ki_nm"))

            # Route `xc50_nm` + `xc50_metric` BEFORE `_resolve_wet_affinity` so `xc50_metric="KD"`
            # obeys the exact same `k_off_status x kd_method` ruling table and self-contradiction
            # gate as a directly reported `kd_nm`.
            xc50_routed_metric: str | None = None
            if a_meta.get("xc50_nm") is not None:
                xc_val = _safe_float(a_meta.get("xc50_nm"))
                if xc_val is not None and xc_val > 0:
                    xm_raw = str(a_meta.get("xc50_metric") or "").strip().upper()
                    if xm_raw == "IC50" and raw_ic50 is None:
                        raw_ic50 = xc_val
                        xc50_routed_metric = "IC50"
                    elif xm_raw == "EC50" and raw_ec50 is None:
                        raw_ec50 = xc_val
                        xc50_routed_metric = "EC50"
                    elif xm_raw == "KD" and (raw_kd is None or raw_kd <= 0):
                        raw_kd = xc_val
                        xc50_routed_metric = "Kd"
                    elif xm_raw == "KI" and raw_ki is None:
                        raw_ki = xc_val
                        xc50_routed_metric = "Ki"
                    elif xm_raw and xm_raw not in ("IC50", "EC50", "KD", "KI"):
                        alarms.append(f"unknown_xc50_metric:{xm_raw[:24]}")
                    elif not xm_raw and raw_ic50 is None:
                        alarms.append("unspecified_xc50_metric")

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
            reported_kinetic_kd = wet_aff.reported_kinetic_kd_nm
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

            # ONE potency gate, keyed on the single resolved QC verdict rather than on any individual
            # field. Suppresses active potency fields (`kd_nm`, etc.) so a QC FAIL never leaks into a
            # strength verdict, while preserving any reported Kd in `reported_kinetic_kd_nm` so the
            # underlying evidence is never confused with "never assayed".
            if qc_pass is False:
                if reported_kinetic_kd is None and raw_kd is not None and raw_kd > 0:
                    reported_kinetic_kd = raw_kd
                kd_nm = None
                kd_ub = None
                raw_ic50 = None
                raw_ec50 = None
                raw_ki = None
                if "qc_failed_potency_suppressed" not in alarms:
                    alarms.append("qc_failed_potency_suppressed")

            ic50_nm = raw_ic50 if (raw_ic50 is not None and raw_ic50 > 0) else None
            ec50_nm = raw_ec50 if (raw_ec50 is not None and raw_ec50 > 0) else None
            ki_nm = raw_ki if (raw_ki is not None and raw_ki > 0) else None
            tm_c = _safe_float(a_meta.get("tm_c"))
            monomer_pct = _safe_float(a_meta.get("monomer_pct"))

            # Cheng-Prusoff assay context, carried per record so the experiment dependence of an
            # IC50 enters the conversion explicitly rather than hiding in a per-assay config table.
            # Accepted in either camelCase-unit or lowercase spelling; never unit-guessed.
            # Every numeric context field is read strictly: a value that was supplied but cannot be
            # parsed raises a named alarm quoting the offending text, instead of silently looking
            # like an empty field.
            cp_bad: dict[str, str] = {}
            for _ctx_key, _ctx_aliases in (
                ("substrate_conc_uM", ("substrate_conc_uM", "substrate_conc_um")),
                ("km_uM", ("km_uM", "km_um")),
                ("tracer_conc_nM", ("tracer_conc_nM", "tracer_conc_nm")),
                ("tracer_kd_nM", ("tracer_kd_nM", "tracer_kd_nm")),
                ("ci_low_nm", ("ci_low_nm", "ci_low_nM", "value_ci_low_nm")),
                ("ci_high_nm", ("ci_high_nm", "ci_high_nM", "value_ci_high_nm")),
            ):
                _bad = _assay_number_or_bad(a_meta, *_ctx_aliases)[1]
                if _bad is not None:
                    cp_bad[_ctx_key] = _bad
                    alarms.append(f"unparseable_{_ctx_key}:{_bad}")
            cp_ctx = {
                "substrate_conc_uM": _pick_first_float(
                    a_meta.get("substrate_conc_uM"), a_meta.get("substrate_conc_um")
                ),
                "km_uM": _pick_first_float(a_meta.get("km_uM"), a_meta.get("km_um")),
                "tracer_conc_nM": _pick_first_float(
                    a_meta.get("tracer_conc_nM"), a_meta.get("tracer_conc_nm")
                ),
                "tracer_kd_nM": _pick_first_float(a_meta.get("tracer_kd_nM"), a_meta.get("tracer_kd_nm")),
                "unparseable_context_fields": dict(sorted(cp_bad.items())) or None,
                # Admission gate for Ki, kept per record so it is auditable (see
                # `classify_inhibition_mode`). Unreported stays None and becomes `assumed_competitive`.
                # "Not reported" and "reported as an empty value" are different facts. A key that
                # is present but blank / None / falsy says the pipeline that wrote it had a problem,
                # and must not be laundered into the benign `assumed_competitive` path.
                "inhibition_mode": _inhibition_mode_raw(a_meta)[0],
                "inhibition_mode_reported_empty": _inhibition_mode_raw(a_meta)[1],
                # Reported confidence interval, one half of the ambiguous-band union.
                "ci_low_nm": _assay_number(a_meta, "ci_low_nm", "ci_low_nM", "value_ci_low_nm"),
                "ci_high_nm": _assay_number(a_meta, "ci_high_nm", "ci_high_nM", "value_ci_high_nm"),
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
            if affinity_metric == "Kd" and wet_aff.affinity_censored and kd_ub is not None:
                affinity_censored = True

            # Replicate intervals, published rather than collapsed into a pick.
            xc50_range = _replicate_range_of(a_meta, "xc50_nm")
            kd_range = _replicate_range_of(a_meta, "kd_nm") or (
                xc50_range if xc50_routed_metric == "Kd" else None
            )
            kd_ub_range = _replicate_range_of(a_meta, "kd_nm_upper_bound")
            ic50_range = _replicate_range_of(a_meta, "ic50_nm") or (
                xc50_range if xc50_routed_metric == "IC50" else None
            )
            ec50_range = _replicate_range_of(a_meta, "ec50_nm") or (
                xc50_range if xc50_routed_metric == "EC50" else None
            )
            ki_range = _replicate_range_of(a_meta, "ki_nm") or (
                xc50_range if xc50_routed_metric == "Ki" else None
            )
            replicate_n = max(
                (
                    int(x)
                    for x in (
                        _safe_float(a_meta.get(f"{f}_replicate_n"))
                        for f in ("kd_nm", "kd_nm_upper_bound", "ic50_nm", "ec50_nm", "ki_nm", "xc50_nm")
                    )
                    if x is not None
                ),
                default=1,
            )
            replicate_disagreement = any(
                str(c.get("kind")) == ASSAY_REPLICATE_DISAGREEMENT for c in a_conflicts
            )
            if affinity_metric == "Kd" and affinity_censored:
                # Preserve replicate range for both direct `kd_nm_upper_bound` replicates and
                # kinetic `below_limit`-censored `kd_nm` replicates so a crossing upper-bound
                # interval never collapses to a geometric mean below threshold.
                affinity_range = kd_ub_range or kd_range
            else:
                affinity_range = {
                    "Kd": kd_range, "IC50": ic50_range, "EC50": ec50_range, "Ki": ki_range,
                }.get(affinity_metric or "")
            if fdr_ok is False or qc_pass is False:
                kd_range = kd_ub_range = ic50_range = ec50_range = ki_range = affinity_range = None

            alarms = sorted(dict.fromkeys(alarms))
            note_parts = [
                val.strip()
                for _, val in _layer_matching_items(a_meta, "assay_note")
                if isinstance(val, str) and val.strip()
            ]
            raw_note = " | ".join(dict.fromkeys(note_parts))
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
                    **cp_ctx,
                    "censor_reason": (
                        wet_aff.censor_reason if (affinity_metric == "Kd" and affinity_censored) else None
                    ),
                    # Provenance of the Kd and of the off-rate fit. An unresolvable off-rate invalidates
                    # the kinetic route only; a steady-state Kd never passes through k_off.
                    "kd_method": kd_method,
                    "k_off_status": gate.k_off_status,
                    # Evidence is never deleted: the lab's own number survives even when unusable.
                    "reported_kinetic_kd_nm": reported_kinetic_kd,
                    "affinity_unavailable_kinetic": wet_aff.affinity_unavailable_kinetic,
                    "affinity_unavailable_reason": wet_aff.unavailable_reason,
                    "affinity_self_contradiction": wet_aff.self_contradiction,
                    # Replicate intervals: both measurements, no selection.
                    "kd_nm_range": kd_range,
                    "kd_nm_upper_bound_range": kd_ub_range,
                    "ic50_nm_range": ic50_range,
                    "ec50_nm_range": ec50_range,
                    "ki_nm_range": ki_range,
                    "affinity_range_nm": affinity_range,
                    "replicate_n": replicate_n,
                    "replicate_disagreement": replicate_disagreement,
                    # Settled strictly from `WetPotencyPolicy` readout + gate below so it can never
                    # contradict `wet_potency_call` or `dry_wet_concordance` on the same row.
                    "wet_strength_call": WET_STRENGTH_UNKNOWN,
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
        mean_plddt = None
        if cpx.plddt_detected:
            # Weight chain means by scored residues only, preserving the full-data weighting.
            poly_chains = [
                (c.mean_bfactor, sum(r["bfactor"] is not None for r in c.sequence_residues))
                for c in cpx.chains if c.polymer_length > 0 and c.mean_bfactor is not None
            ]
            scale = 1.0 if cpx.plddt_scale_100 else 100.0
            tot_len = sum(length for _, length in poly_chains)
            if tot_len:
                weighted_bf = sum(mean * length for mean, length in poly_chains) / tot_len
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
            "pareto_excluded_reason": pareto_excluded_reason,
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
        # ---------------------------------------------------------------
        # Dry-side strength: computed unconditionally so candidates whose only wet readout is an
        # unassessable IC50 / EC50 still expose their dry evidence instead of silently losing it.
        vina_v = _safe_float(row.get("vina_kcal_mol"))
        ipsae_v = _safe_float(row.get("ipsae"))
        iptm_v = _safe_float(row.get("iptm"))
        dry_strong: bool | None
        dry_basis: str | None
        if vina_v is not None:
            dry_strong = vina_v <= -7.5
            dry_basis = "vina_kcal_mol"
        elif ipsae_v is not None:
            dry_strong = ipsae_v >= 0.55
            dry_basis = "ipsae"
        elif iptm_v is not None:
            dry_strong = iptm_v >= 0.65
            dry_basis = "iptm"
        elif rep.interface_evaluated:
            dry_strong = float(row["composite_score"]) >= 0.55
            dry_basis = "composite_score"
        else:
            # Preserve the ranking score, but an empty report supplies no evidence of weakness.
            dry_strong = None
            dry_basis = None
        row["dry_strong"] = dry_strong
        row["dry_strength_basis"] = dry_basis
        row["dry_evidence_type"] = _resolve_dry_evidence_type(row)
        row["dry_evidence_missing_reason"] = (
            "No Vina, ipSAE or ipTM score and no evaluable receptor-partner interface."
            if dry_basis is None else None
        )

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
        # Derived Ki is kept countable so it can be reported at its own evidence tier and never
        # silently pooled into the headline concordance rate.
        row["wet_affinity_is_derived"] = bool(wet_readout["is_derived"]) if wet_readout else False
        row["wet_inhibition_mode"] = wet_readout["inhibition_mode"] if wet_readout else None
        row["wet_assumed_competitive"] = bool(wet_readout["assumed_competitive"]) if wet_readout else False
        row["wet_affinity_ci_low_nm"] = wet_readout["interval_nm"][0] if (wet_readout and wet_readout["interval_nm"]) else None
        row["wet_affinity_ci_high_nm"] = wet_readout["interval_nm"][1] if (wet_readout and wet_readout["interval_nm"]) else None
        row["wet_ambiguous_reason"] = wet_readout["ambiguous_reason"] if wet_readout else None
        row["wet_conversion_refusal"] = wet_readout["conversion_refusal"] if wet_readout else None
        row["wet_unparseable_context_fields"] = (
            wet_readout["unparseable_context_fields"] if wet_readout else None
        )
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
            elif assay_summary.get("assay_identity_status") == ASSAY_IDENTITY_AMBIGUOUS:
                # We do not know that this measurement is this molecule's: no concordance claim is available.
                concordance = "assay_identity_ambiguous"
                assessment_status = "gated"
                assessment_detail = "Assay identity is ambiguous across conflicting records; no dry-wet comparison is attempted"
                row["wet_potency_call"] = None
            elif row.get("pb_valid") is False:
                concordance = "dry_pose_fail"
                assessment_status = "gated"
                assessment_detail = "PoseBusters validity gate failed; no dry-wet comparison is attempted"
            elif assay_summary.get("unreadable_status_tokens"):
                # The lab gave a verdict token the tool cannot classify: evidence survives, conclusion withheld.
                concordance = None
                assessment_status = "gated"
                assessment_detail = (
                    "Unrecognized lab QC verdict token(s) "
                    f"({', '.join(assay_summary['unreadable_status_tokens'])}); conclusion withheld"
                )
                row["wet_potency_call"] = None
            elif assay_summary.get("affinity_self_contradiction"):
                concordance = None
                assessment_status = "gated"
                assessment_detail = (
                    assay_summary.get("affinity_unavailable_reason")
                    or "Reported point estimate contradicts its own upper bound; conclusion withheld"
                )
                row["wet_potency_call"] = None
            elif assay_summary.get("affinity_unavailable_kinetic") and wet_readout is None:
                # Measured, but kinetic Kd is unusable due to a direction-less off-rate failure.
                concordance = None
                assessment_status = "gated"
                assessment_detail = (
                    assay_summary.get("affinity_unavailable_reason")
                    or "Kinetic Kd unusable due to unresolvable off-rate; conclusion withheld"
                )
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
                wet_strong = wet_readout["call"] == "strong"
                if dry_strong is None:
                    assessment_status = "missing_dry_evidence"
                    assessment_detail = row["dry_evidence_missing_reason"]
                    concordance = None
                elif wet_readout["censored"] and wet_strong:
                    # A call resting on a censored bound is a tier of its own: real, but it must
                    # not be folded into the headline point-estimate concordance rate.
                    assessment_status = "assessed_censored"
                    assessment_detail = (
                        f"Censored upper bound ({wet_readout['label']}) sits below the threshold; "
                        "tracked separately from point-estimate dry-wet concordance"
                    )
                    concordance = "concordant_hit_censored" if dry_strong else "wet_surprise_censored"
                else:
                    assessment_status = "assessed"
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
        # Derive `wet_strength_call` strictly from the settled `WetPotencyPolicy` readout + wet-lab
        # gate (never a second hard-coded 100 nM cut), so `wet_strength_call`, `wet_potency_call`,
        # `dry_wet_concordance` and CSV `assay_wet_strength_call` never contradict each other.
        settled_strength_call: str | None = None
        if assay_summary is not None:
            qc_pass_f = assay_summary.get("qc_pass")
            fdr_pass_f = assay_summary.get("fdr_pass")
            if (
                qc_pass_f is False
                or fdr_pass_f is False
                or assay_summary.get("assay_identity_status") == ASSAY_IDENTITY_AMBIGUOUS
                or assay_summary.get("unreadable_status_tokens")
                or assay_summary.get("affinity_self_contradiction")
                or wet_readout is None
                or wet_readout["is_functional"]
            ):
                settled_strength_call = WET_STRENGTH_UNKNOWN
            elif wet_readout["call"] == "strong":
                settled_strength_call = (
                    WET_STRENGTH_STRONG_CENSORED if wet_readout["censored"] else WET_STRENGTH_STRONG
                )
            elif wet_readout["call"] == "weak":
                settled_strength_call = WET_STRENGTH_WEAK
            else:
                settled_strength_call = WET_STRENGTH_UNKNOWN
            assay_summary["wet_strength_call"] = settled_strength_call

        row["dry_wet_concordance"] = concordance
        row["wet_assessment_status"] = assessment_status
        row["wet_assessment_detail"] = assessment_detail
        row["wet_strength_call"] = settled_strength_call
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

    # An ambiguity whose candidates include a file that could not be parsed must say so: otherwise
    # the user hunts for a duplicate structure when the real obstacle is an unreadable file. The
    # note is merged into the ambiguity warning itself, so the two can only survive or vanish
    # together and the explanation never depends on where the retention cap happens to fall.
    for amb_entry, amb_cands in scan_ctx.ambiguous_verdicts:
        if amb_entry is None:
            continue
        broken = [c for c in amb_cands if c in unparsable_keys]
        if broken:
            sidecar_warnings.amend(
                amb_entry,
                f" [{len(broken)} of the candidates could not be parsed as structures "
                f"({', '.join(broken[:4])}); the ambiguity stands because an unreadable file is "
                f"still a file]",
            )

    # Every lookup has now happened, so any sidecar record still unclaimed is genuinely unused data.
    # Reporting it here covers EVERY ingest path at once (invariant 1), including ones added later.
    for _layer in (bindcraft_index, bundle_index, assay_overlay_index, assay_base_index):
        _layer.report_unmatched(scan_truncation, frozenset(unparsable_keys))

    # Sequence clustering (MMseqs2 MIT if present, else deterministic k-mer identity)
    seq_clusters = cluster_sequences(
        [(r["path"], r["partner_sequence"]) for r in rows if r["partner_sequence"]],
        min_seq_id=seq_cluster_identity,
    )
    # Epitope IFP clustering
    epi_clusters = cluster_epitopes_by_ifp(rows, jaccard_threshold=epitope_jaccard_threshold)
    # Filter before dominance comparisons so excluded assays cannot displace eligible rows.
    # Keep the full dry ranking, measurements and clusters available for review.
    pareto_ordered = compute_pareto_frontier([r for r in rows if r["pareto_excluded_reason"] is None])
    pareto_paths = set(pareto_ordered)

    for r in rows:
        r["seq_cluster_id"] = seq_clusters["assignments"].get(r["path"], "S0")
        r["epitope_cluster_id"] = epi_clusters["assignments"].get(r["path"], "E0")
        r["is_pareto_optimal"] = r["path"] in pareto_paths

    hotspots = [k for k, _ in sorted(hotspot_freq.items(), key=lambda kv: (-kv[1], kv[0]))[:18]]
    heatmap_svg = render_ifp_heatmap_svg(rows[:20], hotspots)
    wet_summary = _summarize_wet_assessment(rows)

    # The buffer itself materializes the trailing notice inside the cap (see `_SidecarWarnings`),
    # so consumers that render only the list are not misled and cannot cut the notice off.
    shown_sidecar_warnings: list[dict[str, str]] = sidecar_warnings.entries()

    return {
        "folder": str(base),
        "wet_potency_policy": policy.as_dict(),
        "wet_assessment_summary": wet_summary,
        "scanned_count": len(unique_files),
        "discovered_count": len(discovered_files),
        "files_truncated": files_truncated,
        "succeeded_count": len(rows),
        "error_count": len(errors),
        "errors": errors[:10],
        "sidecar_warning_count": sidecar_warnings.total,
        "sidecar_warning_total": sidecar_warnings.total,
        "sidecar_warnings_shown": len(shown_sidecar_warnings),
        "sidecar_warnings_suppressed": sidecar_warnings.suppressed,
        "sidecar_warnings_truncated": sidecar_warnings.suppressed > 0,
        "sidecar_warnings": shown_sidecar_warnings,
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


def export_triage_policy_sidecar(triage_result: dict[str, Any]) -> str:
    """Serialize the run-level policy and assessment summary that accompany a triage CSV.

    A CSV alone cannot carry batch-level facts: which threshold was applied, how wide the soft zone
    was, and what the two-sided (wet direct/derived x dry evidence type) concordance denominators
    are. Per-row provenance columns cover the first two, but the concordance stratification is a
    property of the batch, so it ships beside the CSV as `<name>.policy.json`. Anyone plotting from
    the CSV can state which line and evidence strata they used without having to re-run the scan.
    """
    summary = triage_result.get("wet_assessment_summary") or {}
    dry_types = summary.get("dry_evidence_types") or []
    hc = summary.get("headline_concordance") or {}
    scope = hc.get("scope")
    direct_total = (summary.get("concordance_rate_direct") or {}).get("n", 0)
    if scope == "largest_homogeneous_stratum":
        top_type = hc.get("dry_evidence_type") or "unknown"
        top_n = hc.get("n", 0)
        caption_note = (
            f"This batch mixes multiple dry-side evidence types ({', '.join(dry_types)}); do not pool "
            "Vina/ipSAE/ipTM/composite into a single rate. Headline dry-wet concordance reports only "
            f"the largest homogeneous direct Kd/Ki stratum ({top_type}, direct n={top_n}); batch-wide "
            f"counts ({direct_total} directly measured across all dry types) are unpooled count totals "
            "only. Any figure or caption reporting a concordance rate must state both the wet-side "
            "direct vs derived split, the dry-side evidence stratification (`by_dry_evidence_type`), "
            "and the threshold used."
        )
    elif scope == "mixed_unpooled":
        caption_note = (
            "No single headline concordance rate is emitted for this batch: dry-side evidence mixes "
            f"multiple types ({', '.join(dry_types)}) with tied or absent uniquely largest direct Kd/Ki "
            f"strata; do not pool Vina/ipSAE/ipTM/composite into a single rate (batch-wide direct "
            f"count={direct_total} is an unpooled count total only). Report each stratum in "
            "`by_dry_evidence_type` separately, and state both the wet-side direct vs derived split, "
            "the dry-side evidence stratification (`by_dry_evidence_type`), and the threshold used."
        )
    elif scope == "homogeneous_batch":
        sole_type = hc.get("dry_evidence_type") or (dry_types[0] if dry_types else "unknown")
        sole_n = hc.get("n", direct_total)
        if sole_n > 0:
            caption_note = (
                "Headline dry-wet concordance uses directly measured Kd/Ki only within homogeneous "
                f"dry-side evidence ({sole_type}, direct n={sole_n}). Any figure or caption reporting "
                f"a concordance rate must state both the wet-side direct vs derived split, the dry-side "
                f"evidence type ({sole_type}), and the threshold used."
            )
        else:
            caption_note = (
                "No single headline concordance rate is emitted for this batch because the directly "
                f"measured Kd/Ki denominator is 0 within homogeneous dry-side evidence ({sole_type}, "
                "direct n=0). Any figure or caption reporting a concordance rate must state both the "
                f"wet-side direct vs derived split, the dry-side evidence type ({sole_type}), and the "
                "threshold used."
            )
    elif scope == "empty" or (summary.get("concordance_denominator", 0) == 0):
        caption_note = (
            "No single headline concordance rate is emitted for this batch because the directly "
            "measured Kd/Ki denominator is 0 (empty concordance denominator). Any figure or caption "
            "reporting a concordance rate must state both the wet-side direct vs derived split, the "
            "dry-side evidence stratification (`by_dry_evidence_type`), and the threshold used."
        )
    else:
        caption_note = (
            "Headline dry-wet concordance uses directly measured Kd/Ki within a homogeneous dry-side "
            "evidence stratum only. Any figure or caption reporting a concordance rate must state both "
            "the wet-side direct vs derived split, the dry-side evidence stratification "
            "(`by_dry_evidence_type`), and the threshold used."
        )
    payload = {
        "schema": "figmol.triage_policy.v1",
        "folder": triage_result.get("folder"),
        "generated_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "wet_potency_policy": triage_result.get("wet_potency_policy"),
        "wet_assessment_summary": triage_result.get("wet_assessment_summary"),
        "caption_note": f"{caption_note} {_concordance_scope_note(summary)}".rstrip(),
    }
    return json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n"


def export_triage_csv(triage_result: dict[str, Any]) -> str:
    """Serialize triage leaderboard to formula-injection-safe RFC 4180 CSV (including FigDock PoseBusters & AssayLink wet-lab columns)."""
    buf = io.StringIO()
    cols = [
        "rank", "name", "filename", "source_kind", "model_family", "partner_kind", "receptor_chain", "partner",
        "composite_score", "is_pareto_optimal", "pareto_excluded_reason", "seq_cluster_id", "epitope_cluster_id", "decision", "starred",
        "dry_wet_concordance",
        "ipsae", "pdockq2", "lis", "iptm", "ptm", "confidence_score", "vina_kcal_mol", "vinardo_kcal_mol",
        "pb_valid", "pb_status", "pb_pass_ratio", "pb_failed_checks", "figdock_consensus_rank_score", "dual_paradigm_consensus",
        "affinity_pred_value",
        "wet_assessment_status", "wet_assessment_detail", "dry_strong", "dry_strength_basis", "dry_evidence_type",
        "assay_plate", "assay_well", "assay_affinity_metric", "assay_affinity_censored",
        "wet_affinity_metric", "wet_affinity_reported_metric", "wet_affinity_value_nm",
        "wet_affinity_reported_value_nm", "wet_affinity_label", "wet_affinity_derived_from",
        "wet_potency_call", "functional_potency_call", "wet_ambiguous_reason",
        "wet_affinity_is_derived", "wet_inhibition_mode", "wet_assumed_competitive",
        "wet_affinity_ci_low_nm", "wet_affinity_ci_high_nm", "wet_conversion_refusal_code",
        "wet_unparseable_context_fields",
        "wet_potency_threshold_nm", "wet_potency_threshold_source",
        "wet_ambiguous_band_factor", "wet_ambiguous_band_source", "wet_ambiguous_band_below_floor",
        "assay_substrate_conc_uM", "assay_km_uM", "assay_tracer_conc_nM", "assay_tracer_kd_nM",
        "assay_inhibition_mode",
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
        "dry_evidence_missing_reason",
    ]
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow([sanitize_csv_cell(c) for c in cols])
    policy = triage_result.get("wet_potency_policy") or {}
    for row in triage_result.get("candidates", []):
        out_r = dict(row)
        if not out_r.get("dry_evidence_type") and out_r.get("dry_strength_basis"):
            out_r["dry_evidence_type"] = _resolve_dry_evidence_type(out_r)
        # Run-level provenance stamped onto every row: a CSV read on its own must still be able to
        # say which threshold line and which soft-zone width produced its calls.
        out_r["wet_ambiguous_band_factor"] = policy.get("ambiguous_band_factor")
        out_r["wet_ambiguous_band_source"] = policy.get("ambiguous_band_source")
        out_r["wet_ambiguous_band_below_floor"] = policy.get("ambiguous_band_below_floor")
        out_r["pb_failed_checks"] = ";".join(_safe_str_list(row.get("pb_failed_checks")))
        out_r["veto_reasons"] = ";".join(_safe_str_list(row.get("veto_reasons")))
        refusal = row.get("wet_conversion_refusal")
        out_r["wet_conversion_refusal_code"] = refusal.get("code") if isinstance(refusal, dict) else None
        out_r["wet_unparseable_context_fields"] = ";".join(
            _safe_str_list(row.get("wet_unparseable_context_fields"))
        )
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
            out_r["assay_inhibition_mode"] = af.get("inhibition_mode")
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
            rng = af.get("kd_nm_range") or af.get("kd_nm_upper_bound_range")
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
