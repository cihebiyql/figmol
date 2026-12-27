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
from collections.abc import Iterator, Sequence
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

    def __init__(
        self,
        layer_name: str,
        warnings_out: _SidecarWarnings,
        scan: _ScannedStructures,
    ) -> None:
        self.layer_name = layer_name
        self.warnings_out = warnings_out
        self.scan = scan
        # ONE map, keyed by the resolved structure. The former `dir_map`/`stem_map` are DELETED,
        # not merely unused: resolving a bare name at INGEST time (against the full file list,
        # uniqueness-checked) replaces matching it loosely at LOOKUP time, which is what let one
        # record attach to several structures.
        self.rel_map: dict[str, dict[str, Any]] = {}
        self.ambiguous_rel: set[str] = set()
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

    def _put_rel(self, key: str, rec: dict[str, Any], src_label: str) -> None:
        if key in self.ambiguous_rel:
            return
        prev = self.rel_map.get(key)
        if prev is not None and _canonical_rec_signature(prev) != _canonical_rec_signature(rec):
            self.ambiguous_rel.add(key)
            self.rel_map.pop(key, None)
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
        scoped_rel, _parent_rel, _stem, err = _normalize_safe_sidecar_id(raw_id, src_parent, base)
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
        # NOTE: when the winning identifier resolves, it is authoritative and the alias is simply
        # ignored. Treating a differing alias as a conflict here was wrong: a FigDock pose's
        # `ligand_id` names a LIGAND, and a folder may legitimately hold a structure stem-named
        # after it, so flagging that coincidence withheld correctly-paired docking scores.
        self._register(rec, src_label, f"'{candidates[0]}'", candidates[0])
        self._put_rel(candidates[0], rec, src_label)
        return True

    def lookup(self, fpath: Path, base: Path) -> dict[str, Any] | None:
        rel_p = _ScannedStructures.key_for(fpath, base)
        if rel_p in self.ambiguous_rel:
            return _AMBIGUOUS_SIDECAR
        hit = self.rel_map.get(rel_p)
        if hit is not None:
            self._mark_matched(hit)
        return hit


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
    sidecar_warnings: _SidecarWarnings,
    scan: _ScannedStructures,
) -> tuple[_SidecarLayerIndex, _SidecarLayerIndex, _SidecarLayerIndex]:
    """Resiliently load FigDock bundles & AssayLink base/overlay sidecars with collision & traversal protection."""
    bundle_idx = _SidecarLayerIndex("figdock", sidecar_warnings, scan)
    assay_overlay_idx = _SidecarLayerIndex("assay_overlay", sidecar_warnings, scan)
    assay_base_idx = _SidecarLayerIndex("assay_base", sidecar_warnings, scan)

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
) -> dict[str, Any]:
    """Scan a heterogeneous folder of Boltz-2/BoltzGen/RFD3/BindCraft/Chai-1/Protenix-v1/AF3/PDB complexes."""
    base = Path(folder).expanduser().resolve()
    if not base.exists() or not base.is_dir():
        raise FileNotFoundError(f"Triage folder does not exist: {base}")

    s_store = store or StructureStore()
    ix_eng = interaction_engine or InteractionEngine()
    rules = InteractionRuleSpec(show_imhb=True)
    sidecar_warnings = _SidecarWarnings()

    patterns = ("*.cif", "*.mmcif", "*.pdb")
    found: list[Path] = []
    for pat in patterns:
        it = base.rglob(pat) if recursive else base.glob(pat)
        found.extend(it)
    found.sort(key=lambda p: p.resolve().as_posix())
    raw_max = _safe_float(max_files)
    eff_max = int(raw_max) if raw_max is not None else 200
    _all_unique = list(dict.fromkeys(found))
    _scan_cap = max(1, min(eff_max, 500))
    unique_files = _all_unique[:_scan_cap]
    scan_truncation = (
        f"max_files={_scan_cap} (scanned {len(unique_files)} of {len(_all_unique)} structure files found)"
        if len(_all_unique) > len(unique_files)
        else None
    )
    # Sidecars are loaded AFTER the scan so every identifier can be resolved against the structures
    # that were actually scanned -- the only set a sidecar row may legitimately denote.
    scan_ctx = _ScannedStructures(
        base,
        [_ScannedStructures.key_for(p, base) for p in unique_files],
        scan_truncation,
        all_keys=[_ScannedStructures.key_for(p, base) for p in _all_unique],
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
        ov_meta = assay_overlay_index.lookup(fpath, base)
        bs_meta = assay_base_index.lookup(fpath, base)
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

            raw_kd = _safe_float(a_meta.get("kd_nm") if "kd_nm" in a_meta else a_meta.get("Kd_nM"))
            kd_nm = raw_kd if (k_off_ok is not False and raw_kd is not None and raw_kd > 0) else None
            kd_ub = _safe_float(a_meta.get("kd_nm_upper_bound"))
            if kd_ub is not None and kd_ub <= 0:
                kd_ub = None
            raw_ic50 = _safe_float(a_meta.get("ic50_nm") if "ic50_nm" in a_meta else a_meta.get("IC50_nM"))
            raw_ec50 = _safe_float(a_meta.get("ec50_nm") if "ec50_nm" in a_meta else a_meta.get("EC50_nM"))
            raw_ki = _safe_float(a_meta.get("ki_nm") if "ki_nm" in a_meta else a_meta.get("Ki_nM"))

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
        # Honest dry-wet concordance label (strictly gates on QC/FDR AND PoseBusters validity; never fabricates!)
        concordance = "unpaired"
        if assay_summary is not None:
            qc_pass_flag = assay_summary.get("qc_pass")
            fdr_pass_flag = assay_summary.get("fdr_pass")
            wet_aff_nm = next(
                (
                    v
                    for v in (
                        assay_summary.get("kd_nm"),
                        assay_summary.get("ki_nm"),
                        assay_summary.get("ic50_nm"),
                        assay_summary.get("ec50_nm"),
                        assay_summary.get("kd_nm_upper_bound"),
                    )
                    if v is not None
                ),
                None,
            )
            if qc_pass_flag is False or fdr_pass_flag is False:
                concordance = "assay_qc_fail"
            elif row.get("pb_valid") is False:
                concordance = "dry_pose_fail"
            elif wet_aff_nm is not None:
                wet_strong = float(wet_aff_nm) <= 100.0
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
                if dry_strong and wet_strong:
                    concordance = "concordant_hit"
                elif dry_strong and not wet_strong:
                    concordance = "dry_false_positive"
                elif not dry_strong and wet_strong:
                    concordance = "wet_surprise"
                else:
                    concordance = "concordant_inactive"
        row["dry_wet_concordance"] = concordance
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
    # Pareto frontier (preserve exact deterministic sorted list — NEVER iterate an unordered set!)
    pareto_ordered = compute_pareto_frontier(rows)
    pareto_paths = set(pareto_ordered)

    for r in rows:
        r["seq_cluster_id"] = seq_clusters["assignments"].get(r["path"], "S0")
        r["epitope_cluster_id"] = epi_clusters["assignments"].get(r["path"], "E0")
        r["is_pareto_optimal"] = r["path"] in pareto_paths

    hotspots = [k for k, _ in sorted(hotspot_freq.items(), key=lambda kv: (-kv[1], kv[0]))[:18]]
    heatmap_svg = render_ifp_heatmap_svg(rows[:20], hotspots)

    # The buffer itself materializes the trailing notice inside the cap (see `_SidecarWarnings`),
    # so consumers that render only the list are not misled and cannot cut the notice off.
    shown_sidecar_warnings: list[dict[str, str]] = sidecar_warnings.entries()

    return {
        "folder": str(base),
        "scanned_count": len(unique_files),
        "succeeded_count": len(rows),
        "error_count": len(errors),
        "errors": errors[:10],
        "sidecar_warning_count": sidecar_warnings.total,
        "sidecar_warnings_shown": len(shown_sidecar_warnings),
        "sidecar_warnings_suppressed": sidecar_warnings.suppressed,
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
        writer.writerow([sanitize_csv_cell(out_r.get(col)) for col in cols])
    return buf.getvalue()
