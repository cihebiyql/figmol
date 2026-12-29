"""Pure-Python layout-aware PDF text reconstruction (column segmentation, mixed layouts,
superscript attachment, header/footer/line-number/watermark filtering, floating caption/table
isolation, and cross-page sentence continuation).

Zero third-party or GPL dependencies — uses strictly Python stdlib.
"""

from __future__ import annotations

import re
import statistics
from bisect import bisect_left, bisect_right
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field, replace
from itertools import accumulate, pairwise

# ==============================================================================
# DATA STRUCTURES & CHARACTER WIDTH ESTIMATION
# ==============================================================================


@dataclass
class FontMetrics:
    """Optional per-font glyph width table extracted from PDF /Widths or CID /W."""

    widths: dict[int, float] = field(default_factory=dict)  # char_code or CID -> width in glyph units (1/1000 em)
    default_width: float = 0.0
    two_byte: bool = False
    scale: float = 0.001  # FontMatrix[0], standard 1/1000

    @property
    def has_metrics(self) -> bool:
        return bool(self.widths or (self.two_byte and self.default_width > 0))

    def advance_em(self, raw_bytes: bytes, decoded_text: str) -> float:
        """Compute text-space horizontal advance (in 1.0-em units) for a PDF string."""
        if not raw_bytes:
            return 0.0
        if self.two_byte and len(raw_bytes) >= 2 and len(raw_bytes) % 2 == 0 and (self.widths or self.default_width > 0):
            total = 0.0
            fb = self.default_width if self.default_width > 0 else 500.0
            for i in range(0, len(raw_bytes), 2):
                cid = (raw_bytes[i] << 8) | raw_bytes[i + 1]
                w = self.widths.get(cid, fb)
                total += w if w > 0 else fb
            return total * self.scale
        if self.widths:
            total = 0.0
            fb = self.default_width if self.default_width > 0 else 500.0
            for b in raw_bytes:
                w_opt = self.widths.get(b)
                if w_opt is not None and w_opt > 0:
                    total += w_opt
                elif b == 0x20:
                    total += 278.0
                else:
                    total += fb
            return total * self.scale
        return estimate_text_width_em(decoded_text)


_NARROW_CHARS = frozenset("ilIjtfr!|.,:;'`")
_THIN_CHARS = frozenset("()[]{}-–—/\\\"°˚")
_WIDE_LOWER = frozenset("mw")
_WIDE_UPPER = frozenset("MWQGOD")
_NARROW_UPPER = frozenset("IJLT")


def estimate_text_width_em(text: str) -> float:
    """Fallback proportional width estimator (in ems) when PDF font omits /Widths."""
    total = 0.0
    for ch in text:
        o = ord(ch)
        if ch == " " or ch == "\u00a0":
            total += 0.27
        elif ch in _NARROW_CHARS:
            total += 0.28
        elif ch in _THIN_CHARS:
            total += 0.34
        elif ch in _WIDE_LOWER:
            total += 0.78
        elif ch in _WIDE_UPPER:
            total += 0.80
        elif ch in _NARROW_UPPER:
            total += 0.42
        elif "a" <= ch <= "z":
            total += 0.49
        elif "A" <= ch <= "Z":
            total += 0.65
        elif "0" <= ch <= "9":
            total += 0.52
        elif 0x3000 <= o <= 0x9FFF or 0xAC00 <= o <= 0xD7AF:
            total += 1.00
        else:
            total += 0.54
    return total


@dataclass(frozen=True, slots=True)
class LayoutText:
    """Text and the offsets of surviving narrow gaps between letters in this fragment."""

    text: str
    gaps: tuple[int, ...] = ()

    @staticmethod
    def join(parts: Iterable[LayoutText | str], sep: str = "") -> LayoutText:
        strings: list[str] = []
        gaps: list[int] = []
        offset = 0
        for part in parts:
            if isinstance(part, str):
                text = part
            else:
                text = part.text
                if part.gaps:
                    gaps.extend(offset + pos for pos in part.gaps)
            strings.append(text)
            offset += len(text) + len(sep)
        return LayoutText(sep.join(strings), tuple(gaps))

    def clean(self, transform: Callable[[str], str]) -> LayoutText:
        # Gaps are between two letters. Whitespace runs, ligatures and
        # line-ending hyphens cannot cross one, so normalize each run once.
        if not self.gaps:
            return LayoutText(transform(self.text))
        runs = [transform(self.text[a:b]) for a, b in pairwise((0, *self.gaps, len(self.text)))]
        return LayoutText("".join(runs), tuple(accumulate(map(len, runs[:-1]))))

    def slice(self, start: int = 0, end: int | None = None) -> LayoutText:
        text = self.text[start:end]
        return LayoutText(text, tuple(g - start for g in self.gaps if start < g < start + len(text)))


@dataclass
class TextSpan:
    """Single positioned text fragment in PDF user space (y increases upward)."""

    x0: float
    x1: float
    y: float
    font_size: float
    text: str
    rotated: bool = False
    positioned: bool = True
    seq_idx: int = 0
    exact_width: bool = True
    gaps: tuple[int, ...] = ()

    @property
    def content(self) -> LayoutText:
        return LayoutText(self.text, self.gaps)

    @content.setter
    def content(self, value: LayoutText) -> None:
        self.text, self.gaps = value.text, value.gaps


@dataclass
class PageLayoutInput:
    """All spans extracted from one PDF page together with its optional MediaBox/CropBox."""

    page_no: int
    spans: list[TextSpan]
    page_box: tuple[float, float, float, float] | None = None


@dataclass
class _VisualLine:
    x0: float
    x1: float
    y: float
    font_size: float
    content: LayoutText
    spans: list[TextSpan] = field(default_factory=list)

    @property
    def text(self) -> str:
        return self.content.text


@dataclass
class _Block:
    kind: str  # body | caption | table | heading | provenance
    content: LayoutText
    y_top: float
    y_bot: float
    font_size: float

    @property
    def text(self) -> str:
        return self.content.text


# ==============================================================================
# REGEXES FOR NOISE, CAPTIONS, HEADINGS, AND CONTINUATION
# ==============================================================================

_WATERMARK_RE = re.compile(
    r"(?:bioRxiv\s+preprint|medRxiv\s+preprint|which\s+was\s+not\s+certified\s+by\s+peer\s+review|"
    r"copyright\s+holder\s+for\s+this\s+preprint|All\s+rights\s+reserved\.\s*No\s+reuse\s+allowed|"
    r"Downloaded\s+from\s+https?://|HHS\s+Public\s+Access|Author\s+[Mm]anuscript|"
    r"^\s*https?://doi\.org/\S+\s*(?:Article|Letter|Review|Brief\s+Communication)?\s*$|"
    r"^\s*(?:Article|Letter|Review|Research\s+Article)\s+https?://doi\.org/\S+\s*$|"
    r"^\s*UNCORRECTED\s+PROOF\s*$|^\s*CONFIDENTIAL\s*$|^\s*DRAFT\s*$)",
    re.IGNORECASE,
)
_STANDALONE_PAGE_NUM_RE = re.compile(
    r"^\s*(?:[-–—]?\s*\d{1,4}\s*[-–—]?|Page\s+\d+(?:\s+of\s+\d+)?|S?\d{1,3})\s*$",
    re.IGNORECASE,
)
_MARGIN_INT_RE = re.compile(r"^\s*\d{1,4}\s*$")
_SUPERSCRIPT_CIT_RE = re.compile(r"^\d{1,3}(?:\s*[,–−\-]\s*\d{1,3})*$")

_AA3_WORDS = frozenset(
    {
        "ala", "arg", "asn", "asp", "cys", "gln", "glu", "gly", "his", "ile",
        "leu", "lys", "met", "phe", "pro", "ser", "thr", "trp", "tyr", "val",
    }
)

_CAPTION_START_RE = re.compile(
    r"^\s*(?:(?:Supplementary|Supplemental|Extended\s+Data)\s+)?"
    r"(?:Fig(?:ure)?\.?|FIG(?:URE)?\.?|Table|TABLE|Scheme|SCHEME)\s*S?\d+[A-Za-z]?"
    r"(?:\s*[.:|—–-]\s+\S|\s+[A-Z][a-z])"
)
_TABLE_TITLE_RE = re.compile(
    r"^\s*(?:(?:Supplementary|Supplemental|Extended\s+Data)\s+)?(?:Table|TABLE)\s*S?\d+[A-Za-z]?"
    r"(?:\s*[.:|—–-]\s+\S|\s*$)|"
    r"^\s*(?:KEY\s+RESOURCES\s+TABLE|REAGENT\s+or\s+RESOURCE)\b",
    re.IGNORECASE,
)
_SECTION_HEADING_RE = re.compile(
    r"^\s*(?:(?:\d+(?:\.\d+)*|[IVX]+)[.)]?\s+)?"
    r"(?:Abstract|Summary|Introduction|Background|Results(?:\s+and\s+Discussion)?|Discussion|"
    r"Conclusions?|Concluding\s+Remarks|Methods|Materials?\s+(?:and|&)\s+Methods?|"
    r"Experimental(?:\s+(?:Section|Procedures?|Methods?))?|STAR\s*[★*]?\s*Methods|"
    r"Online\s+Methods|References|Bibliography|Acknowledgements?|Acknowledgments?|"
    r"Author\s+Contributions|Data\s+Availability|Code\s+Availability|Funding|"
    r"Competing\s+Interests|Conflict\s+of\s+Interest|Supplementary\s+(?:Information|Materials?)|"
    r"Supporting\s+Information|Figure\s+Legends?|Key\s+Resources\s+Table)\s*$",
    re.IGNORECASE,
)

_TERMINAL_END_RE = re.compile(r"[.!?。！？][)\]\"'”’»\s]*$|:\s*$")
_CONTINUES_END_RE = re.compile(
    r"(?:[-\u2010\u2011,;(\[/=~<>≤≥±]|\b(?:a|an|the|of|to|at|in|on|by|for|from|with|and|or|nor|but|"
    r"that|than|as|is|are|was|were|be|been|no|not|between|via|its|their|which|where|when|while|"
    r"whereas|if|about|approximately|both|does|do|did|has|have|had|cannot|can|could|may|might|"
    r"evidence|including|showing|forming|forms|formed|mediated|using|through|into|onto|across))\s*$",
    re.IGNORECASE,
)
_SENTENCE_SPLIT_RE = re.compile(r"[.!?。！？]+(?:[)\]\"'”’»]*(?:\[\d+(?:[,–−\-]\d+)*\])*)?(?=\s+[A-Z0-9(\[\"'“‘]|\s*$)")
_ABBREV_TAIL_RE = re.compile(
    r"\b(?:fig|figs|eq|eqs|ref|refs|tab|al|ca|approx|vs|e\.g|i\.e|dr|prof|no|cf|suppl|supp|vol|ed|eds|st|max|min)\.$",
    re.IGNORECASE,
)


# ==============================================================================
# SPAN FILTERING, SUPERSCRIPT ATTACHMENT & LINE JOINING
# ==============================================================================


def _weighted_median_font_size(spans: list[TextSpan]) -> float:
    weighted: list[tuple[float, int]] = []
    for sp in spans:
        w = len(sp.text.strip())
        if w > 0 and 4.0 <= sp.font_size <= 36.0:
            weighted.append((sp.font_size, w))
    if not weighted:
        return 10.0
    weighted.sort(key=lambda t: t[0])
    total_w = sum(w for _, w in weighted)
    acc = 0
    for fs, w in weighted:
        acc += w
        if acc * 2 >= total_w:
            return max(5.0, min(20.0, fs))
    return 10.0


def _filter_rotated_spans(spans: list[TextSpan]) -> list[TextSpan]:
    """Drop rotated spans (e.g. vertical margin watermarks / plot axes) on horizontal pages."""
    horiz_chars = sum(len(sp.text.strip()) for sp in spans if not sp.rotated)
    rot_chars = sum(len(sp.text.strip()) for sp in spans if sp.rotated)
    if horiz_chars == 0:
        return spans  # Entirely rotated page (e.g. landscape /Rotate 90)
    if horiz_chars >= rot_chars or horiz_chars >= 40:
        return [sp for sp in spans if not sp.rotated]
    return spans


def _filter_margin_line_numbers(spans: list[TextSpan], body_fs: float) -> list[TextSpan]:
    """Remove vertical strips of line numbers sitting strictly outside the body text margins."""
    alpha_spans = [sp for sp in spans if any(c.isalpha() for c in sp.text) and len(sp.text.strip()) >= 3]
    if len(alpha_spans) < 3:
        return spans
    xs0 = sorted(sp.x0 for sp in alpha_spans)
    xs1 = sorted(sp.x1 for sp in alpha_spans)
    body_x0 = xs0[max(0, int(0.05 * len(xs0)))]
    body_x1 = xs1[min(len(xs1) - 1, int(0.95 * len(xs1)))]
    if body_x1 - body_x0 < 120.0:
        return spans

    left_cands: list[int] = []
    right_cands: list[int] = []
    for idx, sp in enumerate(spans):
        t = sp.text.strip()
        if not _MARGIN_INT_RE.match(t):
            continue
        if sp.x1 <= body_x0 - 2.5 and sp.font_size <= 1.25 * body_fs:
            left_cands.append(idx)
        elif sp.x0 >= body_x1 + 2.5 and sp.font_size <= 1.25 * body_fs:
            right_cands.append(idx)

    drop: set[int] = set()
    for cands in (left_cands, right_cands):
        if len(cands) >= 3:
            # Verify they form a vertically aligned margin strip (X spread <= 22 pt)
            c_xs = [spans[i].x0 for i in cands]
            med_x = statistics.median(c_xs)
            aligned = [i for i in cands if abs(spans[i].x0 - med_x) <= 18.0]
            if len(aligned) >= 3:
                drop.update(aligned)

    if not drop:
        return spans
    return [sp for idx, sp in enumerate(spans) if idx not in drop]


def _should_bracket_citation(base_text: str, script_text: str) -> bool:
    """Whether a raised tiny numeric superscript is a reference citation rather than an exponent/unit."""
    st = script_text.strip()
    if not _SUPERSCRIPT_CIT_RE.match(st):
        return False
    bt = base_text.rstrip()
    if not bt:
        return False
    # Never bracket unit powers (Å2, m2, cm-1) or scientific notation (10^6, x10^5) or signs or chemical ions
    if re.search(r"(?:Å|A|nm|pm|µm|μm|mm|cm|m|s|M|K|C|N|O|S|H|Zn|Mg|Ca|Fe|Cu|Mn|10|[×·^+\-−])$", bt):
        # Allow multi-letter English/acronym words ending in m/s/A/M/K/C/N/O/S/H (e.g. FDA, BBL, strains, experiments)
        m_last = re.search(r"([A-Za-z]+)$", bt)
        if not (m_last and len(m_last.group(1)) >= 3 and m_last.group(1).lower() not in _AA3_WORDS and m_last.group(1).lower() not in {"angstrom", "angstroms"}):
            return False
    # Never bracket after a 3-letter amino acid code (e.g. Met^769)
    m_word = re.search(r"([A-Za-z]+)$", bt)
    if m_word and m_word.group(1).lower() in _AA3_WORDS:
        return False
    # Typical citation targets: punctuation (.,;)), words/acronyms (>=2 letters), or named compounds/models (MK-7845, AlphaFold2)
    return bool(
        bt[-1] in ".,;)"
        or re.search(r"[A-Za-z]{2,}$", bt)
        or re.search(r"[A-Za-z]{3,}[-\u2010\u2011]?\d+$", bt)
    )


def _merge_adjacent_scripts(scripts: list[TextSpan]) -> list[TextSpan]:
    """Merge adjacent tiny script spans on the same baseline (e.g. `16`, `–`, `19` -> `16–19`)."""
    if len(scripts) <= 1:
        return scripts
    ordered = sorted(scripts, key=lambda s: (-s.y, s.x0))
    merged: list[TextSpan] = []
    for sc in ordered:
        if merged:
            prev = merged[-1]
            if abs(prev.y - sc.y) <= max(1.8, 0.35 * prev.font_size):
                gap = sc.x0 - prev.x1
                if -2.0 <= gap <= max(5.0, 0.95 * prev.font_size):
                    sep = " " if gap > 0.35 * prev.font_size else ""
                    prev.content = LayoutText.join((prev.content.clean(str.rstrip), sc.content.clean(str.lstrip)), sep)
                    prev.x1 = max(prev.x1, sc.x1)
                    continue
        merged.append(replace(sc))
    return merged


def _attach_scripts_to_baselines(spans: list[TextSpan], body_fs: float) -> list[TextSpan]:
    """Attach small superscript/subscript spans inline to their parent baseline span.

    Prevents superscripts (e.g. M^pro, citation numbers ^26, ^34, Å^2) from forming separate
    floating lines above prose or colliding across two columns.
    """
    if len(spans) < 2:
        return spans

    baselines: list[TextSpan] = []
    scripts: list[TextSpan] = []
    for sp in spans:
        t = sp.text.strip()
        if not t:
            continue
        if sp.font_size <= 0.80 * body_fs and len(t) <= 18:
            scripts.append(sp)
        else:
            baselines.append(sp)

    if not scripts or not baselines:
        return spans

    # Work on copies so we don't mutate caller objects (preserve exact_width!)
    base_copies = [replace(sp) for sp in baselines]
    scripts_sorted = _merge_adjacent_scripts(scripts)
    unattached: list[TextSpan] = []

    # Build coarse Y-buckets with x0-sorted indices and prefix-max x1 so candidate lookup and
    # intervening-span checks run in O((S + B) log B) instead of O(S * B^2).
    bin_h = max(12.0, 1.5 * body_fs)
    y_bins_raw: dict[int, list[int]] = {}
    tall_bases: list[int] = []
    orig_x1s = [b.x1 for b in base_copies]
    for idx_b, b in enumerate(base_copies):
        if b.font_size > bin_h:
            tall_bases.append(idx_b)
        else:
            yb = int(b.y // bin_h)
            y_bins_raw.setdefault(yb, []).append(idx_b)

    # bin_idx -> (sorted_base_indices, sorted_x0s, prefix_max_x1, bin_max_fs)
    y_bins: dict[int, tuple[list[int], list[float], list[float], float]] = {}
    for yb, idxs in y_bins_raw.items():
        idxs.sort(key=lambda k: base_copies[k].x0)
        x0s = [base_copies[k].x0 for k in idxs]
        pref_x1: list[float] = []
        run_max = -1e18
        max_fs = 0.0
        for k in idxs:
            bk = base_copies[k]
            if bk.x1 > run_max:
                run_max = bk.x1
            pref_x1.append(run_max)
            if bk.font_size > max_fs:
                max_fs = bk.font_size
        y_bins[yb] = (idxs, x0s, pref_x1, max_fs)

    max_x1_growth = 0.0

    def _has_intervening_baseline(b_idx: int, b_y: float, b_x0: float, sc_x0: float, line_tol: float) -> bool:
        """Return True iff another baseline span on the same visual line starts strictly between
        `b_x0` and `sc_x0 - 0.2` (never counting punctuation/clauses strictly to the RIGHT of `sc_x0`)."""
        right_lim = sc_x0 - 0.2
        if right_lim <= b_x0:
            return False
        byb = int(b_y // bin_h)
        for nb in (byb - 1, byb, byb + 1):
            binfo = y_bins.get(nb)
            if binfo is None:
                continue
            b_idxs, b_x0s, _, _ = binfo
            lo = bisect_right(b_x0s, b_x0)
            hi = bisect_left(b_x0s, right_lim)
            for pos in range(lo, hi):
                j = b_idxs[pos]
                if j != b_idx:
                    other = base_copies[j]
                    if abs(other.y - b_y) <= line_tol and b_x0 < other.x0 < right_lim:
                        return True
        for j in tall_bases:
            if j != b_idx:
                other = base_copies[j]
                if abs(other.y - b_y) <= line_tol and b_x0 < other.x0 < right_lim:
                    return True
        return False

    for sc in scripts_sorted:
        best_idx = -1
        best_dist = 1e9
        best_after = True

        syb = int(sc.y // bin_h)
        cand_after: list[int] = list(tall_bases)
        cand_before: list[int] = list(tall_bases)
        for nb in (syb - 1, syb, syb + 1):
            binfo = y_bins.get(nb)
            if binfo is None:
                continue
            b_idxs, b_x0s, pref_x1, max_fs = binfo
            max_gap_bin = max(8.0, 1.35 * max_fs)
            lo_a = bisect_left(pref_x1, sc.x0 - max_gap_bin - max_x1_growth)
            hi_a = bisect_right(b_x0s, sc.x0)
            if lo_a < hi_a:
                cand_after.extend(b_idxs[lo_a:hi_a])
            max_lead_bin = max(5.0, 0.75 * max_fs)
            lo_l = bisect_left(b_x0s, sc.x1 - 2.0)
            hi_l = bisect_right(b_x0s, sc.x1 + max_lead_bin)
            if lo_l < hi_l:
                cand_before.extend(b_idxs[lo_l:hi_l])

        for i in cand_after:
            b = base_copies[i]
            dy = sc.y - b.y
            # Superscript sits up to +0.85*fs above baseline; subscript down to -0.50*fs below
            if not (-0.50 * b.font_size <= dy <= 0.85 * b.font_size):
                continue
            # Prefer attaching immediately after `b` (never attach to the END of a span starting to the right of `sc`!)
            min_after_x = b.x0 + 0.5 * min(b.font_size, max(1.0, b.x1 - b.x0))
            max_gap = max(8.0, 1.35 * b.font_size)
            if min_after_x <= sc.x0 <= b.x1 + max_gap:
                # Never steal a script across an intervening baseline span strictly between `b` and `sc`
                # (e.g. `at 2.7` + `Å` + `2` + `, in ...`: `Å` blocks `2.7`, while trailing `,` never blocks `Å`!)
                line_tol = max(2.5, 0.45 * b.font_size)
                if _has_intervening_baseline(i, b.y, b.x0, sc.x0, line_tol):
                    continue
                # Penalize overshoot (`b.x1 > sc.x0`) instead of rewarding it with 0.0!
                if sc.x0 >= b.x1:
                    horiz_d = sc.x0 - b.x1
                else:
                    overshoot = b.x1 - sc.x0
                    if b.exact_width and overshoot > max(4.0, 0.8 * b.font_size):
                        continue
                    horiz_d = overshoot * 2.5
                score = horiz_d + 0.5 * abs(dy)
                if score < best_dist:
                    best_dist = score
                    best_idx = i
                    best_after = True

        for i in cand_before:
            b = base_copies[i]
            dy = sc.y - b.y
            if not (-0.50 * b.font_size <= dy <= 0.85 * b.font_size):
                continue
            if sc.x1 <= b.x0 + 2.0 and b.x0 - sc.x1 <= max(5.0, 0.75 * b.font_size):
                # Rare leading superscript right before a word (never before closing/clause punctuation!)
                bt_l = b.text.lstrip()
                if bt_l and bt_l[0] in ".,;:)]?!":
                    continue
                horiz_d = max(0.0, b.x0 - sc.x1) + 4.0
                score = horiz_d + 0.5 * abs(dy)
                if score < best_dist:
                    best_dist = score
                    best_idx = i
                    best_after = False

        if best_idx >= 0:
            b = base_copies[best_idx]
            dy = sc.y - b.y
            script = sc.content.clean(str.strip)
            st = script.text
            is_raised_sup = dy >= 0.14 * b.font_size and sc.font_size <= 0.78 * b.font_size
            if best_after:
                if is_raised_sup and _should_bracket_citation(b.text, st):
                    base = b.content.clean(str.rstrip)
                    bt_r = base.text
                    if bt_r and bt_r[-1] in ".!?":
                        # Place citation before sentence-ending punctuation (`word [34].`) so sentence
                        # boundaries remain unambiguous (`word.[34]` blocks `. ` sentence termination).
                        b.content = LayoutText.join((base.slice(end=-1).clean(str.rstrip), " [", script, "]", bt_r[-1]))
                    else:
                        b.content = LayoutText.join((base, " [", script, "]"))
                else:
                    # Preserve tight inline script (Mpro, Å2, Zn2+, p21Cip1)
                    b.content = LayoutText.join((b.content.clean(str.rstrip), script))
                b.x1 = max(b.x1, sc.x1)
                growth = b.x1 - orig_x1s[best_idx]
                if growth > max_x1_growth:
                    max_x1_growth = growth
            else:
                if is_raised_sup and _SUPERSCRIPT_CIT_RE.match(st):
                    b.content = LayoutText.join(("[", script, "] ", b.content.clean(str.lstrip)))
                else:
                    b.content = LayoutText.join((script, b.content.clean(str.lstrip)))
                b.x0 = min(b.x0, sc.x0)
        else:
            unattached.append(sc)

    return base_copies + unattached


def _inline_content(spans: list[TextSpan]) -> LayoutText:
    """Join horizontally sorted spans on the same visual line using physical gap width."""
    if not spans:
        return LayoutText("")
    ordered = sorted(spans, key=lambda s: (s.x0, s.seq_idx))
    deduped: list[TextSpan] = []
    for sp in ordered:
        t = sp.text
        if not t.strip():
            continue
        if deduped:
            prev = deduped[-1]
            # Drop fake-bold duplicate overprint at virtually identical position
            if sp.text.strip() == prev.text.strip() and abs(sp.x0 - prev.x0) <= max(1.5, 0.25 * prev.font_size):
                prev.x1 = max(prev.x1, sp.x1)
                continue
        deduped.append(sp)

    if not deduped:
        return LayoutText("")
    out: list[LayoutText | str] = [deduped[0].content]
    prev = deduped[0]
    for sp in deduped[1:]:
        gap = sp.x0 - prev.x1
        fs_ref = max(5.0, 0.5 * (prev.font_size + sp.font_size))
        prev_txt = prev.text
        cur_txt = sp.text
        if prev_txt.endswith((" ", "\t")) or cur_txt.startswith((" ", "\t")):
            out.append(sp.content)
        else:
            need_space = gap > 0.14 * fs_ref
            # Avoid false space before closing punctuation when gap is marginal,
            # or across a split decimal (`2.` + `78`) where slight width estimation error could insert a space.
            is_split_decimal = (
                prev_txt.endswith(".")
                and cur_txt[0].isdigit()
                and len(prev_txt) >= 2
                and prev_txt[-2].isdigit()
            )
            if need_space and (
                (gap < 0.28 * fs_ref and (cur_txt[0] in ".,;:)]?!%" or prev_txt[-1] in "([“‘"))
                or (is_split_decimal and gap < (0.55 if not prev.exact_width else 0.30) * fs_ref)
            ):
                need_space = False
            if need_space:
                out.append(" ")
            out.append(sp.content)
        prev = sp
    # Collapse internal multi-spaces cleanly while preserving single spaces
    return LayoutText.join(out).clean(lambda t: re.sub(r"[ \t]+", " ", t).strip())


def _join_spans_inline(spans: list[TextSpan]) -> str:
    return _inline_content(spans).text


def _group_spans_into_rows(spans: list[TextSpan], body_fs: float) -> list[list[TextSpan]]:
    """Cluster spans into horizontal visual rows sorted top-to-bottom (descending Y)."""
    non_empty = [sp for sp in spans if sp.text.strip()]
    if not non_empty:
        return []
    ordered = sorted(non_empty, key=lambda s: (-s.y, s.x0))
    rows: list[list[TextSpan]] = []
    row_ys: list[float] = []
    row_y_sums: list[float] = []
    for sp in ordered:
        tol = max(2.2, 0.42 * min(body_fs, sp.font_size))
        if rows and abs(row_ys[-1] - sp.y) <= tol:
            rows[-1].append(sp)
            # O(1) running baseline average (avoids O(N^2) re-summation on dense horizontal streams)
            row_y_sums[-1] += sp.y
            row_ys[-1] = row_y_sums[-1] / len(rows[-1])
        else:
            rows.append([sp])
            row_ys.append(sp.y)
            row_y_sums.append(sp.y)
    for r in rows:
        r.sort(key=lambda s: (s.x0, s.seq_idx))
        # Only clamp genuine physical overlaps (never carve artificial whitespace gaps between non-overlapping spans!)
        for idx_s in range(len(r) - 1):
            cur_s = r[idx_s]
            nxt_s = r[idx_s + 1]
            if cur_s.text.strip() == nxt_s.text.strip():
                continue
            if cur_s.x1 > nxt_s.x0:
                cur_s.x1 = max(cur_s.x0 + 2.0, nxt_s.x0)
    return rows


# ==============================================================================
# CROSS-PAGE HEADER / FOOTER / WATERMARK REMOVAL
# ==============================================================================


def _norm_edge_sig(text: str) -> str:
    s = re.sub(r"\d+", "#", text.strip().lower())
    s = re.sub(r"\s+", " ", s)
    return s


def _strip_headers_footers_watermarks(
    page_rows_list: list[list[list[TextSpan]]],
    page_boxes: list[tuple[float, float, float, float]],
    page_body_fs: list[float],
) -> tuple[list[list[list[TextSpan]]], list[list[LayoutText]]]:
    """Identify and strip running headers, running footers, standalone page numbers, and watermarks.

    Returns (cleaned_page_rows_list, figmol_provenance_footers_per_page).
    """
    n_pages = len(page_rows_list)
    top_sig_pages: dict[str, set[int]] = {}
    bot_sig_pages: dict[str, set[int]] = {}

    # Pass 1: collect normalized top/bottom edge line signatures across pages
    for p_idx, (rows, box) in enumerate(zip(page_rows_list, page_boxes, strict=True)):
        if not rows:
            continue
        _, by0, _, by1 = box
        bh = max(100.0, by1 - by0)
        top_cut = by1 - 0.11 * bh
        bot_cut = by0 + 0.10 * bh
        for r_idx, row in enumerate(rows):
            ry = sum(s.y for s in row) / len(row)
            txt = _join_spans_inline(row)
            if not txt:
                continue
            sig = _norm_edge_sig(txt)
            if len(sig) > 160:
                continue
            if r_idx < 2 or ry >= top_cut:
                top_sig_pages.setdefault(sig, set()).add(p_idx)
            if r_idx >= len(rows) - 2 or ry <= bot_cut:
                bot_sig_pages.setdefault(sig, set()).add(p_idx)

    # Signatures repeating on >= 2 distinct pages (including 2-page PDFs!) are running headers/footers
    min_repeat = 2 if n_pages >= 2 else 999
    repeated_top = {sig for sig, ps in top_sig_pages.items() if len(ps) >= min_repeat and len(sig) >= 3}
    repeated_bot = {sig for sig, ps in bot_sig_pages.items() if len(ps) >= min_repeat and len(sig) >= 3}

    cleaned: list[list[list[TextSpan]]] = []
    provenance: list[list[LayoutText]] = []

    for rows, box, bfs in zip(page_rows_list, page_boxes, page_body_fs, strict=True):
        _, by0, _, by1 = box
        bh = max(100.0, by1 - by0)
        top_cut = by1 - 0.11 * bh
        bot_cut = by0 + 0.10 * bh
        strict_top = by1 - 0.09 * bh
        strict_bot = by0 + 0.09 * bh
        p_clean: list[list[TextSpan]] = []
        p_prov: list[LayoutText] = []

        row_ys = [sum(s.y for s in r) / len(r) for r in rows]
        for r_idx, row in enumerate(rows):
            ry = row_ys[r_idx]
            row_fs = max(s.font_size for s in row)
            content = _inline_content(row)
            txt = content.text
            if not txt:
                continue

            # Preserve FigMOL's own exported provenance footer separately (never mixed into body prose)
            if "Generated locally by FigMOL" in txt:
                p_prov.append(content)
                continue

            # Explicit preprint / publisher watermarks anywhere on the page
            if _WATERMARK_RE.search(txt) and len(txt) <= 260:
                continue

            sig = _norm_edge_sig(txt)
            is_top = r_idx < 2 or ry >= top_cut
            is_bot = r_idx >= len(rows) - 2 or ry <= bot_cut

            if is_top and sig in repeated_top and (n_pages >= 3 or (ry >= top_cut and len(txt) <= 120)):
                continue
            if is_bot and sig in repeated_bot and (n_pages >= 3 or (ry <= bot_cut and len(txt) <= 120)):
                continue

            # Isolated non-repeating odd/even running header/footer in the extreme top/bottom 8% margin:
            # smaller font than body, separated by a wide margin gap (>=2.4*body_fs), short, not a heading/caption.
            if (
                n_pages >= 2
                and len(rows) >= 2
                and len(txt) <= 110
                and row_fs <= 0.88 * bfs
                and not _SECTION_HEADING_RE.match(txt)
                and not _CAPTION_START_RE.match(txt)
                and not _TABLE_TITLE_RE.match(txt)
            ):
                if r_idx == 0 and ry >= by1 - 0.08 * bh and (ry - row_ys[1]) >= max(24.0, 2.4 * bfs):
                    continue
                if r_idx == len(rows) - 1 and ry <= by0 + 0.08 * bh and (row_ys[-2] - ry) >= max(24.0, 2.4 * bfs):
                    continue

            # Standalone bare page numbers in top/bottom 9% margin (when page has real content)
            if (
                len(rows) >= 6
                and (ry >= strict_top or ry <= strict_bot or r_idx == 0 or r_idx == len(rows) - 1)
                and _STANDALONE_PAGE_NUM_RE.match(txt)
            ):
                continue

            p_clean.append(row)

        cleaned.append(p_clean)
        provenance.append(p_prov)

    return cleaned, provenance


# ==============================================================================
# COLUMN GUTTER DETECTION & MIXED-LAYOUT Y-BAND SEGMENTATION
# ==============================================================================


def _split_row_into_chunks(row: list[TextSpan], gap_thresh: float) -> list[list[TextSpan]]:
    chunks: list[list[TextSpan]] = []
    for sp in row:
        if chunks and (sp.x0 - chunks[-1][-1].x1) <= gap_thresh:
            chunks[-1].append(sp)
        else:
            chunks.append([sp])
    return chunks


def _is_tabular_row(row: list[TextSpan], body_fs: float) -> bool:
    """Detect rows with >= 3 widely separated short cells (tables, reagent tables, numeric grids)."""
    chunks = _split_row_into_chunks(row, max(18.0, 2.2 * body_fs))
    if len(chunks) < 3:
        return False
    word_counts = [len(_join_spans_inline(ch).split()) for ch in chunks]
    med_words = statistics.median(word_counts)
    if len(chunks) >= 4 and med_words <= 4.0:
        return True
    return len(chunks) >= 3 and med_words <= 2.5


def _split_row_across_gutter(
    r: list[TextSpan],
    gx: float,
    min_gap: float,
    left_margin_ref: float | None = None,
    right_edge_ref: float | None = None,
    body_fs: float = 10.0,
) -> tuple[list[TextSpan], list[TextSpan], list[TextSpan], bool]:
    """Partition row spans into (left, right, crossing, has_clean_gutter_gap) around `gx`.

    For unmetricized synthetic fonts (`exact_width=False`), safely handles estimated-width
    overshoot of a left-column span into a distinct right-column span without altering
    inline spacing or tearing full-width lines with mid-line font switches.
    """
    left = [sp for sp in r if sp.x1 <= gx + 1.5]
    right = [sp for sp in r if sp.x0 >= gx - 1.5]
    crossing = [sp for sp in r if sp.x0 < gx - 1.5 and sp.x1 > gx + 1.5]

    # Case 1: unmetricized 2-span row where left-column span (`exact_width=False`, x0 far left of gx)
    # estimated-overshot into a right-column span starting cleanly at `>= gx`.
    if (
        len(crossing) == 1
        and not crossing[0].exact_width
        and crossing[0].x0 < gx - 100.0
        and right
        and not left
        and min(sp.x0 for sp in right) >= gx
        and crossing[0].x1 <= min(sp.x0 for sp in right) + 12.0
    ):
        left = [crossing[0]]
        crossing = []
        return left, right, crossing, True

    # Case 2: single unmetricized left-column body span whose estimated x1 slightly overshoots gx
    if (
        len(r) == 1
        and len(crossing) == 1
        and not crossing[0].exact_width
        and left_margin_ref is not None
        and right_edge_ref is not None
        and crossing[0].font_size <= 1.15 * body_fs
        and abs(crossing[0].x0 - left_margin_ref) <= 18.0
        and crossing[0].x1 < gx + 0.42 * max(80.0, right_edge_ref - gx)
    ):
        return [crossing[0]], [], [], True

    if crossing:
        return left, right, crossing, False
    if left and right:
        gap = min(sp.x0 for sp in right) - max(sp.x1 for sp in left)
        # Allow minor unmetricized left-span overshoot into right column when spans are column-wide apart
        if gap < min_gap and not left[-1].exact_width and left[-1].x0 < gx - 100.0 and (min(sp.x0 for sp in right) - left[-1].x0) >= 200.0:
            return left, right, [], True
        return left, right, [], gap >= min_gap
    return left, right, [], True


def _detect_page_gutter(
    rows: list[list[TextSpan]],
    body_fs: float,
    prior_gx: float | None = None,
) -> tuple[float | None, int]:
    """Find a genuine 2-column vertical gutter X coordinate via horizontal gap projection.

    Supports both overlapping 2-column pages AND staggered-figure 2-column pages (where left prose
    and right prose occupy non-overlapping Y ranges due to single-column figures).
    Returns (gutter_x, strong_row_count). Returns (None, 0) for single-column pages.
    """
    if len(rows) < 4:
        return None, 0

    all_spans = [sp for r in rows for sp in r if sp.text.strip()]
    if len(all_spans) < 6:
        return None, 0

    xs0 = sorted(sp.x0 for sp in all_spans)
    xs1 = sorted(sp.x1 for sp in all_spans)
    cx0 = xs0[max(0, int(0.02 * len(xs0)))]
    cx1 = xs1[min(len(xs1) - 1, int(0.98 * len(xs1)))]
    cw = cx1 - cx0
    if cw < 180.0:
        return None, 0

    min_gap = max(7.5, 0.95 * body_fs)
    lo = int(cx0 + 0.35 * cw)
    hi = int(cx0 + 0.65 * cw)
    if prior_gx is not None and (cx0 + 0.30 * cw <= prior_gx <= cx0 + 0.70 * cw):
        candidates = list(range(max(lo, int(prior_gx) - 24), min(hi, int(prior_gx) + 24) + 1, 2))
        if not candidates:
            candidates = list(range(lo, hi + 1, 3))
    else:
        candidates = list(range(lo, hi + 1, 3))

    non_table_rows = [r for r in rows if not _is_tabular_row(r, body_fs)]
    if len(non_table_rows) < 3:
        return None, 0

    best_gx: float | None = None
    best_score = -1.0
    best_count = 0

    def _is_prose_side(side: list[TextSpan]) -> bool:
        if not side:
            return False
        w = max(sp.x1 for sp in side) - min(sp.x0 for sp in side)
        txt = _join_spans_inline(side)
        return w >= 0.16 * cw or len(txt.split()) >= 3

    for gx_i in candidates:
        gx = float(gx_i)
        split_pairs: list[tuple[list[TextSpan], list[TextSpan], float]] = []
        left_prose_rows: list[list[TextSpan]] = []
        right_prose_rows: list[list[TextSpan]] = []
        crossing_count = 0

        for r in non_table_rows:
            left, right, crossing, clean_gap = _split_row_across_gutter(r, gx, min_gap)
            if crossing or not clean_gap:
                crossing_count += 1
                continue
            l_ok = _is_prose_side(left)
            r_ok = _is_prose_side(right)
            if l_ok:
                left_prose_rows.append(left)
            if r_ok:
                right_prose_rows.append(right)
            if l_ok and r_ok:
                gap = max(min_gap, min(sp.x0 for sp in right) - max(sp.x1 for sp in left))
                split_pairs.append((left, right, gap))

        n_split = len(split_pairs)
        staggered_ok = False
        if n_split < 3:
            # Handle staggered single-column figures (left prose at top + right prose at bottom, or vice versa)
            min_side = 2 if (prior_gx is not None and abs(gx - prior_gx) <= 18.0) else 3
            if (
                len(left_prose_rows) >= min_side
                and len(right_prose_rows) >= min_side
                and crossing_count <= max(2, int(0.35 * len(non_table_rows)))
            ):
                l_edge_s = max(sp.x1 for side in left_prose_rows for sp in side)
                r_start_s = min(sp.x0 for side in right_prose_rows for sp in side)
                if r_start_s - l_edge_s >= max(8.0, 1.0 * body_fs):
                    staggered_ok = True
            if not staggered_ok:
                continue

        # Verify column-start alignment on left and right prose sets
        l_src = [p[0] for p in split_pairs] if n_split >= 3 else left_prose_rows
        r_src = [p[1] for p in split_pairs] if n_split >= 3 else right_prose_rows
        l_starts = [min(sp.x0 for sp in s) for s in l_src]
        r_starts = [min(sp.x0 for sp in s) for s in r_src]
        l_med = statistics.median(l_starts)
        r_med = statistics.median(r_starts)
        align_frac = 0.45 if n_split >= 3 else 0.60
        l_aligned = sum(1 for x in l_starts if abs(x - l_med) <= 26.0)
        r_aligned = sum(1 for x in r_starts if abs(x - r_med) <= 26.0)
        if l_aligned < max(2, int(align_frac * len(l_src))) or r_aligned < max(2, int(align_frac * len(r_src))):
            continue

        # Verify alphabetic prose ratio (rejects purely numeric 2-column tables)
        alpha_l = sum(sum(c.isalpha() for c in _join_spans_inline(s)) for s in l_src)
        total_l = sum(max(1, len(_join_spans_inline(s))) for s in l_src)
        alpha_r = sum(sum(c.isalpha() for c in _join_spans_inline(s)) for s in r_src)
        total_r = sum(max(1, len(_join_spans_inline(s))) for s in r_src)
        if alpha_l / max(1, total_l) < 0.45 or alpha_r / max(1, total_r) < 0.45:
            continue

        med_gap = (
            statistics.median(p[2] for p in split_pairs)
            if split_pairs
            else max(min_gap, r_med - max(sp.x1 for s in l_src for sp in s))
        )
        prior_bonus = 2.0 if (prior_gx is not None and abs(gx - prior_gx) <= 12.0) else 0.0
        eff_count = n_split if n_split >= 3 else min(len(left_prose_rows), len(right_prose_rows))
        score = eff_count + 0.05 * min(med_gap, 30.0) + prior_bonus - (0.5 if staggered_ok else 0.0)
        if score > best_score:
            best_score = score
            best_gx = gx
            best_count = eff_count

    if best_gx is None:
        return None, 0

    # Refine exact gutter midpoint between left right-edges and right left-edges
    left_edges: list[float] = []
    right_edges: list[float] = []
    for r in non_table_rows:
        left, right, crossing, clean_gap = _split_row_across_gutter(r, best_gx, min_gap)
        if not crossing and clean_gap:
            if left and _is_prose_side(left):
                lx1 = max(sp.x1 for sp in left)
                if lx1 <= best_gx + 2.0:
                    left_edges.append(lx1)
            if right and _is_prose_side(right):
                rx0 = min(sp.x0 for sp in right)
                if rx0 >= best_gx - 2.0:
                    right_edges.append(rx0)
    if left_edges and right_edges:
        left_edges.sort()
        right_edges.sort()
        # Use median right-column margin so 1-2 inline-italic full-width banner lines never drag gutter_x leftward
        r_edge = statistics.median(right_edges)
        valid_left = [x for x in left_edges if x < r_edge - min_gap]
        if valid_left:
            l_edge = valid_left[min(len(valid_left) - 1, int(0.85 * len(valid_left)))]
            best_gx = 0.5 * (l_edge + r_edge)

    return best_gx, best_count


def _rows_to_visual_lines(rows: list[list[TextSpan]]) -> list[_VisualLine]:
    lines: list[_VisualLine] = []
    for r in rows:
        content = _inline_content(r)
        if not content.text:
            continue
        x0 = min(sp.x0 for sp in r)
        x1 = max(sp.x1 for sp in r)
        y = sum(sp.y for sp in r) / len(r)
        fs = max(sp.font_size for sp in r)
        lines.append(_VisualLine(x0=x0, x1=x1, y=y, font_size=fs, content=content, spans=r))
    return lines


def _assemble_column_blocks(
    lines: list[_VisualLine],
    body_fs: float,
    *,
    force_table: bool = False,
) -> list[_Block]:
    """Group visual lines within one column (or full-width band) into semantic blocks."""
    if not lines:
        return []
    if force_table:
        content = LayoutText.join((ln.content for ln in lines), "\n")
        return [_Block("table", content, lines[0].y, lines[-1].y, body_fs)]

    # Empirical typical line pitch (handles single-spaced 11pt AND double-spaced 24pt manuscripts!)
    pitches = [
        lines[i - 1].y - lines[i].y
        for i in range(1, len(lines))
        if 0.85 * body_fs <= (lines[i - 1].y - lines[i].y) <= 2.8 * body_fs
    ]
    typical_pitch = statistics.median(pitches) if pitches else 1.25 * body_fs

    # Column horizontal bounds for paragraph indent / short-last-line detection
    col_x0 = statistics.median(sorted(ln.x0 for ln in lines)[: max(1, len(lines) // 2)])
    col_x1 = max(ln.x1 for ln in lines)
    col_w = max(40.0, col_x1 - col_x0)

    blocks: list[_Block] = []
    cur_lines: list[_VisualLine] = []
    cur_kind = "body"

    def _flush() -> None:
        nonlocal cur_lines, cur_kind
        if not cur_lines:
            return
        # Cleanly join lines within the block; preserve trailing hyphen + \n for paper_claims
        blocks.append(
            _Block(
                kind=cur_kind,
                content=LayoutText.join((ln.content for ln in cur_lines), "\n"),
                y_top=cur_lines[0].y,
                y_bot=cur_lines[-1].y,
                font_size=statistics.median(ln.font_size for ln in cur_lines),
            )
        )
        cur_lines = []
        cur_kind = "body"

    for ln in lines:
        t = ln.text.strip()
        is_cap_start = bool(_CAPTION_START_RE.match(t))
        is_tab_title = bool(_TABLE_TITLE_RE.match(t))
        is_heading = bool(_SECTION_HEADING_RE.match(t))

        if not cur_lines:
            cur_lines = [ln]
            cur_kind = "table" if is_tab_title else ("caption" if is_cap_start else ("heading" if is_heading else "body"))
            continue

        prev = cur_lines[-1]
        dy = prev.y - ln.y
        gap_thresh = max(1.48 * typical_pitch, 1.75 * max(prev.font_size, ln.font_size))
        big_gap = dy > gap_thresh

        # Font-size shift between caption/heading and body
        prev_is_small = prev.font_size <= 0.90 * body_fs
        cur_is_body_size = ln.font_size >= 0.94 * body_fs
        caption_ends_to_body = cur_kind == "caption" and (
            big_gap or (prev_is_small and cur_is_body_size and dy > 1.25 * typical_pitch)
        )

        # Paragraph indentation or short-ended previous sentence
        prev_ended = bool(_TERMINAL_END_RE.search(prev.text))
        indented = (ln.x0 - col_x0) >= max(8.0, 0.75 * body_fs) and (ln.x0 - col_x0) <= 0.25 * col_w
        short_prev = (prev.x1 < col_x1 - 0.18 * col_w) and col_w >= 140.0
        para_break = (
            big_gap
            or is_cap_start
            or is_tab_title
            or is_heading
            or cur_kind == "heading"
            or caption_ends_to_body
            or (prev_ended and (indented or (short_prev and dy >= 1.15 * typical_pitch)))
        )

        if para_break:
            _flush()
            cur_lines = [ln]
            cur_kind = "table" if is_tab_title else ("caption" if is_cap_start else ("heading" if is_heading else "body"))
        else:
            cur_lines.append(ln)

    _flush()
    return blocks


def _is_figure_callout_noise(blk: _Block) -> bool:
    """Detect sparse vector-figure diagram labels (axis ticks, panel letters A/B/C) that are not prose."""
    if blk.kind != "body":
        return False
    lines = [ln.strip() for ln in blk.text.splitlines() if ln.strip()]
    if len(lines) < 4:
        return False
    # Never drop if it contains sentence punctuation + decent words or residue/structure claims
    if any("." in ln and len(ln.split()) >= 5 for ln in lines):
        return False
    avg_words = sum(len(ln.split()) for ln in lines) / len(lines)
    short_frac = sum(1 for ln in lines if len(ln) <= 14) / len(lines)
    return avg_words <= 2.1 and short_frac >= 0.75


def _layout_single_page(
    rows: list[list[TextSpan]],
    body_fs: float,
    gutter_x: float | None,
    provenance_footers: list[LayoutText],
) -> tuple[list[_Block], list[_Block], list[_Block], list[LayoutText]]:
    """Segment one page into ordered (body_blocks, caption_blocks, table_blocks, provenance_footers)."""
    if not rows:
        return [], [], [], provenance_footers

    body_blocks: list[_Block] = []
    caption_blocks: list[_Block] = []
    table_blocks: list[_Block] = []

    def _route_blocks(blks: list[_Block]) -> None:
        for b in blks:
            if b.kind == "caption":
                caption_blocks.append(b)
            elif b.kind == "table":
                table_blocks.append(b)
            elif _is_figure_callout_noise(b):
                # Keep figure diagram noise isolated out of body prose
                continue
            else:
                body_blocks.append(b)

    if gutter_x is None:
        # Single-column page: still separate contiguous multi-column table zones from prose!
        zones: list[tuple[str, list[list[TextSpan]]]] = []
        for r in rows:
            zk = "table" if _is_tabular_row(r, body_fs) else "full"
            if zones and zones[-1][0] == zk:
                zones[-1][1].append(r)
            else:
                zones.append((zk, [r]))
        # Require >= 3 rows to treat a zone as a table (avoids misclassifying a 1-2 line header/title)
        merged_zones: list[tuple[str, list[list[TextSpan]]]] = []
        for zk, zrows in zones:
            eff_k = "table" if (zk == "table" and len(zrows) >= 3) else "full"
            if merged_zones and merged_zones[-1][0] == eff_k:
                merged_zones[-1][1].extend(zrows)
            else:
                merged_zones.append((eff_k, zrows))

        for zk, zrows in merged_zones:
            vlines = _rows_to_visual_lines(zrows)
            _route_blocks(_assemble_column_blocks(vlines, body_fs, force_table=(zk == "table")))
        return body_blocks, caption_blocks, table_blocks, provenance_footers

    # Mixed / Two-column page: first identify genuine multi-row (>=3 consecutive) tabular blocks
    raw_tab_flags = [_is_tabular_row(r, body_fs) for r in rows]
    in_table = [False] * len(rows)
    ti = 0
    while ti < len(rows):
        if raw_tab_flags[ti]:
            tj = ti
            while tj < len(rows) and raw_tab_flags[tj]:
                tj += 1
            if tj - ti >= 3:
                for k in range(ti, tj):
                    in_table[k] = True
            ti = tj
        else:
            ti += 1

    # Classify each row as `table`, `full`, or `two_col`
    min_gap = max(7.0, 0.85 * body_fs)
    all_x0s = [sp.x0 for r in rows for sp in r if sp.x0 < gutter_x]
    all_x1s = [sp.x1 for r in rows for sp in r]
    left_margin_ref = min(all_x0s) if all_x0s else 0.0
    right_edge_ref = max(all_x1s) if all_x1s else gutter_x * 2.0
    # Estimate the true right-column start margin (`right_col_x0`) and left-column right edge (`left_col_x1`)
    # so a full-width line whose inline font-switch gap happens to sit inside the gutter corridor
    # (well left of `right_col_x0`) is NOT misclassified as a two-column split row!
    r_starts_all = sorted(
        min(sp.x0 for sp in r if sp.x0 >= gutter_x - 1.5)
        for r in rows
        if any(sp.x0 >= gutter_x - 1.5 for sp in r) and not any(sp.x0 < gutter_x - 1.5 and sp.x1 > gutter_x + 1.5 for sp in r)
    )
    right_col_x0 = statistics.median(r_starts_all) if r_starts_all else gutter_x
    l_ends_all = sorted(
        max(sp.x1 for sp in r if sp.x1 <= gutter_x + 1.5)
        for r in rows
        if any(sp.x1 <= gutter_x + 1.5 for sp in r) and not any(sp.x0 < gutter_x - 1.5 and sp.x1 > gutter_x + 1.5 for sp in r)
    )
    has_clean_left_ref = len(l_ends_all) >= 2
    left_col_x1 = l_ends_all[min(len(l_ends_all) - 1, int(0.80 * len(l_ends_all)))] if l_ends_all else gutter_x
    gutter_corridor_w = max(0.0, right_col_x0 - left_col_x1)

    row_tags: list[tuple[str, list[TextSpan], list[TextSpan], list[TextSpan]]] = []
    for r_i, r in enumerate(rows):
        if in_table[r_i]:
            row_tags.append(("table", r, [], []))
            continue
        left, right, crossing, clean_gap = _split_row_across_gutter(
            r, gutter_x, min_gap, left_margin_ref, right_edge_ref, body_fs
        )
        # If both sides are present on the row, verify the right side actually starts near the right column
        # (or spans a genuine gutter-sized gap) rather than being an inline font switch inside a full-width line!
        inline_switch_in_corridor = False
        if not crossing and clean_gap and left and right:
            r_x0 = min(sp.x0 for sp in right)
            l_x1 = max(sp.x1 for sp in left)
            row_gap = r_x0 - l_x1
            if r_x0 < right_col_x0 - 16.0 and row_gap < max(1.6 * body_fs, 0.45 * gutter_corridor_w):
                inline_switch_in_corridor = True
            elif (
                has_clean_left_ref
                and gutter_corridor_w >= 14.0
                and row_gap < min_gap
                and l_x1 > left_col_x1 + max(10.0, 0.55 * gutter_corridor_w)
            ):
                # Left span physically crossed >55% of the proven gutter corridor with near-zero gap
                # (e.g. unmetricized full-width Abstract switching inline italic right near right_col_x0).
                inline_switch_in_corridor = True
            elif has_clean_left_ref and l_x1 > right_col_x0 + 4.0:
                inline_switch_in_corridor = True
        if crossing or not clean_gap or inline_switch_in_corridor:
            row_tags.append(("full", r, [], []))
        else:
            row_tags.append(("two_col", r, left, right))

    # Group contiguous zones
    raw_zones: list[tuple[str, list[tuple[list[TextSpan], list[TextSpan], list[TextSpan]]]]] = []
    for tag, full_r, left_r, right_r in row_tags:
        if raw_zones and raw_zones[-1][0] == tag:
            raw_zones[-1][1].append((full_r, left_r, right_r))
        else:
            raw_zones.append((tag, [(full_r, left_r, right_r)]))

    # Smooth tiny anomalies:
    # A short left-only `two_col` run (<= 3 rows, ZERO right-side rows) adjacent to a `full` zone
    # is the short last line of a full-width title/abstract/caption -> merge into `full`.
    smoothed: list[tuple[str, list[tuple[list[TextSpan], list[TextSpan], list[TextSpan]]]]] = []
    for idx, (tag, items) in enumerate(raw_zones):
        eff_tag = tag
        if tag == "two_col" and len(items) <= 3 and all(not it[2] for it in items):
            prev_is_full = idx > 0 and raw_zones[idx - 1][0] == "full"
            next_is_full = idx + 1 < len(raw_zones) and raw_zones[idx + 1][0] == "full"
            if prev_is_full or next_is_full:
                eff_tag = "full"
        if smoothed and smoothed[-1][0] == eff_tag:
            smoothed[-1][1].extend(items)
        else:
            smoothed.append((eff_tag, list(items)))

    def _emit_two_col_group(
        two_col_items: list[tuple[list[TextSpan], list[TextSpan], list[TextSpan]]],
        float_y_bands: list[tuple[float, float]],
    ) -> None:
        if not two_col_items:
            return
        left_rows = [it[1] for it in two_col_items if it[1]]
        right_rows = [it[2] for it in two_col_items if it[2]]
        # Filter figure callout noise BEFORE cross-column / cross-float stitching!
        left_blocks = [b for b in _assemble_column_blocks(_rows_to_visual_lines(left_rows), body_fs) if not _is_figure_callout_noise(b)]
        right_blocks = [b for b in _assemble_column_blocks(_rows_to_visual_lines(right_rows), body_fs) if not _is_figure_callout_noise(b)]

        # Stitch body prose interrupted within the SAME column by an extracted mid-page floating figure/table
        def _stitch_across_floats(col_blocks: list[_Block]) -> list[_Block]:
            if not float_y_bands or len(col_blocks) < 2:
                return col_blocks
            stitched: list[_Block] = [col_blocks[0]]
            for blk in col_blocks[1:]:
                prev = stitched[-1]
                if (
                    prev.kind == "body"
                    and blk.kind == "body"
                    and any(blk.y_top <= fy_top and prev.y_bot >= fy_bot for fy_top, fy_bot in float_y_bands)
                    and _should_join_across_break(prev.text, blk.text, cross_page=False)
                ):
                    prev.content = LayoutText.join((prev.content.clean(str.rstrip), blk.content.clean(str.lstrip)), "\n")
                    prev.y_bot = blk.y_bot
                else:
                    stitched.append(blk)
            return stitched

        left_blocks = _stitch_across_floats(left_blocks)
        right_blocks = _stitch_across_floats(right_blocks)

        # Handle 2-column figure caption split across left & right columns:
        for lb in left_blocks:
            if lb.kind != "caption":
                continue
            for rb in list(right_blocks):
                if (
                    rb.kind == "body"
                    and rb.font_size <= 0.92 * body_fs
                    and rb.y_top <= lb.y_top + 18.0
                    and rb.y_bot >= lb.y_bot - 60.0
                ):
                    lb.content = LayoutText.join((lb.content, rb.content), "\n")
                    right_blocks.remove(rb)
                    break

        # Seamless cross-column body continuation (Left Column bottom -> Right Column top):
        left_body = [b for b in left_blocks if b.kind in ("body", "heading")]
        right_body = [b for b in right_blocks if b.kind in ("body", "heading")]
        if (
            left_body
            and right_body
            and left_body[-1].kind == "body"
            and right_body[0].kind == "body"
            and _should_join_across_break(left_body[-1].text, right_body[0].text, cross_page=False)
        ):
            left_body[-1].content = LayoutText.join((left_body[-1].content, right_body[0].content), "\n")
            right_blocks.remove(right_body[0])

        _route_blocks(left_blocks)
        _route_blocks(right_blocks)

    # Walk zones: extract mid-page floating tables/captions/figures WITHOUT breaking unified Left -> Right reading order!
    # Only a genuine full-width section heading (e.g. full-width `Methods` banner) splits upper and lower 2-col sections.
    pending_two_col: list[tuple[list[TextSpan], list[TextSpan], list[TextSpan]]] = []
    pending_float_bands: list[tuple[float, float]] = []

    for z_idx, (tag, items) in enumerate(smoothed):
        if tag == "two_col":
            pending_two_col.extend(items)
            continue

        vlines = _rows_to_visual_lines([it[0] for it in items])
        z_blocks = _assemble_column_blocks(vlines, body_fs, force_table=(tag == "table"))
        has_more_two_col = any(t == "two_col" for t, _ in smoothed[z_idx + 1 :])

        if not pending_two_col:
            # Top-of-page full-width banner (title/abstract/top figure/top table) before any 2-column prose
            _route_blocks(z_blocks)
            continue

        if has_more_two_col:
            # Mid-page full/table zone between upper and lower two-column bands!
            is_section_split = any(b.kind == "heading" for b in z_blocks)
            if is_section_split:
                _emit_two_col_group(pending_two_col, pending_float_bands)
                pending_two_col = []
                pending_float_bands = []
                _route_blocks(z_blocks)
            else:
                # Floating mid-page figure caption, table, or graphic callout: isolate it and keep 2-col unified!
                if vlines:
                    pending_float_bands.append((vlines[0].y, vlines[-1].y))
                for b in z_blocks:
                    if b.kind == "table":
                        table_blocks.append(b)
                    elif b.kind == "caption":
                        caption_blocks.append(b)
                    elif not _is_figure_callout_noise(b):
                        # Non-caption mid-page full-width float (e.g. legend/callout box): keep as caption/float
                        caption_blocks.append(replace(b, kind="caption"))
        else:
            # Trailing full-width / table zone after the last two-column band
            _emit_two_col_group(pending_two_col, pending_float_bands)
            pending_two_col = []
            pending_float_bands = []
            _route_blocks(z_blocks)

    if pending_two_col:
        _emit_two_col_group(pending_two_col, pending_float_bands)

    return body_blocks, caption_blocks, table_blocks, provenance_footers


# ==============================================================================
# CROSS-COLUMN & CROSS-PAGE CONTINUATION
# ==============================================================================


def _should_join_across_break(tail_text: str, head_text: str, *, cross_page: bool = False) -> bool:
    """Whether `tail_text` (end of column/page) continues directly into `head_text`.

    Cross-page stitching is strictly fail-closed: requires `head_text` to visibly continue
    mid-sentence (lowercase letter, digit, length unit, or continuation punctuation) so an
    unstripped uppercase header/footer/title can NEVER splice onto an incomplete sentence
    to fabricate a period and hide a wrong distance on the next page.
    """
    t = tail_text.rstrip()
    h = head_text.lstrip()
    if len(t) < 12 or not h:
        return False
    if _TERMINAL_END_RE.search(t) and not _ABBREV_TAIL_RE.search(t):
        return False
    if _SECTION_HEADING_RE.match(h.splitlines()[0]) or _CAPTION_START_RE.match(h):
        return False
    # Ends with hyphenated word split
    if t[-1] in "-\u2010\u2011" and h[0].islower():
        return True
    # Next chunk clearly starts mid-sentence (lowercase, digit, unit, closing/open punct)
    if h[0].islower() or h[0].isdigit() or h[0] in "Å°˚±~≈([),;":
        return True
    if cross_page:
        # Fail-closed across page breaks: do not stitch onto an uppercase-starting block
        return False
    # Same-page cross-column / cross-float: allow continuation after unmistakable connector or open paren
    return bool(_CONTINUES_END_RE.search(t) or t.count("(") > t.count(")"))


def _extract_leading_sentence_completion(content: LayoutText) -> tuple[LayoutText, LayoutText]:
    """Split `text` into (leading_sentence_completion, remainder) at the first real sentence boundary."""
    text = content.text
    for m in _SENTENCE_SPLIT_RE.finditer(text):
        prefix = text[: m.end()]
        if _ABBREV_TAIL_RE.search(prefix):
            continue
        if prefix.count("(") > prefix.count(")") and len(prefix) < 400:
            continue
        return content.slice(end=m.end()).clean(str.rstrip), content.slice(m.end()).clean(str.lstrip)
    return content.clean(str.strip), LayoutText("")


def _stitch_cross_page_continuations(
    page_parts: list[tuple[list[_Block], list[_Block], list[_Block], list[LayoutText]]],
) -> None:
    """Pull cross-page body sentence completions from page p+1 onto page p (in-place)."""
    for i in range(len(page_parts) - 1):
        cur_body = page_parts[i][0]
        nxt_body = page_parts[i + 1][0]
        if not cur_body or not nxt_body:
            continue
        tail_blk = cur_body[-1]
        head_blk = nxt_body[0]
        if tail_blk.kind != "body" or head_blk.kind != "body":
            continue
        if not _should_join_across_break(tail_blk.text, head_blk.text, cross_page=True):
            continue
        completion, remainder = _extract_leading_sentence_completion(head_blk.content)
        if not completion.text:
            continue
        tail_blk.content = LayoutText.join((tail_blk.content.clean(str.rstrip), completion), "\n")
        if remainder.text:
            head_blk.content = remainder
        else:
            nxt_body.pop(0)


# ==============================================================================
# PUBLIC ENTRYPOINT
# ==============================================================================


def _finalize_page_text(
    body_blocks: list[_Block],
    caption_blocks: list[_Block],
    table_blocks: list[_Block],
    provenance_footers: list[LayoutText],
) -> LayoutText:
    # If the page's body prose ends mid-sentence (unstitched cut-off at page break), keep that
    # trailing incomplete body block AFTER floating captions/tables so `segment_pages` preserves
    # `cut_at_page_end = True` and never treats the next page's first sentence as complete!
    trailing_cut_block: _Block | None = None
    body_main = list(body_blocks)
    if (
        body_main
        and (caption_blocks or table_blocks)
        and body_main[-1].kind == "body"
        and not _TERMINAL_END_RE.search(body_main[-1].text.rstrip())
    ):
        trailing_cut_block = body_main.pop()

    sections = [b.content for b in (*body_main, *caption_blocks, *table_blocks)]
    if trailing_cut_block is not None:
        sections.append(trailing_cut_block.content)
    sections.extend(provenance_footers)
    out = LayoutText.join((s.clean(str.strip) for s in sections if s.text.strip()), "\n\n").clean(_clean_page)
    # Close a trailing floating caption block with a blank line so `segment_pages` keeps ALL sentences
    # of the caption in `section="figure_caption"` (instead of leaking sentence 2+ into Methods/unknown).
    if out.text and caption_blocks and not table_blocks and trailing_cut_block is None and not provenance_footers:
        return LayoutText(out.text + "\n\n", out.gaps)
    return out


def _clean_page(raw_txt: str) -> str:
    # Normalize common ligatures & Angstrom symbol while preserving `word-\nnext` for paper_claims
    raw_txt = (
        raw_txt.replace("\ufb01", "fi")
        .replace("\ufb02", "fl")
        .replace("\ufb00", "ff")
        .replace("\ufb03", "ffi")
        .replace("\ufb04", "ffl")
        .replace("\u212b", "Å")
        .replace("\u00ad", "")
    )
    # Fix stray space after end-of-line hyphen ("senes- \ncent" -> "senes-\ncent")
    raw_txt = re.sub(r"([A-Za-z][-\u2010\u2011])[ \t]+\n", r"\1\n", raw_txt)
    raw_txt = re.sub(r"[ \t]+", " ", raw_txt)
    raw_txt = re.sub(r"\n{3,}", "\n\n", raw_txt)
    return raw_txt.strip()


def _clean_unpositioned(text: str) -> str:
    text = text.replace("\ufb01", "fi").replace("\ufb02", "fl").replace("\ufb00", "ff").replace("\u212b", "Å")
    return re.sub(r"[ \t]+", " ", text).strip()


def reconstruct_document_pages(pages_in: list[PageLayoutInput]) -> list[str]:
    """Reconstruct reading-order text across all pages of a PDF document."""
    return [page.text for page in reconstruct_page_content(pages_in)]


def reconstruct_page_content(pages_in: list[PageLayoutInput]) -> list[LayoutText]:
    """Keep gaps attached to their own source characters throughout layout."""
    if not pages_in:
        return []

    n = len(pages_in)
    raw_unpositioned: dict[int, LayoutText] = {}
    page_rows_list: list[list[list[TextSpan]]] = [[] for _ in range(n)]
    page_boxes: list[tuple[float, float, float, float]] = [(0.0, 0.0, 612.0, 792.0) for _ in range(n)]
    page_body_fs: list[float] = [10.0 for _ in range(n)]

    # Phase 1: Per-page rotation filter, margin line-number filter, superscript attachment & row grouping
    for idx, pin in enumerate(pages_in):
        spans = [sp for sp in pin.spans if sp.text.strip()]
        if not spans:
            continue
        pos_spans = [sp for sp in spans if sp.positioned]
        if not pos_spans:
            # Purely unpositioned legacy content stream: preserve emission order
            runs = (sp.content.clean(str.strip) for sp in sorted(spans, key=lambda s: s.seq_idx))
            raw_unpositioned[idx] = LayoutText.join(runs, "\n").clean(_clean_unpositioned)
            continue

        filtered = _filter_rotated_spans(pos_spans)
        body_fs = _weighted_median_font_size(filtered)
        page_body_fs[idx] = body_fs
        filtered = _filter_margin_line_numbers(filtered, body_fs)
        attached = _attach_scripts_to_baselines(filtered, body_fs)
        rows = _group_spans_into_rows(attached, body_fs)
        page_rows_list[idx] = rows

        if pin.page_box is not None and pin.page_box[2] > pin.page_box[0] and pin.page_box[3] > pin.page_box[1]:
            page_boxes[idx] = pin.page_box
        elif attached:
            page_boxes[idx] = (
                min(sp.x0 for sp in attached),
                min(sp.y for sp in attached),
                max(sp.x1 for sp in attached),
                max(sp.y for sp in attached) + body_fs,
            )

    # Phase 2: Document-wide running header / footer / watermark stripping
    cleaned_rows_list, provenance_list = _strip_headers_footers_watermarks(page_rows_list, page_boxes, page_body_fs)

    # Phase 3: Document-wide 2-column gutter estimation (consensus across pages)
    initial_gutters: list[float] = []
    for idx, rows in enumerate(cleaned_rows_list):
        if idx in raw_unpositioned or not rows:
            continue
        gx, cnt = _detect_page_gutter(rows, page_body_fs[idx], prior_gx=None)
        if gx is not None and cnt >= 6:
            initial_gutters.append(gx)

    doc_gx: float | None = None
    if len(initial_gutters) >= 2 or (len(initial_gutters) == 1 and n <= 2):
        doc_gx = statistics.median(initial_gutters)

    # Phase 4: Per-page layout zone segmentation (single-col / 2-col / mixed + floating caption/table isolation)
    page_parts: list[tuple[list[_Block], list[_Block], list[_Block], list[LayoutText]]] = []
    for idx, rows in enumerate(cleaned_rows_list):
        if idx in raw_unpositioned:
            page_parts.append(([], [], [], []))
            continue
        gx, _ = _detect_page_gutter(rows, page_body_fs[idx], prior_gx=doc_gx)
        parts = _layout_single_page(rows, page_body_fs[idx], gx, provenance_list[idx])
        page_parts.append(parts)

    # Phase 5: Cross-page body prose continuation stitching
    _stitch_cross_page_continuations(page_parts)

    # Phase 6: Finalize page strings
    out_pages: list[LayoutText] = []
    for idx in range(n):
        if idx in raw_unpositioned:
            out_pages.append(raw_unpositioned[idx])
        else:
            body_b, cap_b, tab_b, prov_f = page_parts[idx]
            out_pages.append(_finalize_page_text(body_b, cap_b, tab_b, prov_f))
    return out_pages
