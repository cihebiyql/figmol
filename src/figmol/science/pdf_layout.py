"""Pure-Python layout-aware PDF text reconstruction (column segmentation, mixed layouts,
superscript attachment, header/footer/line-number/watermark filtering, floating caption/table
isolation, and cross-page sentence continuation).

Zero third-party or GPL dependencies — uses strictly Python stdlib.
"""

from __future__ import annotations

import re
import statistics
from dataclasses import dataclass, field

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
    text: str
    spans: list[TextSpan] = field(default_factory=list)


@dataclass
class _Block:
    kind: str  # body | caption | table | heading | provenance
    text: str
    y_top: float
    y_bot: float
    font_size: float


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
                    prev.text = prev.text.rstrip() + sep + sc.text.lstrip()
                    prev.x1 = max(prev.x1, sc.x1)
                    continue
        merged.append(
            TextSpan(sc.x0, sc.x1, sc.y, sc.font_size, sc.text, sc.rotated, sc.positioned, sc.seq_idx)
        )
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

    # Work on copies so we don't mutate caller objects
    base_copies = [
        TextSpan(sp.x0, sp.x1, sp.y, sp.font_size, sp.text, sp.rotated, sp.positioned, sp.seq_idx)
        for sp in baselines
    ]
    scripts_sorted = _merge_adjacent_scripts(scripts)
    unattached: list[TextSpan] = []

    for sc in scripts_sorted:
        best_idx = -1
        best_dist = 1e9
        best_after = True
        for i, b in enumerate(base_copies):
            dy = sc.y - b.y
            # Superscript sits up to +0.85*fs above baseline; subscript down to -0.50*fs below
            if not (-0.50 * b.font_size <= dy <= 0.85 * b.font_size):
                continue
            # Prefer attaching immediately after `b` (same horizontal neighborhood, never across a column gutter!)
            max_gap = max(8.0, 1.35 * b.font_size)
            if b.x0 - 2.0 <= sc.x0 <= b.x1 + max_gap:
                horiz_d = max(0.0, sc.x0 - b.x1)
                score = horiz_d + 0.5 * abs(dy)
                if score < best_dist:
                    best_dist = score
                    best_idx = i
                    best_after = True
            elif sc.x1 <= b.x0 + 2.0 and b.x0 - sc.x1 <= max(5.0, 0.75 * b.font_size):
                # Rare leading superscript right before a word
                horiz_d = max(0.0, b.x0 - sc.x1) + 4.0
                score = horiz_d + 0.5 * abs(dy)
                if score < best_dist:
                    best_dist = score
                    best_idx = i
                    best_after = False

        if best_idx >= 0:
            b = base_copies[best_idx]
            dy = sc.y - b.y
            st = sc.text.strip()
            is_raised_sup = dy >= 0.14 * b.font_size and sc.font_size <= 0.78 * b.font_size
            if best_after:
                if is_raised_sup and _should_bracket_citation(b.text, st):
                    bt_r = b.text.rstrip()
                    if bt_r and bt_r[-1] in ".!?":
                        # Place citation before sentence-ending punctuation (`word [34].`) so sentence
                        # boundaries remain unambiguous (`word.[34]` blocks `. ` sentence termination).
                        b.text = bt_r[:-1].rstrip() + f" [{st}]" + bt_r[-1]
                    else:
                        b.text = bt_r + f" [{st}]"
                else:
                    # Preserve tight inline script (Mpro, Å2, Zn2+, p21Cip1)
                    b.text = b.text.rstrip() + st
                b.x1 = max(b.x1, sc.x1)
            else:
                if is_raised_sup and _SUPERSCRIPT_CIT_RE.match(st):
                    b.text = f"[{st}] " + b.text.lstrip()
                else:
                    b.text = st + b.text.lstrip()
                b.x0 = min(b.x0, sc.x0)
        else:
            unattached.append(sc)

    return base_copies + unattached


def _join_spans_inline(spans: list[TextSpan]) -> str:
    """Join horizontally sorted spans on the same visual line using physical gap width."""
    if not spans:
        return ""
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
        return ""
    out: list[str] = [deduped[0].text]
    prev = deduped[0]
    for sp in deduped[1:]:
        gap = sp.x0 - prev.x1
        fs_ref = max(5.0, 0.5 * (prev.font_size + sp.font_size))
        prev_txt = out[-1]
        cur_txt = sp.text
        if prev_txt.endswith((" ", "\t")) or cur_txt.startswith((" ", "\t")):
            out.append(cur_txt)
        else:
            need_space = gap > 0.14 * fs_ref
            # Avoid false space before closing punctuation/decimals when gap is marginal
            if need_space and gap < 0.28 * fs_ref and (
                cur_txt[0] in ".,;:)]?!%"
                or prev_txt[-1] in "([“‘"
                or (prev_txt.endswith(".") and cur_txt[0].isdigit() and len(prev_txt) >= 2 and prev_txt[-2].isdigit())
            ):
                need_space = False
            if need_space:
                out.append(" ")
            out.append(cur_txt)
        prev = sp
    txt = "".join(out)
    # Collapse internal multi-spaces cleanly while preserving single spaces
    return re.sub(r"[ \t]+", " ", txt).strip()


def _group_spans_into_rows(spans: list[TextSpan], body_fs: float) -> list[list[TextSpan]]:
    """Cluster spans into horizontal visual rows sorted top-to-bottom (descending Y)."""
    non_empty = [sp for sp in spans if sp.text.strip()]
    if not non_empty:
        return []
    ordered = sorted(non_empty, key=lambda s: (-s.y, s.x0))
    rows: list[list[TextSpan]] = []
    row_ys: list[float] = []
    for sp in ordered:
        tol = max(2.2, 0.42 * min(body_fs, sp.font_size))
        if rows and abs(row_ys[-1] - sp.y) <= tol:
            rows[-1].append(sp)
            # Update running baseline average weighted lightly
            row_ys[-1] = sum(s.y for s in rows[-1]) / len(rows[-1])
        else:
            rows.append([sp])
            row_ys.append(sp.y)
    for r in rows:
        r.sort(key=lambda s: (s.x0, s.seq_idx))
        # Clamp estimated-width overshoots when a font omitted /Widths (e.g. synthetic Base-14 PDFs)
        # and another distinct span starts far to its right on the same visual row.
        for idx_s in range(len(r) - 1):
            cur_s = r[idx_s]
            nxt_s = r[idx_s + 1]
            if cur_s.text.strip() == nxt_s.text.strip():
                continue
            if not cur_s.exact_width and (nxt_s.x0 - cur_s.x0) >= 120.0 and cur_s.x1 > nxt_s.x0 - 12.0:
                cur_s.x1 = max(cur_s.x0 + 10.0, nxt_s.x0 - 14.0)
            elif (nxt_s.x0 - cur_s.x0) >= 120.0 and cur_s.x1 > nxt_s.x0 + 25.0:
                cur_s.x1 = max(cur_s.x0 + 10.0, nxt_s.x0 - 12.0)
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
) -> tuple[list[list[list[TextSpan]]], list[list[str]]]:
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

    # Signatures repeating on >= 2 distinct pages (when doc has >= 3 pages) are running headers/footers
    min_repeat = 2 if n_pages >= 3 else 999
    repeated_top = {sig for sig, ps in top_sig_pages.items() if len(ps) >= min_repeat and len(sig) >= 3}
    repeated_bot = {sig for sig, ps in bot_sig_pages.items() if len(ps) >= min_repeat and len(sig) >= 3}

    cleaned: list[list[list[TextSpan]]] = []
    provenance: list[list[str]] = []

    for rows, box in zip(page_rows_list, page_boxes, strict=True):
        _, by0, _, by1 = box
        bh = max(100.0, by1 - by0)
        top_cut = by1 - 0.11 * bh
        bot_cut = by0 + 0.10 * bh
        strict_top = by1 - 0.09 * bh
        strict_bot = by0 + 0.09 * bh
        p_clean: list[list[TextSpan]] = []
        p_prov: list[str] = []

        for r_idx, row in enumerate(rows):
            ry = sum(s.y for s in row) / len(row)
            txt = _join_spans_inline(row)
            if not txt:
                continue

            # Preserve FigMOL's own exported provenance footer separately (never mixed into body prose)
            if "Generated locally by FigMOL" in txt:
                p_prov.append(txt)
                continue

            # Explicit preprint / publisher watermarks anywhere on the page
            if _WATERMARK_RE.search(txt) and len(txt) <= 260:
                continue

            sig = _norm_edge_sig(txt)
            is_top = r_idx < 2 or ry >= top_cut
            is_bot = r_idx >= len(rows) - 2 or ry <= bot_cut

            if is_top and sig in repeated_top:
                continue
            if is_bot and sig in repeated_bot:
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


def _detect_page_gutter(
    rows: list[list[TextSpan]],
    body_fs: float,
    prior_gx: float | None = None,
) -> tuple[float | None, int]:
    """Find a genuine 2-column vertical gutter X coordinate via horizontal gap projection.

    Returns (gutter_x, strong_split_row_count). Returns (None, 0) for single-column pages.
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
        # Search around document prior first, plus full central band
        candidates = list(range(max(lo, int(prior_gx) - 24), min(hi, int(prior_gx) + 24) + 1, 2))
        if not candidates:
            candidates = list(range(lo, hi + 1, 3))
    else:
        candidates = list(range(lo, hi + 1, 3))

    # Pre-filter out strongly tabular rows (>=4 short cells) from voting for 2-column prose
    non_table_rows = [r for r in rows if not _is_tabular_row(r, body_fs)]
    if len(non_table_rows) < 3:
        return None, 0

    best_gx: float | None = None
    best_score = -1.0
    best_count = 0

    for gx_i in candidates:
        gx = float(gx_i)
        split_pairs: list[tuple[list[TextSpan], list[TextSpan], float]] = []
        for r in non_table_rows:
            left = [sp for sp in r if sp.x1 <= gx + 1.5]
            right = [sp for sp in r if sp.x0 >= gx - 1.5]
            crossing = [sp for sp in r if sp.x0 < gx - 1.5 and sp.x1 > gx + 1.5]
            if crossing or not left or not right:
                continue
            gap = min(sp.x0 for sp in right) - max(sp.x1 for sp in left)
            if gap < min_gap:
                continue
            # Require genuine text density on both halves (not just 1-char labels)
            l_w = max(sp.x1 for sp in left) - min(sp.x0 for sp in left)
            r_w = max(sp.x1 for sp in right) - min(sp.x0 for sp in right)
            l_txt = _join_spans_inline(left)
            r_txt = _join_spans_inline(right)
            if (l_w >= 0.16 * cw or len(l_txt.split()) >= 3) and (r_w >= 0.16 * cw or len(r_txt.split()) >= 3):
                split_pairs.append((left, right, gap))

        n_split = len(split_pairs)
        min_needed = 3
        if n_split < min_needed:
            continue

        # Verify column-start alignment (filters out random figure labels / scattered diagrams)
        l_starts = [min(sp.x0 for sp in p[0]) for p in split_pairs]
        r_starts = [min(sp.x0 for sp in p[1]) for p in split_pairs]
        l_med = statistics.median(l_starts)
        r_med = statistics.median(r_starts)
        l_aligned = sum(1 for x in l_starts if abs(x - l_med) <= 26.0)
        r_aligned = sum(1 for x in r_starts if abs(x - r_med) <= 26.0)
        if l_aligned < max(2, int(0.45 * n_split)) or r_aligned < max(2, int(0.45 * n_split)):
            continue

        # Verify alphabetic prose ratio (rejects purely numeric 2-column tables)
        alpha_l = sum(sum(c.isalpha() for c in _join_spans_inline(p[0])) for p in split_pairs)
        total_l = sum(max(1, len(_join_spans_inline(p[0]))) for p in split_pairs)
        alpha_r = sum(sum(c.isalpha() for c in _join_spans_inline(p[1])) for p in split_pairs)
        total_r = sum(max(1, len(_join_spans_inline(p[1]))) for p in split_pairs)
        if alpha_l / max(1, total_l) < 0.45 or alpha_r / max(1, total_r) < 0.45:
            continue

        # Score favors maximum split rows + clean wide gutter + closeness to document prior
        med_gap = statistics.median(p[2] for p in split_pairs)
        prior_bonus = 2.0 if (prior_gx is not None and abs(gx - prior_gx) <= 12.0) else 0.0
        score = n_split + 0.05 * min(med_gap, 30.0) + prior_bonus
        if score > best_score:
            best_score = score
            best_gx = gx
            best_count = n_split

    if best_gx is None:
        return None, 0

    # Refine exact gutter midpoint between median left-col right edge and median right-col left edge
    left_edges: list[float] = []
    right_edges: list[float] = []
    for r in non_table_rows:
        left = [sp for sp in r if sp.x1 <= best_gx + 1.5]
        right = [sp for sp in r if sp.x0 >= best_gx - 1.5]
        crossing = [sp for sp in r if sp.x0 < best_gx - 1.5 and sp.x1 > best_gx + 1.5]
        if not crossing and left and right:
            lx1 = max(sp.x1 for sp in left)
            rx0 = min(sp.x0 for sp in right)
            if rx0 - lx1 >= min_gap:
                left_edges.append(lx1)
                right_edges.append(rx0)
    if left_edges and right_edges:
        # Use 85th percentile of left right-edges and 15th percentile of right left-edges
        left_edges.sort()
        right_edges.sort()
        l_edge = left_edges[min(len(left_edges) - 1, int(0.85 * len(left_edges)))]
        r_edge = right_edges[max(0, int(0.15 * len(right_edges)))]
        if r_edge > l_edge:
            best_gx = 0.5 * (l_edge + r_edge)

    return best_gx, best_count


def _rows_to_visual_lines(rows: list[list[TextSpan]]) -> list[_VisualLine]:
    lines: list[_VisualLine] = []
    for r in rows:
        txt = _join_spans_inline(r)
        if not txt:
            continue
        x0 = min(sp.x0 for sp in r)
        x1 = max(sp.x1 for sp in r)
        y = sum(sp.y for sp in r) / len(r)
        fs = max(sp.font_size for sp in r)
        lines.append(_VisualLine(x0=x0, x1=x1, y=y, font_size=fs, text=txt, spans=r))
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
        txt = "\n".join(ln.text for ln in lines)
        return [_Block("table", txt, lines[0].y, lines[-1].y, body_fs)]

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
        out_parts: list[str] = []
        for ln in cur_lines:
            t = ln.text.strip()
            if t:
                out_parts.append(t)
        if out_parts:
            blocks.append(
                _Block(
                    kind=cur_kind,
                    text="\n".join(out_parts),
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
    provenance_footers: list[str],
) -> tuple[list[_Block], list[_Block], list[_Block], list[str]]:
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
    row_tags: list[tuple[str, list[TextSpan], list[TextSpan], list[TextSpan]]] = []
    for r_i, r in enumerate(rows):
        if in_table[r_i]:
            row_tags.append(("table", r, [], []))
            continue
        left = [sp for sp in r if sp.x1 <= gutter_x + 1.5]
        right = [sp for sp in r if sp.x0 >= gutter_x - 1.5]
        crossing = [sp for sp in r if sp.x0 < gutter_x - 1.5 and sp.x1 > gutter_x + 1.5]
        # Handle single left-column unmetricized spans (exact_width=False) whose estimated x1
        # slightly overshoots gutter_x without reaching far into the right column, provided font size is body-sized.
        if (
            len(r) == 1
            and len(crossing) == 1
            and not crossing[0].exact_width
            and crossing[0].font_size <= 1.15 * body_fs
            and abs(crossing[0].x0 - left_margin_ref) <= 18.0
            and crossing[0].x1 < gutter_x + 0.42 * max(80.0, right_edge_ref - gutter_x)
        ):
            row_tags.append(("two_col", r, [crossing[0]], []))
        elif crossing or (left and right and (min(sp.x0 for sp in right) - max(sp.x1 for sp in left)) < min_gap):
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

    for tag, items in smoothed:
        if tag == "table":
            vlines = _rows_to_visual_lines([it[0] for it in items])
            _route_blocks(_assemble_column_blocks(vlines, body_fs, force_table=True))
        elif tag == "full":
            vlines = _rows_to_visual_lines([it[0] for it in items])
            _route_blocks(_assemble_column_blocks(vlines, body_fs, force_table=False))
        else:
            # Two-column zone: read Left Column top-to-bottom, THEN Right Column top-to-bottom!
            left_rows = [it[1] for it in items if it[1]]
            right_rows = [it[2] for it in items if it[2]]
            left_blocks = _assemble_column_blocks(_rows_to_visual_lines(left_rows), body_fs)
            right_blocks = _assemble_column_blocks(_rows_to_visual_lines(right_rows), body_fs)

            # Handle 2-column figure caption split across left & right columns:
            # match a right-column block sitting at the same Y-band as a left-column caption (e.g. bottom of page!)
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
                        lb.text = lb.text + "\n" + rb.text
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
                and _should_join_across_break(left_body[-1].text, right_body[0].text)
            ):
                left_body[-1].text = left_body[-1].text + "\n" + right_body[0].text
                right_blocks.remove(right_body[0])

            _route_blocks(left_blocks)
            _route_blocks(right_blocks)

    return body_blocks, caption_blocks, table_blocks, provenance_footers


# ==============================================================================
# CROSS-COLUMN & CROSS-PAGE CONTINUATION
# ==============================================================================


def _should_join_across_break(tail_text: str, head_text: str) -> bool:
    """Whether `tail_text` (end of column/page) continues directly into `head_text`."""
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
    # Tail ends with an unmistakable continuation token or unclosed parenthesis
    return bool(_CONTINUES_END_RE.search(t) or t.count("(") > t.count(")"))


def _extract_leading_sentence_completion(text: str) -> tuple[str, str]:
    """Split `text` into (leading_sentence_completion, remainder) at the first real sentence boundary."""
    for m in _SENTENCE_SPLIT_RE.finditer(text):
        prefix = text[: m.end()]
        if _ABBREV_TAIL_RE.search(prefix):
            continue
        if prefix.count("(") > prefix.count(")") and len(prefix) < 400:
            continue
        return prefix.rstrip(), text[m.end() :].lstrip()
    return text.strip(), ""


def _stitch_cross_page_continuations(
    page_parts: list[tuple[list[_Block], list[_Block], list[_Block], list[str]]],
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
        if not _should_join_across_break(tail_blk.text, head_blk.text):
            continue
        completion, remainder = _extract_leading_sentence_completion(head_blk.text)
        if not completion:
            continue
        tail_blk.text = tail_blk.text.rstrip() + "\n" + completion
        if remainder:
            head_blk.text = remainder
        else:
            nxt_body.pop(0)


# ==============================================================================
# PUBLIC ENTRYPOINT
# ==============================================================================


def _finalize_page_text(
    body_blocks: list[_Block],
    caption_blocks: list[_Block],
    table_blocks: list[_Block],
    provenance_footers: list[str],
) -> str:
    sections: list[str] = []
    for blk in body_blocks:
        if blk.text.strip():
            sections.append(blk.text.strip())
    for blk in caption_blocks:
        if blk.text.strip():
            sections.append(blk.text.strip())
    for blk in table_blocks:
        if blk.text.strip():
            sections.append(blk.text.strip())
    for pf in provenance_footers:
        if pf.strip():
            sections.append(pf.strip())

    raw_txt = "\n\n".join(sections)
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


def reconstruct_document_pages(pages_in: list[PageLayoutInput]) -> list[str]:
    """Reconstruct reading-order text across all pages of a PDF document."""
    if not pages_in:
        return []

    n = len(pages_in)
    raw_unpositioned: dict[int, str] = {}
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
            txt = "\n".join(sp.text.strip() for sp in sorted(spans, key=lambda s: s.seq_idx))
            txt = (
                txt.replace("\ufb01", "fi")
                .replace("\ufb02", "fl")
                .replace("\ufb00", "ff")
                .replace("\u212b", "Å")
            )
            txt = re.sub(r"[ \t]+", " ", txt)
            raw_unpositioned[idx] = txt.strip()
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
    cleaned_rows_list, provenance_list = _strip_headers_footers_watermarks(page_rows_list, page_boxes)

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
    page_parts: list[tuple[list[_Block], list[_Block], list[_Block], list[str]]] = []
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
    out_pages: list[str] = []
    for idx in range(n):
        if idx in raw_unpositioned:
            out_pages.append(raw_unpositioned[idx])
        else:
            body_b, cap_b, tab_b, prov_f = page_parts[idx]
            out_pages.append(_finalize_page_text(body_b, cap_b, tab_b, prov_f))
    return out_pages
