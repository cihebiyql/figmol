"""Paper PDF <-> 3D Structure Companion: pure-Python PDF text/CMap extractor, structural entity & claim
extractor, consensus numbering-offset detector, live 3D fact-checking, and curated classic paper digests.

Zero third-party PDF or GPL dependencies — uses strictly Python stdlib (zlib, re, base64, unicodedata).
Uploaded PDFs are processed strictly in memory and never persisted to disk.
"""

from __future__ import annotations

import base64
import math
import re
import unicodedata
import zlib
from bisect import bisect_right
from dataclasses import dataclass, field
from decimal import Decimal
from pathlib import Path
from typing import Any, Literal

from figmol.science.interactions import InteractionReport, contact_distance_limits, format_res_label
from figmol.science.paper_claims import (
    CONTACT_SUBJECT_VERB,
    Entity,
    Extraction,
    Measurement,
    Quantity,
    Sentence,
    can_head_contact,
    classify_sentence,
    extract_quantities,
    has_length_sign,
    has_water_head,
    is_contact_object,
    is_endpoint_modifier,
    ligand_mentions,
    mask_adjacent_water_absence,
    mentions_contact,
    method_at_gap,
    modifies_bond_with_water,
    names_mutual_contact,
    names_water_partner,
    paired_contact_arguments,
    passive_contact_pair,
    segment_pages,
    shares_object_with_water,
    split_assertions,
    split_negated_clauses,
    validation_mention_text,
    water_takes_pair,
    without_locations,
)
from figmol.science.pdf_layout import (
    FontMetrics,
    LayoutText,
    PageLayoutInput,
    TextSpan,
    estimate_text_width_em,
    reconstruct_document_pages,
    reconstruct_page_content,
)
from figmol.science.structure import CanonicalComplex
from figmol.spec.models import InteractionRuleSpec

MAX_PDF_BYTES = 30 * 1024 * 1024  # 30 MB upload ceiling
MAX_STREAM_BYTES = 4 * 1024 * 1024
MAX_TOTAL_DECOMPRESSED = 16 * 1024 * 1024

AA_1_TO_3: dict[str, str] = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}

STANDARD_3_SET = set(AA_1_TO_3.values())

_PDB_NOISE_BLOCKLIST = {
    "1H2O", "2ME2", "3DNA", "3UTR", "5UTR", "4EBP", "5HT2", "16SR", "23SR", "5FU1",
    "2D3D", "3D2D", "1D2D", "100X", "200X", "500X", "300K", "298K", "310K",
}

_GLYPH_TO_UNICODE: dict[str, str] = {
    "space": " ", "hyphen": "-", "minus": "−", "endash": "–", "emdash": "—",
    "period": ".", "comma": ",", "colon": ":", "semicolon": ";", "slash": "/",
    "parenleft": "(", "parenright": ")", "bracketleft": "[", "bracketright": "]",
    "Aring": "Å", "angstrom": "Å", "degree": "°", "plusminus": "±", "multiply": "×",
    "alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "Delta": "Δ", "epsilon": "ε",
    "zeta": "ζ", "eta": "η", "theta": "θ", "Theta": "Θ", "kappa": "κ", "lambda": "λ",
    "Lambda": "Λ", "mu": "μ", "nu": "ν", "xi": "ξ", "pi": "π", "Pi": "Π", "rho": "ρ",
    "sigma": "σ", "Sigma": "Σ", "tau": "τ", "phi": "φ", "Phi": "Φ", "chi": "χ",
    "psi": "ψ", "Psi": "Ψ", "omega": "ω", "Omega": "Ω",
    "fi": "fi", "fl": "fl", "ff": "ff", "ffi": "ffi", "ffl": "ffl",
    "quotesingle": "'", "quotedbl": '"', "quoteright": "'", "quoteleft": "'",
    "quotedblleft": '"', "quotedblright": '"', "bullet": "·", "periodcentered": "·",
    "arrowright": "→", "arrowboth": "↔", "lessequal": "≤", "greaterequal": "≥",
    "lessorequalslant": "≤", "greaterorequalslant": "≥", "dagger": "†",
}

# ==============================================================================
# 1. PURE-PYTHON STDLIB PDF TEXT EXTRACTOR (FlateDecode + ObjStm + ToUnicode CMap)
# ==============================================================================


@dataclass
class PdfExtractionResult:
    status: str  # ok | encrypted | scanned_or_custom_encoding
    notice: str | None
    pages: list[str]
    title: str
    # Page number → candidate offsets after NO in the final page text.
    # These include both local spacing increases and ambiguous initials
    # under uniform tracking. An offset alone does not prove a separate NO.
    method_gaps: dict[int, tuple[int, ...]] = field(default_factory=dict)


def _unfilter_png_predictor(data: bytes, columns: int, predictor: int) -> bytes:
    """Undo PNG row predictors (10..15) used in modern PDF 1.5+ ObjStm / XRef streams."""
    if predictor < 10 or columns <= 0 or columns >= len(data) or columns > MAX_STREAM_BYTES:
        return data
    stride = columns + 1
    out = bytearray()
    prev = bytearray(columns)
    n = len(data)
    pos = 0
    while pos + stride <= n:
        ftype = data[pos]
        row = bytearray(data[pos + 1 : pos + stride])
        pos += stride
        if ftype == 1:  # Sub
            for i in range(1, columns):
                row[i] = (row[i] + row[i - 1]) & 0xFF
        elif ftype == 2:  # Up
            for i in range(columns):
                row[i] = (row[i] + prev[i]) & 0xFF
        elif ftype == 3:  # Average
            for i in range(columns):
                left = row[i - 1] if i > 0 else 0
                row[i] = (row[i] + ((left + prev[i]) >> 1)) & 0xFF
        elif ftype == 4:  # Paeth
            for i in range(columns):
                a = row[i - 1] if i > 0 else 0
                b = prev[i]
                c = prev[i - 1] if i > 0 else 0
                p = a + b - c
                pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
                pr = a if (pa <= pb and pa <= pc) else (b if pb <= pc else c)
                row[i] = (row[i] + pr) & 0xFF
        out.extend(row)
        prev = row
    return bytes(out)


def _decode_pdf_stream(header: bytes, raw: bytes, budget: list[int]) -> bytes | None:
    """Safely decode FlateDecode / ASCII85Decode / ASCIIHexDecode streams within ZIP-bomb budget."""
    if b"/Subtype /Image" in header or b"/Subtype/Image" in header:
        return None
    if b"/Subtype /Type1C" in header or b"/Subtype /CIDFontType0C" in header or b"/Length1 " in header:
        return None
    data = raw.lstrip(b"\r\n")
    if data.endswith(b"\r\n"):
        data = data[:-2]
    elif data.endswith(b"\n") or data.endswith(b"\r"):
        data = data[:-1]

    filters = re.findall(rb"/([A-Za-z0-9]+Decode)", header)
    if not filters:
        if budget[0] <= 0:
            return None
        cap = min(MAX_STREAM_BYTES, budget[0])
        out = data[:cap]
        budget[0] -= len(out)
        return out

    debited = False
    for flt in filters:
        if flt == b"ASCIIHexDecode":
            cleaned = re.sub(rb"[^0-9A-Fa-f]", b"", data.split(b">", 1)[0])[: MAX_STREAM_BYTES * 2]
            if len(cleaned) % 2 == 1:
                cleaned += b"0"
            try:
                data = bytes.fromhex(cleaned.decode("ascii"))
            except ValueError:
                return None
        elif flt == b"ASCII85Decode":
            try:
                raw_a85 = data.strip()
                if raw_a85.startswith(b"<~"):
                    raw_a85 = raw_a85[2:]
                data = base64.a85decode(raw_a85.split(b"~>", 1)[0][: MAX_STREAM_BYTES * 2], adobe=False)[:MAX_STREAM_BYTES]
            except Exception:
                return None
        elif flt == b"FlateDecode":
            if budget[0] <= 0:
                return None
            cap = min(MAX_STREAM_BYTES, budget[0])
            try:
                dec = zlib.decompressobj()
                out = dec.decompress(data, cap)
            except zlib.error:
                try:
                    dec = zlib.decompressobj(-zlib.MAX_WBITS)
                    out = dec.decompress(data, cap)
                except zlib.error:
                    return None
            budget[0] -= len(out)
            debited = True
            pred_m = re.search(rb"/Predictor\s+(\d+)", header)
            col_m = re.search(rb"/Columns\s+(\d+)", header)
            if pred_m and int(pred_m.group(1)) >= 10:
                out = _unfilter_png_predictor(out, int(col_m.group(1)) if col_m else 1, int(pred_m.group(1)))
            data = out
        else:
            return None
    if not debited:
        if budget[0] <= 0:
            return None
        cap = min(MAX_STREAM_BYTES, budget[0])
        data = data[:cap]
        budget[0] -= len(data)
    return data


def _parse_tounicode_cmap(cmap_bytes: bytes) -> dict[bytes, str]:
    """Parse PDF /ToUnicode CMap beginbfchar and beginbfrange mappings."""
    mapping: dict[bytes, str] = {}
    txt = cmap_bytes.decode("latin-1", errors="ignore")

    def _hex_to_str(hx: str) -> str:
        try:
            b = bytes.fromhex(hx)
            return b.decode("utf-16-be", errors="ignore") if len(b) >= 2 and len(b) % 2 == 0 else b.decode("latin-1", errors="ignore")
        except ValueError:
            return ""

    for blk in re.findall(r"beginbfchar(.*?)endbfchar", txt, re.DOTALL):
        for src_h, dst_h in re.findall(r"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>", blk):
            try:
                mapping[bytes.fromhex(src_h)] = _hex_to_str(dst_h)
            except ValueError:
                continue

    for blk in re.findall(r"beginbfrange(.*?)endbfrange", txt, re.DOTALL):
        # Array form: <start> <end> [ <u1> <u2> ... ]
        for s_h, e_h, arr_body in re.findall(r"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>\s*\[(.*?)\]", blk, re.DOTALL):
            try:
                start_i, end_i = int(s_h, 16), int(e_h, 16)
                byte_len = max(1, len(s_h) // 2)
                dsts = re.findall(r"<([0-9A-Fa-f]+)>", arr_body)
                for off, dh in enumerate(dsts[: min(256, end_i - start_i + 1)]):
                    mapping[(start_i + off).to_bytes(byte_len, "big")] = _hex_to_str(dh)
            except Exception:
                continue
        # Scalar form: <start> <end> <dstStart>
        for s_h, e_h, d_h in re.findall(r"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>", blk):
            try:
                start_i, end_i = int(s_h, 16), int(e_h, 16)
                dst_i = int(d_h, 16)
                byte_len = max(1, len(s_h) // 2)
                dst_len = max(2, len(d_h) // 2)
                for off in range(min(512, end_i - start_i + 1)):
                    key = (start_i + off).to_bytes(byte_len, "big")
                    val_b = (dst_i + off).to_bytes(dst_len, "big")
                    mapping[key] = val_b.decode("utf-16-be", errors="ignore")
            except Exception:
                continue
    return mapping


def _parse_differences_encoding(body: bytes) -> dict[int, str]:
    """Parse PDF /Differences [code /glyphname ...] array."""
    diffs: dict[int, str] = {}
    m = re.search(rb"/Differences\s*\[(.*?)\]", body, re.DOTALL)
    if not m:
        return diffs
    cur = 0
    for tok in re.findall(rb"\d+|/[A-Za-z0-9._-]+", m.group(1)):
        if tok.startswith(b"/"):
            gname = tok[1:].decode("latin-1", errors="ignore")
            if gname in _GLYPH_TO_UNICODE:
                diffs[cur] = _GLYPH_TO_UNICODE[gname]
            elif len(gname) == 1:
                diffs[cur] = gname
            cur += 1
        else:
            cur = int(tok)
    return diffs


def _decode_pdf_literal(raw_bytes: bytes, cmap: dict[bytes, str], diffs: dict[int, str]) -> str:
    """Decode a PDF string (literal or hex bytes): active font CMap/Differences first, UTF-16BE BOM only when unmapped."""
    if cmap:
        # Support mixed 1-byte and 2-byte variable-length CMaps (greedy longest match: 2-byte -> 1-byte)
        lens = sorted({len(k) for k in cmap if 1 <= len(k) <= 4}, reverse=True)
        out: list[str] = []
        i = 0
        n = len(raw_bytes)
        while i < n:
            matched = False
            for bl in lens:
                if i + bl <= n and raw_bytes[i : i + bl] in cmap:
                    out.append(cmap[raw_bytes[i : i + bl]])
                    i += bl
                    matched = True
                    break
            if not matched:
                b = raw_bytes[i]
                out.append(diffs.get(b, bytes([b]).decode("cp1252", errors="ignore")))
                i += 1
        return "".join(out)
    if diffs:
        return "".join(diffs.get(b, bytes([b]).decode("cp1252", errors="ignore")) for b in raw_bytes)
    if len(raw_bytes) >= 2 and raw_bytes.startswith(b"\xfe\xff") and len(raw_bytes) % 2 == 0:
        return raw_bytes[2:].decode("utf-16-be", errors="ignore")
    return raw_bytes.decode("cp1252", errors="ignore")


def _unescape_pdf_string(s: bytes) -> bytes:
    out = bytearray()
    i = 0
    n = len(s)
    while i < n:
        ch = s[i]
        if ch == 0x5C and i + 1 < n:  # backslash
            nxt = s[i + 1]
            if nxt in b"nrtbf()\\":
                esc_map = {ord("n"): 10, ord("r"): 13, ord("t"): 9, ord("b"): 8, ord("f"): 12, ord("("): 40, ord(")"): 41, ord("\\"): 92}
                out.append(esc_map[nxt])
                i += 2
            elif nxt in b"\r\n":
                i += 2
                if nxt == 13 and i < n and s[i] == 10:
                    i += 1
            elif 48 <= nxt <= 55:
                oct_s = bytes([nxt])
                i += 2
                for _ in range(2):
                    if i < n and 48 <= s[i] <= 55:
                        oct_s += bytes([s[i]])
                        i += 1
                    else:
                        break
                out.append(int(oct_s, 8) & 0xFF)
            else:
                out.append(nxt)
                i += 2
        else:
            out.append(ch)
            i += 1
    return bytes(out)


def _reorder_multicolumn_spans(spans: list[tuple[float, float, float, str]]) -> str:
    """Reconstruct natural reading order for single-column, 2-column, and mixed-layout PDFs."""
    text_spans = [
        TextSpan(
            x0=x,
            x1=x + estimate_text_width_em(s) * max(4.0, fs),
            y=y,
            font_size=max(4.0, fs),
            text=s,
            rotated=False,
            positioned=True,
            seq_idx=idx,
        )
        for idx, (x, y, fs, s) in enumerate(spans)
        if s.strip()
    ]
    if not text_spans:
        return ""
    return reconstruct_document_pages([PageLayoutInput(page_no=1, spans=text_spans)])[0]


def _ctm_mul(
    m1: tuple[float, float, float, float, float, float],
    m2: tuple[float, float, float, float, float, float],
) -> tuple[float, float, float, float, float, float]:
    """Compose 6-parameter PDF affine matrices [a b 0; c d 0; e f 1]: m2 * m1 (row-vector convention)."""
    a1, b1, c1, d1, e1, f1 = m1
    a2, b2, c2, d2, e2, f2 = m2
    return (
        a2 * a1 + b2 * c1,
        a2 * b1 + b2 * d1,
        c2 * a1 + d2 * c1,
        c2 * b1 + d2 * d1,
        e2 * a1 + f2 * c1 + e1,
        e2 * b1 + f2 * d1 + f1,
    )


def _strip_pdf_comments(chunk: bytes) -> bytes:
    """Strip PDF `% ...` comments outside literal strings so `q`/`Q`/`cm` inside comments never mutate CTM."""
    out = bytearray()
    i = 0
    n = len(chunk)
    in_str = 0
    while i < n:
        b = chunk[i]
        if in_str > 0:
            out.append(b)
            if b == 0x5C and i + 1 < n:
                out.append(chunk[i + 1])
                i += 2
                continue
            if b == 0x28:
                in_str += 1
            elif b == 0x29:
                in_str -= 1
            i += 1
        elif b == 0x28:
            in_str = 1
            out.append(b)
            i += 1
        elif b == 0x25:  # % comment to end of line
            nl = chunk.find(b"\n", i)
            i = n if nl < 0 else nl + 1
            out.append(0x0A)
        else:
            out.append(b)
            i += 1
    return bytes(out)


MAX_FORM_DEPTH = 8
MAX_FORM_EXPANSIONS = 64
MAX_RESOURCE_DEPTH = 64
MAX_RESOURCE_REFS = 2048
MAX_PAGE_TREE_NODES = 4096

_GFX_OP_RE = re.compile(
    rb"(?<![A-Za-z])([qQ])(?![A-Za-z])|"
    rb"([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s+"
    rb"([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s+cm\b|"
    rb"/([A-Za-z0-9._+-]+)\s+Do\b"
)

_MATRIX_RE = re.compile(
    rb"/Matrix\s*\[\s*([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s+"
    rb"([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s*\]"
)

_PDF_DELIMS = frozenset(b" \t\r\n\x0c\x00()<>[]{}/%")


def _split_stream_bt_blocks(stream: bytes) -> tuple[list[tuple[bytes, bytes]], bytes]:
    """Single-pass PDF content lexer identifying top-level `BT ... ET` blocks outside literal/hex strings and comments.

    Prevents legitimate scientific prose such as `(The ET domain includes T790M ...)` from truncating extraction.
    """
    blocks: list[tuple[bytes, bytes]] = []
    n = len(stream)
    i = 0
    in_bt = False
    gfx_start = 0
    bt_body_start = 0
    pending_gfx = b""

    while i < n:
        b = stream[i]
        if b == 0x25:  # % comment to end of line
            nl = stream.find(b"\n", i)
            i = n if nl < 0 else nl + 1
            continue
        if b == 0x28:  # ( literal string ) with nested parens and backslash escapes
            depth_p = 1
            i += 1
            while i < n and depth_p > 0:
                ch = stream[i]
                if ch == 0x5C:  # backslash escape
                    i += 2
                    continue
                if ch == 0x28:
                    depth_p += 1
                elif ch == 0x29:
                    depth_p -= 1
                i += 1
            continue
        if b == 0x3C and i + 1 < n and stream[i + 1] != 0x3C:  # <hex string>
            end = stream.find(b">", i + 1)
            i = n if end < 0 else end + 1
            continue
        if b in _PDF_DELIMS:
            i += 1
            continue
        tok_start = i
        while i < n and stream[i] not in _PDF_DELIMS:
            i += 1
        tok = stream[tok_start:i]
        if not in_bt and tok == b"BT":
            pending_gfx = stream[gfx_start:tok_start]
            bt_body_start = i
            in_bt = True
        elif in_bt and tok == b"ET":
            blocks.append((pending_gfx, stream[bt_body_start:tok_start]))
            gfx_start = i
            in_bt = False

    if in_bt:
        blocks.append((pending_gfx, stream[bt_body_start:]))
        return blocks, b""
    return blocks, stream[gfx_start:]


def _extract_balanced_pdf_dict(body: bytes, key: bytes) -> bytes | None:
    """Extract the inner bytes of `key << ... >>` handling arbitrary nested `<< ... >>` dictionaries and strings."""
    m = re.search(re.escape(key) + rb"\s*<<", body)
    if not m:
        return None
    start = m.end()
    i = start
    n = len(body)
    depth = 1
    while i < n and depth > 0:
        b = body[i]
        if b == 0x28:  # literal string
            dp = 1
            i += 1
            while i < n and dp > 0:
                if body[i] == 0x5C:
                    i += 2
                    continue
                if body[i] == 0x28:
                    dp += 1
                elif body[i] == 0x29:
                    dp -= 1
                i += 1
            continue
        if b == 0x3C and i + 1 < n and body[i + 1] == 0x3C:
            depth += 1
            i += 2
            continue
        if b == 0x3E and i + 1 < n and body[i + 1] == 0x3E:
            depth -= 1
            if depth == 0:
                return body[start:i]
            i += 2
            continue
        i += 1
    return body[start:]


_FontEntry = tuple[dict[bytes, str], dict[int, str], FontMetrics]
_DEFAULT_METRICS = FontMetrics()
_IDENTITY_MATRIX: tuple[float, float, float, float, float, float] = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)
_BT_ARR_NUM_RE = re.compile(rb"[+-]?(?:\d+\.?\d*|\.\d+)")
_BT_NAME_RE = re.compile(rb"/([A-Za-z0-9._+-]+)")
_BT_NUM_RE = re.compile(rb"[+-]?(?:\d+\.?\d*|\.\d+)(?![A-Za-z])")
_BT_OP_RE = re.compile(rb"[A-Za-z*'\"0-9]+")


def _extract_pdf_array(body: bytes, key: bytes, objects: dict[int, bytes]) -> bytes | None:
    """Resolve either an inline `key [...]` or indirect `key N 0 R` PDF array."""
    m_ref = re.search(re.escape(key) + rb"\s+(\d+)\s+\d+\s+R\b", body)
    src = body
    start = -1
    if m_ref:
        oid = int(m_ref.group(1))
        if oid not in objects:
            return None
        src = objects[oid]
        start = src.find(b"[")
    else:
        m_arr = re.search(re.escape(key) + rb"\s*\[", body)
        if m_arr:
            start = m_arr.end() - 1
    if start < 0:
        return None
    depth = 0
    i = start
    n = len(src)
    while i < n:
        b = src[i]
        if b == 0x5B:  # [
            depth += 1
        elif b == 0x5D:  # ]
            depth -= 1
            if depth == 0:
                return src[start + 1 : i]
        i += 1
    return None


def _parse_font_metrics(body: bytes, objects: dict[int, bytes], cmap: dict[bytes, str]) -> FontMetrics:
    """Parse PDF /Widths (simple font) or CIDFont /W & /DW (Type0 font) for exact span width computation."""
    scale = 0.001
    fm_m = re.search(rb"/FontMatrix\s*\[\s*([+-]?(?:\d+\.?\d*|\.\d+))", body)
    if fm_m:
        try:
            s_val = abs(float(fm_m.group(1)))
            if 1e-5 <= s_val <= 1.0:
                scale = s_val
        except ValueError:
            pass

    is_type0 = b"/Subtype /Type0" in body or b"/Subtype/Type0" in body or b"/DescendantFonts" in body
    if is_type0:
        two_byte = (
            b"/Identity-H" in body
            or b"/Identity-V" in body
            or any(len(k) == 2 for k in cmap)
        )
        desc_body = body
        df_arr = _extract_pdf_array(body, b"/DescendantFonts", objects)
        if df_arr:
            m_cid = re.search(rb"(\d+)\s+\d+\s+R", df_arr)
            if m_cid and int(m_cid.group(1)) in objects:
                desc_body = objects[int(m_cid.group(1))]
        dw = 1000.0
        dw_m = re.search(rb"/DW\s+([+-]?(?:\d+\.?\d*|\.\d+))", desc_body)
        if dw_m:
            try:
                dw = abs(float(dw_m.group(1)))
            except ValueError:
                pass
        w_map: dict[int, float] = {}
        w_arr = _extract_pdf_array(desc_body, b"/W", objects)
        if w_arr:
            toks = re.findall(rb"\[|\]|[+-]?(?:\d+\.?\d*|\.\d+)", w_arr)
            ti = 0
            nt = len(toks)
            while ti < nt and len(w_map) < 16384:
                if toks[ti] in (b"[", b"]"):
                    ti += 1
                    continue
                try:
                    c_start = int(float(toks[ti]))
                except ValueError:
                    ti += 1
                    continue
                ti += 1
                if ti >= nt:
                    break
                if toks[ti] == b"[":
                    ti += 1
                    off = 0
                    while ti < nt and toks[ti] != b"]":
                        try:
                            w_map[c_start + off] = float(toks[ti])
                        except ValueError:
                            pass
                        off += 1
                        ti += 1
                    if ti < nt and toks[ti] == b"]":
                        ti += 1
                elif ti + 1 < nt and toks[ti] not in (b"[", b"]") and toks[ti + 1] not in (b"[", b"]"):
                    try:
                        c_end = int(float(toks[ti]))
                        w_val = float(toks[ti + 1])
                        for cid in range(c_start, min(c_end + 1, c_start + 2048)):
                            w_map[cid] = w_val
                    except ValueError:
                        pass
                    ti += 2
                else:
                    ti += 1
        return FontMetrics(widths=w_map, default_width=dw if (w_map or dw_m) else 0.0, two_byte=two_byte, scale=scale)

    # Simple font (/Type1, /TrueType, /Type3)
    w_simple: dict[int, float] = {}
    fc_m = re.search(rb"/FirstChar\s+(\d+)", body)
    first_char = int(fc_m.group(1)) if fc_m else 0
    w_arr = _extract_pdf_array(body, b"/Widths", objects)
    if w_arr:
        for off, num_b in enumerate(re.findall(rb"[+-]?(?:\d+\.?\d*|\.\d+)", w_arr)[:512]):
            try:
                w_simple[first_char + off] = float(num_b)
            except ValueError:
                pass
    missing_w = 0.0
    mw_m = re.search(rb"/MissingWidth\s+([+-]?(?:\d+\.?\d*|\.\d+))", body)
    if not mw_m:
        fd_m = re.search(rb"/FontDescriptor\s+(\d+)\s+\d+\s+R", body)
        if fd_m and int(fd_m.group(1)) in objects:
            mw_m = re.search(rb"/MissingWidth\s+([+-]?(?:\d+\.?\d*|\.\d+))", objects[int(fd_m.group(1))])
    if mw_m:
        try:
            missing_w = abs(float(mw_m.group(1)))
        except ValueError:
            pass
    return FontMetrics(widths=w_simple, default_width=missing_w, two_byte=False, scale=scale)


def _parse_page_box(body: bytes, key: bytes) -> tuple[float, float, float, float] | None:
    m = re.search(
        re.escape(key)
        + rb"\s*\[\s*([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s+([+-]?(?:\d+\.?\d*|\.\d+))\s*\]",
        body,
    )
    if not m:
        return None
    x0, y0, x1, y1 = float(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4))
    return (min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))


_CONSONANT_INITIALS = re.compile(r"[B-DF-HJ-NP-TV-Z]{2,10}\b")


def _in_tracking_run(after: list[Decimal], pos: int) -> bool:
    # Check the three-gap windows containing the boundary before pos. The
    # last character has no neighbour to its right, so exclude its advance.
    return any(
        after[i] == after[i + 1] == after[i + 2]
        for i in range(max(0, pos - 3), min(pos, len(after) - 3))
    )


def _spaced_content(text: str, after: list[Decimal], spaces: list[int]) -> LayoutText:
    """Resolve spaces and NO candidates using glyph advances, independently of PDF strings."""
    # Wide tracking can reach the space threshold. Keep actual local
    # increases and literal spaces, even within a tracked line.
    spaces = [pos for pos in spaces if not _in_tracking_run(after, pos)]
    gaps: list[int] = []
    for match in re.finditer(r"NO(?=[A-Z])", text):
        pos = match.end()
        gap = after[pos - 1]
        inserted = bisect_right(spaces, pos)
        if gap <= 0 or (inserted and spaces[inserted - 1] == pos):
            continue
        # A local increase can separate words. Uniform tracking alone cannot,
        # but NO followed by consonant initials (e.g. NMRD) remains ambiguous
        # even in a single string. Keep that candidate for the evidence check.
        # The next restored space ends the word just like a literal space.
        # Keep the match in glyph coordinates until recording the offset.
        word_end = spaces[inserted] if inserted < len(spaces) else len(text)
        if gap > max(after[pos - 2], after[pos]) or _CONSONANT_INITIALS.match(text, pos, word_end):
            gaps.append(pos + inserted)
    if spaces:
        parts = []
        start = 0
        for pos in spaces:
            parts.append(text[start:pos])
            start = pos
        parts.append(text[start:])
        text = " ".join(parts)
    return LayoutText(text, tuple(gaps))


def _extract_spans_from_content_stream(
    stream: bytes,
    font_cmaps: dict[str, _FontEntry],
    fallback_cmap: dict[bytes, str],
    *,
    xobject_map: dict[str, int] | None = None,
    form_registry: dict[int, tuple[bytes, bytes, tuple[float, float, float, float, float, float], dict[str, _FontEntry], dict[str, int]]] | None = None,
    budget: list[int] | None = None,
) -> list[TextSpan]:
    """Coordinate-aware PDF content stream extractor with full 6-param CTM, Tm/Tlm, font widths & nested Form XObject (`Do`) expansion."""
    spans: list[TextSpan] = []
    seq_y = 10000.0
    seq_counter = 0
    expansions = [0]
    eff_budget = budget if budget is not None else [MAX_TOTAL_DECOMPRESSED]

    def _walk_stream(
        cur_stream: bytes,
        cur_fonts: dict[str, _FontEntry],
        cur_xobjs: dict[str, int],
        init_ctm: tuple[float, float, float, float, float, float],
        active_forms: frozenset[int],
        depth: int,
    ) -> None:
        nonlocal seq_y, seq_counter
        cur_font = ""
        cur_size = 10.0
        leading = 0.0
        char_space = 0.0
        word_space = 0.0
        h_scale = Decimal(1)
        rise = 0.0
        ctm_stack: list[tuple[float, float, float, float, float, float]] = [init_ctm]

        def _apply_gfx(raw_gfx: bytes) -> None:
            pre = _strip_pdf_comments(raw_gfx)
            for g_m in _GFX_OP_RE.finditer(pre):
                if g_m.group(1) == b"q":
                    ctm_stack.append(ctm_stack[-1])
                elif g_m.group(1) == b"Q" and len(ctm_stack) > 1:
                    ctm_stack.pop()
                elif g_m.group(2) is not None:
                    m_new = (
                        float(g_m.group(2)),
                        float(g_m.group(3)),
                        float(g_m.group(4)),
                        float(g_m.group(5)),
                        float(g_m.group(6)),
                        float(g_m.group(7)),
                    )
                    ctm_stack[-1] = _ctm_mul(ctm_stack[-1], m_new)
                elif g_m.group(8) is not None and form_registry is not None:
                    xname = g_m.group(8).decode("latin-1", errors="ignore")
                    f_oid = cur_xobjs.get(xname)
                    if (
                        f_oid is None
                        or f_oid not in form_registry
                        or f_oid in active_forms
                        or depth >= MAX_FORM_DEPTH
                        or expansions[0] >= MAX_FORM_EXPANSIONS
                        or eff_budget[0] <= 0
                    ):
                        continue
                    f_hdr, f_raw, f_mat, f_fonts, f_xobjs = form_registry[f_oid]
                    expansions[0] += 1
                    f_dec = _decode_pdf_stream(f_hdr, f_raw, eff_budget)
                    if not f_dec:
                        continue
                    merged_form_fonts = dict(cur_fonts)
                    merged_form_fonts.update(f_fonts)
                    merged_form_xobjs = dict(cur_xobjs)
                    merged_form_xobjs.update(f_xobjs)
                    form_ctm = _ctm_mul(ctm_stack[-1], f_mat)
                    _walk_stream(
                        f_dec,
                        merged_form_fonts,
                        merged_form_xobjs,
                        form_ctm,
                        active_forms | {f_oid},
                        depth + 1,
                    )

        def _exec_bt_tokens(
            tokens: list[tuple[str, Any]],
            cur_ctm: tuple[float, float, float, float, float, float],
        ) -> None:
            nonlocal seq_y, seq_counter, cur_font, cur_size, leading, char_space, word_space, h_scale, rise
            # Per ISO 32000-1 §9.4.1, Tm and Tlm reset to identity at each BT
            ctm_translated = cur_ctm != _IDENTITY_MATRIX
            tm = _IDENTITY_MATRIX
            tlm = _IDENTITY_MATRIX
            blk_has_pos = ctm_translated
            cur_buf: list[str] = []
            # Thousandths of an em after each decoded character. The last
            # advance is provisional until the following glyph is shown.
            letter_gaps: list[Decimal] = []
            word_breaks: list[int] = []
            pending_shift = Decimal(0)
            last_em = Decimal(1)
            last_spacing = Decimal(0)
            cur_adv_ts = 0.0
            span_start_tm = _IDENTITY_MATRIX
            span_has_pos = ctm_translated
            span_fs_ts = cur_size
            span_rise_ts = rise
            span_exact_w = True

            def _emit_span() -> None:
                nonlocal seq_y, seq_counter, cur_adv_ts, span_exact_w, pending_shift
                pending_shift = Decimal(0)
                if not cur_buf:
                    return
                txt = "".join(cur_buf)
                content = _spaced_content(txt, letter_gaps, word_breaks)
                txt = content.text
                word_breaks.clear()
                letter_gaps.clear()
                cur_buf.clear()
                adv = cur_adv_ts
                cur_adv_ts = 0.0
                ex_w = span_exact_w
                span_exact_w = True
                if not txt.strip():
                    return
                trm = _ctm_mul(cur_ctm, span_start_tm)
                fs_y = span_fs_ts * math.hypot(trm[2], trm[3])
                fs_x = span_fs_ts * math.hypot(trm[0], trm[1])
                eff_fs = max(1.0, fs_y if fs_y > 0.1 else fs_x)
                rotated = (trm[0] < -1e-6) or (abs(trm[1]) > 0.35 * max(1e-6, abs(trm[0])))
                if span_has_pos:
                    ux0 = trm[4] + trm[2] * span_rise_ts
                    uy0 = trm[5] + trm[3] * span_rise_ts
                    ux1 = trm[0] * adv + trm[4] + trm[2] * span_rise_ts
                    x0, x1 = (ux0, ux1) if ux0 <= ux1 else (ux1, ux0)
                    if x1 <= x0:
                        x1 = x0 + estimate_text_width_em(txt) * eff_fs
                        ex_w = False
                    uy = uy0
                else:
                    x0 = 0.0
                    x1 = estimate_text_width_em(txt) * eff_fs
                    ex_w = False
                    uy = seq_y
                    seq_y -= max(10.0, eff_fs * 1.2)
                seq_counter += 1
                spans.append(
                    TextSpan(
                        x0=x0,
                        x1=x1,
                        y=uy,
                        font_size=eff_fs,
                        text=txt,
                        rotated=rotated,
                        positioned=span_has_pos,
                        seq_idx=seq_counter,
                        exact_width=ex_w,
                        gaps=content.gaps,
                    )
                )

            def _move_tj(adjustment: Decimal, em: Decimal) -> None:
                """Move now, in the units of this TJ. Only the next glyph establishes a gap."""
                nonlocal tm, pending_shift
                shift = -adjustment * em / 1000
                tm = _ctm_mul(tm, (1.0, 0.0, 0.0, 1.0, float(shift), 0.0))
                if cur_buf:
                    pending_shift += shift

            def _finish_gap() -> None:
                nonlocal cur_adv_ts, pending_shift
                if not cur_buf:
                    return
                if rise != span_rise_ts:
                    _emit_span()
                    return
                if not pending_shift and not last_spacing:
                    # Preserve separate font sizes for layout in unspaced runs.
                    if cur_size != span_fs_ts:
                        _emit_span()
                    return
                # Tc already advanced the preceding glyph. Measure the net
                # separation in that glyph's em, even across Tf/Tz/Tc changes.
                gap = (pending_shift + last_spacing) * 1000 / last_em
                if gap >= 1300:
                    _emit_span()
                    return
                letter_gaps[-1] = gap
                if gap >= 125 and not cur_buf[-1].endswith(" "):
                    word_breaks.append(len(letter_gaps))
                cur_adv_ts += float(pending_shift)
                pending_shift = Decimal(0)

            def _append_str(raw_b: bytes, s_dec: str, metrics: FontMetrics, tc_cancels_in_tj: bool) -> None:
                nonlocal tm, cur_adv_ts, span_start_tm, span_has_pos, span_fs_ts, span_rise_ts, span_exact_w
                adv_em = metrics.advance_em(raw_b, s_dec)
                n_chars = len(s_dec)
                n_spaces = raw_b.count(0x20) if not metrics.two_byte else s_dec.count(" ")
                adv_ts = (adv_em * cur_size + n_chars * char_space + n_spaces * word_space) * float(h_scale)
                if adv_ts < 0.0:
                    adv_ts = 0.0
                # Some PDF generators (Nature/InDesign) encode word spaces via large positive Tc (>=0.15 em)
                # inside short 2-char boundary strings `(ca)`, `(do)`, `(ft)` in a TJ array that cancels Tc
                # with large positive adjustments inside words.
                if tc_cancels_in_tj and cur_size > 1e-4 and (char_space / cur_size) >= 0.15 and len(s_dec) == 2 and " " not in s_dec:
                    s_out = s_dec[0] + " " + s_dec[1]
                else:
                    s_out = s_dec
                if not cur_buf:
                    span_start_tm = tm
                    span_has_pos = blk_has_pos
                    span_fs_ts = cur_size
                    span_rise_ts = rise
                    span_exact_w = metrics.has_metrics
                    cur_adv_ts = 0.0
                else:
                    span_exact_w = span_exact_w and metrics.has_metrics
                cur_buf.append(s_out)
                cur_adv_ts += adv_ts
                tm = _ctm_mul(tm, (1.0, 0.0, 0.0, 1.0, adv_ts, 0.0))

            def _show_text(
                items: list[tuple[str, Any]], cmap: dict[bytes, str], diffs: dict[int, str], metrics: FontMetrics,
            ) -> None:
                nonlocal last_em, last_spacing
                # Coalesce adjacent numbers within this operator, including
                # across empty strings. Later operators may use different units.
                pending_tj: Decimal | None = None
                pieces: list[tuple[Decimal | None, bytes, str]] = []
                for kind, value in items:
                    if kind == "num":
                        pending_tj = value if pending_tj is None else pending_tj + value
                    elif decoded := _decode_pdf_literal(value, cmap, diffs):
                        pieces.append((pending_tj, value, decoded))
                        pending_tj = None
                has_tc_cancel = cur_size > 1e-4 and char_space / cur_size >= 0.15 and any(
                    adj is not None and adj >= 140 for adj, _, _ in pieces
                )
                em = Decimal(str(cur_size)) * h_scale
                spacing = Decimal(str(char_space)) * h_scale
                tracking = spacing * 1000 / em
                for adj, raw_b, text in pieces:
                    if adj is not None:
                        _move_tj(adj, em)
                    _finish_gap()
                    _append_str(raw_b, text, metrics, has_tc_cancel)
                    letter_gaps.extend([tracking] * len(cur_buf[-1]))
                    last_em, last_spacing = em, spacing
                if pending_tj is not None:
                    _move_tj(pending_tj, em)

            stack: list[tuple[str, Any]] = []
            for kind, val in tokens:
                if kind != "op":
                    stack.append((kind, val))
                    continue
                cmap, diffs, metrics = cur_fonts.get(cur_font, (fallback_cmap, {}, _DEFAULT_METRICS))
                if val == "Tf" and len(stack) >= 2:
                    if stack[-2][0] == "name":
                        cur_font = str(stack[-2][1])
                    if stack[-1][0] == "num":
                        f_sz = abs(float(stack[-1][1]))
                        cur_size = f_sz if f_sz > 1e-4 else 1.0
                elif val == "Tc" and stack and stack[-1][0] == "num":
                    char_space = float(stack[-1][1])
                elif val == "Tw" and stack and stack[-1][0] == "num":
                    word_space = float(stack[-1][1])
                elif val == "Tz" and stack and stack[-1][0] == "num":
                    tz = float(stack[-1][1])
                    h_scale = Decimal(str(tz)) / 100 if abs(tz) > 1e-4 else Decimal(1)
                elif val == "Ts" and stack and stack[-1][0] == "num":
                    rise = float(stack[-1][1])
                elif val == "TL" and stack and stack[-1][0] == "num":
                    leading = abs(float(stack[-1][1]))
                elif val == "Tm" and len(stack) >= 6:
                    _emit_span()
                    if all(stack[-k][0] == "num" for k in range(1, 7)):
                        tm = (
                            float(stack[-6][1]),
                            float(stack[-5][1]),
                            float(stack[-4][1]),
                            float(stack[-3][1]),
                            float(stack[-2][1]),
                            float(stack[-1][1]),
                        )
                        tlm = tm
                        blk_has_pos = True
                elif val in ("Td", "TD") and len(stack) >= 2:
                    dx = float(stack[-2][1]) if stack[-2][0] == "num" else 0.0
                    dy = float(stack[-1][1]) if stack[-1][0] == "num" else 0.0
                    if val == "TD":
                        leading = abs(dy)
                    _emit_span()
                    tlm = _ctm_mul(tlm, (1.0, 0.0, 0.0, 1.0, dx, dy))
                    tm = tlm
                    blk_has_pos = True
                elif val in ("T*", "'", '"'):
                    _emit_span()
                    if val == '"' and len(stack) >= 3:
                        if stack[-3][0] == "num":
                            word_space = float(stack[-3][1])
                        if stack[-2][0] == "num":
                            char_space = float(stack[-2][1])
                    eff_lead = leading if leading > 1e-4 else 1.2 * cur_size
                    tlm = _ctm_mul(tlm, (1.0, 0.0, 0.0, 1.0, 0.0, -eff_lead))
                    tm = tlm
                    if val in ("'", '"') and stack and stack[-1][0] == "str":
                        _show_text([stack[-1]], cmap, diffs, metrics)
                elif val == "Tj" and stack and stack[-1][0] == "str":
                    _show_text([stack[-1]], cmap, diffs, metrics)
                elif val == "TJ" and stack and stack[-1][0] == "arr":
                    _show_text(stack[-1][1], cmap, diffs, metrics)
                stack.clear()
            _emit_span()

        bt_blocks, trailing_gfx = _split_stream_bt_blocks(cur_stream)
        for gfx_before, bt_blk in bt_blocks:
            if gfx_before:
                _apply_gfx(gfx_before)
            cur_ctm = ctm_stack[-1]
            i = 0
            n = len(bt_blk)
            tokens: list[tuple[str, Any]] = []
            while i < n:
                b = bt_blk[i]
                if b in b" \t\r\n\x0c":
                    i += 1
                    continue
                if b == 0x25:  # % comment
                    nl = bt_blk.find(b"\n", i)
                    i = n if nl < 0 else nl + 1
                    continue
                if b == 0x28:  # ( literal string )
                    depth_p = 1
                    j = i + 1
                    while j < n and depth_p > 0:
                        if bt_blk[j] == 0x5C:
                            j += 2
                            continue
                        if bt_blk[j] == 0x28:
                            depth_p += 1
                        elif bt_blk[j] == 0x29:
                            depth_p -= 1
                        j += 1
                    tokens.append(("str", _unescape_pdf_string(bt_blk[i + 1 : j - 1])))
                    i = j
                elif b == 0x3C and i + 1 < n and bt_blk[i + 1] != 0x3C:  # <hex string>
                    end = bt_blk.find(b">", i + 1)
                    if end < 0:
                        break
                    hx = re.sub(rb"[^0-9A-Fa-f]", b"", bt_blk[i + 1 : end])
                    if len(hx) % 2 == 1:
                        hx += b"0"
                    try:
                        tokens.append(("str", bytes.fromhex(hx.decode("ascii"))))
                    except ValueError:
                        tokens.append(("str", b""))
                    i = end + 1
                elif b == 0x5B:  # [ TJ array ]
                    j = i + 1
                    arr_items: list[tuple[str, Any]] = []
                    while j < n and bt_blk[j] != 0x5D:
                        c = bt_blk[j]
                        if c in b" \t\r\n\x0c":
                            j += 1
                        elif c == 0x28:
                            depth_p = 1
                            k = j + 1
                            while k < n and depth_p > 0:
                                if bt_blk[k] == 0x5C:
                                    k += 2
                                    continue
                                if bt_blk[k] == 0x28:
                                    depth_p += 1
                                elif bt_blk[k] == 0x29:
                                    depth_p -= 1
                                k += 1
                            arr_items.append(("str", _unescape_pdf_string(bt_blk[j + 1 : k - 1])))
                            j = k
                        elif c == 0x3C:
                            end = bt_blk.find(b">", j + 1)
                            if end < 0:
                                j = n
                                break
                            hx = re.sub(rb"[^0-9A-Fa-f]", b"", bt_blk[j + 1 : end])
                            if len(hx) % 2 == 1:
                                hx += b"0"
                            try:
                                arr_items.append(("str", bytes.fromhex(hx.decode("ascii"))))
                            except ValueError:
                                pass
                            j = end + 1
                        else:
                            m_num = _BT_ARR_NUM_RE.match(bt_blk, j)
                            if m_num:
                                arr_items.append(("num", Decimal(m_num.group(0).decode("ascii"))))
                                j = m_num.end()
                            else:
                                j += 1
                    tokens.append(("arr", arr_items))
                    i = min(n, j + 1)
                elif b == 0x2F:  # /Name
                    m_nm = _BT_NAME_RE.match(bt_blk, i)
                    if m_nm:
                        tokens.append(("name", m_nm.group(1).decode("latin-1", errors="ignore")))
                        i = m_nm.end()
                    else:
                        i += 1
                else:
                    m_num = _BT_NUM_RE.match(bt_blk, i)
                    if m_num:
                        tokens.append(("num", float(m_num.group(0))))
                        i = m_num.end()
                    else:
                        m_op = _BT_OP_RE.match(bt_blk, i)
                        if m_op:
                            tokens.append(("op", m_op.group(0).decode("latin-1", errors="ignore")))
                            i = m_op.end()
                        else:
                            i += 1
            _exec_bt_tokens(tokens, cur_ctm)

        # Always process trailing graphics ops after the final BT..ET (handles pages whose text lives strictly inside `/Fm Do`!)
        if trailing_gfx:
            _apply_gfx(trailing_gfx)

    _walk_stream(stream, font_cmaps, xobject_map or {}, _IDENTITY_MATRIX, frozenset(), 0)
    return spans


def _extract_text_from_content_stream(
    stream: bytes,
    font_cmaps: dict[str, _FontEntry],
    fallback_cmap: dict[bytes, str],
    *,
    xobject_map: dict[str, int] | None = None,
    form_registry: dict[int, tuple[bytes, bytes, tuple[float, float, float, float, float, float], dict[str, _FontEntry], dict[str, int]]] | None = None,
    budget: list[int] | None = None,
    page_box: tuple[float, float, float, float] | None = None,
) -> str:
    """Single-page wrapper over coordinate-aware span extraction & layout reconstruction."""
    spans = _extract_spans_from_content_stream(
        stream,
        font_cmaps,
        fallback_cmap,
        xobject_map=xobject_map,
        form_registry=form_registry,
        budget=budget,
    )
    if not spans:
        return ""
    return reconstruct_document_pages([PageLayoutInput(page_no=1, spans=spans, page_box=page_box)])[0]


_OBJ_START_RE = re.compile(rb"(?:^|[\r\n\s])(\d+)\s+\d+\s+obj(?=[\s<\[\(/])")
_LENGTH_INT_RE = re.compile(rb"/Length\s+(\d+)\b")
_LENGTH_REF_RE = re.compile(rb"/Length\s+(\d+)\s+\d+\s+R\b")
_INT_OBJ_RE = re.compile(rb"(?:^|[\r\n\s])(\d+)\s+\d+\s+obj\s+(\d+)\s+endobj\b")
_ENDSTREAM_OBJ_RE = re.compile(rb"endstream[\r\n\s]+endobj\b")


def _scan_pdf_objects(pdf_bytes: bytes) -> tuple[dict[int, bytes], dict[int, tuple[bytes, bytes]], bool]:
    """Stream-aware PDF indirect object scanner supporting both direct and indirect `/Length N 0 R` hints.

    Skips past `stream ... endstream` payloads using integer or resolved indirect `/Length` hints (or `endstream\\nendobj`
    anchors) so literal strings containing `endstream`, `endobj`, or `/Encrypt` NEVER truncate parsing or trigger false guards.
    """
    objects: dict[int, bytes] = {}
    streams: dict[int, tuple[bytes, bytes]] = {}
    non_stream_chunks: list[bytes] = []
    # Pre-index standalone scalar integer objects so `/Length N 0 R` can jump over embedded `endstream` payloads safely
    int_objects: dict[int, int] = {
        int(im.group(1)): int(im.group(2)) for im in _INT_OBJ_RE.finditer(pdf_bytes)
    }
    pos = 0
    n = len(pdf_bytes)

    while pos < n:
        m = _OBJ_START_RE.search(pdf_bytes, pos)
        if not m:
            non_stream_chunks.append(pdf_bytes[pos:])
            break
        non_stream_chunks.append(pdf_bytes[pos : m.start()])
        obj_num = int(m.group(1))
        body_start = m.end()

        # Find earliest `stream` or `endobj` in object dictionary header
        endobj_idx = pdf_bytes.find(b"endobj", body_start)
        stream_m = re.search(rb"stream(?:\r\n|\n|\r)", pdf_bytes[body_start : body_start + 4096])
        if stream_m and (endobj_idx == -1 or body_start + stream_m.start() < endobj_idx):
            dict_end = body_start + stream_m.start()
            hdr = pdf_bytes[body_start:dict_end]
            non_stream_chunks.append(hdr)
            st_data_start = body_start + stream_m.end()

            # Resolve either direct `/Length 123` OR indirect `/Length 20 0 R`
            decl_len: int | None = None
            ref_m = _LENGTH_REF_RE.search(hdr)
            if ref_m:
                decl_len = int_objects.get(int(ref_m.group(1)))
            else:
                len_m = _LENGTH_INT_RE.search(hdr)
                if len_m:
                    decl_len = int(len_m.group(1))

            st_data_end = -1
            if decl_len is not None and 0 <= decl_len <= MAX_PDF_BYTES:
                cand = st_data_start + decl_len
                if cand <= n:
                    after = pdf_bytes[cand : cand + 24]
                    es_rel = after.find(b"endstream")
                    if es_rel != -1:
                        st_data_end = cand
                        after_es = cand + es_rel + len(b"endstream")
                        next_endobj = pdf_bytes.find(b"endobj", after_es)
                        pos = (next_endobj + len(b"endobj")) if next_endobj != -1 else after_es
            if st_data_end == -1:
                es_obj_m = _ENDSTREAM_OBJ_RE.search(pdf_bytes, st_data_start)
                if es_obj_m:
                    st_data_end = es_obj_m.start()
                    pos = es_obj_m.end()
                else:
                    es_idx = pdf_bytes.find(b"endstream", st_data_start)
                    if es_idx == -1:
                        break
                    st_data_end = es_idx
                    next_endobj = pdf_bytes.find(b"endobj", es_idx + len(b"endstream"))
                    pos = (next_endobj + len(b"endobj")) if next_endobj != -1 else (es_idx + len(b"endstream"))

            raw_st = pdf_bytes[st_data_start:st_data_end]
            objects[obj_num] = hdr
            streams[obj_num] = (hdr, raw_st)
        else:
            if endobj_idx == -1:
                break
            body = pdf_bytes[body_start:endobj_idx]
            non_stream_chunks.append(body)
            objects[obj_num] = body
            pos = endobj_idx + len(b"endobj")

    # Check /Encrypt strictly in structural trailer / XRef / non-stream dictionaries (NEVER inside text streams!)
    struct_bytes = b"\n".join(non_stream_chunks)
    is_encrypted = bool(re.search(rb"/Encrypt\s+\d+\s+\d+\s+R|/Encrypt\s*<<", struct_bytes))
    return objects, streams, is_encrypted


def extract_pdf_text(pdf_bytes: bytes, fallback_title: str = "Uploaded Paper") -> PdfExtractionResult:
    """Extract page-ordered text from a scientific PDF using pure Python stdlib."""
    if len(pdf_bytes) > MAX_PDF_BYTES:
        raise ValueError(f"PDF exceeds maximum allowed size ({MAX_PDF_BYTES // (1024 * 1024)} MB).")
    if b"%PDF-" not in pdf_bytes[:1024]:
        raise ValueError("File does not start with a valid %PDF- header.")

    objects, streams, is_encrypted = _scan_pdf_objects(pdf_bytes)
    if is_encrypted:
        return PdfExtractionResult(
            status="encrypted",
            notice="This PDF is encrypted; it can still be read in the viewer, or paste key paragraphs into the Paste tab for instant 3D verification.",
            pages=[],
            title=fallback_title,
        )

    budget = [MAX_TOTAL_DECOMPRESSED]

    # Unpack PDF 1.5+ /Type /ObjStm compressed object streams (used by Nature/Springer/Elsevier PDFs!)
    for _obj_num, (hdr, raw_st) in list(streams.items()):
        if b"/Type /ObjStm" not in hdr and b"/Type/ObjStm" not in hdr:
            continue
        dec = _decode_pdf_stream(hdr, raw_st, budget)
        if not dec:
            continue
        n_m = re.search(rb"/N\s+(\d+)", hdr)
        first_m = re.search(rb"/First\s+(\d+)", hdr)
        if not (n_m and first_m):
            continue
        n_objs, first_off = int(n_m.group(1)), int(first_m.group(1))
        pairs = [int(x) for x in re.findall(rb"\d+", dec[:first_off])]
        if len(pairs) < 2 * n_objs:
            continue
        body_part = dec[first_off:]
        for k in range(n_objs):
            sub_id = pairs[2 * k]
            start_o = pairs[2 * k + 1]
            end_o = pairs[2 * (k + 1) + 1] if (k + 1) < n_objs else len(body_part)
            objects.setdefault(sub_id, body_part[start_o:end_o])

    # Extract optional /Title metadata (supports ASCII literal and UTF-16BE <FEFF...> hex strings)
    title = fallback_title
    tm_hex = re.search(rb"/Title\s*<([0-9A-Fa-f]{8,720})>", pdf_bytes)
    tm = re.search(rb"/Title\s*\(([^)]{3,180})\)", pdf_bytes)
    if tm_hex:
        try:
            hb = bytes.fromhex(tm_hex.group(1).decode("ascii"))
            if hb.startswith(b"\xfe\xff"):
                cand_t = hb[2:].decode("utf-16-be", errors="ignore").strip()
                if len(cand_t) >= 4:
                    title = cand_t
        except Exception:
            pass
    elif tm:
        cand_t = _unescape_pdf_string(tm.group(1)).decode("latin-1", errors="ignore").strip()
        if len(cand_t) >= 4 and sum(c.isalnum() for c in cand_t) / len(cand_t) > 0.5:
            title = cand_t

    # Build font CMap + Differences + glyph width metrics for every /Font object
    font_obj_map: dict[int, _FontEntry] = {}
    merged_cmap: dict[bytes, str] = {}
    for oid, body in objects.items():
        if b"/Type /Font" not in body and b"/Type/Font" not in body and b"/ToUnicode" not in body:
            continue
        cmap: dict[bytes, str] = {}
        tu_m = re.search(rb"/ToUnicode\s+(\d+)\s+\d+\s+R", body)
        if tu_m:
            tu_id = int(tu_m.group(1))
            if tu_id in streams:
                dec = _decode_pdf_stream(*streams[tu_id], budget)
                if dec:
                    cmap = _parse_tounicode_cmap(dec)
                    merged_cmap.update(cmap)
        diffs = _parse_differences_encoding(body)
        enc_m = re.search(rb"/Encoding\s+(\d+)\s+\d+\s+R", body)
        if enc_m and int(enc_m.group(1)) in objects:
            diffs.update(_parse_differences_encoding(objects[int(enc_m.group(1))]))
        metrics = _parse_font_metrics(body, objects, cmap)
        font_obj_map[oid] = (cmap, diffs, metrics)

    def _collect_font_names(root_body: bytes) -> dict[str, _FontEntry]:
        """Iteratively resolve indirect `/Resources` -> `/Font` dictionaries with strict depth & ref budgets (immune to RecursionError)."""
        res: dict[str, _FontEntry] = {}
        seen: set[int] = set()
        stack: list[tuple[bytes, int]] = [(root_body, 0)]
        steps = 0
        while stack and steps < MAX_RESOURCE_REFS:
            cur_body, depth = stack.pop()
            steps += 1
            for fn_b, foid_b in re.findall(rb"/([A-Za-z0-9._+-]+)\s+(\d+)\s+\d+\s+R", cur_body):
                foid = int(foid_b)
                if foid in font_obj_map:
                    res[fn_b.decode("latin-1", errors="ignore")] = font_obj_map[foid]
            if depth >= MAX_RESOURCE_DEPTH:
                continue
            for r_ref in re.findall(rb"/Resources\s+(\d+)\s+\d+\s+R", cur_body):
                rid = int(r_ref)
                if rid not in seen and rid in objects:
                    seen.add(rid)
                    stack.append((objects[rid], depth + 1))
            for f_ref in re.findall(rb"/Font\s+(\d+)\s+\d+\s+R", cur_body):
                fid = int(f_ref)
                if fid not in seen and fid in objects:
                    seen.add(fid)
                    stack.append((objects[fid], depth + 1))
        return res

    def _collect_xobject_names(root_body: bytes) -> dict[str, int]:
        """Iteratively resolve indirect `/Resources` -> `/XObject` name maps with balanced `<<...>>` parsing & bounded depth."""
        res: dict[str, int] = {}
        seen: set[int] = set()
        stack: list[tuple[bytes, int, bool]] = [(root_body, 0, False)]
        steps = 0
        while stack and steps < MAX_RESOURCE_REFS:
            cur_body, depth, is_xobj_dict = stack.pop()
            steps += 1
            xo_inner = _extract_balanced_pdf_dict(cur_body, b"/XObject")
            scan_target = xo_inner if xo_inner is not None else (cur_body if is_xobj_dict else b"")
            if scan_target:
                for xn_b, xoid_b in re.findall(rb"/([A-Za-z0-9._+-]+)\s+(\d+)\s+\d+\s+R", scan_target):
                    xoid = int(xoid_b)
                    if xoid in streams:
                        res[xn_b.decode("latin-1", errors="ignore")] = xoid
            if depth >= MAX_RESOURCE_DEPTH:
                continue
            for r_ref in re.findall(rb"/Resources\s+(\d+)\s+\d+\s+R", cur_body):
                rid = int(r_ref)
                if rid not in seen and rid in objects:
                    seen.add(rid)
                    stack.append((objects[rid], depth + 1, False))
            for x_ref in re.findall(rb"/XObject\s+(\d+)\s+\d+\s+R", cur_body):
                xid = int(x_ref)
                if xid not in seen and xid in objects:
                    seen.add(xid)
                    stack.append((objects[xid], depth + 1, True))
        return res

    # Build Form XObject registry (`/Subtype /Form`) with local `/Matrix`, `/Font`, and nested `/XObject` maps
    form_registry: dict[
        int,
        tuple[
            bytes,
            bytes,
            tuple[float, float, float, float, float, float],
            dict[str, _FontEntry],
            dict[str, int],
        ],
    ] = {}
    for oid, (hdr, raw_st) in streams.items():
        if re.search(rb"/Subtype\s*/Form\b", hdr):
            mm = _MATRIX_RE.search(hdr)
            f_mat = (
                (float(mm.group(1)), float(mm.group(2)), float(mm.group(3)), float(mm.group(4)), float(mm.group(5)), float(mm.group(6)))
                if mm
                else _IDENTITY_MATRIX
            )
            form_registry[oid] = (hdr, raw_st, f_mat, _collect_font_names(hdr), _collect_xobject_names(hdr))

    # Iteratively collect ordered /Page objects via /Pages tree (immune to deep-tree RecursionError!)
    page_entries: list[
        tuple[int, dict[str, _FontEntry], dict[str, int], tuple[float, float, float, float] | None]
    ] = []
    visited: set[int] = set()

    def _walk_pages_iter(root_oid: int) -> None:
        stack: list[
            tuple[
                int,
                dict[str, _FontEntry],
                dict[str, int],
                tuple[float, float, float, float] | None,
                int,
            ]
        ] = [(root_oid, {}, {}, None, 0)]
        nodes_seen = 0
        while stack and nodes_seen < MAX_PAGE_TREE_NODES:
            oid, inherited_fonts, inherited_xobjs, inherited_box, depth = stack.pop()
            if oid in visited or oid not in objects or depth > MAX_RESOURCE_DEPTH:
                continue
            visited.add(oid)
            nodes_seen += 1
            b = objects[oid]
            merged_f = dict(inherited_fonts)
            merged_f.update(_collect_font_names(b))
            merged_x = dict(inherited_xobjs)
            merged_x.update(_collect_xobject_names(b))
            cur_box = _parse_page_box(b, b"/CropBox") or _parse_page_box(b, b"/MediaBox") or inherited_box
            if re.search(rb"/Type\s*/Pages\b", b):
                kids_bytes: bytes | None = None
                km = re.search(rb"/Kids\s*\[(.*?)\]", b, re.DOTALL)
                if km:
                    kids_bytes = km.group(1)
                else:
                    km_ref = re.search(rb"/Kids\s+(\d+)\s+\d+\s+R", b)
                    if km_ref and int(km_ref.group(1)) in objects:
                        kids_bytes = objects[int(km_ref.group(1))]
                if kids_bytes is not None:
                    kids = [int(kid) for kid in re.findall(rb"(\d+)\s+\d+\s+R", kids_bytes)]
                    # Push in reverse so leftmost page is visited first!
                    for kid in reversed(kids):
                        stack.append((kid, merged_f, merged_x, cur_box, depth + 1))
            elif re.search(rb"/Type\s*/Page\b", b):
                page_entries.append((oid, merged_f, merged_x, cur_box))

    for _oid, b in objects.items():
        if re.search(rb"/Type\s*/Catalog\b", b):
            pm = re.search(rb"/Pages\s+(\d+)\s+\d+\s+R", b)
            if pm:
                _walk_pages_iter(int(pm.group(1)))
                break
    if not page_entries:
        page_entries = [
            (
                oid,
                _collect_font_names(b),
                _collect_xobject_names(b),
                _parse_page_box(b, b"/CropBox") or _parse_page_box(b, b"/MediaBox"),
            )
            for oid, b in sorted(objects.items())
            if re.search(rb"/Type\s*/Page\b", b) and not re.search(rb"/Type\s*/Pages\b", b)
        ]

    page_inputs: list[PageLayoutInput] = []
    for p_idx, (poid, p_fonts, p_xobjs, p_box) in enumerate(page_entries, start=1):
        pb = objects[poid]
        content_ids: list[int] = []
        cm_arr = re.search(rb"/Contents\s*\[(.*?)\]", pb, re.DOTALL)
        if cm_arr:
            content_ids = [int(x) for x in re.findall(rb"(\d+)\s+\d+\s+R", cm_arr.group(1))]
        else:
            cm_one = re.search(rb"/Contents\s+(\d+)\s+\d+\s+R", pb)
            if cm_one:
                cid_one = int(cm_one.group(1))
                if cid_one in objects and cid_one not in streams and b"[" in objects[cid_one]:
                    content_ids = [int(x) for x in re.findall(rb"(\d+)\s+\d+\s+R", objects[cid_one])]
                else:
                    content_ids = [cid_one]
        # Concatenate decoded `/Contents` streams per page so PDF graphics state (q/Q/cm) carries across streams!
        decoded_chunks: list[bytes] = []
        seen_cids: set[int] = set()
        for cid in content_ids:
            if budget[0] <= 0:
                break
            if cid in seen_cids or cid not in streams:
                continue
            seen_cids.add(cid)
            dec = _decode_pdf_stream(*streams[cid], budget)
            if dec:
                decoded_chunks.append(dec)
        merged_stream = b"\n".join(decoded_chunks)
        if merged_stream and (b"BT" in merged_stream or (b"Do" in merged_stream and form_registry)):
            p_spans = _extract_spans_from_content_stream(
                merged_stream,
                p_fonts,
                merged_cmap,
                xobject_map=p_xobjs,
                form_registry=form_registry,
                budget=budget,
            )
            page_inputs.append(PageLayoutInput(page_no=p_idx, spans=p_spans, page_box=p_box))
        else:
            page_inputs.append(PageLayoutInput(page_no=p_idx, spans=[], page_box=p_box))

    pages = reconstruct_page_content(page_inputs)

    # Fallback: scan all BT..ET streams when page tree was absent/malformed
    if not any(p.text.strip() for p in pages):
        all_fonts: dict[str, _FontEntry] = {}
        for _oid, b in objects.items():
            if b"/Font" in b:
                all_fonts.update(_collect_font_names(b))
        fb_parts: list[LayoutText] = []
        for oid in sorted(streams.keys()):
            dec = _decode_pdf_stream(*streams[oid], budget)
            if dec and b"BT" in dec and b"ET" in dec:
                spans = _extract_spans_from_content_stream(dec, all_fonts, merged_cmap)
                (part,) = reconstruct_page_content([PageLayoutInput(page_no=1, spans=spans)])
                if part.text:
                    fb_parts.append(part)
        if fb_parts:
            pages = [LayoutText.join(fb_parts, "\n")]

    pages_text = [p.text for p in pages]
    joined = "\n".join(pages_text)
    total_chars = len(joined.strip())
    alnum = sum(1 for c in joined if c.isalnum())
    alpha_ratio = alnum / max(1, total_chars)
    if total_chars < 60 or alpha_ratio < 0.35:
        return PdfExtractionResult(
            status="scanned_or_custom_encoding",
            notice="Low extractable text (scanned PDF or subset font). The PDF stays readable on the left — paste any paragraph in the Paste tab for instant 3D verification.",
            pages=pages_text,
            title=title,
        )
    # Only retained source characters contribute gaps. Check the method
    # phrase after layout so its noun and link may be on the next line.
    method_gaps: dict[int, tuple[int, ...]] = {}
    for page_no, page in enumerate(pages, 1):
        offsets = tuple(pos for pos in page.gaps if method_at_gap(page.text, pos))
        if offsets:
            method_gaps[page_no] = offsets
    return PdfExtractionResult(status="ok", notice=None, pages=pages_text, title=title, method_gaps=method_gaps)


# ==============================================================================
# 2. SMART STRUCTURAL ENTITY & CLAIM EXTRACTOR + LIVE 3D FACT-CHECKING
# ==============================================================================

_PDB_CAND_RE = re.compile(r"(?<![A-Za-z0-9])([1-9][A-Za-z0-9]{3})(?![A-Za-z0-9])")
_PDB_UNIT_RE = re.compile(r"^[1-9]\d{2}[KMGUVXNSAWC]$")
_PDB_CTX_RE = re.compile(
    r"\b(?:pdb|protein\s+data\s+bank|accession|entry|entries|code|codes|id|ids|structure|crystal|cryo-?em|complex|deposited|rcsb|mmcif|coordinates)\b",
    re.IGNORECASE,
)

_AA3_LIST = "|".join(
    sorted(
        {
            *(a.capitalize() for a in STANDARD_3_SET),
            *STANDARD_3_SET,
        },
        key=len,
        reverse=True,
    )
)
# A line break after the hyphen in "Met-\n769" becomes a space on the card.
_RES3_RE = re.compile(rf"(?<![A-Za-z])(?:([A-Z]):)?({_AA3_LIST})(?:[-‐‑]\s*|\s?)(\d{{1,4}})([A-Za-z])?(?![A-Za-z0-9])")
_MUT1_RE = re.compile(r"(?<![A-Za-z0-9])([ACDEFGHIKLMNPQRSTVWY])(\d{2,4})([ACDEFGHIKLMNPQRSTVWY])(?![A-Za-z0-9])")
# "Met 5.9 Å" names no residue 5: the digits belong to the distance
_NUMBER_GOES_ON_RE = re.compile(r"[.,·]\d|\s*(?:Å|\u212b|A\u030a|[˚°º∘]\s?A|[Aa]ngstr)")

_INTERACTION_CUES: list[tuple[str, re.Pattern[str]]] = [
    ("WaterBridge", re.compile(r"water[-\u2010-\u2015\u2212 ]?mediated|water[-\u2010-\u2015\u2212 ]?bridge|bridging\s?water", re.IGNORECASE)),
    ("SaltBridge", re.compile(r"salt[-\u2010-\u2015\u2212 ]?bridge|electrostatic|ion\s+pair|ionic\s+interaction", re.IGNORECASE)),
    ("HBond", re.compile(r"hydrogen[-\u2010-\u2015\u2212 ]?bond|h[-\u2010-\u2015\u2212]?bond", re.IGNORECASE)),
    ("PiStacking", re.compile(r"(?:π|\bpi)[-\u2010-\u2015\u2212](?:π|pi\b)|stacking|stacks|stacked|aromatic\s+interaction|t-?shaped", re.IGNORECASE)),
    ("CationPi", re.compile(r"cation[-\u2010-\u2015\u2212]\s?(?:π|pi\b)|(?:π|\bpi)[-\u2010-\u2015\u2212]\s?cation", re.IGNORECASE)),
    ("CHPi", re.compile(r"\bC[-\u2010-\u2015\u2212]?H[-\u2010-\u2015\u2212]\s?(?:π|pi\b)", re.IGNORECASE)),
    ("Halogen", re.compile(r"halogen[- ]?bond", re.IGNORECASE)),
    ("CovalentBridge", re.compile(r"(?<!non)(?<!non[- \u2010\u2011])covalent|disulfide|thioether|lactam|adduct", re.IGNORECASE)),
    ("Metal", re.compile(r"metal\s+coordinat|zn2\+|mg2\+|chelat", re.IGNORECASE)),
    ("Hydrophobic", re.compile(r"hydrophobic|van\s+der\s+waals|vdw|lipophilic", re.IGNORECASE)),
]
# Words that go with an interaction without stating one ("hinge", "pocket"). They label the card, but neither confirm nor refute.
_CONTEXT_CUES: list[tuple[str, re.Pattern[str]]] = [
    ("WaterBridge", re.compile(r"ordered\s+water|crystallographic\s+water|bound\s+water", re.IGNORECASE)),
    ("HBond", re.compile(r"hinge|backbone\s+amide|backbone\s+nh|backbone\s+carbonyl|donor|acceptor", re.IGNORECASE)),
    ("CovalentBridge", re.compile(r"macrocycl|cycliz|warhead", re.IGNORECASE)),
    ("Metal", re.compile(r"zinc", re.IGNORECASE)),
    ("Hydrophobic", re.compile(r"apolar|packing|pocket", re.IGNORECASE)),
]


# One interaction named with the words of two: "water-mediated hydrogen bond", "cation–π stacking"
_COMPOUND_NAME_RE = re.compile(
    r"(water[-\u2010-\u2015\u2212 ]?mediated)\s?(?:hydrogen[-\u2010-\u2015\u2212 ]?bond|h[-\u2010-\u2015\u2212]?bond)\w*"
    r"|((?:cation|C[-\u2010-\u2015\u2212]?H)[-\u2010-\u2015\u2212]\s?(?:π|pi\b))[- ]?(?:stacking|stacks|stacked)",
    re.IGNORECASE,
)


def _stated_kinds(text: str) -> list[str]:
    text = _COMPOUND_NAME_RE.sub(lambda m: m[1] or m[2], text)
    return [k for k, pat in _INTERACTION_CUES if pat.search(text)]


def _available_local_pdbs(cache_dir: Path | None = None) -> tuple[set[str], set[str]]:
    bundled: set[str] = set()
    for folder in (
        Path(__file__).resolve().parents[3] / "benchmarks",
        Path(__file__).resolve().parent.parent / "samples",
    ):
        if folder.exists():
            for p in folder.glob("*.cif"):
                bundled.add(p.stem.upper())
    cached: set[str] = set()
    if cache_dir and cache_dir.exists():
        for p in cache_dir.glob("*.cif"):
            if len(p.stem) == 4:
                cached.add(p.stem.upper())
    return bundled, cached


MAX_CLAIMS = 36
MAX_SHOWN_CHARS = 360  # display only; sentences are always read in full


@dataclass(frozen=True)
class _Mention:
    start: int
    end: int
    raw: str
    key: str
    resname_3: str
    seq: int
    chain_hint: str | None = None
    icode: str = ""
    mut_to: str | None = None


@dataclass
class _RawClaim:
    entities: list[Entity]
    full_text: str
    asides: tuple[tuple[int, int], ...]
    extraction: Extraction
    stated: bool  # names an interaction or a length, whatever the class
    card: dict[str, Any]


# ==============================================================================
# 2b. COMPARING A CLAIM WITH THE MODEL
# ==============================================================================

_DIST_TOL: dict[str, float] = {
    "HBond": 0.55,
    "SaltBridge": 0.55,
    "WaterBridge": 0.55,
    "Metal": 0.55,
    "Halogen": 0.55,
    "CovalentBridge": 0.45,
    "PiStacking": 0.85,
    "CationPi": 0.85,
    "CHPi": 0.85,
    "SPi": 0.85,
    "AmidePi": 0.85,
    "Hydrophobic": 0.85,
}
_GENERIC_LIGAND = r"ligand|inhibitor|drug|compound|substrate|cofactor|quinazoline|warhead"
# A named molecule only stands for the loaded ligand when it is that ligand
_NAMED_LIGANDS: dict[str, set[str]] = {
    "erlotinib": {"AQ4"}, "gefitinib": {"IRE"}, "osimertinib": {"YY3"}, "lapatinib": {"FMM"}, "afatinib": {"0WM", "0WN"}, "imatinib": {"STI"},
    "atp": {"ATP"}, "adp": {"ADP"}, "amp": {"AMP"}, "gtp": {"GTP"}, "gdp": {"GDP"}, "heme": {"HEM", "HEC", "HEA"},
}
# Read coordinated predicates only when the second verb has no new subject.
_WATER_ADJUNCT = (
    r"(?:(?:is|was)\s+)?(?:bound\s+to|next\s+to|adjacent\s+to|in\s+contact\s+with|stabili[sz]ed\s+by)"
    r"\s+(?:(?:an?|the|ordered|bound|structural)\s+)*water(?:\s+molecule)?"
)
_SHARED_SUBJECT_RE = re.compile(
    rf"^,?\s+(?:{_WATER_ADJUNCT},?(?:\s+and)?|(?:binds?|bound)(?:\s+(?:the\s+)?(?:kinase|enzyme|protein|receptor|target|domain|complex))?\s+and"
    r"|occup(?:ies|ied|ying)\s+(?:the\s+)?(?:[\w-]+\s+)?(?:site|pocket|cleft|interface)(?:\s+and)?"
    r"|(?:(?:is|was)\s+)?bound(?:\s+and)?|located|positioned)"
    rf"(?=\s+(?:also\s+|still\s+|directly\s+)?{CONTACT_SUBJECT_VERB})", re.IGNORECASE,
)
_LIGAND_PART_RE = re.compile(
    r"\s+(?:in\s+question\s+)?(?:ring|plane|group|atom|oxygen|nitrogen|carbonyl|amide|N\d+|O\d+)\b",
    re.IGNORECASE,
)
_LIGAND_SUBJECT_RE = re.compile(
    rf"(?:\s*(?:in\s+question\s+)?(?:not\s+only\s+)?(?:(?:\w+ly|also|still)\s+){{0,2}}{CONTACT_SUBJECT_VERB}"
    rf"|{_LIGAND_PART_RE.pattern})",
    re.IGNORECASE,
)
_COORDINATED_ENDS_RE = re.compile(
    r"\s?(?:(?:ring|group|atom|oxygen|nitrogen|amide|carbonyl)\s+)?and\s?(?:the\s?)?(?:(?:bound|residue|gatekeeper|side\s+chain\s+of)\s+)?",
    re.IGNORECASE,
)
_PARTNER_BREAK_RE = re.compile(
    r"[;,]|\b(?:yet|but|while|whereas|when|where|whereby|if|unless|once|that|because|since"
    r"|although|though|after|before|until|despite|so\s+that|in\s+which|near\s+which|enabling|allowing|permitting)\b"
    r"|\bas\b(?!\s+(?:an?|the)\s+(?:[\w-]+\s+){0,2}(?:donor|acceptor|partner|bridge|ligand|inhibitor)\b|\s+well\s+as\b)"
    r"|\band\b(?!\s+(?:its|an?|the)\s+(?:[\w-]+\s+){0,2}(?:bonds?|bridges?|contacts?|interactions?)\b)",
    re.IGNORECASE,
)
_NOMINAL_MOD_BLOCKED = (
    r"(?:and|or|but|yet|while|whereas|when|where|whereby|if|unless|once|although|though"
    r"|after|before|until|despite|because|since|that|which|as"
    r"|waters?|solvents?"
    r"|is|are|was|were|be|been|being|has|have|had|do|does|did|can|could|may|might|will|would|should|must"
    r"|forms?|formed|forming|makes?|made|making|retains?|retained|retaining|maintains?|maintained|maintaining"
    r"|preserves?|preserved|preserving|sustains?|sustained|sustaining|keeps?|kept|keeping"
    r"|establish\w*|allows?|allowing|enables?|enabling|permits?|permitting)\b"
)
_NOMINAL_MOD = rf"(?!{_NOMINAL_MOD_BLOCKED})[A-Za-z0-9\u2010-\u2015-]+"
_LIGAND_PREP_TAIL_RE = re.compile(
    rf"(?P<prep>with|to|from|against|onto|into|of|by)\s*(?:{_NOMINAL_MOD}\s+){{0,5}}(?:(?:the|an?)\s?)?$",
    re.IGNORECASE,
)
_DIRECT_TRANSITIVE_GAP_RE = re.compile(
    rf"\b(?:contacts?|contacted|binds?|engages?|engaged)\s+(?:{_NOMINAL_MOD}\s+){{0,4}}$",
    re.IGNORECASE,
)
_ABSOLUTE_PARTICIPLE_RE = re.compile(
    r"^\s*(?:(?:\w+ly|also|still|directly)\s+){0,2}"
    r"(?:forming|making|establishing|retaining|maintaining|preserving|sustaining|keeping"
    r"|donating|accepting|sharing|mediating|contacting|interacting|binding|engaging|participating"
    r"|(?:hydrogen[-\u2010-\u2015\u2212 ]?|h[-\u2010-\u2015\u2212]?)bonding)\b",
    re.IGNORECASE,
)
_FRONTED_RESIDUE_RE = re.compile(r"(?:^|[,;:])\s*(?:with|to|from)\s+(?:the\s+)?$", re.IGNORECASE)


def _ligand_subject_reaches_residue(gap: str, tail_after_residue: str) -> bool:
    """Require a ligand-first subject predicate to link via a contact rather than an unrelated object."""
    prep_match = _LIGAND_PREP_TAIL_RE.search(gap)
    if prep_match and prep_match["prep"].lower() == "with" and _ABSOLUTE_PARTICIPLE_RE.match(tail_after_residue):
        return False
    if is_contact_object(gap, len(gap)):
        return True
    if _DIRECT_TRANSITIVE_GAP_RE.search(gap):
        return True
    return bool(prep_match and mentions_contact(gap[:prep_match.start()]))


def _contact_partner(part: str, mention: re.Match[str], residues: list[Entity], start: int) -> Literal["ligand", "water"] | None:
    """Identify the partner in the assertion containing this ligand mention."""
    for residue in residues:
        residue_span = (residue.start - start, residue.end - start)
        first, second = sorted((mention.span(), residue_span))
        gap = part[first[1]:second[0]]
        if passive_contact_pair(part, first, second):
            return "ligand"
        # Resolve the original noun phrase before removing any location. A
        # modifier object cannot inherit the main verb in either word order.
        water_head = has_water_head(part, first[0])
        embedded = (first == mention.span() or water_head) and not can_head_contact(part, *first)
        if embedded:
            if not paired_contact_arguments(part, first[0], gap, bool(_COORDINATED_ENDS_RE.fullmatch(gap))):
                continue
        elif first == mention.span():
            # A relative subject refers back to the ligand. Keep checking the
            # rest of the gap for a second, independently introduced subject.
            gap = without_locations(gap)
            gap = re.sub(r"^,?\s+(?:which|that)\s+", " ", gap, flags=re.IGNORECASE)
            gap = _SHARED_SUBJECT_RE.sub("", gap)
            subject = _LIGAND_SUBJECT_RE.match(gap)
        else:
            subject = _LIGAND_SUBJECT_RE.match(part, mention.end())
            if subject and modifies_bond_with_water(part, first[1], mention.start()):
                continue
            # Keep a named antecedent in "water stabilizes Met769, which forms ...".
            if part[:first[0]].rstrip().endswith(",") or (water_head and re.match(r",\s+which\b", gap, re.IGNORECASE)):
                gap = gap.removeprefix(",")
        if embedded or _COORDINATED_ENDS_RE.fullmatch(gap):
            return "water" if water_takes_pair(part, first[0], second[1]) else "ligand"
        if _PARTNER_BREAK_RE.search(gap) or names_water_partner(gap):
            continue
        if is_contact_object(part, mention.start()) or (
            subject
            and (
                _ligand_subject_reaches_residue(gap, part[second[1]:])
                if first == mention.span()
                else (
                    bool(_LIGAND_PART_RE.match(part, mention.end()))
                    or (not gap.strip() and bool(_FRONTED_RESIDUE_RE.search(part[:first[0]])))
                )
            )
        ):
            if shares_object_with_water(part, *second):
                return "water"
            return "ligand"
    return None


_SECOND_WATER_OBJECT_RE = re.compile(
    r"\s+and\s+(?:(?:another|(?:accepts?|accepted|donates?|donated)\s+one)\s+)?(?:with|to|from)\s+", re.IGNORECASE,
)
# The engine measures heavy atom to heavy atom (ring centres for stacking), so these claims are about another distance
_OTHER_ATOMS_RE = re.compile(
    r"\bC\s?[αβ]|\bCa\b|\bC-?(?:alpha|beta)\b|\bcent(?:er|re|roid)s?\b|\bcent(?:er|re)-to-|\bH\s*[·•⋯…]+\s*[A-Z]|\b[NO]-?H\s*[·•⋯….]+\s*[A-Zπ]|\bproton\b|\bhydrogen\s+atom",
    re.IGNORECASE,
)
# "Asp1 (Oδ1)-His93 (Nε2)": the contact found may join other atoms of the same two residues
_NAMED_ATOM_RE = re.compile(r"\b[NOCS]\s?[γδεζη]\s?\d?\b|\b(?:O[DEGH]\d?|N[DEHZ]\d?|SG|SD)\b")
_SHORTEST_HEAVY_ATOM_HBOND = 2.4

# Most decisive first: one part of a sentence that could not be checked keeps the whole sentence from being confirmed
_VERDICT_PRIORITY = (
    "out_of_scope", "distance_mismatch", "not_checked", "unverified", "partial", "confirmed_wide_tolerance", "confirmed_kind_only", "confirmed", "context_only",
)
# Every verdict has its own counter, so the counters always add up to claims_total
_SUMMARY_FIELDS: dict[str, str] = {
    "confirmed": "claims_confirmed_with_distance",
    "confirmed_kind_only": "claims_confirmed_kind_only",
    "confirmed_wide_tolerance": "claims_confirmed_wide_tolerance",
    "distance_mismatch": "claims_mismatch",
    "partial": "claims_partial",
    "out_of_scope": "claims_out_of_scope",
    "not_checked": "claims_not_checked",
    "unverified": "claims_unverified",
    "context_only": "claims_context_only",
}

_NO_LINK_REASON = "the contact list holds no contact between the named residues (contacts inside one partner are not computed)"

_ResKey = tuple[str, int, str]


def _contact_entry(c: Any) -> dict[str, Any]:
    legs: list[float] = []
    if c.kind == "WaterBridge" and isinstance(c.via_water, dict):
        legs = [round(float(d), 2) for d in (c.via_water.get("d1"), c.via_water.get("d2")) if d is not None]
    if not legs:
        legs.append(round(float(c.distance), 2))
    return {
        "id": c.id,
        "kind": c.kind,
        "pair_label": f"{c.partner_chain}:{format_res_label(c.partner_resname, c.partner_auth_seq, c.partner_icode)} ↔ {c.receptor_chain}:{format_res_label(c.receptor_resname, c.receptor_auth_seq, c.receptor_icode)}",
        "distance": round(float(c.distance), 2),
        "leg_distances": legs,
    }


@dataclass
class _Verdict:
    verdict: str
    badge: str
    reason: str
    check: dict[str, Any] | None = None
    contacts: list[Any] = field(default_factory=list)
    scope: dict[str, Any] | None = None
    parts: list[dict[str, str]] = field(default_factory=list)  # filled for sentences whose parts have different verdicts


def _rate(n: int, of: int) -> dict[str, Any]:
    return {"n": n, "of": of, "rate": round(n / of, 4) if of else None}


def _not_checked(reason: str, contacts: list[Any] | None = None) -> _Verdict:
    return _Verdict("not_checked", "– Not checked", reason, contacts=contacts or [])


def _all_matched(allowed: list[set[int]]) -> bool:
    """Whether every claimed distance can be given a measured one of its own."""

    def _place(i: int, used: frozenset[int]) -> bool:
        return i == len(allowed) or any(_place(i + 1, used | {j}) for j in allowed[i] - used)

    return len(allowed) <= 6 and _place(0, frozenset())


class _ClaimJudge:
    """Compares claim sentences with the contacts of the loaded model. Whatever is ambiguous is not checked."""

    def __init__(
        self, grounded: dict[str, dict[str, Any]], ligand: str, ligand_pattern: re.Pattern[str],
        report: InteractionReport | None, rules: InteractionRuleSpec,
    ) -> None:
        self.grounded = grounded
        self.limits = contact_distance_limits(rules)
        self.contacts: list[Any] = list(report.contacts) if report is not None else []
        self.ligand = ligand
        self.ligand_pattern = ligand_pattern

    @staticmethod
    def _ends(c: Any) -> tuple[_ResKey, _ResKey]:
        return (
            (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode.strip()),
            (c.partner_chain, c.partner_auth_seq, c.partner_icode.strip()),
        )

    def _links(self, a: _ResKey, b: _ResKey | None) -> list[Any]:
        """Contacts between residues a and b, or between a and the ligand when b is None."""
        out = []
        for c in self.contacts:
            ends = self._ends(c)
            if b is None:
                names = (c.receptor_resname.upper(), c.partner_resname.upper())
                if (ends[0] == a and names[1] == self.ligand) or (ends[1] == a and names[0] == self.ligand):
                    out.append(c)
            elif set(ends) == {a, b}:
                out.append(c)
        return out

    def judge(self, text: str, entities: list[Entity], asides: tuple[tuple[int, int], ...], ex: Extraction) -> _Verdict:
        blockers: list[Quantity] = [*ex.unread, *ex.ranges]
        if blockers:
            return _not_checked("; ".join(f"'{q.raw}': {q.reason}" for q in blockers[:3]))
        for e in entities:
            if any(a <= e.start < b for a, b in asides) and self.grounded.get(e.key, {}).get("structure_resname") != self.grounded.get(e.key, {}).get("resname_3"):
                return _not_checked(f"cannot tell whether the loaded structure carries {e.key}")
        inherited = _stated_kinds(text)
        results = [v for a, b in split_assertions(text, ex) if (v := self._judge_part(text, a, b, entities, asides, ex, inherited)) is not None]
        if not results:
            return _Verdict("context_only", "○ Mapped in 3D", "no contact between named residues is stated")
        weakest = min(results, key=lambda v: _VERDICT_PRIORITY.index(v.verdict))
        verdicts = [v.verdict for v in results if v.verdict != "context_only"]
        if len(set(verdicts)) > 1:
            # Say so, or the sentence looks as if its weakest part were all the evidence there is
            weakest.parts = [{"verdict": v.verdict, "badge": v.badge, "reason": v.reason} for v in results if v.verdict != "context_only"]
            weakest.reason = f"mixed sentence, counted by its weakest part ({' + '.join(verdicts)}): {weakest.reason}"
            if weakest.check is None:
                weakest.check = next((v.check for v in results if v.check), None) if weakest.verdict == "confirmed_kind_only" else None
        return weakest

    def _out_of_scope(self, value: float, kinds: set[str]) -> _Verdict | None:
        """A distance longer than any contact record of the claimed kind can carry cannot be compared.

        The tolerance is added because a contact just inside the cutoff may still agree with a claim just outside it.
        The widest of the stated kinds applies; only a sentence that states no kind falls back to all enabled ones.
        """
        stated = [k for k in self.limits if k in kinds]
        kind = max(stated or self.limits, key=lambda k: self.limits[k] + _DIST_TOL[k])
        cutoff, tol = self.limits[kind], _DIST_TOL[kind]
        limit = round(cutoff + tol, 2)
        if value <= limit + 1e-9:
            return None
        per_leg = " per water leg" if kind == "WaterBridge" else ""
        return _Verdict(
            "out_of_scope",
            f"– Out of range: {value:.2f} Å > {limit:.2f} Å",
            f"the claimed {value:g} Å exceeds this run's detection limit of {limit:g} Å ({kind} cutoff {cutoff:g} Å{per_leg} + {tol:g} Å tolerance); "
            "not checked. This is a limit of the tool, not a finding about the paper",
            scope={"claimed_a": value, "limit_a": limit, "cutoff_a": cutoff, "tolerance_a": tol, "kind": kind, "kind_stated": bool(stated)},
        )

    def _judge_part(
        self, text: str, start: int, end: int, entities: list[Entity], asides: tuple[tuple[int, int], ...], ex: Extraction, inherited: list[str]
    ) -> _Verdict | None:
        part = text[start:end]
        measured = [m for m in ex.measurements if start <= m.start < end]
        here = [e for e in entities if start <= e.start < end and not any(a <= e.start < b for a, b in asides)]
        # "near Lys721" and "at the Lys721-binding site" locate the contact.
        here = [e for e in here if not is_endpoint_modifier(text, e.start, e.end)]
        residues = [e for e in here if not e.is_mutation]
        if not residues:
            return _not_checked("the distance is not tied to a named residue pair") if measured else None
        kinds = set(_stated_kinds(part) or inherited)
        if len(here) != len(residues):
            return _not_checked("the statement involves a mutant, the loaded structure may differ")
        recs = {e.key: self.grounded.get(e.key) for e in residues}
        absent = [k for k, r in recs.items() if r is None or r.get("chain") is None or r["status"] in ("mismatch_resname", "not_in_structure")]
        if absent:
            return _Verdict("unverified", "? Not in active structure", f"{', '.join(absent)} not found in the loaded structure")
        keys: list[_ResKey] = list(dict.fromkeys((r["chain"], r["auth_seq_id"], r["icode"]) for r in recs.values() if r is not None))

        mentions = ligand_mentions(part, self.ligand_pattern)
        foreign = [m[0] for m in mentions if (codes := _NAMED_LIGANDS.get(m[0].lower())) and self.ligand not in codes]
        if foreign:
            return _not_checked(f"{foreign[0]} is not the ligand of the loaded structure")
        between_residues = names_mutual_contact(part) or any(
            re.search(r"\bbetween\s?(?:the\s?)?$", text[: a.start]) and re.fullmatch(r"\s?and\s?(?:the\s?)?", text[a.end : b.start]) for a, b in zip(residues, residues[1:], strict=False)
        )
        partners = {_contact_partner(part, m, residues, start) for m in mentions} if self.ligand and not between_residues else set()
        names_ligand = "ligand" in partners or "water" in partners
        water_partner = "water" in partners and "ligand" not in partners
        if not names_ligand and len(residues) == 2:
            # The same "between X and Y" or "with X and Y" can describe
            # water when both names are residues. Keep separate predicates apart.
            left, right = residues
            gap = text[left.end:right.start]
            if _COORDINATED_ENDS_RE.fullmatch(gap) or _SECOND_WATER_OBJECT_RE.fullmatch(gap):
                water_partner = water_takes_pair(part, left.start - start, right.end - start)
        if water_partner and kinds != {"WaterBridge"}:
            return _not_checked("water is a contact partner, so the statement does not establish a direct contact between the named molecules")
        if len(keys) == 1 and not names_ligand and (kinds or measured):
            if any(keys[0] in self._ends(c) for c in self.contacts):
                return _Verdict("partial", "◐ Missing partner", "the sentence does not name both partners of the contact")
            return _not_checked("the sentence does not name both partners of the contact")
        if measured:
            if (far := self._out_of_scope(max(m.value_a for m in measured), kinds)) is not None:
                return far
            if len(keys) + names_ligand != 2:
                return _not_checked("several residue pairs are named, the distance cannot be assigned to one of them")
            # "with Val135 at 3.4 Å and Lys85": the second residue starts something new
            if not names_ligand and residues[-1].start >= measured[-1].end and re.match(r"\s*\)?\s*(?:,|and\b|or\b)", text[measured[-1].end :]):
                return _not_checked("the distance stands between two residues that it does not connect")
            return self._judge_distance(part, keys[0], None if names_ligand else keys[1], measured, kinds)
        return self._judge_contact(keys, names_ligand, kinds)

    def _judge_contact(self, keys: list[_ResKey], names_ligand: bool, kinds: set[str]) -> _Verdict | None:
        """A contact is stated without a distance: every named residue must take part in one of the stated kind."""
        if not kinds:
            return _Verdict("context_only", "○ Mapped in 3D", "no kind of interaction is stated")
        per_residue = [[c for other in ([None] if names_ligand else [k for k in keys if k != key]) for c in self._links(key, other)] for key in keys]
        flat = list({c.id: c for cs in per_residue for c in cs}.values())
        if not flat:
            return _Verdict("unverified", "? No direct contact detected", _NO_LINK_REASON)
        same_kind = [c for c in flat if c.kind in kinds]
        if kinds <= {c.kind for c in same_kind} and all(any(c.kind in kinds for c in cs) for cs in per_residue):
            if "Hydrophobic" in kinds:
                # Two residues that touch nearly always share some apolar contact, so finding one says next to nothing
                return _Verdict("partial", "◐ Hydrophobic", "a hydrophobic contact without a distance is too unspecific to be confirmed", contacts=same_kind)
            return _Verdict(
                "confirmed_kind_only", f"✓ {same_kind[0].kind} (kind only)", "this kind of contact was found between the named residues; the sentence quotes no distance", contacts=same_kind
            )
        return _Verdict("partial", f"◐ {flat[0].kind} {flat[0].distance:.2f} Å", "only part of the stated contacts was found", contacts=flat)

    def _judge_distance(self, part: str, a: _ResKey, b: _ResKey | None, measured: list[Measurement], kinds: set[str]) -> _Verdict:
        links = self._links(a, b)
        if not links:
            return _Verdict("unverified", "? No direct contact detected", _NO_LINK_REASON)
        if _OTHER_ATOMS_RE.search(part) and not kinds & {"PiStacking"}:
            return _not_checked("the paper refers to atoms other than the ones the contact is measured between", links)
        pool = [c for c in links if not kinds or c.kind in kinds]
        if not pool:
            return _Verdict("partial", f"◐ {links[0].kind} {links[0].distance:.2f} Å", "the residues are in contact, but not of the stated kind", contacts=links)

        legs = [(leg, _DIST_TOL.get(c.kind, 0.45), c, e) for c in pool for e in (_contact_entry(c),) for leg in e["leg_distances"]]
        allowed: list[set[int]] = []
        for m in measured:
            err = m.uncertainty_a or 0.0
            allowed.append({j for j, (leg, tol, _, _) in enumerate(legs) if abs(leg - m.value_a) <= tol + err + 1e-9})
        # Report the worst claimed distance against its nearest measured one
        nearest = [min(legs, key=lambda x, v=m.value_a: abs(x[0] - v)) for m in measured]  # type: ignore[misc]
        worst = max(range(len(measured)), key=lambda i: abs(nearest[i][0] - measured[i].value_a) - (measured[i].uncertainty_a or 0.0))
        m, (leg, tol, contact, entry) = measured[worst], nearest[worst]
        check = {
            "claimed_a": round(m.value_a, 2),
            "claimed_uncertainty_a": m.uncertainty_a,
            "measured_a": round(leg, 2),
            "delta_a": round(leg - m.value_a, 2),
            "tolerance_a": tol,
            "effective_tolerance_a": round(tol + (m.uncertainty_a or 0.0), 3),
            "within_tolerance": bool(allowed[worst]),
            "water_legs": entry["leg_distances"] if contact.kind == "WaterBridge" and len(entry["leg_distances"]) == 2 else None,
        }
        if _all_matched(allowed):
            if any((x.uncertainty_a or 0.0) > n[1] for x, n in zip(measured, nearest, strict=True)):
                return _Verdict(
                    "confirmed_wide_tolerance", f"≈ {contact.kind} {leg:.2f} Å (paper ± {max(x.uncertainty_a or 0.0 for x in measured):g} Å)",
                    "the claimed error is larger than the tolerance itself, so agreement proves little", check, pool,
                )
            return _Verdict("confirmed", f"✓ {contact.kind} {leg:.2f} Å", "contact found at the claimed distance", check, pool)
        if any(allowed):
            return _not_checked("the model supports only some of the claimed distances", pool)
        # From here on we would tell the reader that the paper disagrees with the model: only on an unambiguous statement
        if not kinds:
            return _not_checked("the paper does not say which atoms or which interaction the distance refers to", pool)
        if kinds <= {"HBond", "WaterBridge"} and m.value_a < _SHORTEST_HEAVY_ATOM_HBOND:
            return _not_checked("probably measured from the hydrogen atom, the model is measured between heavy atoms", pool)
        if _NAMED_ATOM_RE.search(part):
            return _not_checked("the paper names the atoms, the contact found may join other atoms of the same residues", pool)
        if m.value_a > self.limits.get(contact.kind, 0.0) + tol + 1e-9:
            # "a hydrogen bond or π stacking at 5.2 Å" with only the hydrogen bond in the model: that one never was the 5.2 Å
            return _not_checked(f"{m.value_a:g} Å is out of range for the {contact.kind} contact that was found, and no other stated kind was found", pool)
        if self._copy_agrees(a, b, m, kinds):
            return _not_checked("another copy of the residue pair in the structure agrees with the paper", pool)
        return _Verdict("distance_mismatch", f"≠ Dist {leg:.2f} Å (paper {m.value_a:.2f} Å)", "the model shows this contact at another distance", check, pool)

    def _copy_agrees(self, a: _ResKey, b: _ResKey | None, m: Measurement, kinds: set[str]) -> bool:
        seqs = {a[1:], b[1:]} if b is not None else {a[1:]}
        for c in self.contacts:
            if kinds and c.kind not in kinds:
                continue
            ends = self._ends(c)
            if b is None:
                names = (c.receptor_resname.upper(), c.partner_resname.upper())
                if self.ligand not in names:
                    continue
                non_ligand_seqs = {end[1:] for end, name in zip(ends, names, strict=True) if name != self.ligand}
                matched = a[1:] in non_ligand_seqs
            else:
                matched = seqs <= {e[1:] for e in ends}
            if matched:
                tol = _DIST_TOL.get(c.kind, 0.45) + (m.uncertainty_a or 0.0)
                if any(abs(leg - m.value_a) <= tol for leg in _contact_entry(c)["leg_distances"]):
                    return True
        return False


def ground_paper_on_complex(
    *,
    pages: list[str],
    title: str,
    source_kind: str,
    extraction_status: str,
    extraction_notice: str | None = None,
    filename: str | None = None,
    paper_id: str | None = None,
    citation: str | None = None,
    doi: str | None = None,
    cpx: CanonicalComplex | None = None,
    report: InteractionReport | None = None,
    rules: InteractionRuleSpec | None = None,
    numbering: str = "auth",
    cache_dir: Path | None = None,
    method_gaps: dict[int, tuple[int, ...]] | None = None,
) -> dict[str, Any]:
    """Extract PDB IDs, residues, mutations, and claimed contacts from paper pages and ground on active 3D complex."""
    bundled_pdbs, cached_pdbs = _available_local_pdbs(cache_dir)
    active_stem = cpx.source_path.stem.upper() if cpx is not None else ""
    ligand = (report.partner_resname or "").upper() if report is not None and cpx is not None and cpx.partner_kind == "ligand" else ""
    code = rf"|(?-i:{re.escape(ligand)})" if ligand else ""
    ligand_pattern = re.compile(rf"\b(?:{_GENERIC_LIGAND}|{'|'.join(_NAMED_LIGANDS)}{code})\b", re.IGNORECASE)

    # Build dynamic non-standard CCD residue regex from loaded complex (e.g. CCS13, DAL1, MLE2, MVA4, BMT5, AQ4)
    nonstd_names: set[str] = set()
    if cpx is not None:
        for ch in cpx.chains:
            nonstd_names.update(r.upper() for r in ch.nonstandard_residues if len(r) >= 3)
            for lg in ch.ligands:
                if len(lg["resname"]) >= 3:
                    nonstd_names.add(lg["resname"].upper())
    nonstd_re = (
        re.compile(rf"(?<![A-Za-z0-9])({'|'.join(sorted(nonstd_names, key=len, reverse=True))})[\s\-]?(\d{{1,4}})?(?![A-Za-z0-9])")
        if nonstd_names
        else None
    )

    # Index active complex residues for fast O(1) grounding
    auth_index: dict[tuple[str, int, str], list[Any]] = {}
    auth_by_seq: dict[int, list[Any]] = {}
    label_index: dict[tuple[str, int], list[Any]] = {}
    if cpx is not None:
        for r in cpx.residues:
            auth_index.setdefault((r.resname.upper(), r.auth_seq_id, r.icode.strip()), []).append(r)
            auth_by_seq.setdefault(r.auth_seq_id, []).append(r)
            label_index.setdefault((r.resname.upper(), r.label_seq_id), []).append(r)

    # Index active contacts & interface residues by (chain, auth_seq, icode)
    contacts_by_res: dict[tuple[str, int, str], list[Any]] = {}
    iface_by_res: dict[tuple[str, int, str], dict[str, Any]] = {}
    if report is not None:
        for c in report.contacts:
            for rk in (
                (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode.strip()),
                (c.partner_chain, c.partner_auth_seq, c.partner_icode.strip()),
            ):
                contacts_by_res.setdefault(rk, []).append(c)
        for r_d in [*report.interface_receptor_residues, *report.interface_partner_residues]:
            iface_by_res[(str(r_d["chain"]), int(r_d["auth_seq_id"]), str(r_d.get("icode", "")).strip())] = r_d

    # 1. Extract PDB IDs across pages
    pdb_hits: dict[str, dict[str, Any]] = {}
    for p_num, p_txt in enumerate(pages, start=1):
        for m in _PDB_CAND_RE.finditer(p_txt):
            code = m.group(1).upper()
            if code in _PDB_NOISE_BLOCKLIST or _PDB_UNIT_RE.match(code):
                continue
            if not any(ch.isalpha() for ch in code):
                continue
            ctx = p_txt[max(0, m.start() - 65) : min(len(p_txt), m.end() + 65)]
            is_hi = bool(_PDB_CTX_RE.search(ctx)) or code in bundled_pdbs or code == active_stem
            if not is_hi:
                continue
            rec = pdb_hits.setdefault(
                code,
                {
                    "pdb_id": code,
                    "mentions": 0,
                    "high_confidence": True,
                    "pages": [],
                    "context_snippet": " ".join(ctx.split())[:110],
                    "is_bundled": code in bundled_pdbs,
                    "is_cached": code in cached_pdbs,
                    "is_active": code == active_stem,
                },
            )
            rec["mentions"] += 1
            if p_num not in rec["pages"]:
                rec["pages"].append(p_num)

    # 2. Extract residue & mutation mentions + candidate claim sentences
    res_mentions: dict[str, dict[str, Any]] = {}
    raw_claims: list[_RawClaim] = []

    def _register_res(
        key: str,
        raw_text: str,
        resname_3: str | None,
        seq_num: int,
        chain_hint: str | None,
        icode_hint: str,
        is_mut: bool,
        mut_to: str | None,
        page_num: int,
    ) -> None:
        rec = res_mentions.setdefault(
            key,
            {
                "key": key,
                "raw_text": raw_text,
                "resname_3": resname_3,
                "seq_num": seq_num,
                "chain_hint": chain_hint,
                "icode_hint": icode_hint,
                "is_mutation": is_mut,
                "mut_to_aa1": mut_to,
                "mention_count": 0,
                "pages": [],
            },
        )
        rec["mention_count"] += 1
        if page_num not in rec["pages"]:
            rec["pages"].append(page_num)

    def _find_mentions(text: str) -> list[_Mention]:
        found: list[_Mention] = []

        def _add(m: re.Match[str], **kw: Any) -> None:
            if not _NUMBER_GOES_ON_RE.match(text, m.end()) and not any(m.start() < f.end and f.start < m.end() for f in found):
                found.append(_Mention(start=m.start(), end=m.end(), raw=m.group(0), **kw))

        for m in _RES3_RE.finditer(validation_mention_text(text)):
            ch_h, aa3_raw, seq_s, trail = m.groups()
            aa3 = aa3_raw.upper()
            seq = int(seq_s)
            ic = ""
            if trail:
                if cpx is not None and (aa3, seq, trail.upper()) in auth_index:
                    ic = trail.upper()
                elif not ch_h and cpx is not None and any(c.auth_asym_id == trail.upper() for c in cpx.chains):
                    ch_h = trail.upper()
                else:
                    ic = trail.upper()
            key = f"{ch_h}:{aa3.capitalize()}{seq}{ic}" if ch_h else f"{aa3.capitalize()}{seq}{ic}"
            _add(m, key=key, resname_3=aa3, seq=seq, chain_hint=ch_h, icode=ic)
        for m in _MUT1_RE.finditer(text):
            aa1_wt, seq_s, aa1_mut = m.groups()
            _add(m, key=f"{aa1_wt}{int(seq_s)}{aa1_mut}", resname_3=AA_1_TO_3[aa1_wt], seq=int(seq_s), mut_to=aa1_mut)
        if nonstd_re is not None:
            for m in nonstd_re.finditer(text):
                cc_code, seq_s = m.groups()
                if seq_s:
                    _add(m, key=f"{cc_code}{int(seq_s)}", resname_3=cc_code, seq=int(seq_s))
        return sorted(found, key=lambda f: f.start)

    # Scan full page text first so short figure labels & table cells (e.g. 'Met769', 'A:Thr766', 'H:Tyr100A') are never skipped
    for p_num, p_txt in enumerate(pages, start=1):
        for f in _find_mentions(p_txt):
            _register_res(f.key, f.raw, f.resname_3, f.seq, f.chain_hint, f.icode, f.mut_to is not None, f.mut_to, p_num)

    excluded_sentences: list[dict[str, Any]] = []

    def _read_statement(st: Sentence, *, allow_split: bool = True) -> None:
        mentions = _find_mentions(st.text)
        if not mentions:
            return
        entities = [Entity(f.start, f.end, f.key, f.mut_to is not None) for f in mentions]
        if method_gaps and st.page in method_gaps:
            split_methods = frozenset(
                token for pos in method_gaps[st.page]
                if st.start < pos < st.end and (token := method_at_gap(pages[st.page - 1], pos))
            )
            cls = classify_sentence(st, entities, ligand_pattern, split_methods=split_methods)
        else:
            cls = classify_sentence(st, entities, ligand_pattern)
        if allow_split and cls.kind == "negation" and (parts := split_negated_clauses(st, entities, ligand_pattern, _NAMED_LIGANDS)):
            # Re-read each clause so card text, residue spans and quantities all use the same local offsets.
            for part in parts:
                _read_statement(part, allow_split=False)
            return
        shown = st.text[:MAX_SHOWN_CHARS]
        if cls.kind == "definition":
            excluded_sentences.append({"page": st.page, "section": st.section, "sentence": shown, "class_evidence": list(cls.evidence)})
            return
        context_text = mask_adjacent_water_absence(st.text)
        cues = _stated_kinds(st.text) or [k for k, pat in _CONTEXT_CUES if pat.search(context_text)]
        if not (cues or has_length_sign(st.text) or mentions_contact(st.text) or len(mentions) >= 2):
            return
        ex = extract_quantities(st.text, entities, active_stem, cls.asides) if cls.kind == "claim" else Extraction()
        raw_claims.append(
            _RawClaim(
                entities=entities,
                full_text=st.text,
                asides=cls.asides,
                extraction=ex,
                stated=bool(_stated_kinds(st.text) or has_length_sign(st.text)),
                card={
                    "page": st.page,
                    "section": st.section,
                    "sentence": shown,
                    "sentence_class": cls.kind,
                    "class_evidence": list(cls.evidence),
                    "claimed_kinds": cues,
                    "claimed_distances": [m.value_a for m in ex.measurements],
                    "claimed_uncertainties": [m.uncertainty_a for m in ex.measurements],
                    "unread_quantities": [f"{q.raw}: {q.reason}" for q in [*ex.unread, *ex.ranges]],
                    "extraction_warnings": ex.warnings,
                    "inline_spans": [{"start": f.start, "end": f.end, "raw": f.raw, "residue_key": f.key} for f in mentions if f.end <= len(shown)],
                    "residue_keys": list(dict.fromkeys(f.key for f in mentions)),
                },
            )
        )

    for sentence in segment_pages(pages):
        _read_statement(sentence)

    # 3. Consensus Precursor/Signal-Peptide Offset Detection (e.g. EGFR T790M/L858R -> 1M17 Thr766/Leu834 Δ=-24!)
    # Vote strictly by unique (chain, delta) -> set of distinct paper residue keys so duplicated homodimer chains
    # NEVER turn 1 residue mention into 2 fake consensus votes!
    chain_delta_mentions: dict[tuple[str, int], set[str]] = {}
    if cpx is not None:
        for key, rec in res_mentions.items():
            aa3 = rec["resname_3"]
            seq = rec["seq_num"]
            ic = rec["icode_hint"]
            ch_h = rec["chain_hint"]
            if not aa3 or (aa3, seq, ic) in auth_index or (aa3, seq) in label_index:
                continue
            for r in cpx.residues:
                if r.resname.upper() == aa3 and r.is_polymer:
                    if ch_h and r.chain_auth != ch_h:
                        continue
                    d = r.auth_seq_id - seq
                    if 0 < abs(d) <= 60:
                        chain_delta_mentions.setdefault((r.chain_auth, d), set()).add(key)

    detected_offset: dict[str, Any] | None = None
    if chain_delta_mentions:
        best_pair, matched_keys = max(
            chain_delta_mentions.items(),
            key=lambda kv: (len(kv[1]), kv[0][0] in {cpx.default_receptor_chain, cpx.default_partner_chain} if cpx else False, -abs(kv[0][1])),
        )
        best_chain, best_delta = best_pair
        if len(matched_keys) >= 2:
            detected_offset = {
                "delta": best_delta,
                "chain": best_chain,
                "matched_count": len(matched_keys),
                "note": f"Auto-aligned numbering offset Δ={best_delta:+d} on chain {best_chain} across {len(matched_keys)} paper residues",
            }

    def _pick_best_residue(cands: list[Any], chain_hint: str | None) -> Any | None:
        if chain_hint:
            for r in cands:
                if r.chain_auth == chain_hint:
                    return r
            # Respect explicit chain qualification: do not silently pick a different chain when user/paper specified one!
            return None
        # Prefer residues with active contacts or in interface
        def _score(r: Any) -> tuple[int, int, int]:
            rk = (r.chain_auth, r.auth_seq_id, r.icode.strip())
            has_c = 1 if rk in contacts_by_res else 0
            in_if = 1 if rk in iface_by_res else 0
            pref_ch = 1 if (cpx and r.chain_auth in {cpx.default_receptor_chain, cpx.default_partner_chain}) else 0
            return (has_c, in_if, pref_ch)

        return sorted(cands, key=_score, reverse=True)[0]

    # 4. Ground every extracted residue onto CanonicalComplex + InteractionReport
    grounded_by_key: dict[str, dict[str, Any]] = {}
    for key, rec in res_mentions.items():
        aa3 = rec["resname_3"]
        seq = rec["seq_num"]
        ic = rec["icode_hint"]
        ch_h = rec["chain_hint"]
        matched_r: Any = None
        offset_used: int | None = None

        if cpx is not None and aa3:
            cands = auth_index.get((aa3, seq, ic)) or (auth_index.get((aa3, seq, "")) if not ic else None)
            if cands:
                matched_r = _pick_best_residue(cands, ch_h)
            elif not ic and (aa3, seq) in label_index:
                matched_r = _pick_best_residue(label_index[(aa3, seq)], ch_h)
            if matched_r is None and detected_offset is not None:
                shifted = seq + int(detected_offset["delta"])
                scands = auth_index.get((aa3, shifted, ""))
                if scands:
                    eff_chain = ch_h or detected_offset.get("chain")
                    matched_r = _pick_best_residue(scands, eff_chain)
                    if matched_r is not None:
                        offset_used = int(detected_offset["delta"])

        if matched_r is not None:
            rk = (matched_r.chain_auth, matched_r.auth_seq_id, matched_r.icode.strip())
            c_list = contacts_by_res.get(rk, [])
            if_d = iface_by_res.get(rk)
            contact_cards = []
            for c in c_list[:6]:
                if c.kind == "WaterBridge" and c.via_water:
                    badge = f"H₂O {c.via_water.get('d1', c.distance):.2f}/{c.via_water.get('d2', c.distance):.2f} Å"
                else:
                    badge = f"{c.kind} {c.distance:.2f} Å"
                contact_cards.append(
                    {
                        "id": c.id,
                        "kind": c.kind,
                        "partner_label": format_res_label(c.partner_resname, c.partner_auth_seq, c.partner_icode),
                        "partner_atom": c.partner_atom,
                        "receptor_label": format_res_label(c.receptor_resname, c.receptor_auth_seq, c.receptor_icode),
                        "receptor_atom": c.receptor_atom,
                        "distance": round(c.distance, 2),
                        "badge": badge,
                    }
                )
            if contact_cards:
                status = "verified_contact"
            elif if_d is not None:
                status = "in_interface"
            else:
                status = "matched_non_interface"
            note = None
            if rec["is_mutation"] and contact_cards:
                note = f"WT {matched_r.chain_auth}:{format_res_label(matched_r.resname, matched_r.auth_seq_id)} forms {contact_cards[0]['badge']}"
            elif offset_used is not None:
                note = f"Mapped via consensus offset Δ{offset_used:+d} → {matched_r.chain_auth}:{format_res_label(matched_r.resname, matched_r.auth_seq_id)}"
            grounded_by_key[key] = {
                **{k: v for k, v in rec.items() if k not in ("chain_hint", "icode_hint")},
                "status": status,
                "chain": matched_r.chain_auth,
                "auth_seq_id": matched_r.auth_seq_id,
                "icode": matched_r.icode.strip(),
                "structure_resname": matched_r.resname,
                "offset_delta": offset_used,
                "coord": matched_r.centroid,
                "buried_sasa_a2": round(float(if_d["buried_sasa_a2"]), 1) if if_d and if_d.get("buried_sasa_a2") is not None else None,
                "min_distance": round(float(if_d["min_distance"]), 2) if if_d and if_d.get("min_distance") is not None else None,
                "contacts": contact_cards,
                "note": note,
            }
        elif cpx is not None and seq in auth_by_seq:
            other = auth_by_seq[seq][0]
            grounded_by_key[key] = {
                **{k: v for k, v in rec.items() if k not in ("chain_hint", "icode_hint")},
                "status": "mismatch_resname",
                "chain": other.chain_auth,
                "auth_seq_id": other.auth_seq_id,
                "icode": other.icode.strip(),
                "structure_resname": other.resname,
                "offset_delta": None,
                "coord": other.centroid,
                "buried_sasa_a2": None,
                "min_distance": None,
                "contacts": [],
                "note": f"Paper cites {key}, loaded structure has {other.chain_auth}:{format_res_label(other.resname, other.auth_seq_id)}",
            }
        else:
            grounded_by_key[key] = {
                **{k: v for k, v in rec.items() if k not in ("chain_hint", "icode_hint")},
                "status": "not_in_structure",
                "chain": None,
                "auth_seq_id": None,
                "icode": "",
                "structure_resname": None,
                "offset_delta": None,
                "coord": None,
                "buried_sasa_a2": None,
                "min_distance": None,
                "contacts": [],
                "note": None,
            }

    # 5. Compare every claim sentence with the live contacts
    judge = _ClaimJudge(grounded_by_key, ligand, ligand_pattern, report, rules or InteractionRuleSpec())
    verified_claims: list[dict[str, Any]] = []
    for idx, rc in enumerate(raw_claims[:MAX_CLAIMS], start=1):
        kind = rc.card["sentence_class"]
        if kind == "claim":
            v = judge.judge(rc.full_text, rc.entities, rc.asides, rc.extraction)
            if v.contacts and re.search(r"\b(?:only|solely|exclusively|strictly)\s+with\b", rc.full_text, re.IGNORECASE):
                rc.card["exclusivity_unchecked"] = True
                v.reason += ". The check covers the named contact and does not assess exclusivity."
        elif kind == "negation":
            v = _Verdict("not_checked", "– Negated statement", f"the sentence contains a negation ({rc.card['class_evidence'][0]})")
        elif rc.stated:
            v = _not_checked(f"not read as a measured claim ({rc.card['class_evidence'][0]})")
        elif any(grounded_by_key[k].get("chain") for k in rc.card["residue_keys"] if k in grounded_by_key):
            v = _Verdict("context_only", "○ Mapped in 3D", "no contact or distance is stated")
        else:
            v = _Verdict("unverified", "? Not in active structure", "none of the named residues was found in the loaded structure")
        verified_claims.append(
            {
                "id": f"claim_{idx}",
                **rc.card,
                "verdict": v.verdict,
                "verdict_badge": v.badge,
                "verdict_reason": v.reason,
                "distance_check": v.check,
                "scope_check": v.scope,
                "mixed_parts": v.parts,
                "matched_contacts": [_contact_entry(c) for c in v.contacts[:6]],
            }
        )

    status_rank = {"verified_contact": 0, "in_interface": 1, "matched_non_interface": 2, "mismatch_resname": 3, "not_in_structure": 4}
    sorted_residues = sorted(
        grounded_by_key.values(),
        key=lambda r: (status_rank.get(r["status"], 9), -r["mention_count"], r["seq_num"]),
    )
    verdict_rank = {
        "confirmed": 0, "distance_mismatch": 1, "confirmed_kind_only": 2, "confirmed_wide_tolerance": 3, "partial": 4, "out_of_scope": 5, "not_checked": 6, "context_only": 7, "unverified": 8,
    }
    verified_claims.sort(key=lambda c: (verdict_rank.get(c["verdict"], 9), c["page"]))

    words = sum(len(p.split()) for p in pages)
    claim_counts = dict.fromkeys(_SUMMARY_FIELDS.values(), 0)
    for card in verified_claims:
        claim_counts[_SUMMARY_FIELDS[card["verdict"]]] += 1
    with_distance, kind_only = claim_counts["claims_confirmed_with_distance"], claim_counts["claims_confirmed_kind_only"]
    summary = {
        "total_residues": len(sorted_residues),
        "verified_contact": sum(1 for r in sorted_residues if r["status"] == "verified_contact"),
        "in_interface": sum(1 for r in sorted_residues if r["status"] == "in_interface"),
        "matched_non_interface": sum(1 for r in sorted_residues if r["status"] == "matched_non_interface"),
        "mismatch_resname": sum(1 for r in sorted_residues if r["status"] == "mismatch_resname"),
        "not_in_structure": sum(1 for r in sorted_residues if r["status"] == "not_in_structure"),
        "claims_total": len(verified_claims),
        **claim_counts,
        "confirmed_rate": _rate(with_distance, len(verified_claims)),  # headline: a distance was there to compare
        "confirmed_rate_including_kind_only": _rate(with_distance + kind_only, len(verified_claims)),
        "claims_beyond_limit": max(0, len(raw_claims) - MAX_CLAIMS),
        "definition_sentences_excluded": len(excluded_sentences),
    }

    return {
        "source_kind": source_kind,
        "paper_id": paper_id,
        "title": unicodedata.normalize("NFKC", title)[:180],
        "citation": citation,
        "doi": doi,
        "filename": filename,
        "extraction_status": extraction_status,
        "extraction_notice": extraction_notice,
        "page_count": len(pages),
        "word_count": words,
        "active_structure_name": cpx.source_path.name if cpx is not None else None,
        "active_numbering": numbering,
        "detected_offset": detected_offset,
        "pdb_ids": sorted(pdb_hits.values(), key=lambda x: (-int(x["is_active"]), -int(x["is_bundled"]), -x["mentions"], x["pdb_id"])),
        "summary": summary,
        "residues": sorted_residues[:60],
        "claims": verified_claims,
        "excluded_sentences": excluded_sentences[:20],
    }


# ==============================================================================
# 3. FIVE CURATED CLASSIC STRUCTURAL BIOLOGY PAPER DIGESTS (CC0 BENCHMARKS)
# ==============================================================================

CURATED_CLASSIC_PAPERS: list[dict[str, Any]] = [
    {
        "paper_id": "1M17",
        "pdb_id": "1M17",
        "default_template": "T2_pocket_2d_split",
        "title": "Structure of the Epidermal Growth Factor Receptor Kinase Domain Alone and in Complex with Erlotinib (OSI-774)",
        "citation": "Stamos, Sliwkowski & Eigenbrot · J. Biol. Chem. 277, 46265–46272 (2002)",
        "doi": "10.1074/jbc.M207135200",
        "tag": "Kinase · Drug",
        "pages": [
            (
                "Crystal structure PDB 1M17 reveals erlotinib (AQ4) bound in the ATP cleft of the EGFR kinase domain. "
                "The quinazoline N1 nitrogen accepts a direct hinge hydrogen bond from the backbone amide of Met769 at 2.70 Å. "
                "A conserved bridging water molecule mediates a water bridge between the quinazoline ring and gatekeeper Thr766 (2.78 Å). "
                "The aniline ring packs into the hydrophobic back pocket bordered by Leu694, Ala719, Lys721, Leu764, and Leu768. "
                "Clinically important resistance mutations T790M (gatekeeper) and L858R (activation loop, near DFG Asp831) map directly onto the mature EGFR kinase fold."
            )
        ],
    },
    {
        "paper_id": "6M0J",
        "pdb_id": "6M0J",
        "default_template": "T1_overview_inset",
        "title": "Structure of the SARS-CoV-2 Spike Receptor-Binding Domain Bound to the ACE2 Receptor",
        "citation": "Lan et al. · Nature 581, 215–220 (2020)",
        "doi": "10.1038/s41586-020-2180-5",
        "tag": "PPI · Nature",
        "pages": [
            (
                "In the crystal structure PDB 6M0J of SARS-CoV-2 RBD bound to human ACE2, Lys417 of RBD forms a unique salt bridge with Asp30 of ACE2 at 2.90 Å (disrupted by K417N). "
                "Tyr449 engages Asp38 and Gln42 via hydrophilic hydrogen bond contacts (2.70 Å), while Asn487 forms hydrogen bonds with Gln24 and Tyr83. "
                "Gly502 and Gly496 establish backbone hydrogen bonds with ACE2 Lys353, and Thr500 hydrogen bonds with Tyr41. "
                "Phe486 inserts into a hydrophobic pocket lined by Met82 and Leu79; key variant mutations N501Y and E484K sit at the receptor-binding motif."
            )
        ],
    },
    {
        "paper_id": "5O45",
        "pdb_id": "5O45",
        "default_template": "T6_cyclic_modification",
        "title": "Macrocyclic Peptide Inhibitors of the PD-1/PD-L1 Immune Checkpoint",
        "citation": "Magiera-Mularz et al. · Angew. Chem. Int. Ed. 56, 13732–13735 (2017)",
        "doi": "10.1002/anie.201707707",
        "tag": "Cyclic Peptide",
        "pages": [
            (
                "Crystal structure PDB 5O45 captures macrocyclic peptide-57 bound to human PD-L1. "
                "The macrocycle closes via a covalent thioether bridge between Phe1 and CCS13 (1.32 Å). "
                "Phe1 makes aromatic π–π stacking with PD-L1 Tyr56, while Leu12 and CCS13 form hydrogen bonds with Glu58 and Asn63. "
                "Ordered water molecules form water bridges connecting Trp10 to Arg113 and CCS13 to Val76, while Trp10 and MEA7 pack against Tyr123 and Met115 via hydrophobic and CH–π contacts."
            )
        ],
    },
    {
        "paper_id": "1CWA",
        "pdb_id": "1CWA",
        "default_template": "T6_cyclic_modification",
        "title": "X-Ray Structure of Monomeric Cyclophilin A–Cyclosporin A Complex",
        "citation": "Mikol et al. · J. Mol. Biol. 234, 1119–1130 (1993)",
        "doi": "10.1006/jmbi.1993.1664",
        "tag": "N-Me Macrocycle",
        "pages": [
            (
                "In PDB 1CWA, the oral macrocyclic peptide cyclosporin A forms a head-to-tail covalent lactam closure between DAL1 and Ala11 and carries 7 N-methylated amides. "
                "MLE3 forms direct hydrogen bonds with cyclophilin A Arg55 (2.77 Å), MLE2 hydrogen bonds with Trp121 (2.90 Å), ABA6 and MVA4 contact Asn102, and BMT5 interacts with Gln63. "
                "Hydrophobic and CH–π contacts with Phe60 and Phe113 anchor the macrocycle, while ordered waters bridge BMT5 to His54 and ABA6 to Thr73."
            )
        ],
    },
    {
        "paper_id": "7C8V",
        "pdb_id": "7C8V",
        "default_template": "T1_overview_inset",
        "title": "Potent Synthetic Nanobody (Sybody SR4) Neutralizing SARS-CoV-2 Spike RBD",
        "citation": "Li et al. · Nature Communications 12, 4635 (2021)",
        "doi": "10.1038/s41467-021-24905-z",
        "tag": "Nanobody · VHH",
        "pages": [
            (
                "Crystal structure PDB 7C8V shows synthetic nanobody SR4 recognizing the ACE2-binding face of SARS-CoV-2 RBD. "
                "CDR loop residue Arg59 forms a hydrogen bond with RBD Asn501 (2.91 Å), while Ser31 and Asn33 hydrogen bond with Gln493 and Tyr453. "
                "His54 forms aromatic π–π stacking with Tyr489 and Phe456, and Trp32 forms a water bridge to RBD Glu484."
            )
        ],
    },
]


def get_curated_paper(paper_id: str) -> dict[str, Any]:
    key = paper_id.strip().upper()
    for p in CURATED_CLASSIC_PAPERS:
        if p["paper_id"] == key:
            return p
    raise KeyError(f"Unknown curated paper ID '{paper_id}'. Available: {[p['paper_id'] for p in CURATED_CLASSIC_PAPERS]}")


def list_curated_papers_meta(active_stem: str = "", cache_dir: Path | None = None) -> list[dict[str, Any]]:
    bundled, cached = _available_local_pdbs(cache_dir)
    out = []
    for p in CURATED_CLASSIC_PAPERS:
        pid = p["pdb_id"]
        out.append(
            {
                "paper_id": p["paper_id"],
                "pdb_id": pid,
                "default_template": p["default_template"],
                "title": p["title"],
                "citation": p["citation"],
                "doi": p["doi"],
                "tag": p["tag"],
                "is_local": (pid in bundled) or (pid in cached),
                "is_active": pid == active_stem.upper(),
            }
        )
    return out
