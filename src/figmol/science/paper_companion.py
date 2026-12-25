"""Paper PDF <-> 3D Structure Companion: pure-Python PDF text/CMap extractor, structural entity & claim
extractor, consensus numbering-offset detector, live 3D fact-checking, and curated classic paper digests.

Zero third-party PDF or GPL dependencies — uses strictly Python stdlib (zlib, re, base64, unicodedata).
Uploaded PDFs are processed strictly in memory and never persisted to disk.
"""

from __future__ import annotations

import base64
import re
import unicodedata
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from figmol.science.interactions import InteractionReport, format_res_label
from figmol.science.structure import CanonicalComplex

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
    """Reconstruct natural reading order for both single-column and 2-column academic journal PDFs.

    Each span is `(x, y, font_size, text)` in PDF user space (y increases upward).
    Detects a genuine central column gutter when substantial text sits cleanly on both left and right halves
    and reads: Top Full-Width Banner -> Left Column (top-to-bottom) -> Right Column (top-to-bottom) -> Bottom Footer.
    """
    non_empty = [(x, y, fs, s.strip()) for x, y, fs, s in spans if s.strip()]
    if not non_empty:
        return ""

    def _assemble_lines(items: list[tuple[float, float, float, str]]) -> str:
        if not items:
            return ""
        # Group into visual lines by Y-proximity (tolerance ~0.45 * median font size), sorted top-to-bottom then left-to-right
        ordered = sorted(items, key=lambda t: (-t[1], t[0]))
        lines: list[list[tuple[float, float, float, str]]] = []
        for sp in ordered:
            tol = max(2.5, 0.45 * sp[2])
            if lines and abs(lines[-1][0][1] - sp[1]) <= tol:
                lines[-1].append(sp)
            else:
                lines.append([sp])
        out_lines: list[str] = []
        prev_y: float | None = None
        for ln in lines:
            ln.sort(key=lambda t: t[0])
            line_y = ln[0][1]
            line_fs = max(6.0, ln[0][2])
            if prev_y is not None and (prev_y - line_y) > 1.85 * line_fs:
                out_lines.append("")
            out_lines.append(" ".join(t[3] for t in ln))
            prev_y = line_y
        return "\n".join(out_lines)

    # Check whether spans carry genuine 2D positioning (at least 6 spans spanning >200 pt horizontally)
    xs = [t[0] for t in non_empty]
    min_x, max_x = min(xs), max(xs)
    x_span = max_x - min_x
    if len(non_empty) < 6 or x_span < 180.0:
        return _assemble_lines(non_empty)

    # Reject tabular/multi-column-figure layouts with >= 3 distinct stable X-start columns (keep tables row-major!)
    x_clusters: list[list[float]] = []
    for xv in sorted(xs):
        placed_c = False
        for cl in x_clusters:
            if abs(cl[0] - xv) <= 22.0:
                cl.append(xv)
                placed_c = True
                break
        if not placed_c:
            x_clusters.append([xv])
    major_x_clusters = [cl for cl in x_clusters if len(cl) >= 2]
    if len(major_x_clusters) >= 3:
        return _assemble_lines(non_empty)

    # Detect genuine 2-column prose: two dominant column-start clusters on left (<45%) and right (>48%) of page width
    mid_x = min_x + 0.48 * x_span
    left_starts = [t for t in non_empty if t[0] < min_x + 0.42 * x_span]
    right_starts = [t for t in non_empty if t[0] >= mid_x]
    if len(left_starts) < 3 or len(right_starts) < 3:
        return _assemble_lines(non_empty)

    # Require average words/span >= 3 in BOTH halves so short figure callouts / numeric table cells never trigger column split
    right_words = sum(len(t[3].split()) for t in right_starts)
    left_words = sum(len(t[3].split()) for t in left_starts)
    if right_words < 9 or left_words < 9 or (right_words / len(right_starts)) < 2.2 or (left_words / len(left_starts)) < 2.2:
        return _assemble_lines(non_empty)

    # Estimate right-column left margin (20th percentile of right_starts X)
    r_xs = sorted(t[0] for t in right_starts)
    right_col_x = r_xs[max(0, len(r_xs) // 5)]
    gutter_x = 0.5 * ((min_x + 0.42 * x_span) + right_col_x)
    ly_min, ly_max = min(t[1] for t in left_starts), max(t[1] for t in left_starts)
    ry_min, ry_max = min(t[1] for t in right_starts), max(t[1] for t in right_starts)
    y_overlap = min(ly_max, ry_max) - max(ly_min, ry_min)
    if y_overlap < 24.0:
        return _assemble_lines(non_empty)

    # Use outermost column Y bounds (never kick uneven left/right continuation lines into bottom footer!)
    # Only promote spans clearly above the right column AND larger font (title/header) as top banner.
    top_banner = [t for t in non_empty if t[1] > ry_max + 18.0 and (t[2] >= 11.5 or t[1] > max(ly_max, ry_max) - 4.0)]
    top_set = {id(t) for t in top_banner}
    body = [t for t in non_empty if id(t) not in top_set]
    left_col = [t for t in body if t[0] < gutter_x]
    right_col = [t for t in body if t[0] >= gutter_x]

    parts = [
        _assemble_lines(top_banner),
        _assemble_lines(left_col),
        _assemble_lines(right_col),
    ]
    return "\n\n".join(p for p in parts if p.strip())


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


def _extract_text_from_content_stream(
    stream: bytes,
    font_cmaps: dict[str, tuple[dict[bytes, str], dict[int, str]]],
    fallback_cmap: dict[bytes, str],
    *,
    xobject_map: dict[str, int] | None = None,
    form_registry: dict[int, tuple[bytes, bytes, tuple[float, float, float, float, float, float], dict[str, tuple[dict[bytes, str], dict[int, str]]], dict[str, int]]] | None = None,
    budget: list[int] | None = None,
) -> str:
    """Coordinate-aware PDF content stream extractor with full 6-param CTM, nested Form XObject (`Do`) expansion & 2-column reordering."""
    spans: list[tuple[float, float, float, str]] = []
    positioned_count = 0
    unpositioned_count = 0
    seq_y = 10000.0
    expansions = [0]
    eff_budget = budget if budget is not None else [MAX_TOTAL_DECOMPRESSED]

    def _flush_buf(
        buf: list[str],
        bx: float,
        by: float,
        has_pos: bool,
        ctm: tuple[float, float, float, float, float, float],
        fs: float,
    ) -> None:
        nonlocal seq_y, positioned_count, unpositioned_count
        if buf:
            txt = "".join(buf)
            if txt.strip():
                a_c, b_c, c_c, d_c, e_c, f_c = ctm
                if has_pos:
                    ux = a_c * bx + c_c * by + e_c
                    uy = b_c * bx + d_c * by + f_c
                    positioned_count += 1
                else:
                    ux, uy = 0.0, seq_y
                    seq_y -= max(10.0, fs * 1.2)
                    unpositioned_count += 1
                spans.append((ux, uy, fs, txt))
            buf.clear()

    def _walk_stream(
        cur_stream: bytes,
        cur_fonts: dict[str, tuple[dict[bytes, str], dict[int, str]]],
        cur_xobjs: dict[str, int],
        init_ctm: tuple[float, float, float, float, float, float],
        active_forms: frozenset[int],
        depth: int,
    ) -> None:
        cur_font = ""
        cur_size = 10.0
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

        bt_blocks, trailing_gfx = _split_stream_bt_blocks(cur_stream)
        for gfx_before, bt_blk in bt_blocks:
            if gfx_before:
                _apply_gfx(gfx_before)
            cur_ctm = ctm_stack[-1]
            ctm_translated = cur_ctm != (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)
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
                            m_num = re.match(rb"[+-]?(?:\d+\.?\d*|\.\d+)", bt_blk[j:])
                            if m_num:
                                arr_items.append(("num", float(m_num.group(0))))
                                j += m_num.end()
                            else:
                                j += 1
                    tokens.append(("arr", arr_items))
                    i = min(n, j + 1)
                elif b == 0x2F:  # /Name
                    m_nm = re.match(rb"/([A-Za-z0-9._+-]+)", bt_blk[i:])
                    if m_nm:
                        tokens.append(("name", m_nm.group(1).decode("latin-1", errors="ignore")))
                        i += m_nm.end()
                    else:
                        i += 1
                else:
                    m_num = re.match(rb"[+-]?(?:\d+\.?\d*|\.\d+)(?![A-Za-z])", bt_blk[i:])
                    if m_num:
                        tokens.append(("num", float(m_num.group(0))))
                        i += m_num.end()
                    else:
                        m_op = re.match(rb"[A-Za-z*'\"0-9]+", bt_blk[i:])
                        if m_op:
                            tokens.append(("op", m_op.group(0).decode("latin-1", errors="ignore")))
                            i += m_op.end()
                        else:
                            i += 1

            # Text state within this BT..ET block
            tx, ty = 0.0, 0.0
            leading = 12.0
            blk_has_pos = ctm_translated
            cur_buf: list[str] = []
            buf_x, buf_y = 0.0, (0.0 if ctm_translated else seq_y)

            stack: list[tuple[str, Any]] = []
            for kind, val in tokens:
                if kind != "op":
                    stack.append((kind, val))
                    continue
                cmap, diffs = cur_fonts.get(cur_font, (fallback_cmap, {}))
                if val == "Tf" and len(stack) >= 2:
                    if stack[-2][0] == "name":
                        cur_font = str(stack[-2][1])
                    if stack[-1][0] == "num":
                        cur_size = max(4.0, abs(float(stack[-1][1])))
                elif val == "TL" and stack and stack[-1][0] == "num":
                    leading = abs(float(stack[-1][1])) or 12.0
                elif val == "Tm" and len(stack) >= 6:
                    _flush_buf(cur_buf, buf_x, buf_y, blk_has_pos, cur_ctm, cur_size)
                    tx = float(stack[-2][1]) if stack[-2][0] == "num" else tx
                    ty = float(stack[-1][1]) if stack[-1][0] == "num" else ty
                    blk_has_pos = True
                    buf_x, buf_y = tx, ty
                elif val in ("Td", "TD") and len(stack) >= 2:
                    dx = float(stack[-2][1]) if stack[-2][0] == "num" else 0.0
                    dy = float(stack[-1][1]) if stack[-1][0] == "num" else 0.0
                    if val == "TD":
                        leading = abs(dy) or leading
                    if abs(dy) > 0.35 * cur_size or abs(dx) > 4.0 * cur_size:
                        _flush_buf(cur_buf, buf_x, buf_y, blk_has_pos, cur_ctm, cur_size)
                        tx += dx
                        ty += dy
                        blk_has_pos = True
                        buf_x, buf_y = tx, ty
                    else:
                        if abs(dx) > 0.25 * cur_size and cur_buf:
                            cur_buf.append(" ")
                        tx += dx
                        ty += dy
                elif val in ("T*", "'", '"'):
                    _flush_buf(cur_buf, buf_x, buf_y, blk_has_pos, cur_ctm, cur_size)
                    ty -= leading
                    buf_x, buf_y = tx, ty
                    if val in ("'", '"') and stack and stack[-1][0] == "str":
                        cur_buf.append(_decode_pdf_literal(stack[-1][1], cmap, diffs))
                elif val == "Tj" and stack and stack[-1][0] == "str":
                    if not cur_buf:
                        buf_x, buf_y = tx, ty
                    cur_buf.append(_decode_pdf_literal(stack[-1][1], cmap, diffs))
                elif val == "TJ" and stack and stack[-1][0] == "arr":
                    if not cur_buf:
                        buf_x, buf_y = tx, ty
                    for ak, av in stack[-1][1]:
                        if ak == "str":
                            cur_buf.append(_decode_pdf_literal(av, cmap, diffs))
                        elif ak == "num" and float(av) < -120.0:
                            cur_buf.append(" ")
                stack.clear()
            _flush_buf(cur_buf, buf_x, buf_y, blk_has_pos, cur_ctm, cur_size)

        # Always process trailing graphics ops after the final BT..ET (handles pages whose text lives strictly inside `/Fm Do`!)
        if trailing_gfx:
            _apply_gfx(trailing_gfx)

    _walk_stream(stream, font_cmaps, xobject_map or {}, (1.0, 0.0, 0.0, 1.0, 0.0, 0.0), frozenset(), 0)

    # Only invoke 2D coordinate reordering when ALL spans have explicit coordinates (never mix unpositioned x=0 spans!)
    raw_txt = _reorder_multicolumn_spans(spans) if (positioned_count > 0 and unpositioned_count == 0) else "\n".join(s[3] for s in spans)
    # Normalize ligatures, soft-hyphen line breaks, Angstrom sign, and whitespace
    raw_txt = raw_txt.replace("\ufb01", "fi").replace("\ufb02", "fl").replace("\ufb00", "ff").replace("\u212b", "Å")
    raw_txt = re.sub(r"([A-Za-z])-\s*\n\s*([A-Za-z0-9])", r"\1\2", raw_txt)
    raw_txt = re.sub(r"[ \t]+", " ", raw_txt)
    raw_txt = re.sub(r"\n{3,}", "\n\n", raw_txt)
    return raw_txt.strip()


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

    # Build font CMap + Differences table for every /Font object
    font_obj_map: dict[int, tuple[dict[bytes, str], dict[int, str]]] = {}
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
        font_obj_map[oid] = (cmap, diffs)

    def _collect_font_names(root_body: bytes) -> dict[str, tuple[dict[bytes, str], dict[int, str]]]:
        """Iteratively resolve indirect `/Resources` -> `/Font` dictionaries with strict depth & ref budgets (immune to RecursionError)."""
        res: dict[str, tuple[dict[bytes, str], dict[int, str]]] = {}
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
            dict[str, tuple[dict[bytes, str], dict[int, str]]],
            dict[str, int],
        ],
    ] = {}
    for oid, (hdr, raw_st) in streams.items():
        if re.search(rb"/Subtype\s*/Form\b", hdr):
            mm = _MATRIX_RE.search(hdr)
            f_mat = (
                (float(mm.group(1)), float(mm.group(2)), float(mm.group(3)), float(mm.group(4)), float(mm.group(5)), float(mm.group(6)))
                if mm
                else (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)
            )
            form_registry[oid] = (hdr, raw_st, f_mat, _collect_font_names(hdr), _collect_xobject_names(hdr))

    # Iteratively collect ordered /Page objects via /Pages tree (immune to deep-tree RecursionError!)
    page_entries: list[tuple[int, dict[str, tuple[dict[bytes, str], dict[int, str]]], dict[str, int]]] = []
    visited: set[int] = set()

    def _walk_pages_iter(root_oid: int) -> None:
        stack: list[
            tuple[
                int,
                dict[str, tuple[dict[bytes, str], dict[int, str]]],
                dict[str, int],
                int,
            ]
        ] = [(root_oid, {}, {}, 0)]
        nodes_seen = 0
        while stack and nodes_seen < MAX_PAGE_TREE_NODES:
            oid, inherited_fonts, inherited_xobjs, depth = stack.pop()
            if oid in visited or oid not in objects or depth > MAX_RESOURCE_DEPTH:
                continue
            visited.add(oid)
            nodes_seen += 1
            b = objects[oid]
            merged_f = dict(inherited_fonts)
            merged_f.update(_collect_font_names(b))
            merged_x = dict(inherited_xobjs)
            merged_x.update(_collect_xobject_names(b))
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
                        stack.append((kid, merged_f, merged_x, depth + 1))
            elif re.search(rb"/Type\s*/Page\b", b):
                page_entries.append((oid, merged_f, merged_x))

    for _oid, b in objects.items():
        if re.search(rb"/Type\s*/Catalog\b", b):
            pm = re.search(rb"/Pages\s+(\d+)\s+\d+\s+R", b)
            if pm:
                _walk_pages_iter(int(pm.group(1)))
                break
    if not page_entries:
        page_entries = [
            (oid, _collect_font_names(b), _collect_xobject_names(b))
            for oid, b in sorted(objects.items())
            if re.search(rb"/Type\s*/Page\b", b) and not re.search(rb"/Type\s*/Pages\b", b)
        ]

    pages_text: list[str] = []
    for poid, p_fonts, p_xobjs in page_entries:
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
            pages_text.append(
                _extract_text_from_content_stream(
                    merged_stream,
                    p_fonts,
                    merged_cmap,
                    xobject_map=p_xobjs,
                    form_registry=form_registry,
                    budget=budget,
                )
            )
        else:
            pages_text.append("")

    # Fallback: scan all BT..ET streams when page tree was absent/malformed
    if not any(p.strip() for p in pages_text):
        all_fonts: dict[str, tuple[dict[bytes, str], dict[int, str]]] = {}
        for _oid, b in objects.items():
            if b"/Font" in b:
                all_fonts.update(_collect_font_names(b))
        fb_parts: list[str] = []
        for oid in sorted(streams.keys()):
            dec = _decode_pdf_stream(*streams[oid], budget)
            if dec and b"BT" in dec and b"ET" in dec:
                t = _extract_text_from_content_stream(dec, all_fonts, merged_cmap)
                if t:
                    fb_parts.append(t)
        if fb_parts:
            pages_text = ["\n".join(fb_parts)]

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
    return PdfExtractionResult(status="ok", notice=None, pages=pages_text, title=title)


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
_RES3_RE = re.compile(rf"(?<![A-Za-z])(?:([A-Z]):)?({_AA3_LIST})[\s\-]?(\d{{1,4}})([A-Za-z])?(?![A-Za-z0-9])")
_MUT1_RE = re.compile(r"(?<![A-Za-z0-9])([ACDEFGHIKLMNPQRSTVWY])(\d{2,4})([ACDEFGHIKLMNPQRSTVWY])(?![A-Za-z0-9])")
_DIST_RE = re.compile(r"(\d\.\d{1,2})\s*(?:Å|angstrom)", re.IGNORECASE)

_INTERACTION_CUES: list[tuple[str, re.Pattern[str]]] = [
    ("WaterBridge", re.compile(r"water[- ]mediated|water\s+bridge|bridging\s+water|ordered\s+water|crystallographic\s+water|bound\s+water", re.IGNORECASE)),
    ("SaltBridge", re.compile(r"salt\s+bridge|electrostatic|ion\s+pair|ionic\s+interaction", re.IGNORECASE)),
    ("HBond", re.compile(r"hydrogen\s+bond|h-?bond|hinge|backbone\s+amide|backbone\s+nh|backbone\s+carbonyl|donor|acceptor", re.IGNORECASE)),
    ("PiStacking", re.compile(r"π[–-]π|pi[–-]pi|stacking|aromatic\s+interaction|t-?shaped|ch[–-]π|ch-pi|cation[–-]π", re.IGNORECASE)),
    ("CovalentBridge", re.compile(r"covalent|disulfide|thioether|macrocycl|cycliz|warhead|lactam|adduct", re.IGNORECASE)),
    ("Metal", re.compile(r"metal\s+coordinat|zinc|zn2\+|mg2\+|chelat", re.IGNORECASE)),
    ("Hydrophobic", re.compile(r"hydrophobic|van\s+der\s+waals|vdw|apolar|packing|pocket|lipophilic", re.IGNORECASE)),
]


def _split_sentences(text: str) -> list[str]:
    protected = re.sub(r"\b(Fig|Figs|Eq|Table|Ref|et al|e\.g|i\.e|vs|Dr|Prof|No)\.", r"\1<DOT>", text)
    protected = re.sub(r"(\d)\.(\d)", r"\1<DEC>\2", protected)
    raw = re.split(r"(?<=[.!?。！？])\s+|\n{2,}", protected)
    return [s.replace("<DOT>", ".").replace("<DEC>", ".").strip() for s in raw if len(s.strip()) >= 14]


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
    numbering: str = "auth",
    cache_dir: Path | None = None,
) -> dict[str, Any]:
    """Extract PDB IDs, residues, mutations, and claimed contacts from paper pages and ground on active 3D complex."""
    bundled_pdbs, cached_pdbs = _available_local_pdbs(cache_dir)
    active_stem = cpx.source_path.stem.upper() if cpx is not None else ""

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
    raw_claims: list[dict[str, Any]] = []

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

    for p_num, p_txt in enumerate(pages, start=1):
        # First scan full page text so short Figure labels & Table cells (e.g. 'Met769', 'A:Thr766', 'H:Tyr100A') are NEVER skipped!
        for m in _RES3_RE.finditer(p_txt):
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
            _register_res(key, m.group(0), aa3, seq, ch_h, ic, False, None, p_num)

        for m in _MUT1_RE.finditer(p_txt):
            aa1_wt, seq_s, aa1_mut = m.groups()
            after = p_txt[m.end() : m.end() + 2]
            if after and after[0].isdigit():
                continue
            seq = int(seq_s)
            aa3 = AA_1_TO_3[aa1_wt]
            key = f"{aa1_wt}{seq}{aa1_mut}"
            _register_res(key, m.group(0), aa3, seq, None, "", True, aa1_mut, p_num)

        if nonstd_re is not None:
            for m in nonstd_re.finditer(p_txt):
                cc_code, seq_s = m.groups()
                if not seq_s:
                    continue
                seq = int(seq_s)
                key = f"{cc_code}{seq}"
                _register_res(key, m.group(0), cc_code, seq, None, "", False, None, p_num)

        # Then extract rich multi-word claim sentences with inline clickable spans (truncate BEFORE spans so indices always match!)
        for raw_sent in _split_sentences(p_txt):
            sent = raw_sent[:360]
            spans: list[dict[str, Any]] = []
            seen_span_pos: set[tuple[int, int]] = set()

            for m in _RES3_RE.finditer(sent):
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
                spans.append({"start": m.start(), "end": m.end(), "raw": m.group(0), "residue_key": key})
                seen_span_pos.add((m.start(), m.end()))

            for m in _MUT1_RE.finditer(sent):
                if any(not (m.end() <= a or m.start() >= b) for a, b in seen_span_pos):
                    continue
                aa1_wt, seq_s, aa1_mut = m.groups()
                after = sent[m.end() : m.end() + 2]
                if after and after[0].isdigit():
                    continue
                seq = int(seq_s)
                key = f"{aa1_wt}{seq}{aa1_mut}"
                spans.append({"start": m.start(), "end": m.end(), "raw": m.group(0), "residue_key": key})
                seen_span_pos.add((m.start(), m.end()))

            if nonstd_re is not None:
                for m in nonstd_re.finditer(sent):
                    if any(not (m.end() <= a or m.start() >= b) for a, b in seen_span_pos):
                        continue
                    cc_code, seq_s = m.groups()
                    if not seq_s:
                        continue
                    seq = int(seq_s)
                    key = f"{cc_code}{seq}"
                    spans.append({"start": m.start(), "end": m.end(), "raw": m.group(0), "residue_key": key})
                    seen_span_pos.add((m.start(), m.end()))

            if not spans:
                continue
            cues = [k for k, pat in _INTERACTION_CUES if pat.search(sent)]
            dists = [float(d) for d in _DIST_RE.findall(sent)]
            if cues or dists or len(spans) >= 2:
                spans.sort(key=lambda s: s["start"])
                raw_claims.append(
                    {
                        "page": p_num,
                        "sentence": sent,
                        "claimed_kinds": cues,
                        "claimed_distances": dists,
                        "inline_spans": spans,
                        "residue_keys": list(dict.fromkeys(s["residue_key"] for s in spans)),
                    }
                )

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

    # 5. Fact-check every extracted claim sentence against live contacts with strict pairwise & distance gating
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
    _MUTUAL_PAIR_RE = re.compile(r"\b(?:to|with)\s+each\s+other\b|\bbetween\s+[A-Za-z0-9:]+\s+and\s+[A-Za-z0-9:]+\b", re.IGNORECASE)
    lig_words = {"ligand", "inhibitor", "drug", "compound", "substrate", "cofactor", "quinazoline", "erlotinib", "gefitinib", "osimertinib", "atp", "adp", "amp", "gtp", "gdp", "heme", "warhead", "n1", "n3"}
    if report is not None and report.partner_resname:
        lig_words.add(report.partner_resname.lower())
    is_ligand_complex = bool(cpx is not None and cpx.partner_kind == "ligand")

    def _contact_entry(c: Any) -> dict[str, Any]:
        legs: list[float] = []
        if c.kind == "WaterBridge" and isinstance(c.via_water, dict):
            d1 = c.via_water.get("d1")
            d2 = c.via_water.get("d2")
            if d1 is not None:
                legs.append(round(float(d1), 2))
            if d2 is not None:
                legs.append(round(float(d2), 2))
        if not legs:
            legs.append(round(float(c.distance), 2))
        return {
            "id": c.id,
            "kind": c.kind,
            "pair_label": f"{c.partner_chain}:{format_res_label(c.partner_resname, c.partner_auth_seq, c.partner_icode)} ↔ {c.receptor_chain}:{format_res_label(c.receptor_resname, c.receptor_auth_seq, c.receptor_icode)}",
            "distance": round(float(c.distance), 2),
            "leg_distances": legs,
        }

    verified_claims: list[dict[str, Any]] = []
    for idx, cl in enumerate(raw_claims[:36], start=1):
        r_objs = [grounded_by_key[k] for k in cl["residue_keys"] if k in grounded_by_key]
        matched_r_keys = {
            (r["chain"], r["auth_seq_id"], r["icode"]) for r in r_objs if r.get("chain") and r.get("auth_seq_id") is not None
        }
        sent_low = cl["sentence"].lower()
        mentions_ligand = is_ligand_complex and any(re.search(rf"\b{re.escape(w)}\b", sent_low) for w in lig_words)
        explicit_mutual = bool(_MUTUAL_PAIR_RE.search(cl["sentence"]))

        pair_hits_raw: list[Any] = []
        single_hits_raw: list[Any] = []
        if report is not None and matched_r_keys:
            for c in report.contacts:
                rk = (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode.strip())
                pk = (c.partner_chain, c.partner_auth_seq, c.partner_icode.strip())
                if rk in matched_r_keys and pk in matched_r_keys:
                    pair_hits_raw.append(c)
                elif rk in matched_r_keys or pk in matched_r_keys:
                    single_hits_raw.append(c)

        # Strict pairwise gating: when a claim names >= 2 grounded residues, NEVER let unrelated single-residue
        # contacts certify a claimed interaction between those two residues unless it's explicitly a ligand-complex
        # sentence referencing the ligand/drug (and NOT a mutual "to each other" residue-residue claim)!
        multi_residue_pair_required = len(matched_r_keys) >= 2 and (not mentions_ligand or explicit_mutual)
        eligible_raw = pair_hits_raw if multi_residue_pair_required else (pair_hits_raw + single_hits_raw)
        matched_contacts = [_contact_entry(c) for c in eligible_raw[:6]]
        fallback_single = [_contact_entry(c) for c in single_hits_raw[:4]] if (multi_residue_pair_required and not pair_hits_raw) else []

        claim_cues = set(cl["claimed_kinds"])
        exact_kind_hits = [
            mc
            for mc in matched_contacts
            if not claim_cues
            or mc["kind"] in claim_cues
            or ("PiStacking" in claim_cues and mc["kind"] in ("PiStacking", "CHPi", "CationPi"))
        ]
        exact_kind_hit = exact_kind_hits[0] if exact_kind_hits else None

        # Evaluate claimed distance(s) against nearest arm (supports both WaterBridge legs d1 & d2!)
        dist_check = None
        distance_ok = True
        if cl["claimed_distances"] and matched_contacts:
            pool_for_dist = exact_kind_hits if exact_kind_hits else matched_contacts
            best_dist_match: tuple[float, float, float, dict[str, Any]] | None = None
            for claimed_d in cl["claimed_distances"]:
                for mc in pool_for_dist:
                    for leg_d in mc["leg_distances"]:
                        err = abs(leg_d - claimed_d)
                        if best_dist_match is None or err < best_dist_match[0]:
                            best_dist_match = (err, claimed_d, leg_d, mc)
            if best_dist_match is not None:
                err_a, claimed_d, meas_d, best_mc = best_dist_match
                tol = _DIST_TOL.get(best_mc["kind"], 0.65)
                distance_ok = err_a <= tol
                dist_check = {
                    "claimed_a": round(claimed_d, 2),
                    "measured_a": round(meas_d, 2),
                    "delta_a": round(meas_d - claimed_d, 2),
                    "tolerance_a": tol,
                    "within_tolerance": distance_ok,
                    "water_legs": best_mc["leg_distances"] if best_mc["kind"] == "WaterBridge" and len(best_mc["leg_distances"]) == 2 else None,
                }

        if exact_kind_hit is not None and not distance_ok and dist_check is not None:
            verdict = "distance_mismatch"
            verdict_badge = f"≠ Dist {dist_check['measured_a']:.2f} Å (paper {dist_check['claimed_a']:.2f} Å)"
        elif exact_kind_hit is not None:
            verdict = "confirmed"
            disp_d = dist_check["measured_a"] if dist_check is not None else exact_kind_hit["distance"]
            verdict_badge = f"✓ {exact_kind_hit['kind']} {disp_d:.2f} Å"
        elif matched_contacts:
            verdict = "partial"
            verdict_badge = f"◐ {matched_contacts[0]['kind']} {matched_contacts[0]['distance']:.2f} Å"
        elif multi_residue_pair_required and (claim_cues or cl["claimed_distances"]):
            verdict = "unverified"
            verdict_badge = "✕ No direct pairwise contact"
        elif any(r["status"] == "in_interface" for r in r_objs) and not multi_residue_pair_required:
            verdict = "partial"
            verdict_badge = "◐ Interface residue"
        elif matched_r_keys:
            verdict = "context_only"
            verdict_badge = "○ Mapped in 3D"
        else:
            verdict = "unverified"
            verdict_badge = "? Not in active structure"

        verified_claims.append(
            {
                "id": f"claim_{idx}",
                **cl,
                "verdict": verdict,
                "verdict_badge": verdict_badge,
                "distance_check": dist_check,
                "matched_contacts": matched_contacts if matched_contacts else fallback_single,
            }
        )

    status_rank = {"verified_contact": 0, "in_interface": 1, "matched_non_interface": 2, "mismatch_resname": 3, "not_in_structure": 4}
    sorted_residues = sorted(
        grounded_by_key.values(),
        key=lambda r: (status_rank.get(r["status"], 9), -r["mention_count"], r["seq_num"]),
    )
    verdict_rank = {"confirmed": 0, "distance_mismatch": 1, "partial": 2, "context_only": 3, "unverified": 4}
    verified_claims.sort(key=lambda c: (verdict_rank.get(c["verdict"], 9), c["page"]))

    words = sum(len(p.split()) for p in pages)
    summary = {
        "total_residues": len(sorted_residues),
        "verified_contact": sum(1 for r in sorted_residues if r["status"] == "verified_contact"),
        "in_interface": sum(1 for r in sorted_residues if r["status"] == "in_interface"),
        "matched_non_interface": sum(1 for r in sorted_residues if r["status"] == "matched_non_interface"),
        "mismatch_resname": sum(1 for r in sorted_residues if r["status"] == "mismatch_resname"),
        "not_in_structure": sum(1 for r in sorted_residues if r["status"] == "not_in_structure"),
        "claims_total": len(verified_claims),
        "claims_confirmed": sum(1 for c in verified_claims if c["verdict"] == "confirmed"),
        "claims_mismatch": sum(1 for c in verified_claims if c["verdict"] == "distance_mismatch"),
        "claims_partial": sum(1 for c in verified_claims if c["verdict"] == "partial"),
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
        "claims": verified_claims[:28],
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
