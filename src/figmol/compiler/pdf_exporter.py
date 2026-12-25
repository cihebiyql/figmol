"""Zero-dependency pure-Python PDF 1.4 Publication Vector & Manuscript Sheet Exporter.

Compiles FigMOL's co-registered high-DPI 3D PNG layer + pure vector SVG overlay into:
  1. `figure_only` PDF: exact physical journal dimensions (mm -> pt), lossless FlateDecode 3D
     raster cropped tightly to alpha-channel bounds, plus 100% native editable PDF vector paths
     (elliptical rounded rects, circles, ellipses, polygons, polylines, dashed lines, cubic/quadratic/
     smooth S/T Beziers, compact SVG elliptical arcs, full SVG affine transform stacks, named PDF
     Optional Content Group layers for Adobe Illustrator) and clean scientific typography
     (/Helvetica, /Helvetica-Bold, /Symbol with /ToUnicode CMap, full cp1252 Latin-1, typographic
     PDF Ts subscripts/superscripts, and Adobe AFM advance widths).
  2. `manuscript_sheet` PDF: multi-page A4 review/submission sheet with Page 1 physical-scale
     vector figure + flowing auto-caption; Page 2+ auto-paginated native vector Supplementary
     Table S1 (right-aligned numeric columns, dual-leg water bridges, clean evidence labels),
     optional paginated Δ-Diff table, and full word-wrapped Methods + untruncated Reproducible CLI.

Zero third-party PDF or GPL dependencies — uses strictly Python stdlib + Pillow (already required).
"""

from __future__ import annotations

import io
import math
import re
import xml.etree.ElementTree as ET
import zlib
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from PIL import Image

from figmol._version import __version__

MM_TO_PT = 72.0 / 25.4
A4_W_PT = 595.276
A4_H_PT = 841.890
BEZIER_K = 0.5522847498

# Strict decoded-image safety ceilings (comfortably above 600 DPI 175x120 mm, blocks PNG decompression bombs)
MAX_PNG_DIM = 12_000
MAX_PNG_PIXELS = 64_000_000

# Standard-14 Adobe AFM advance widths (1/1000 em): exact Helvetica Regular AND Helvetica-Bold tables
# so centered pills, right-aligned Table S1 columns, and wrapped paragraphs never drift across PDF viewers.
_HELV_W: dict[str, int] = {
    " ": 278, "!": 278, '"': 355, "#": 556, "$": 556, "%": 889, "&": 667, "'": 191,
    "(": 333, ")": 333, "*": 389, "+": 584, ",": 278, "-": 333, ".": 278, "/": 278,
    "0": 556, "1": 556, "2": 556, "3": 556, "4": 556, "5": 556, "6": 556, "7": 556,
    "8": 556, "9": 556, ":": 278, ";": 278, "<": 584, "=": 584, ">": 584, "?": 556,
    "@": 1015, "A": 667, "B": 667, "C": 722, "D": 722, "E": 667, "F": 611, "G": 778,
    "H": 722, "I": 278, "J": 500, "K": 667, "L": 556, "M": 833, "N": 722, "O": 778,
    "P": 667, "Q": 778, "R": 722, "S": 667, "T": 611, "U": 722, "V": 667, "W": 944,
    "X": 667, "Y": 667, "Z": 611, "[": 278, "\\": 278, "]": 278, "^": 469, "_": 556,
    "`": 333, "a": 556, "b": 556, "c": 500, "d": 556, "e": 556, "f": 278, "g": 556,
    "h": 556, "i": 222, "j": 222, "k": 500, "l": 222, "m": 833, "n": 556, "o": 556,
    "p": 556, "q": 556, "r": 333, "s": 500, "t": 278, "u": 556, "v": 500, "w": 722,
    "x": 500, "y": 500, "z": 500, "{": 334, "|": 260, "}": 334, "~": 584,
    "Å": 667, "\u212b": 667, "²": 333, "³": 333, "°": 400, "·": 278, "×": 584, "÷": 584,
    "é": 556, "è": 556, "ê": 556, "ë": 556, "ö": 556, "ü": 556, "ä": 556, "ñ": 556,
    "ç": 500, "ß": 611, "±": 584, "µ": 576, "–": 556, "—": 1000, "…": 1000,
    "’": 222, "‘": 222, "“": 333, "”": 333, "•": 350, "§": 556, "©": 737, "®": 737,
}

_HELV_BOLD_W: dict[str, int] = {
    " ": 278, "!": 333, '"': 474, "#": 556, "$": 556, "%": 889, "&": 722, "'": 238,
    "(": 333, ")": 333, "*": 389, "+": 584, ",": 278, "-": 333, ".": 278, "/": 278,
    "0": 556, "1": 556, "2": 556, "3": 556, "4": 556, "5": 556, "6": 556, "7": 556,
    "8": 556, "9": 556, ":": 333, ";": 333, "<": 584, "=": 584, ">": 584, "?": 611,
    "@": 975, "A": 722, "B": 722, "C": 722, "D": 722, "E": 667, "F": 611, "G": 778,
    "H": 722, "I": 278, "J": 556, "K": 722, "L": 611, "M": 833, "N": 722, "O": 778,
    "P": 667, "Q": 778, "R": 722, "S": 667, "T": 611, "U": 722, "V": 667, "W": 944,
    "X": 667, "Y": 667, "Z": 611, "[": 333, "\\": 278, "]": 333, "^": 584, "_": 556,
    "`": 333, "a": 556, "b": 611, "c": 556, "d": 611, "e": 556, "f": 333, "g": 611,
    "h": 611, "i": 278, "j": 278, "k": 556, "l": 278, "m": 889, "n": 611, "o": 611,
    "p": 611, "q": 611, "r": 389, "s": 556, "t": 333, "u": 611, "v": 556, "w": 778,
    "x": 556, "y": 556, "z": 500, "{": 389, "|": 280, "}": 389, "~": 584,
    "Å": 722, "\u212b": 722, "²": 333, "³": 333, "°": 400, "·": 278, "×": 584, "÷": 584,
    "é": 556, "ö": 611, "ü": 611, "ä": 556, "±": 584, "µ": 611, "–": 556, "—": 1000, "…": 1000,
}

# WinAnsi byte codes for common scientific characters (plus automatic cp1252 lookup for all Latin accents!)
_WINANSI_EXTRA: dict[str, int] = {
    "Å": 0xC5, "\u212b": 0xC5, "²": 0xB2, "³": 0xB3, "°": 0xB0, "·": 0xB7, "×": 0xD7,
    "±": 0xB1, "µ": 0xB5, "–": 0x96, "—": 0x97, "…": 0x85, "’": 0x92, "‘": 0x91,
    "“": 0x93, "”": 0x94, "•": 0x95, "§": 0xA7, "©": 0xA9, "®": 0xAE, "÷": 0xF7,
}

# Adobe Symbol font byte codes + widths (1/1000 em) + Unicode code points for /ToUnicode CMap
_SYMBOL_MAP: dict[str, tuple[int, int]] = {
    "Γ": (0x47, 603), "Δ": (0x44, 612), "Θ": (0x51, 741), "Λ": (0x4C, 686),
    "Ξ": (0x58, 645), "Π": (0x50, 768), "Σ": (0x53, 592), "Υ": (0xA1, 620),
    "Φ": (0x46, 763), "Ψ": (0x59, 795), "Ω": (0x57, 768),
    "α": (0x61, 631), "β": (0x62, 549), "γ": (0x67, 411), "δ": (0x64, 494),
    "ε": (0x65, 439), "ζ": (0x7A, 494), "η": (0x68, 603), "θ": (0x71, 521),
    "ι": (0x69, 329), "κ": (0x6B, 549), "λ": (0x6C, 549), "μ": (0x6D, 576),
    "ν": (0x6E, 521), "ξ": (0x78, 493), "π": (0x70, 549), "ρ": (0x72, 549),
    "σ": (0x73, 603), "ς": (0x56, 439), "τ": (0x74, 439), "υ": (0x75, 576),
    "φ": (0x66, 521), "ϕ": (0x6A, 603), "χ": (0x63, 549), "ψ": (0x79, 686),
    "ω": (0x77, 686),
    "−": (0x2D, 549), "≤": (0xA3, 549), "≥": (0xB3, 549), "≠": (0xB9, 549),
    "≈": (0xBB, 549), "∞": (0xA5, 713), "∝": (0xB5, 713), "∠": (0xD0, 768),
    "↔": (0xAB, 1042), "←": (0xAC, 987), "↑": (0xAD, 603), "→": (0xAE, 987),
    "↓": (0xAF, 603), "′": (0xA2, 247), "″": (0xB2, 411),
}

_SUBSCRIPTS: dict[str, str] = {"₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4", "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9"}
_SUPERSCRIPTS: dict[str, str] = {"⁰": "0", "¹": "1", "⁴": "4", "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "⁺": "+", "⁻": "-"}

_COLOR_RGBA_RE = re.compile(r"rgba?\(\s*([\d.]+)\s*,\s*([\d.]+)\s*,\s*([\d.]+)(?:\s*,\s*([\d.]+))?\s*\)", re.IGNORECASE)
_TRANSFORM_FN_RE = re.compile(r"([a-zA-Z]+)\s*\(([^)]*)\)")
_NUM_RE = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")
_PATH_CMD_OR_NUM_RE = re.compile(r"[MmLlHhVvCcSsQqTtAaZz]|[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")

_EVIDENCE_LABELS: dict[str, str] = {
    "heavy_atom": "Geometry",
    "explicit_h": "Explicit H",
    "ambiguous_flip": "Ambig. flip",
    "annotated": "Annotated",
    "repaired": "Repaired",
}

_NAMED_OCG_IDS: dict[str, str] = {
    "panel-overview": "Overview Panel (a)",
    "panel-primary-3d": "3D Viewport Annotations",
    "panel-secondary": "2D Vector Map / PAE",
    "layer-labels": "Editable Labels",
    "layer-legend": "Figure Legend",
}


def _parse_color(raw: str | None) -> tuple[tuple[float, float, float] | None, float]:
    """Parse #RGB, #RRGGBB, rgb(), rgba(), or 'none' into ((r,g,b) in [0..1], alpha in [0..1])."""
    if not raw:
        return None, 1.0
    s = raw.strip()
    if s.lower() in ("none", "transparent"):
        return None, 0.0
    if s.startswith("#"):
        h = s[1:]
        if len(h) == 3:
            h = "".join(c * 2 for c in h)
        if len(h) == 6:
            try:
                return (int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0), 1.0
            except ValueError:
                return (0.0, 0.0, 0.0), 1.0
    m = _COLOR_RGBA_RE.match(s)
    if m:
        r, g, b = float(m.group(1)) / 255.0, float(m.group(2)) / 255.0, float(m.group(3)) / 255.0
        a = float(m.group(4)) if m.group(4) is not None else 1.0
        return (max(0.0, min(1.0, r)), max(0.0, min(1.0, g)), max(0.0, min(1.0, b))), max(0.0, min(1.0, a))
    named = {"white": (1.0, 1.0, 1.0), "black": (0.0, 0.0, 0.0), "red": (0.86, 0.15, 0.15), "blue": (0.15, 0.39, 0.92)}
    return named.get(s.lower(), (0.06, 0.09, 0.16)), 1.0


def _is_dark_hex(hex_color: str | None) -> bool:
    rgb, _ = _parse_color(hex_color or "#FFFFFF")
    if rgb is None:
        return False
    lum = 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]
    return lum < 0.32


def _open_safe_rgba(layer_3d_png: bytes | Image.Image) -> Image.Image:
    """Safely open PNG bytes/Image enforcing strict dimension & pixel-count ceilings before RGBA decoding."""
    if isinstance(layer_3d_png, Image.Image):
        im = layer_3d_png
        w, h = im.size
        if w <= 0 or h <= 0 or w > MAX_PNG_DIM or h > MAX_PNG_DIM or (w * h) > MAX_PNG_PIXELS:
            raise ValueError(f"3D image dimensions {w}x{h} exceed safe ceiling ({MAX_PNG_DIM}px / {MAX_PNG_PIXELS} total pixels).")
        return im.convert("RGBA")

    prev_limit = Image.MAX_IMAGE_PIXELS
    Image.MAX_IMAGE_PIXELS = MAX_PNG_PIXELS
    try:
        with Image.open(io.BytesIO(layer_3d_png)) as im:
            w, h = im.size
            if w <= 0 or h <= 0 or w > MAX_PNG_DIM or h > MAX_PNG_DIM or (w * h) > MAX_PNG_PIXELS:
                raise ValueError(
                    f"3D image dimensions {w}x{h} exceed safe ceiling ({MAX_PNG_DIM}px / {MAX_PNG_PIXELS} total pixels)."
                )
            return im.convert("RGBA")
    except Image.DecompressionBombError as exc:
        raise ValueError("3D PNG exceeds maximum allowed decoded pixel ceiling.") from exc
    finally:
        Image.MAX_IMAGE_PIXELS = prev_limit


def _parse_safe_svg(svg_text: str) -> ET.Element:
    """Parse SVG safely while rejecting XML entity/DTD expansion bombs."""
    if "<!ENTITY" in svg_text.upper() or "<!DOCTYPE" in svg_text.upper():
        raise ValueError("SVG containing DTD/ENTITY declarations is rejected for security.")
    return ET.fromstring(svg_text)


def _short_atom(atom: str) -> str:
    s = str(atom or "").strip()
    if s.startswith("RING:"):
        return "RING"
    if s.startswith("CATION:") or s.startswith("ANION:"):
        return s.split(":", 1)[0][:3]
    return s


def _pdf_escape_bytes(raw: bytes) -> str:
    """Encode byte string into pure 7-bit ASCII PDF literal string `(...)`."""
    out: list[str] = ["("]
    for b in raw:
        if b == 0x28:
            out.append(r"\(")
        elif b == 0x29:
            out.append(r"\)")
        elif b == 0x5C:
            out.append(r"\\")
        elif 0x20 <= b <= 0x7E:
            out.append(chr(b))
        else:
            out.append(f"\\{b:03o}")
    out.append(")")
    return "".join(out)


def _pdf_unicode_string(text: str) -> str:
    """Encode PDF metadata string as ASCII literal or ISO 32000-1 UTF-16BE hex string <FEFF...>."""
    cleaned = text.replace("\r", " ").replace("\n", " ")[:180]
    if all(0x20 <= ord(c) <= 0x7E for c in cleaned):
        return _pdf_escape_bytes(cleaned.encode("ascii"))
    return "<" + (b"\xfe\xff" + cleaned.encode("utf-16-be")).hex().upper() + ">"


def _char_width_em(ch: str, bold: bool = False) -> float:
    if ch in _SYMBOL_MAP:
        return _SYMBOL_MAP[ch][1] / 1000.0
    if ch in _SUBSCRIPTS or ch in _SUPERSCRIPTS:
        return 0.37 * (1.05 if bold else 1.0)
    tbl = _HELV_BOLD_W if bold else _HELV_W
    if ch in tbl:
        return tbl[ch] / 1000.0
    if ch in _HELV_W:
        return (_HELV_W[ch] / 1000.0) * (1.05 if bold else 1.0)
    if ord(ch) > 127:
        return 0.58 * (1.05 if bold else 1.0)
    return 0.556 * (1.05 if bold else 1.0)


def _measure_text_pt(text: str, fs_pt: float, bold: bool = False) -> float:
    return sum(_char_width_em(ch, bold=bold) for ch in text) * fs_pt


def _split_scientific_runs(text: str, fs_pt: float, bold: bool = False) -> list[tuple[str, float, float, bytes]]:
    """Split Unicode scientific text into (font_ref, font_size_pt, text_rise_pt, encoded_bytes) runs.

    Zero raw UTF-8 ever reaches the PDF stream:
      - WinAnsi printable ASCII + full cp1252 Latin-1 accents (Förster, é, ö, ü, Å, ², °, ·, ×, –, —, …) -> /F1 or /F2
      - Full Greek & math/arrows (Δ, π, κ, χ, η, ζ, Φ, Σ, α, σ, −, ≤, ≥, ↔, →, ↑, ↓, ∠) -> /F3 (/Symbol + /ToUnicode)
      - Subscripts (₂, ₃) & Superscripts (⁺, ⁻) -> PDF `Ts` text rise at 0.66x size
      - Unrepresentable glyphs emit a visible `?` marker rather than silently disappearing into spaces.
    """
    base_font = "/F2" if bold else "/F1"
    runs: list[tuple[str, float, float, bytes]] = []

    def _push(fref: str, sz: float, rise: float, b: int) -> None:
        if runs and runs[-1][0] == fref and abs(runs[-1][1] - sz) < 1e-3 and abs(runs[-1][2] - rise) < 1e-3:
            runs[-1] = (fref, sz, rise, runs[-1][3] + bytes([b]))
        else:
            runs.append((fref, sz, rise, bytes([b])))

    for ch in text:
        code = ord(ch)
        if 0x20 <= code <= 0x7E:
            _push(base_font, fs_pt, 0.0, code)
        elif ch in _WINANSI_EXTRA:
            _push(base_font, fs_pt, 0.0, _WINANSI_EXTRA[ch])
        elif ch in _SYMBOL_MAP:
            _push("/F3", fs_pt, 0.0, _SYMBOL_MAP[ch][0])
        elif ch in _SUBSCRIPTS:
            _push(base_font, round(fs_pt * 0.66, 3), round(-fs_pt * 0.22, 3), ord(_SUBSCRIPTS[ch]))
        elif ch in _SUPERSCRIPTS:
            rep = _SUPERSCRIPTS[ch]
            if rep == "-":
                _push("/F3", round(fs_pt * 0.68, 3), round(fs_pt * 0.34, 3), 0x2D)
            else:
                _push(base_font, round(fs_pt * 0.68, 3), round(fs_pt * 0.34, 3), ord(rep))
        elif ch == "✓":
            _push(base_font, fs_pt, 0.0, ord("*"))
        elif ch == "⚠":
            _push(base_font, fs_pt, 0.0, ord("!"))
        elif ch in ("\n", "\r", "\t"):
            _push(base_font, fs_pt, 0.0, 0x20)
        else:
            try:
                enc = ch.encode("cp1252")
                if len(enc) == 1 and enc[0] >= 0x80:
                    _push(base_font, fs_pt, 0.0, enc[0])
                    continue
            except UnicodeEncodeError:
                pass
            # Visible fallback prevents silent loss of unknown scientific / non-Latin glyphs
            _push(base_font, fs_pt, 0.0, ord("?"))
    return runs


def _symbol_tounicode_cmap() -> bytes:
    """Attach a standard /ToUnicode CMap to /F3 (/Symbol) so Δ, π, κ, −, →, ↔ copy-paste cleanly as Unicode."""
    entries = sorted({(code, ord(ch)) for ch, (code, _) in _SYMBOL_MAP.items()})
    lines = [
        "/CIDInit /ProcSet findresource begin",
        "12 dict begin",
        "begincmap",
        "/CIDSystemInfo << /Registry (FigMOL) /Ordering (SymbolUCS) /Supplement 0 >> def",
        "/CMapName /FigMOL-Symbol-ToUnicode def",
        "/CMapType 2 def",
        "1 begincodespacerange",
        "<00> <FF>",
        "endcodespacerange",
        f"{len(entries)} beginbfchar",
    ]
    for code, uni in entries:
        lines.append(f"<{code:02X}> <{uni:04X}>")
    lines.extend(["endbfchar", "endcmap", "CMapName currentdict /CMap defineresource pop", "end", "end"])
    return ("\n".join(lines) + "\n").encode("ascii")


# ==============================================================================
# 2D AFFINE TRANSFORM HELPERS (SVG coordinate space: [a c e; b d f; 0 0 1])
# ==============================================================================

_IDENT_MAT: tuple[float, float, float, float, float, float] = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)


def _mat_mul(
    m1: tuple[float, float, float, float, float, float],
    m2: tuple[float, float, float, float, float, float],
) -> tuple[float, float, float, float, float, float]:
    a1, b1, c1, d1, e1, f1 = m1
    a2, b2, c2, d2, e2, f2 = m2
    return (
        a1 * a2 + c1 * b2,
        b1 * a2 + d1 * b2,
        a1 * c2 + c1 * d2,
        b1 * c2 + d1 * d2,
        a1 * e2 + c1 * f2 + e1,
        b1 * e2 + d1 * f2 + f1,
    )


def _mat_apply(m: tuple[float, float, float, float, float, float], x: float, y: float) -> tuple[float, float]:
    a, b, c, d, e, f = m
    return (a * x + c * y + e, b * x + d * y + f)


def _parse_svg_transform(raw: str | None) -> tuple[float, float, float, float, float, float]:
    """Compose SVG transform list (`translate`, `scale`, `rotate`, `skewX`, `skewY`, `matrix`) in exact SVG order."""
    if not raw or not raw.strip():
        return _IDENT_MAT
    mat = _IDENT_MAT
    for fn, args_s in _TRANSFORM_FN_RE.findall(raw):
        vals = [float(x) for x in _NUM_RE.findall(args_s)]
        fname = fn.lower()
        step = _IDENT_MAT
        if fname == "translate" and len(vals) >= 1:
            tx = vals[0]
            ty = vals[1] if len(vals) >= 2 else 0.0
            step = (1.0, 0.0, 0.0, 1.0, tx, ty)
        elif fname == "scale" and len(vals) >= 1:
            sx = vals[0]
            sy = vals[1] if len(vals) >= 2 else sx
            step = (sx, 0.0, 0.0, sy, 0.0, 0.0)
        elif fname == "rotate" and len(vals) >= 1:
            ang = math.radians(vals[0])
            ca, sa = math.cos(ang), math.sin(ang)
            if len(vals) >= 3:
                cx, cy = vals[1], vals[2]
                step = _mat_mul(_mat_mul((1.0, 0.0, 0.0, 1.0, cx, cy), (ca, sa, -sa, ca, 0.0, 0.0)), (1.0, 0.0, 0.0, 1.0, -cx, -cy))
            else:
                step = (ca, sa, -sa, ca, 0.0, 0.0)
        elif fname == "skewx" and len(vals) >= 1:
            step = (1.0, 0.0, math.tan(math.radians(vals[0])), 1.0, 0.0, 0.0)
        elif fname == "skewy" and len(vals) >= 1:
            step = (1.0, math.tan(math.radians(vals[0])), 0.0, 1.0, 0.0, 0.0)
        elif fname == "matrix" and len(vals) >= 6:
            step = (vals[0], vals[1], vals[2], vals[3], vals[4], vals[5])
        mat = _mat_mul(mat, step)
    return mat


def _svg_arc_to_cubics(
    x1: float,
    y1: float,
    rx_in: float,
    ry_in: float,
    phi_deg: float,
    large_arc: int,
    sweep: int,
    x2: float,
    y2: float,
) -> list[tuple[float, float, float, float, float, float]]:
    """W3C SVG 1.1 Appendix F.6.5 endpoint-to-center arc conversion into exact cubic Bezier segments in SVG space."""
    if math.hypot(x2 - x1, y2 - y1) < 1e-6 or rx_in == 0.0 or ry_in == 0.0:
        return []
    rx, ry = abs(rx_in), abs(ry_in)
    phi = math.radians(phi_deg % 360.0)
    cos_p, sin_p = math.cos(phi), math.sin(phi)
    dx2, dy2 = 0.5 * (x1 - x2), 0.5 * (y1 - y2)
    x1p = cos_p * dx2 + sin_p * dy2
    y1p = -sin_p * dx2 + cos_p * dy2

    lam = (x1p * x1p) / (rx * rx) + (y1p * y1p) / (ry * ry)
    if lam > 1.0:
        s_lam = math.sqrt(lam)
        rx *= s_lam
        ry *= s_lam

    num = max(0.0, rx * rx * ry * ry - rx * rx * y1p * y1p - ry * ry * x1p * x1p)
    den = rx * rx * y1p * y1p + ry * ry * x1p * x1p
    coef = math.sqrt(num / den) if den > 1e-12 else 0.0
    if large_arc == sweep:
        coef = -coef
    cxp = coef * (rx * y1p / ry)
    cyp = coef * (-ry * x1p / rx)
    cx = cos_p * cxp - sin_p * cyp + 0.5 * (x1 + x2)
    cy = sin_p * cxp + cos_p * cyp + 0.5 * (y1 + y2)

    def _angle(ux: float, uy: float, vx: float, vy: float) -> float:
        dot = ux * vx + uy * vy
        mag = math.hypot(ux, uy) * math.hypot(vx, vy)
        c_val = max(-1.0, min(1.0, dot / max(1e-12, mag)))
        ang = math.acos(c_val)
        return -ang if (ux * vy - uy * vx) < 0 else ang

    vx1, vy1 = (x1p - cxp) / rx, (y1p - cyp) / ry
    vx2, vy2 = (-x1p - cxp) / rx, (-y1p - cyp) / ry
    theta1 = _angle(1.0, 0.0, vx1, vy1)
    dtheta = _angle(vx1, vy1, vx2, vy2)
    if sweep == 0 and dtheta > 0:
        dtheta -= 2.0 * math.pi
    elif sweep == 1 and dtheta < 0:
        dtheta += 2.0 * math.pi

    n_seg = max(1, int(math.ceil(abs(dtheta) / (math.pi * 0.5))))
    delta = dtheta / n_seg
    alpha = (4.0 / 3.0) * math.tan(delta * 0.25)

    segs: list[tuple[float, float, float, float, float, float]] = []
    for k in range(n_seg):
        t0 = theta1 + k * delta
        t1 = t0 + delta
        c0, s0 = math.cos(t0), math.sin(t0)
        c1, s1 = math.cos(t1), math.sin(t1)

        def _pt(ux: float, uy: float) -> tuple[float, float]:
            ex, ey = rx * ux, ry * uy
            return (cos_p * ex - sin_p * ey + cx, sin_p * ex + cos_p * ey + cy)

        cp1 = _pt(c0 - alpha * s0, s0 + alpha * c0)
        cp2 = _pt(c1 + alpha * s1, s1 - alpha * c1)
        ep = _pt(c1, s1)
        segs.append((cp1[0], cp1[1], cp2[0], cp2[1], ep[0], ep[1]))
    return segs


def _tokenize_svg_path_with_arcs(d: str) -> list[str]:
    """Tokenize SVG path `d` including compact arc flag pairs without separators (e.g. `a5,5 0 0110,0`)."""
    raw_tokens: list[str] = []
    i = 0
    n = len(d)
    cmd = ""
    arg_idx = 0
    while i < n:
        ch = d[i]
        if ch in " \t\r\n,":
            i += 1
            continue
        if ch.isalpha() and ch not in ("e", "E"):
            cmd = ch
            raw_tokens.append(cmd)
            arg_idx = 0
            i += 1
            continue
        # For SVG Arc commands (`A`/`a`), arguments 3 and 4 (0-indexed) are single-digit binary flags (0 or 1)!
        if cmd in ("A", "a") and (arg_idx % 7) in (3, 4) and ch in ("0", "1"):
            raw_tokens.append(ch)
            arg_idx += 1
            i += 1
            continue
        m = _NUM_RE.match(d, i)
        if m:
            raw_tokens.append(m.group(0))
            arg_idx += 1
            i = m.end()
        else:
            i += 1
    return raw_tokens


class _PdfBuilder:
    """Minimal, strictly valid ISO 32000-1 PDF 1.4 binary writer with optional Illustrator OCG layers."""

    def __init__(self, title: str = "FigMOL Publication Figure") -> None:
        self._objs: list[bytes] = []
        self._title = title

    def reserve(self) -> int:
        self._objs.append(b"")
        return len(self._objs)

    def set_obj(self, obj_id: int, body: bytes) -> None:
        self._objs[obj_id - 1] = body

    def add_obj(self, body: bytes) -> int:
        self._objs.append(body)
        return len(self._objs)

    def add_stream(self, dict_entries: str, raw_bytes: bytes, compress: bool = True) -> int:
        data = zlib.compress(raw_bytes, level=6) if compress else raw_bytes
        filt = "/Filter /FlateDecode " if compress else ""
        extra = (dict_entries.strip() + " ") if dict_entries.strip() else ""
        body = f"<< {extra}{filt}/Length {len(data)} >>\nstream\n".encode("ascii") + data + b"\nendstream"
        return self.add_obj(body)

    def add_rgb_image(self, im: Image.Image, *, transparent: bool = False, bg_rgb: tuple[int, int, int] = (255, 255, 255)) -> int:
        rgba = im.convert("RGBA")
        w, h = rgba.size
        if not transparent:
            bg = Image.new("RGBA", (w, h), (*bg_rgb, 255))
            flat = Image.alpha_composite(bg, rgba).convert("RGB")
            return self.add_stream(
                f"/Type /XObject /Subtype /Image /Width {w} /Height {h} /ColorSpace /DeviceRGB /BitsPerComponent 8 /Interpolate true",
                flat.tobytes(),
                compress=True,
            )
        alpha = rgba.getchannel("A")
        bg_fill = Image.new("RGB", (w, h), bg_rgb)
        rgb_src = rgba.convert("RGB")
        mask_nz = alpha.point(lambda p: 255 if p > 0 else 0)
        bg_fill.paste(rgb_src, mask=mask_nz)
        smask_id = self.add_stream(
            f"/Type /XObject /Subtype /Image /Width {w} /Height {h} /ColorSpace /DeviceGray /BitsPerComponent 8",
            alpha.tobytes(),
            compress=True,
        )
        return self.add_stream(
            f"/Type /XObject /Subtype /Image /Width {w} /Height {h} /ColorSpace /DeviceRGB /BitsPerComponent 8 /Interpolate true /SMask {smask_id} 0 R",
            bg_fill.tobytes(),
            compress=True,
        )

    def register_standard_fonts(self) -> tuple[int, int, int]:
        f1 = self.add_obj(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>")
        f2 = self.add_obj(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>")
        to_uni_id = self.add_stream("", _symbol_tounicode_cmap(), compress=True)
        f3 = self.add_obj(
            f"<< /Type /Font /Subtype /Type1 /BaseFont /Symbol /ToUnicode {to_uni_id} 0 R >>".encode("ascii")
        )
        return f1, f2, f3

    def finish(self, catalog_id: int) -> bytes:
        now = datetime.now(UTC).strftime("D:%Y%m%d%H%M%SZ")
        info_id = self.add_obj(
            (
                f"<< /Title {_pdf_unicode_string(self._title)} "
                f"/Subject (Layered Vector PDF 1.4 - Standard-14 Helvetica/Symbol + /ToUnicode CMap) "
                f"/Creator (FigMOL v{__version__}) "
                f"/Producer (FigMOL Pure-Python PDF 1.4 Vector Engine) "
                f"/CreationDate ({now}) >>"
            ).encode("ascii")
        )
        buf = io.BytesIO()
        buf.write(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
        offsets: list[int] = [0]
        for idx, body in enumerate(self._objs, start=1):
            offsets.append(buf.tell())
            buf.write(f"{idx} 0 obj\n".encode("ascii"))
            buf.write(body)
            buf.write(b"\nendobj\n")
        xref_pos = buf.tell()
        buf.write(f"xref\n0 {len(self._objs) + 1}\n".encode("ascii"))
        buf.write(b"0000000000 65535 f \n")
        for off in offsets[1:]:
            buf.write(f"{off:010d} 00000 n \n".encode("ascii"))
        buf.write(
            f"trailer\n<< /Size {len(self._objs) + 1} /Root {catalog_id} 0 R /Info {info_id} 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode(
                "ascii"
            )
        )
        return buf.getvalue()


class _SvgToPdfStream:
    """Compile FigMOL's pure-vector SVG tree into exact PDF 1.4 drawing operators with affine transforms & OCG layers."""

    def __init__(self, target_x: float, target_y: float, target_w: float, target_h: float, svg_w: float, svg_h: float) -> None:
        self.ox = target_x
        self.oy = target_y
        self.tw = target_w
        self.th = target_h
        self.sx = target_w / max(1e-6, svg_w)
        self.sy = target_h / max(1e-6, svg_h)
        self.ops: list[str] = []
        self.extgstates: dict[tuple[float, float], str] = {}
        self.ocg_layers: dict[str, tuple[str, str]] = {}  # id -> (pdf_oc_name, display_name)

    def _pt(self, x: float, y: float, mat: tuple[float, float, float, float, float, float]) -> tuple[float, float]:
        tx, ty = _mat_apply(mat, x, y)
        return (self.ox + tx * self.sx, self.oy + self.th - ty * self.sy)

    def _scale_factor(self, mat: tuple[float, float, float, float, float, float]) -> float:
        a, b, c, d, _, _ = mat
        det = abs(a * d - b * c)
        return math.sqrt(det) if det > 1e-9 else 1.0

    def _gs_name(self, fill_a: float, stroke_a: float) -> str | None:
        fa = round(max(0.0, min(1.0, fill_a)), 3)
        sa = round(max(0.0, min(1.0, stroke_a)), 3)
        if fa >= 0.999 and sa >= 0.999:
            return None
        key = (fa, sa)
        if key not in self.extgstates:
            self.extgstates[key] = f"GS{len(self.extgstates) + 1}"
        return self.extgstates[key]

    def _paint_path(
        self,
        path_cmds: str,
        fill_raw: str | None,
        stroke_raw: str | None,
        sw_raw: str | None,
        dash_raw: str | None,
        cap_raw: str | None,
        opacity: float,
        fill_op: float,
        stroke_op: float,
        mat: tuple[float, float, float, float, float, float],
    ) -> None:
        fc, fa = _parse_color(fill_raw if fill_raw is not None else "#000000")
        sc, sa = _parse_color(stroke_raw)
        fa *= opacity * fill_op
        sa *= opacity * stroke_op
        do_fill = fc is not None and fa > 0.005
        do_stroke = sc is not None and sa > 0.005
        if not (do_fill or do_stroke):
            return

        m_scale = self._scale_factor(mat)
        self.ops.append("q")
        gs = self._gs_name(fa if do_fill else 1.0, sa if do_stroke else 1.0)
        if gs:
            self.ops.append(f"/{gs} gs")
        if do_fill and fc is not None:
            self.ops.append(f"{fc[0]:.4f} {fc[1]:.4f} {fc[2]:.4f} rg")
        if do_stroke and sc is not None:
            self.ops.append(f"{sc[0]:.4f} {sc[1]:.4f} {sc[2]:.4f} RG")
            sw = float(sw_raw or "1.0") * self.sx * m_scale
            # Print-safe 0.25 pt hairline floor (Adobe Illustrator / Nature preflight standard)
            self.ops.append(f"{max(0.25, sw):.3f} w")
            if cap_raw == "round":
                self.ops.append("1 J 1 j")
            if dash_raw and dash_raw.strip().lower() != "none":
                dvals = [float(p) * self.sx * m_scale for p in re.split(r"[\s,]+", dash_raw.strip()) if p]
                if dvals:
                    self.ops.append(f"[{' '.join(f'{v:.3f}' for v in dvals)}] 0 d")
        self.ops.append(path_cmds)
        if do_fill and do_stroke:
            self.ops.append("B")
        elif do_fill:
            self.ops.append("f")
        else:
            self.ops.append("S")
        self.ops.append("Q")

    def _emit_rect(self, el: ET.Element, parent_op: float, mat: tuple[float, float, float, float, float, float], inherited: dict[str, str]) -> None:
        x = float(el.attrib.get("x", "0"))
        y = float(el.attrib.get("y", "0"))
        w = float(el.attrib.get("width", "0"))
        h = float(el.attrib.get("height", "0"))
        if w <= 0 or h <= 0:
            return
        rx_s = el.attrib.get("rx")
        ry_s = el.attrib.get("ry")
        if rx_s is not None and ry_s is not None:
            rx, ry = float(rx_s or "0"), float(ry_s or "0")
        elif rx_s is not None:
            rx = ry = float(rx_s or "0")
        elif ry_s is not None:
            rx = ry = float(ry_s or "0")
        else:
            rx = ry = 0.0
        rx = min(max(0.0, rx), w * 0.5)
        ry = min(max(0.0, ry), h * 0.5)

        op = parent_op * float(el.attrib.get("opacity", "1"))
        fop = float(el.attrib.get("fill-opacity", inherited.get("fill-opacity", "1")))
        sop = float(el.attrib.get("stroke-opacity", inherited.get("stroke-opacity", "1")))

        def _p(sx: float, sy: float) -> str:
            px, py = self._pt(sx, sy, mat)
            return f"{px:.3f} {py:.3f}"

        x0, x1, y0, y1 = x, x + w, y, y + h
        if rx <= 0.15 and ry <= 0.15:
            path = f"{_p(x0, y0)} m {_p(x1, y0)} l {_p(x1, y1)} l {_p(x0, y1)} l h"
        else:
            kx, ky = BEZIER_K * rx, BEZIER_K * ry
            path = " ".join(
                [
                    f"{_p(x0 + rx, y0)} m",
                    f"{_p(x1 - rx, y0)} l",
                    f"{_p(x1 - rx + kx, y0)} {_p(x1, y0 + ry - ky)} {_p(x1, y0 + ry)} c",
                    f"{_p(x1, y1 - ry)} l",
                    f"{_p(x1, y1 - ry + ky)} {_p(x1 - rx + kx, y1)} {_p(x1 - rx, y1)} c",
                    f"{_p(x0 + rx, y1)} l",
                    f"{_p(x0 + rx - kx, y1)} {_p(x0, y1 - ry + ky)} {_p(x0, y1 - ry)} c",
                    f"{_p(x0, y0 + ry)} l",
                    f"{_p(x0, y0 + ry - ky)} {_p(x0 + rx - kx, y0)} {_p(x0 + rx, y0)} c h",
                ]
            )
        self._paint_path(
            path,
            el.attrib.get("fill", inherited.get("fill", "#000000")),
            el.attrib.get("stroke", inherited.get("stroke")),
            el.attrib.get("stroke-width", inherited.get("stroke-width")),
            el.attrib.get("stroke-dasharray", inherited.get("stroke-dasharray")),
            el.attrib.get("stroke-linecap", inherited.get("stroke-linecap")),
            op,
            fop,
            sop,
            mat,
        )

    def _emit_ellipse_or_circle(
        self, el: ET.Element, parent_op: float, mat: tuple[float, float, float, float, float, float], inherited: dict[str, str], is_ellipse: bool
    ) -> None:
        cx = float(el.attrib.get("cx", "0"))
        cy = float(el.attrib.get("cy", "0"))
        if is_ellipse:
            rx = float(el.attrib.get("rx", "0"))
            ry = float(el.attrib.get("ry", "0"))
        else:
            rx = ry = float(el.attrib.get("r", "0"))
        if rx <= 0 or ry <= 0:
            return
        kx, ky = BEZIER_K * rx, BEZIER_K * ry

        def _p(sx: float, sy: float) -> str:
            px, py = self._pt(sx, sy, mat)
            return f"{px:.3f} {py:.3f}"

        path = " ".join(
            [
                f"{_p(cx + rx, cy)} m",
                f"{_p(cx + rx, cy + ky)} {_p(cx + kx, cy + ry)} {_p(cx, cy + ry)} c",
                f"{_p(cx - kx, cy + ry)} {_p(cx - rx, cy + ky)} {_p(cx - rx, cy)} c",
                f"{_p(cx - rx, cy - ky)} {_p(cx - kx, cy - ry)} {_p(cx, cy - ry)} c",
                f"{_p(cx + kx, cy - ry)} {_p(cx + rx, cy - ky)} {_p(cx + rx, cy)} c h",
            ]
        )
        self._paint_path(
            path,
            el.attrib.get("fill", inherited.get("fill", "#000000")),
            el.attrib.get("stroke", inherited.get("stroke")),
            el.attrib.get("stroke-width", inherited.get("stroke-width")),
            el.attrib.get("stroke-dasharray", inherited.get("stroke-dasharray")),
            el.attrib.get("stroke-linecap", inherited.get("stroke-linecap")),
            parent_op * float(el.attrib.get("opacity", "1")),
            float(el.attrib.get("fill-opacity", inherited.get("fill-opacity", "1"))),
            float(el.attrib.get("stroke-opacity", inherited.get("stroke-opacity", "1"))),
            mat,
        )

    def _emit_line(self, el: ET.Element, parent_op: float, mat: tuple[float, float, float, float, float, float], inherited: dict[str, str]) -> None:
        x1, y1 = float(el.attrib.get("x1", "0")), float(el.attrib.get("y1", "0"))
        x2, y2 = float(el.attrib.get("x2", "0")), float(el.attrib.get("y2", "0"))
        p1x, p1y = self._pt(x1, y1, mat)
        p2x, p2y = self._pt(x2, y2, mat)
        path = f"{p1x:.3f} {p1y:.3f} m {p2x:.3f} {p2y:.3f} l"
        self._paint_path(
            path,
            "none",
            el.attrib.get("stroke", inherited.get("stroke", "#000000")),
            el.attrib.get("stroke-width", inherited.get("stroke-width")),
            el.attrib.get("stroke-dasharray", inherited.get("stroke-dasharray")),
            el.attrib.get("stroke-linecap", inherited.get("stroke-linecap")),
            parent_op * float(el.attrib.get("opacity", "1")),
            1.0,
            float(el.attrib.get("stroke-opacity", inherited.get("stroke-opacity", "1"))),
            mat,
        )

    def _emit_poly(
        self, el: ET.Element, parent_op: float, mat: tuple[float, float, float, float, float, float], inherited: dict[str, str], close: bool
    ) -> None:
        nums = [float(x) for x in _NUM_RE.findall(el.attrib.get("points", ""))]
        if len(nums) < 4:
            return
        cmds: list[str] = []
        for idx in range(0, len(nums) - 1, 2):
            px, py = self._pt(nums[idx], nums[idx + 1], mat)
            cmds.append(f"{px:.3f} {py:.3f} {'m' if idx == 0 else 'l'}")
        if close:
            cmds.append("h")
        self._paint_path(
            " ".join(cmds),
            el.attrib.get("fill", inherited.get("fill", "#000000" if close else "none")),
            el.attrib.get("stroke", inherited.get("stroke")),
            el.attrib.get("stroke-width", inherited.get("stroke-width")),
            el.attrib.get("stroke-dasharray", inherited.get("stroke-dasharray")),
            el.attrib.get("stroke-linecap", inherited.get("stroke-linecap")),
            parent_op * float(el.attrib.get("opacity", "1")),
            float(el.attrib.get("fill-opacity", inherited.get("fill-opacity", "1"))),
            float(el.attrib.get("stroke-opacity", inherited.get("stroke-opacity", "1"))),
            mat,
        )

    def _emit_path(self, el: ET.Element, parent_op: float, mat: tuple[float, float, float, float, float, float], inherited: dict[str, str]) -> None:
        d = el.attrib.get("d", "")
        tokens = _tokenize_svg_path_with_arcs(d)
        if not tokens:
            return
        cmds: list[str] = []
        i = 0
        cmd = ""
        prev_cmd = ""
        cx, cy = 0.0, 0.0
        sx0, sy0 = 0.0, 0.0
        last_c2x, last_c2y = 0.0, 0.0
        last_qx, last_qy = 0.0, 0.0
        n = len(tokens)

        def _f() -> float:
            nonlocal i
            v = float(tokens[i])
            i += 1
            return v

        def _p(sx: float, sy: float) -> str:
            px, py = self._pt(sx, sy, mat)
            return f"{px:.3f} {py:.3f}"

        while i < n:
            if tokens[i].isalpha():
                cmd = tokens[i]
                i += 1
            if cmd in ("M", "m"):
                x, y = _f(), _f()
                if cmd == "m":
                    x += cx
                    y += cy
                cx, cy, sx0, sy0 = x, y, x, y
                cmds.append(f"{_p(cx, cy)} m")
                prev_cmd = cmd
                cmd = "L" if cmd == "M" else "l"
            elif cmd in ("L", "l"):
                x, y = _f(), _f()
                if cmd == "l":
                    x += cx
                    y += cy
                cx, cy = x, y
                cmds.append(f"{_p(cx, cy)} l")
                prev_cmd = cmd
            elif cmd in ("H", "h"):
                x = _f() + (cx if cmd == "h" else 0.0)
                cx = x
                cmds.append(f"{_p(cx, cy)} l")
                prev_cmd = cmd
            elif cmd in ("V", "v"):
                y = _f() + (cy if cmd == "v" else 0.0)
                cy = y
                cmds.append(f"{_p(cx, cy)} l")
                prev_cmd = cmd
            elif cmd in ("C", "c"):
                x1, y1, x2, y2, x, y = _f(), _f(), _f(), _f(), _f(), _f()
                if cmd == "c":
                    x1, y1, x2, y2, x, y = x1 + cx, y1 + cy, x2 + cx, y2 + cy, x + cx, y + cy
                cmds.append(f"{_p(x1, y1)} {_p(x2, y2)} {_p(x, y)} c")
                last_c2x, last_c2y = x2, y2
                cx, cy = x, y
                prev_cmd = cmd
            elif cmd in ("S", "s"):
                # Smooth cubic Bezier: reflect previous C/S second control point across current point
                if prev_cmd in ("C", "c", "S", "s"):
                    x1, y1 = 2.0 * cx - last_c2x, 2.0 * cy - last_c2y
                else:
                    x1, y1 = cx, cy
                x2, y2, x, y = _f(), _f(), _f(), _f()
                if cmd == "s":
                    x2, y2, x, y = x2 + cx, y2 + cy, x + cx, y + cy
                cmds.append(f"{_p(x1, y1)} {_p(x2, y2)} {_p(x, y)} c")
                last_c2x, last_c2y = x2, y2
                cx, cy = x, y
                prev_cmd = cmd
            elif cmd in ("Q", "q"):
                qx, qy, x, y = _f(), _f(), _f(), _f()
                if cmd == "q":
                    qx, qy, x, y = qx + cx, qy + cy, x + cx, y + cy
                c1x, c1y = cx + (2.0 / 3.0) * (qx - cx), cy + (2.0 / 3.0) * (qy - cy)
                c2x, c2y = x + (2.0 / 3.0) * (qx - x), y + (2.0 / 3.0) * (qy - y)
                cmds.append(f"{_p(c1x, c1y)} {_p(c2x, c2y)} {_p(x, y)} c")
                last_qx, last_qy = qx, qy
                cx, cy = x, y
                prev_cmd = cmd
            elif cmd in ("T", "t"):
                # Smooth quadratic Bezier: reflect previous Q/T control point across current point
                if prev_cmd in ("Q", "q", "T", "t"):
                    qx, qy = 2.0 * cx - last_qx, 2.0 * cy - last_qy
                else:
                    qx, qy = cx, cy
                x, y = _f(), _f()
                if cmd == "t":
                    x += cx
                    y += cy
                c1x, c1y = cx + (2.0 / 3.0) * (qx - cx), cy + (2.0 / 3.0) * (qy - cy)
                c2x, c2y = x + (2.0 / 3.0) * (qx - x), y + (2.0 / 3.0) * (qy - y)
                cmds.append(f"{_p(c1x, c1y)} {_p(c2x, c2y)} {_p(x, y)} c")
                last_qx, last_qy = qx, qy
                cx, cy = x, y
                prev_cmd = cmd
            elif cmd in ("A", "a"):
                rx, ry, rot, large, sweep, x, y = _f(), _f(), _f(), int(_f()), int(_f()), _f(), _f()
                if cmd == "a":
                    x += cx
                    y += cy
                for c1x, c1y, c2x, c2y, ex, ey in _svg_arc_to_cubics(cx, cy, rx, ry, rot, large, sweep, x, y):
                    cmds.append(f"{_p(c1x, c1y)} {_p(c2x, c2y)} {_p(ex, ey)} c")
                cx, cy = x, y
                prev_cmd = cmd
            elif cmd in ("Z", "z"):
                cmds.append("h")
                cx, cy = sx0, sy0
                prev_cmd = cmd
                cmd = ""
            else:
                break

        if cmds:
            self._paint_path(
                " ".join(cmds),
                el.attrib.get("fill", inherited.get("fill", "none")),
                el.attrib.get("stroke", inherited.get("stroke")),
                el.attrib.get("stroke-width", inherited.get("stroke-width")),
                el.attrib.get("stroke-dasharray", inherited.get("stroke-dasharray")),
                el.attrib.get("stroke-linecap", inherited.get("stroke-linecap")),
                parent_op * float(el.attrib.get("opacity", "1")),
                float(el.attrib.get("fill-opacity", inherited.get("fill-opacity", "1"))),
                float(el.attrib.get("stroke-opacity", inherited.get("stroke-opacity", "1"))),
                mat,
            )

    def _emit_text(self, el: ET.Element, parent_op: float, mat: tuple[float, float, float, float, float, float], inherited: dict[str, str]) -> None:
        raw_txt = "".join(el.itertext())
        if not raw_txt.strip():
            return
        x = float(el.attrib.get("x", "0"))
        y = float(el.attrib.get("y", "0"))
        fs_raw = el.attrib.get("font-size", inherited.get("font-size", "12"))
        fs_svg = float(str(fs_raw).replace("px", "").replace("pt", "") or "12")
        fs_pt = fs_svg * self.sx
        fw = str(el.attrib.get("font-weight", inherited.get("font-weight", "400"))).lower()
        bold = fw in ("bold", "600", "700", "800", "900")
        anchor = el.attrib.get("text-anchor", inherited.get("text-anchor", "start")).strip().lower()
        fc, fa = _parse_color(el.attrib.get("fill", inherited.get("fill", "#0F172A")))
        fa *= parent_op * float(el.attrib.get("opacity", "1"))
        if fc is None or fa <= 0.005:
            return

        w_pt = _measure_text_pt(raw_txt, fs_pt, bold=bold)
        anchor_frac = 0.5 if anchor == "middle" else (1.0 if anchor == "end" else 0.0)
        tx, ty = self._pt(x, y, mat)
        # Convert SVG affine linear part [a c; b d] into PDF Y-up coordinates
        a, b, c, d, _, _ = mat
        pa, pb, pc, pd = a, -b * (self.sy / max(1e-6, self.sx)), -c * (self.sx / max(1e-6, self.sy)), d
        # Apply horizontal anchor shift along the transformed local X baseline vector (pa, pb)
        shift = anchor_frac * w_pt
        tx -= shift * pa
        ty -= shift * pb
        tm_op = f"{pa:.5f} {pb:.5f} {pc:.5f} {pd:.5f} {tx:.3f} {ty:.3f} Tm"

        runs = _split_scientific_runs(raw_txt, fs_pt, bold=bold)
        self.ops.append("q")
        gs = self._gs_name(fa, 1.0)
        if gs:
            self.ops.append(f"/{gs} gs")
        self.ops.append(f"{fc[0]:.4f} {fc[1]:.4f} {fc[2]:.4f} rg")
        self.ops.append(f"BT {tm_op}")
        cur_rise = 0.0
        for fref, r_sz, r_rise, r_bytes in runs:
            if abs(r_rise - cur_rise) > 1e-3:
                self.ops.append(f"{r_rise:.3f} Ts")
                cur_rise = r_rise
            self.ops.append(f"{fref} {r_sz:.3f} Tf {_pdf_escape_bytes(r_bytes)} Tj")
        if abs(cur_rise) > 1e-3:
            self.ops.append("0 Ts")
        self.ops.append("ET Q")

    def walk(
        self,
        node: ET.Element,
        parent_op: float = 1.0,
        parent_mat: tuple[float, float, float, float, float, float] = _IDENT_MAT,
        parent_style: dict[str, str] | None = None,
    ) -> None:
        tag = node.tag.split("}")[-1].lower()
        local_mat = _parse_svg_transform(node.attrib.get("transform"))
        mat = _mat_mul(parent_mat, local_mat) if local_mat != _IDENT_MAT else parent_mat
        inherited = dict(parent_style or {})
        for k in ("fill", "stroke", "stroke-width", "stroke-dasharray", "stroke-linecap", "fill-opacity", "stroke-opacity", "font-size", "font-weight", "text-anchor"):
            if k in node.attrib:
                inherited[k] = node.attrib[k]

        if tag in ("svg", "g"):
            op = parent_op * float(node.attrib.get("opacity", "1"))
            gid = (node.attrib.get("id") or "").strip()
            oc_opened = False
            if tag == "g" and gid in _NAMED_OCG_IDS:
                if gid not in self.ocg_layers:
                    self.ocg_layers[gid] = (f"OC{len(self.ocg_layers) + 1}", _NAMED_OCG_IDS[gid])
                self.ops.append(f"/OC /{self.ocg_layers[gid][0]} BDC")
                oc_opened = True
            for child in node:
                self.walk(child, op, mat, inherited)
            if oc_opened:
                self.ops.append("EMC")
        elif tag == "rect":
            self._emit_rect(node, parent_op, mat, inherited)
        elif tag == "circle":
            self._emit_ellipse_or_circle(node, parent_op, mat, inherited, is_ellipse=False)
        elif tag == "ellipse":
            self._emit_ellipse_or_circle(node, parent_op, mat, inherited, is_ellipse=True)
        elif tag == "line":
            self._emit_line(node, parent_op, mat, inherited)
        elif tag == "polygon":
            self._emit_poly(node, parent_op, mat, inherited, close=True)
        elif tag == "polyline":
            self._emit_poly(node, parent_op, mat, inherited, close=False)
        elif tag == "path":
            self._emit_path(node, parent_op, mat, inherited)
        elif tag == "text":
            self._emit_text(node, parent_op, mat, inherited)


def _wrap_text(text: str, max_w_pt: float, fs_pt: float, bold: bool = False) -> list[str]:
    """Word-wrap text accurately using AFM advance widths (handles ultra-long tokens gracefully without clipping!)."""
    words = text.split()
    lines: list[str] = []
    cur = ""
    for w in words:
        cand = f"{cur} {w}".strip()
        if not cur or _measure_text_pt(cand, fs_pt, bold=bold) <= max_w_pt:
            cur = cand
        else:
            lines.append(cur)
            if _measure_text_pt(w, fs_pt, bold=bold) <= max_w_pt:
                cur = w
            else:
                # Hard-break an overly long continuous token (e.g. long filename/flag) so nothing crosses margin
                part = ""
                for ch in w:
                    if part and _measure_text_pt(part + ch, fs_pt, bold=bold) > max_w_pt:
                        lines.append(part)
                        part = ch
                    else:
                        part += ch
                cur = part
    if cur:
        lines.append(cur)
    return lines or [""]


def _emit_pdf_text_line(
    ops: list[str], x: float, y: float, text: str, fs_pt: float, rgb: tuple[float, float, float], bold: bool = False, align: str = "left"
) -> None:
    if not text:
        return
    w = _measure_text_pt(text, fs_pt, bold=bold)
    tx = x - 0.5 * w if align == "center" else (x - w if align == "right" else x)
    runs = _split_scientific_runs(text, fs_pt, bold=bold)
    ops.append(f"q {rgb[0]:.4f} {rgb[1]:.4f} {rgb[2]:.4f} rg BT 1 0 0 1 {tx:.3f} {y:.3f} Tm")
    cur_rise = 0.0
    for fref, r_sz, r_rise, r_bytes in runs:
        if abs(r_rise - cur_rise) > 1e-3:
            ops.append(f"{r_rise:.3f} Ts")
            cur_rise = r_rise
        ops.append(f"{fref} {r_sz:.3f} Tf {_pdf_escape_bytes(r_bytes)} Tj")
    if abs(cur_rise) > 1e-3:
        ops.append("0 Ts")
    ops.append("ET Q")


def compose_vector_pdf_bytes(
    layer_3d_png: bytes | Image.Image,
    svg_text: str,
    *,
    width_mm: float = 175.0,
    height_mm: float = 98.0,
    background_hex: str = "#FFFFFF",
    transparent_bg: bool = False,
    title: str = "FigMOL Publication Figure",
) -> bytes:
    """Compile a 1-page exact physical-size (mm -> pt) Publication Vector PDF 1.4 with Illustrator OCG layers."""
    rgba = _open_safe_rgba(layer_3d_png)
    total_w, total_h = rgba.size

    root = _parse_safe_svg(svg_text)
    svg_w = float(root.attrib.get("width", str(total_w)).replace("px", ""))
    svg_h = float(root.attrib.get("height", str(total_h)).replace("px", ""))

    page_w_pt = max(72.0, width_mm * MM_TO_PT)
    page_h_pt = max(72.0, height_mm * MM_TO_PT)

    bg_rgb_f, _ = _parse_color(background_hex)
    bg_rgb_f = bg_rgb_f or (1.0, 1.0, 1.0)
    bg_rgb_u8 = (int(round(bg_rgb_f[0] * 255)), int(round(bg_rgb_f[1] * 255)), int(round(bg_rgb_f[2] * 255)))

    pdf = _PdfBuilder(title=title)
    catalog_id = pdf.reserve()
    pages_id = pdf.reserve()
    f1, f2, f3 = pdf.register_standard_fonts()

    # Alpha-only bounding box crop (ignores non-zero RGB inside fully transparent pixels!)
    bbox = rgba.getchannel("A").getbbox()
    page_ops: list[str] = []
    if not transparent_bg:
        page_ops.append(f"{bg_rgb_f[0]:.4f} {bg_rgb_f[1]:.4f} {bg_rgb_f[2]:.4f} rg 0 0 {page_w_pt:.3f} {page_h_pt:.3f} re f")

    xobj_entries: list[str] = []
    if bbox is not None:
        x0, y0, x1, y1 = bbox
        cropped = rgba.crop(bbox)
        img_id = pdf.add_rgb_image(cropped, transparent=transparent_bg, bg_rgb=bg_rgb_u8)
        xobj_entries.append(f"/Im3D {img_id} 0 R")
        sx_im = page_w_pt / max(1, total_w)
        sy_im = page_h_pt / max(1, total_h)
        ix_pt = x0 * sx_im
        iy_pt = page_h_pt - y1 * sy_im
        iw_pt = (x1 - x0) * sx_im
        ih_pt = (y1 - y0) * sy_im
        page_ops.append(f"q {iw_pt:.4f} 0 0 {ih_pt:.4f} {ix_pt:.4f} {iy_pt:.4f} cm /Im3D Do Q")

    svg_compiler = _SvgToPdfStream(0.0, 0.0, page_w_pt, page_h_pt, svg_w, svg_h)
    svg_compiler.walk(root)
    page_ops.extend(svg_compiler.ops)

    gs_entries: list[str] = []
    for (fa, sa), name in svg_compiler.extgstates.items():
        gs_id = pdf.add_obj(f"<< /Type /ExtGState /ca {fa:.3f} /CA {sa:.3f} >>".encode("ascii"))
        gs_entries.append(f"/{name} {gs_id} 0 R")

    ocg_prop_entries: list[str] = []
    ocg_ids: list[int] = []
    for _gid, (oc_name, disp_name) in svg_compiler.ocg_layers.items():
        ocg_id = pdf.add_obj(f"<< /Type /OCG /Name {_pdf_unicode_string(disp_name)} >>".encode("ascii"))
        ocg_ids.append(ocg_id)
        ocg_prop_entries.append(f"/{oc_name} {ocg_id} 0 R")

    content_id = pdf.add_stream("", ("\n".join(page_ops) + "\n").encode("ascii"), compress=True)
    xobj_str = f"/XObject << {' '.join(xobj_entries)} >> " if xobj_entries else ""
    gs_str = f"/ExtGState << {' '.join(gs_entries)} >> " if gs_entries else ""
    prop_str = f"/Properties << {' '.join(ocg_prop_entries)} >> " if ocg_prop_entries else ""
    page_id = pdf.add_obj(
        (
            f"<< /Type /Page /Parent {pages_id} 0 R "
            f"/MediaBox [0 0 {page_w_pt:.3f} {page_h_pt:.3f}] /CropBox [0 0 {page_w_pt:.3f} {page_h_pt:.3f}] "
            f"/Resources << /Font << /F1 {f1} 0 R /F2 {f2} 0 R /F3 {f3} 0 R >> {xobj_str}{gs_str}{prop_str}>> "
            f"/Contents {content_id} 0 R >>"
        ).encode("ascii")
    )
    pdf.set_obj(pages_id, f"<< /Type /Pages /Kids [{page_id} 0 R] /Count 1 >>".encode("ascii"))
    if ocg_ids:
        refs = " ".join(f"{oid} 0 R" for oid in ocg_ids)
        oc_props = f" /OCProperties << /OCGs [{refs}] /D << /ON [{refs}] /Order [{refs}] >> >>"
    else:
        oc_props = ""
    pdf.set_obj(catalog_id, f"<< /Type /Catalog /Pages {pages_id} 0 R{oc_props} >>".encode("ascii"))
    return pdf.finish(catalog_id)


def compose_manuscript_sheet_pdf_bytes(
    layer_3d_png: bytes | Image.Image,
    svg_text: str,
    *,
    width_mm: float,
    height_mm: float,
    background_hex: str,
    title: str,
    subtitle: str,
    caption_text: str,
    methods_text: str,
    equivalent_cli: str,
    contacts_rows: list[list[str]],
    diff_summary: dict[str, Any] | None = None,
    diff_rows: list[list[str]] | None = None,
) -> bytes:
    """Compile a multi-page A4 Publication Review Sheet PDF with zero silent text truncation.

    Layout:
      - Page 1: Editorial header + physical-scale vector figure (capped to A4 printable width) + flowing Caption.
      - Page 2+: Auto-paginated Supplementary Table S1 (right-aligned numeric columns, clean heading/subtitle).
      - Optional Δ-Diff Comparison Table (every emitted diff row paginated cleanly).
      - Flowing Publication Methods & complete untruncated Reproducible CLI (spills onto extra pages if needed).
    """
    rgba = _open_safe_rgba(layer_3d_png)
    total_w, total_h = rgba.size

    root = _parse_safe_svg(svg_text)
    svg_w = float(root.attrib.get("width", str(total_w)).replace("px", ""))
    svg_h = float(root.attrib.get("height", str(total_h)).replace("px", ""))

    bg_rgb_f, _ = _parse_color(background_hex)
    bg_rgb_f = bg_rgb_f or (1.0, 1.0, 1.0)
    bg_rgb_u8 = (int(round(bg_rgb_f[0] * 255)), int(round(bg_rgb_f[1] * 255)), int(round(bg_rgb_f[2] * 255)))

    pdf = _PdfBuilder(title=f"{title} — Manuscript Figure Sheet")
    catalog_id = pdf.reserve()
    pages_id = pdf.reserve()
    f1, f2, f3 = pdf.register_standard_fonts()

    margin = 42.0
    content_w = A4_W_PT - 2 * margin
    bottom_guard = 58.0
    ink = (0.078, 0.082, 0.094)
    body_ink = (0.20, 0.23, 0.29)
    muted = (0.38, 0.41, 0.47)
    accent = (0.043, 0.42, 0.796)
    line_col = (0.86, 0.88, 0.91)

    # Collect per-page (ops, extra_resources_dict_str) so we can stamp accurate "Page X of N" at the end
    pages_draft: list[tuple[list[str], str]] = []

    def _new_a4_page(heading: str, sub_lines: list[str] | None = None) -> tuple[list[str], float]:
        ops: list[str] = [
            f"1 1 1 rg 0 0 {A4_W_PT:.3f} {A4_H_PT:.3f} re f",
            f"{accent[0]:.4f} {accent[1]:.4f} {accent[2]:.4f} rg 0 {A4_H_PT - 5.0:.3f} {A4_W_PT:.3f} 5.0 re f",
        ]
        y = A4_H_PT - 34.0
        for h_ln in _wrap_text(heading, content_w, 12.0, bold=True):
            _emit_pdf_text_line(ops, margin, y, h_ln, 12.0, ink, bold=True)
            y -= 15.0
        if sub_lines:
            for s_ln in sub_lines:
                _emit_pdf_text_line(ops, margin, y, s_ln, 8.2, muted)
                y -= 11.2
        y -= 4.0
        ops.append(f"{line_col[0]:.3f} {line_col[1]:.3f} {line_col[2]:.3f} RG 0.55 w {margin:.1f} {y:.1f} m {A4_W_PT - margin:.1f} {y:.1f} l S")
        return ops, y - 14.0

    # --- PAGE 1: Editorial Header + Physical-Scale Vector Figure + Flowing Auto Caption ---
    p1_ops: list[str] = [
        f"1 1 1 rg 0 0 {A4_W_PT:.3f} {A4_H_PT:.3f} re f",
        f"{accent[0]:.4f} {accent[1]:.4f} {accent[2]:.4f} rg 0 {A4_H_PT - 5.0:.3f} {A4_W_PT:.3f} 5.0 re f",
    ]
    y1 = A4_H_PT - 34.0
    for t_ln in _wrap_text(title, content_w, 13.5, bold=True)[:2]:
        _emit_pdf_text_line(p1_ops, margin, y1, t_ln, 13.5, ink, bold=True)
        y1 -= 16.0
    for s_ln in _wrap_text(subtitle, content_w, 8.6)[:2]:
        _emit_pdf_text_line(p1_ops, margin, y1, s_ln, 8.6, muted)
        y1 -= 11.2
    y1 -= 3.0
    p1_ops.append(f"{line_col[0]:.3f} {line_col[1]:.3f} {line_col[2]:.3f} RG 0.6 w {margin:.1f} {y1:.1f} m {A4_W_PT - margin:.1f} {y1:.1f} l S")

    # Honor true physical journal width (e.g. 85 mm stays 85 mm, 175 mm fits printable A4 width without distortion!)
    aspect = max(0.25, width_mm / max(1.0, height_mm))
    phys_w_pt = max(120.0, width_mm * MM_TO_PT)
    fig_w = min(content_w, phys_w_pt)
    fig_h = fig_w / aspect
    max_fig_h = min(430.0, max(180.0, y1 - 220.0))
    if fig_h > max_fig_h:
        fig_h = max_fig_h
        fig_w = fig_h * aspect
    fig_x = margin + 0.5 * (content_w - fig_w)
    fig_y = y1 - 14.0 - fig_h

    p1_ops.append(
        f"{bg_rgb_f[0]:.4f} {bg_rgb_f[1]:.4f} {bg_rgb_f[2]:.4f} rg "
        f"{line_col[0]:.3f} {line_col[1]:.3f} {line_col[2]:.3f} RG 0.6 w "
        f"{fig_x:.3f} {fig_y:.3f} {fig_w:.3f} {fig_h:.3f} re B"
    )
    xobj_entries: list[str] = []
    bbox = rgba.getchannel("A").getbbox()
    if bbox is not None:
        x0, y0, x1, y1_im = bbox
        img_id = pdf.add_rgb_image(rgba.crop(bbox), transparent=False, bg_rgb=bg_rgb_u8)
        xobj_entries.append(f"/Im3D {img_id} 0 R")
        sx_im, sy_im = fig_w / max(1, total_w), fig_h / max(1, total_h)
        ix_pt = fig_x + x0 * sx_im
        iy_pt = fig_y + fig_h - y1_im * sy_im
        p1_ops.append(f"q {(x1 - x0) * sx_im:.4f} 0 0 {(y1_im - y0) * sy_im:.4f} {ix_pt:.4f} {iy_pt:.4f} cm /Im3D Do Q")

    svg_c = _SvgToPdfStream(fig_x, fig_y, fig_w, fig_h, svg_w, svg_h)
    svg_c.walk(root)
    p1_ops.extend(svg_c.ops)

    # Flowing Publication Caption (continues onto an overflow page if extraordinarily long — zero silent loss!)
    cur_y = fig_y - 22.0
    _emit_pdf_text_line(p1_ops, margin, cur_y, "Figure Caption (Auto-Generated from FigMOL Verified Metrics)", 9.5, ink, bold=True)
    cur_y -= 14.0
    cap_lines = _wrap_text(caption_text, content_w, 8.8)
    cap_spill: list[str] = []
    for ln in cap_lines:
        if cur_y < bottom_guard + 8.0:
            cap_spill.append(ln)
        else:
            _emit_pdf_text_line(p1_ops, margin, cur_y, ln, 8.8, body_ink)
            cur_y -= 12.2

    gs_entries: list[str] = []
    for (fa, sa), name in svg_c.extgstates.items():
        gs_id = pdf.add_obj(f"<< /Type /ExtGState /ca {fa:.3f} /CA {sa:.3f} >>".encode("ascii"))
        gs_entries.append(f"/{name} {gs_id} 0 R")
    ocg_prop_entries: list[str] = []
    ocg_ids: list[int] = []
    for _gid, (oc_name, disp_name) in svg_c.ocg_layers.items():
        ocg_id = pdf.add_obj(f"<< /Type /OCG /Name {_pdf_unicode_string(disp_name)} >>".encode("ascii"))
        ocg_ids.append(ocg_id)
        ocg_prop_entries.append(f"/{oc_name} {ocg_id} 0 R")
    xobj_str = f"/XObject << {' '.join(xobj_entries)} >> " if xobj_entries else ""
    gs_str = f"/ExtGState << {' '.join(gs_entries)} >> " if gs_entries else ""
    prop_str = f"/Properties << {' '.join(ocg_prop_entries)} >> " if ocg_prop_entries else ""
    pages_draft.append((p1_ops, f"{xobj_str}{gs_str}{prop_str}"))

    if cap_spill:
        spill_ops, sy = _new_a4_page("Figure Caption (continued)", _wrap_text(title, content_w, 8.2))
        for ln in cap_spill:
            if sy < bottom_guard:
                pages_draft.append((spill_ops, ""))
                spill_ops, sy = _new_a4_page("Figure Caption (continued)", _wrap_text(title, content_w, 8.2))
            _emit_pdf_text_line(spill_ops, margin, sy, ln, 8.8, body_ink)
            sy -= 12.2
        pages_draft.append((spill_ops, ""))

    # --- PAGE 2+: Paginated Native Vector Supplementary Table S1 ---
    headers = ["Type", "Partner", "Partner atom", "Receptor", "Receptor atom", "Dist (Å)", "Angles (°)", "ΔSASA", "Evidence"]
    weights = [1.10, 1.25, 0.92, 1.25, 0.92, 0.88, 1.16, 0.78, 1.08]
    right_cols = {5, 7}  # Right-align numeric Dist (Å) and ΔSASA
    w_sum = sum(weights)
    col_ws = [content_w * (w / w_sum) for w in weights]
    col_xs = [margin]
    for cw in col_ws[:-1]:
        col_xs.append(col_xs[-1] + cw)

    row_h = 16.5
    rows_per_page = 34
    chunks = [contacts_rows[i : i + rows_per_page] for i in range(0, len(contacts_rows), rows_per_page)] if contacts_rows else [[]]

    last_table_ops: list[str] = []
    last_table_y = A4_H_PT - 120.0
    for c_idx, chunk in enumerate(chunks):
        heading = "Supplementary Table S1. Interface Contacts" + (f" (continued, part {c_idx + 1})" if c_idx > 0 else "")
        sub_text = f"{title} · Showing {len(chunk)} of {len(contacts_rows)} detected contacts · synchronized with FigMOL figure."
        p_ops, y_top = _new_a4_page(heading, _wrap_text(sub_text, content_w, 8.2))

        # Table header bar
        p_ops.append(f"0.078 0.094 0.145 rg {margin:.2f} {y_top - 18.0:.2f} {content_w:.2f} 18.0 re f")
        for c_i, (cx, cw, h_txt) in enumerate(zip(col_xs, col_ws, headers, strict=True)):
            if c_i in right_cols:
                _emit_pdf_text_line(p_ops, cx + cw - 4.0, y_top - 12.5, h_txt, 7.2, (1.0, 1.0, 1.0), bold=True, align="right")
            else:
                _emit_pdf_text_line(p_ops, cx + 4.0, y_top - 12.5, h_txt, 7.2, (1.0, 1.0, 1.0), bold=True)

        y_row = y_top - 18.0
        if not chunk:
            y_row -= row_h + 4.0
            p_ops.append(f"0.968 0.972 0.980 rg {margin:.2f} {y_row:.2f} {content_w:.2f} {row_h + 4.0:.2f} re f")
            p_ops.append(f"0.90 0.91 0.93 RG 0.35 w {margin:.2f} {y_row:.2f} m {margin + content_w:.2f} {y_row:.2f} l S")
            _emit_pdf_text_line(
                p_ops,
                margin + 0.5 * content_w,
                y_row + 6.5,
                "No non-covalent interface contacts detected under current thresholds.",
                8.0,
                muted,
                align="center",
            )
        else:
            for r_i, row in enumerate(chunk):
                y_row -= row_h
                if r_i % 2 == 1:
                    p_ops.append(f"0.968 0.972 0.980 rg {margin:.2f} {y_row:.2f} {content_w:.2f} {row_h:.2f} re f")
                p_ops.append(f"0.90 0.91 0.93 RG 0.35 w {margin:.2f} {y_row:.2f} m {margin + content_w:.2f} {y_row:.2f} l S")
                for c_i, (cx, cw, val) in enumerate(zip(col_xs, col_ws, row, strict=True)):
                    s_val = str(val)
                    while len(s_val) > 3 and _measure_text_pt(s_val, 7.3, bold=(c_i == 0)) > cw - 7.0:
                        s_val = s_val[:-2] + "…"
                    if c_i in right_cols:
                        _emit_pdf_text_line(p_ops, cx + cw - 4.0, y_row + 5.0, s_val, 7.3, ink, bold=False, align="right")
                    else:
                        _emit_pdf_text_line(p_ops, cx + 4.0, y_row + 5.0, s_val, 7.3, ink, bold=(c_i == 0))

        pages_draft.append((p_ops, ""))
        last_table_ops = p_ops
        last_table_y = y_row

    # --- FLOWING SECTION HELPER (Δ-Diff Table + Full Methods + Complete Untruncated CLI) ---
    cur_ops = last_table_ops
    cur_y = last_table_y - 22.0

    def _ensure_space(need_pt: float, cont_heading: str) -> None:
        nonlocal cur_ops, cur_y
        if cur_y - need_pt < bottom_guard:
            cur_ops, cur_y = _new_a4_page(cont_heading, _wrap_text(title, content_w, 8.2))
            pages_draft.append((cur_ops, ""))

    def _flow_paragraph(text: str, fs_pt: float, color: tuple[float, float, float], leading: float, cont_heading: str, bold: bool = False) -> None:
        nonlocal cur_y
        for ln in _wrap_text(text, content_w, fs_pt, bold=bold):
            _ensure_space(leading + 4.0, cont_heading)
            _emit_pdf_text_line(cur_ops, margin, cur_y, ln, fs_pt, color, bold=bold)
            cur_y -= leading

    # Render active Δ-Diff Summary & Full Diff Contacts Table (every row preserved across pages!)
    if diff_summary and diff_rows:
        _ensure_space(90.0, "Supplementary Table S2. Δ-Diff Interface Comparison")
        _emit_pdf_text_line(cur_ops, margin, cur_y, "Supplementary Table S2. Δ-Diff Interface Comparison", 10.0, ink, bold=True)
        cur_y -= 14.0
        sc = diff_summary.get("status_counts", {})
        dd = float(diff_summary.get("delta_buried_area_a2", 0.0))
        diff_summary_txt = (
            f"Comparison ({diff_summary.get('reference_name')} → {diff_summary.get('variant_name')}): "
            f"+{sc.get('gained', 0)} Gained · −{sc.get('lost', 0)} Lost · Δ{sc.get('mutated', 0)} Mutated · "
            f"↑{sc.get('strengthened', 0)} Stronger · ↓{sc.get('weakened', 0)} Weaker · ΔΔSASA {dd:+.1f} Å²"
        )
        _flow_paragraph(diff_summary_txt, 8.3, (0.02, 0.48, 0.34), 11.4, "Supplementary Table S2. Δ-Diff (continued)", bold=True)
        cur_y -= 4.0

        d_headers = ["Status", "Type", "Partner", "Receptor", "ΔDist / Dist (Å)"]
        d_weights = [1.05, 1.15, 1.75, 1.75, 1.30]
        dw_sum = sum(d_weights)
        d_ws = [content_w * (w / dw_sum) for w in d_weights]
        d_xs = [margin]
        for cw in d_ws[:-1]:
            d_xs.append(d_xs[-1] + cw)

        def _emit_diff_header() -> None:
            nonlocal cur_y
            cur_ops.append(f"0.078 0.094 0.145 rg {margin:.2f} {cur_y - 17.0:.2f} {content_w:.2f} 17.0 re f")
            for ci, (cx, cw, ht) in enumerate(zip(d_xs, d_ws, d_headers, strict=True)):
                if ci == 4:
                    _emit_pdf_text_line(cur_ops, cx + cw - 4.0, cur_y - 11.8, ht, 7.2, (1.0, 1.0, 1.0), bold=True, align="right")
                else:
                    _emit_pdf_text_line(cur_ops, cx + 4.0, cur_y - 11.8, ht, 7.2, (1.0, 1.0, 1.0), bold=True)
            cur_y -= 17.0

        _ensure_space(40.0, "Supplementary Table S2. Δ-Diff (continued)")
        _emit_diff_header()
        status_rgb: dict[str, tuple[float, float, float]] = {
            "GAINED": (0.02, 0.55, 0.35),
            "LOST": (0.78, 0.12, 0.22),
            "MUTATED": (0.48, 0.22, 0.85),
            "STRENGTHENED": (0.03, 0.45, 0.78),
            "WEAKENED": (0.76, 0.42, 0.04),
        }
        for r_i, drow in enumerate(diff_rows):
            if cur_y - row_h < bottom_guard:
                cur_ops, cur_y = _new_a4_page("Supplementary Table S2. Δ-Diff (continued)", _wrap_text(title, content_w, 8.2))
                pages_draft.append((cur_ops, ""))
                _emit_diff_header()
            cur_y -= row_h
            if r_i % 2 == 1:
                cur_ops.append(f"0.968 0.972 0.980 rg {margin:.2f} {cur_y:.2f} {content_w:.2f} {row_h:.2f} re f")
            cur_ops.append(f"0.90 0.91 0.93 RG 0.35 w {margin:.2f} {cur_y:.2f} m {margin + content_w:.2f} {cur_y:.2f} l S")
            padded = list(drow) + ["—"] * max(0, 5 - len(drow))
            for ci, (cx, cw, val) in enumerate(zip(d_xs, d_ws, padded[:5], strict=True)):
                sv = str(val)
                while len(sv) > 3 and _measure_text_pt(sv, 7.3, bold=(ci == 0)) > cw - 7.0:
                    sv = sv[:-2] + "…"
                col_rgb = status_rgb.get(sv.upper(), ink) if ci == 0 else ink
                if ci == 4:
                    _emit_pdf_text_line(cur_ops, cx + cw - 4.0, cur_y + 5.0, sv, 7.3, col_rgb, align="right")
                else:
                    _emit_pdf_text_line(cur_ops, cx + 4.0, cur_y + 5.0, sv, 7.3, col_rgb, bold=(ci == 0))
        cur_y -= 20.0

    # Render FULL Publication Methods & COMPLETE Reproducible CLI (paginated cleanly across A4 pages — zero clipping!)
    _ensure_space(68.0, "Publication Methods & Reproducibility")
    _emit_pdf_text_line(cur_ops, margin, cur_y, "Publication Methods (Auto-Synced Thresholds & Provenance)", 9.8, ink, bold=True)
    cur_y -= 14.0
    _flow_paragraph(methods_text, 8.2, body_ink, 11.4, "Publication Methods (continued)")

    cur_y -= 10.0
    _ensure_space(40.0, "Publication Methods & Reproducibility")
    _emit_pdf_text_line(cur_ops, margin, cur_y, "Reproducible Command-Line Invocation (Complete)", 8.8, ink, bold=True)
    cur_y -= 12.5
    _flow_paragraph(equivalent_cli, 7.6, accent, 10.4, "Publication Methods & Reproducibility (continued)")

    # Finalize all pages with uniform "Page X of N" footer
    total_pages = len(pages_draft)
    page_ids: list[int] = []
    for p_num, (ops, extra_res) in enumerate(pages_draft, start=1):
        ops.append(f"{line_col[0]:.3f} {line_col[1]:.3f} {line_col[2]:.3f} RG 0.45 w {margin:.1f} 48.0 m {A4_W_PT - margin:.1f} 48.0 l S")
        _emit_pdf_text_line(ops, margin, 35.0, f"Generated locally by FigMOL v{__version__} · Zero-Cloud Provenance", 7.4, muted)
        _emit_pdf_text_line(ops, A4_W_PT - margin, 35.0, f"Page {p_num} of {total_pages}", 7.4, muted, align="right")
        cid = pdf.add_stream("", ("\n".join(ops) + "\n").encode("ascii"), compress=True)
        page_ids.append(
            pdf.add_obj(
                (
                    f"<< /Type /Page /Parent {pages_id} 0 R /MediaBox [0 0 {A4_W_PT:.3f} {A4_H_PT:.3f}] "
                    f"/Resources << /Font << /F1 {f1} 0 R /F2 {f2} 0 R /F3 {f3} 0 R >> {extra_res}>> "
                    f"/Contents {cid} 0 R >>"
                ).encode("ascii")
            )
        )

    kids = " ".join(f"{pid} 0 R" for pid in page_ids)
    pdf.set_obj(pages_id, f"<< /Type /Pages /Kids [{kids}] /Count {len(page_ids)} >>".encode("ascii"))
    if ocg_ids:
        refs = " ".join(f"{oid} 0 R" for oid in ocg_ids)
        oc_props = f" /OCProperties << /OCGs [{refs}] /D << /ON [{refs}] /Order [{refs}] >> >>"
    else:
        oc_props = ""
    pdf.set_obj(catalog_id, f"<< /Type /Catalog /Pages {pages_id} 0 R{oc_props} >>".encode("ascii"))
    return pdf.finish(catalog_id)


def export_publication_pdf_from_engine(
    engine: Any,
    layer_3d_png: bytes | Image.Image,
    svg_text: str,
    *,
    include_sheet: bool = False,
    transparent_bg: bool | None = None,
    background_override: str | None = None,
    out_path: Path | None = None,
) -> bytes:
    """Export either exact journal-dimension Vector PDF or multi-page A4 Manuscript Sheet PDF from StudioEngine."""
    cpx = engine.active_complex
    if cpx is None:
        raise RuntimeError("No structure loaded yet. Open a structure before exporting PDF.")
    spec = engine.spec
    report = engine._compute_interactions(spec, cpx)
    from figmol.compiler.mvs_compiler import generate_methods_snippet

    bg_hex = background_override or spec.postprocessing.background or "#FFFFFF"
    title = f"{cpx.source_path.stem} — Structural Interface Figure"

    if not include_sheet:
        # Never strip page background on dark canvases by default (keeps white scale bars & labels crisp on paper!)
        eff_transparent = (
            bool(transparent_bg)
            if transparent_bg is not None
            else (bool(spec.postprocessing.transparent_3d) and not _is_dark_hex(bg_hex))
        )
        pdf_bytes = compose_vector_pdf_bytes(
            layer_3d_png,
            svg_text,
            width_mm=float(spec.layout.width_mm),
            height_mm=float(spec.layout.height_mm),
            background_hex=bg_hex,
            transparent_bg=eff_transparent,
            title=title,
        )
    else:
        methods = generate_methods_snippet(
            spec, cpx, report, superposition_info=engine._active_superposition, active_diff=engine._active_diff
        )
        raw_cli = engine.build_equivalent_cli()
        cli_cmd = raw_cli.replace(str(cpx.source_path), cpx.source_path.name)
        counts = report.summary_counts
        rec_label = "+".join(spec.receptor_chains) if spec.receptor_chains else (report.receptor_chain or "?")
        par_label = (
            f"{report.partner_chain}:{report.partner_resname}"
            if report.partner_resname
            else ("+".join(spec.partner_chains) if spec.partner_chains else (report.partner_chain or "?"))
        )
        caption = (
            f"Structural visualization of {cpx.source_path.stem} ({cpx.experimental_method}; template {spec.template_id}, "
            f"{spec.layout.width_mm:.0f} × {spec.layout.height_mm:.0f} mm). Interface between partner ({par_label}) and "
            f"receptor (chain {rec_label}) buries {report.buried_area_a2:.1f} Å² of solvent-accessible surface area "
            f"(apolar {report.apolar_buried_area_a2:.1f} Å²), stabilized by {counts.get('HBond', 0)} hydrogen bond(s), "
            f"{counts.get('SaltBridge', 0)} salt bridge(s), {counts.get('PiStacking', 0)} π–π stacking, and "
            f"{counts.get('WaterBridge', 0)} water bridge(s) ({len(report.steric_clashes)} steric clash(es))."
        )
        contacts_rows: list[list[str]] = []
        for c in report.contacts:
            d = c.to_dict(numbering=spec.numbering)
            angs = []
            if d.get("donor_angle_deg") is not None:
                angs.append(f"D:{d['donor_angle_deg']:.0f}")
            if d.get("acceptor_angle_deg") is not None:
                angs.append(f"A:{d['acceptor_angle_deg']:.0f}")
            elif d.get("angle_deg") is not None:
                angs.append(f"{d['angle_deg']:.0f}")
            # Show both legs for water bridges (e.g. "2.78 / 3.10") instead of only max leg
            if d.get("kind") == "WaterBridge" and isinstance(d.get("via_water"), dict):
                vw = d["via_water"]
                dist_str = f"{float(vw.get('d1', d['distance'])):.2f} / {float(vw.get('d2', d['distance'])):.2f}"
            else:
                dist_str = f"{float(d['distance']):.2f}"
            raw_ev = str(d.get("evidence_level") or "heavy_atom")
            ev_label = _EVIDENCE_LABELS.get(raw_ev, raw_ev.replace("_", " ").title())
            contacts_rows.append(
                [
                    str(d["kind"]),
                    f"{d['partner_chain']}:{d['partner_label']}",
                    _short_atom(str(d["partner_atom"])),
                    f"{d['receptor_chain']}:{d['receptor_label']}",
                    _short_atom(str(d["receptor_atom"])),
                    dist_str,
                    "/".join(angs) if angs else "—",
                    f"{d['buried_sasa_a2']:.1f}" if d.get("buried_sasa_a2") is not None else "—",
                    ev_label,
                ]
            )
        diff_summary = None
        diff_rows = None
        if isinstance(engine._active_diff, dict) and engine._active_diff.get("summary"):
            diff_summary = engine._active_diff["summary"]
            diff_rows = []
            for dc in engine._active_diff.get("diff_contacts", []):
                if dc.get("delta_distance_a") is not None:
                    d_txt = f"{float(dc['delta_distance_a']):+.2f} Å"
                elif dc.get("var_distance_a") is not None:
                    d_txt = f"{float(dc['var_distance_a']):.2f} Å"
                elif dc.get("ref_distance_a") is not None:
                    d_txt = f"{float(dc['ref_distance_a']):.2f} Å"
                else:
                    d_txt = "—"
                diff_rows.append(
                    [
                        str(dc["status"]).upper(),
                        str(dc["kind"]),
                        f"{dc['partner_chain']}:{dc['partner_label']}.{_short_atom(str(dc['partner_atom']))}",
                        f"{dc['receptor_chain']}:{dc['receptor_label']}.{_short_atom(str(dc['receptor_atom']))}",
                        d_txt,
                    ]
                )
        raw_title = (cpx.title or "").strip()
        if len(raw_title) > 76:
            raw_title = raw_title[:76].rsplit(" ", 1)[0] + "…"
        sub_parts = [p for p in (cpx.experimental_method, spec.template_id, raw_title) if p]
        pdf_bytes = compose_manuscript_sheet_pdf_bytes(
            layer_3d_png,
            svg_text,
            width_mm=float(spec.layout.width_mm),
            height_mm=float(spec.layout.height_mm),
            background_hex=bg_hex,
            title=title,
            subtitle=" · ".join(sub_parts),
            caption_text=caption,
            methods_text=methods,
            equivalent_cli=cli_cmd,
            contacts_rows=contacts_rows,
            diff_summary=diff_summary,
            diff_rows=diff_rows,
        )

    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(pdf_bytes)
    return pdf_bytes
