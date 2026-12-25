"""Zero-dependency pure-Python ECMA-376 OpenXML (.pptx) editable presentation slide exporter.

Generates native widescreen (16:9) PowerPoint decks opening cleanly in Microsoft PowerPoint,
Apple Keynote, WPS Office, Google Slides, and LibreOffice Impress without any C-extension
or third-party OOXML dependency:
  - Slide 1: Editable title, KPI metrics strip, aspect-locked high-DPI figure image, caption & speaker notes (Methods + CLI)
  - Slide 2: Native editable Supplementary Table S1 (interface contacts) + Methods paragraph
  - Slide 3 (optional): Native editable Δ-Difference comparison table when Δ-Diff overlay is active
"""

from __future__ import annotations

import io
import re
import zipfile
from datetime import UTC, datetime
from pathlib import Path
from typing import Any
from xml.sax.saxutils import escape

from PIL import Image

from figmol._version import __version__

# 16:9 widescreen dimensions in EMUs (1 inch = 914400 EMU)
SLIDE_W = 12192000  # 13.333 in
SLIDE_H = 6858000   # 7.500 in
EMU_PER_IN = 914400


def _in(val: float) -> int:
    return int(round(val * EMU_PER_IN))


_XML_CTRL_RE = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def _xml_esc(s: Any) -> str:
    cleaned = _XML_CTRL_RE.sub("", str(s if s is not None else ""))
    return escape(cleaned, {'"': "&quot;", "'": "&apos;"})


def _textbox_xml(
    sp_id: int,
    name: str,
    x: int,
    y: int,
    cx: int,
    cy: int,
    paragraphs: list[tuple[str, int, bool, str]],
    fill_hex: str | None = None,
    border_hex: str | None = None,
    align: str = "l",
    pad_lr: int = 91440,
    pad_tb: int = 45720,
    rounded: bool = False,
) -> str:
    """Build a native editable PowerPoint text shape (<p:sp>).

    Each paragraph tuple: (text, font_size_pt_x100, bold, rgb_hex_6).
    """
    prst = "roundRect" if rounded else "rect"
    fill_xml = f'<a:solidFill><a:srgbClr val="{fill_hex}"/></a:solidFill>' if fill_hex else "<a:noFill/>"
    ln_xml = f'<a:ln w="9525"><a:solidFill><a:srgbClr val="{border_hex}"/></a:solidFill></a:ln>' if border_hex else "<a:ln><a:noFill/></a:ln>"
    p_xmls: list[str] = []
    for text, sz, bold, col in paragraphs:
        b_attr = ' b="1"' if bold else ""
        lines = str(text).split("\n")
        for line in lines:
            p_xmls.append(
                f'<a:p><a:pPr algn="{align}"/>'
                f'<a:r><a:rPr lang="en-US" sz="{sz}"{b_attr} dirty="0">'
                f'<a:solidFill><a:srgbClr val="{col}"/></a:solidFill>'
                f'<a:latin typeface="Arial"/><a:ea typeface="Microsoft YaHei"/>'
                f"</a:rPr><a:t>{_xml_esc(line)}</a:t></a:r></a:p>"
            )
    if not p_xmls:
        p_xmls.append("<a:p><a:endParaRPr lang=\"en-US\"/></a:p>")
    return (
        f'<p:sp><p:nvSpPr><p:cNvPr id="{sp_id}" name="{_xml_esc(name)}"/>'
        f'<p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr>'
        f'<p:spPr><a:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm>'
        f'<a:prstGeom prst="{prst}"><a:avLst/></a:prstGeom>{fill_xml}{ln_xml}</p:spPr>'
        f'<p:txBody><a:bodyPr wrap="square" lIns="{pad_lr}" tIns="{pad_tb}" rIns="{pad_lr}" bIns="{pad_tb}" anchor="ctr"/>'
        f'<a:lstStyle/>{"".join(p_xmls)}</p:txBody></p:sp>'
    )


def _picture_xml(sp_id: int, name: str, rel_id: str, x: int, y: int, cx: int, cy: int) -> str:
    return (
        f'<p:pic><p:nvPicPr><p:cNvPr id="{sp_id}" name="{_xml_esc(name)}"/>'
        f'<p:cNvPicPr><a:picLocks noChangeAspect="1"/></p:cNvPicPr><p:nvPr/></p:nvPicPr>'
        f'<p:blipFill><a:blip r:embed="{rel_id}"/><a:stretch><a:fillRect/></a:stretch></p:blipFill>'
        f'<p:spPr><a:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm>'
        f'<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic>'
    )


def _table_xml(
    sp_id: int,
    name: str,
    x: int,
    y: int,
    cx: int,
    cy: int,
    headers: list[str],
    rows: list[list[str]],
    col_weights: list[float],
    row_highlights: list[str | None] | None = None,
) -> str:
    """Build a native editable PowerPoint table (<p:graphicFrame> with <a:tbl>)."""
    total_w = sum(col_weights) or 1.0
    col_widths = [int(round(cx * (w / total_w))) for w in col_weights]
    grid_cols = "".join(f'<a:gridCol w="{w}"/>' for w in col_widths)
    n_rows = max(1, len(rows) + 1)
    row_h = max(220000, min(330000, cy // n_rows))

    def _cell(txt: str, bg: str, fg: str, bold: bool = False, sz: int = 950) -> str:
        b_attr = ' b="1"' if bold else ""
        return (
            f'<a:tc><a:txBody><a:bodyPr anchor="ctr" lIns="54864" rIns="54864" tIns="27432" bIns="27432"/>'
            f'<a:lstStyle/><a:p><a:pPr algn="l"/><a:r><a:rPr lang="en-US" sz="{sz}"{b_attr} dirty="0">'
            f'<a:solidFill><a:srgbClr val="{fg}"/></a:solidFill>'
            f'<a:latin typeface="Arial"/><a:ea typeface="Microsoft YaHei"/>'
            f"</a:rPr><a:t>{_xml_esc(txt)}</a:t></a:r></a:p></a:txBody>"
            f'<a:tcPr anchor="ctr">'
            f'<a:lnL w="6350"><a:solidFill><a:srgbClr val="E2E8F0"/></a:solidFill></a:lnL>'
            f'<a:lnR w="6350"><a:solidFill><a:srgbClr val="E2E8F0"/></a:solidFill></a:lnR>'
            f'<a:lnT w="6350"><a:solidFill><a:srgbClr val="E2E8F0"/></a:solidFill></a:lnT>'
            f'<a:lnB w="6350"><a:solidFill><a:srgbClr val="E2E8F0"/></a:solidFill></a:lnB>'
            f'<a:solidFill><a:srgbClr val="{bg}"/></a:solidFill></a:tcPr></a:tc>'
        )

    tr_xmls = [
        f'<a:tr h="{int(row_h * 1.1)}">{"".join(_cell(h, "0F172A", "FFFFFF", bold=True, sz=950) for h in headers)}</a:tr>'
    ]
    for r_i, row in enumerate(rows):
        hi = row_highlights[r_i] if (row_highlights and r_i < len(row_highlights)) else None
        bg = hi or ("F8FAFC" if r_i % 2 == 1 else "FFFFFF")
        tr_xmls.append(
            f'<a:tr h="{row_h}">{"".join(_cell(c, bg, "0F172A", bold=(c_i == 0), sz=900) for c_i, c in enumerate(row))}</a:tr>'
        )

    return (
        f'<p:graphicFrame><p:nvGraphicFramePr><p:cNvPr id="{sp_id}" name="{_xml_esc(name)}"/>'
        f'<p:cNvGraphicFramePr><a:graphicFrameLocks noGrp="1"/></p:cNvGraphicFramePr><p:nvPr/></p:nvGraphicFramePr>'
        f'<p:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{cx}" cy="{cy}"/></p:xfrm>'
        f'<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/table">'
        f'<a:tbl><a:tblPr firstRow="1" bandRow="1"/><a:tblGrid>{grid_cols}</a:tblGrid>{"".join(tr_xmls)}</a:tbl>'
        f"</a:graphicData></a:graphic></p:graphicFrame>"
    )


def _wrap_slide(shapes_xml: str, bg_hex: str = "FFFFFF") -> str:
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<p:sld xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
        'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">'
        f'<p:cSld><p:bg><p:bgPr><a:solidFill><a:srgbClr val="{bg_hex}"/></a:solidFill><a:effectLst/></p:bgPr></p:bg>'
        '<p:spTree>'
        '<p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>'
        '<p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>'
        f"{shapes_xml}"
        "</p:spTree></p:cSld>"
        '<p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sld>'
    )


def _notes_slide_xml(notes_text: str) -> str:
    paras = "".join(
        f'<a:p><a:r><a:rPr lang="en-US" sz="1100"/><a:t>{_xml_esc(line)}</a:t></a:r></a:p>'
        for line in notes_text.splitlines()
    )
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<p:notes xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
        'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">'
        "<p:cSld><p:spTree>"
        '<p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>'
        '<p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>'
        '<p:sp><p:nvSpPr><p:cNvPr id="2" name="Notes"/><p:cNvSpPr><a:spLocks noGrp="1"/></p:cNvSpPr>'
        '<p:nvPr><p:ph type="body" idx="1"/></p:nvPr></p:nvSpPr><p:spPr/>'
        f"<p:txBody><a:bodyPr/><a:lstStyle/>{paras}</p:txBody></p:sp>"
        "</p:spTree></p:cSld>"
        '<p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:notes>'
    )


def build_editable_pptx_bytes(
    *,
    title: str,
    subtitle: str,
    figure_png_bytes: bytes,
    kpis: list[tuple[str, str]],
    contacts_rows: list[list[str]],
    methods_text: str,
    equivalent_cli: str,
    dark_mode: bool = False,
    diff_summary: dict[str, Any] | None = None,
    diff_rows: list[list[str]] | None = None,
) -> bytes:
    """Compile a native 2-to-3-slide editable PowerPoint (.pptx) deck completely in memory (zero C deps)."""
    # Normalize & inspect figure PNG aspect ratio
    with Image.open(io.BytesIO(figure_png_bytes)) as im:
        img_w, img_h = im.size
        buf_img = io.BytesIO()
        im.convert("RGBA").save(buf_img, format="PNG")
        clean_png = buf_img.getvalue()

    bg_hex = "0F172A" if dark_mode else "FFFFFF"
    ink_hex = "F8FAFC" if dark_mode else "0F172A"
    muted_hex = "94A3B8" if dark_mode else "475569"
    card_bg = "1E293B" if dark_mode else "F8FAFC"
    card_border = "334155" if dark_mode else "CBD5E1"

    # --- Slide 1: Hero Publication Slide ---
    s1_shapes: list[str] = []
    # Top accent bar
    s1_shapes.append(
        _textbox_xml(2, "AccentBar", 0, 0, SLIDE_W, _in(0.08), [], fill_hex="0284C7", pad_lr=0, pad_tb=0)
    )
    # Editable Title & Subtitle
    s1_shapes.append(
        _textbox_xml(
            3,
            "Title",
            _in(0.45),
            _in(0.18),
            _in(8.6),
            _in(0.68),
            [
                (title, 2000, True, ink_hex),
                (subtitle, 1050, False, muted_hex),
            ],
            pad_lr=0,
            pad_tb=0,
        )
    )
    # Top-right KPI badges (up to 4)
    kpi_x = _in(9.15)
    kpi_w = _in(0.95)
    for k_i, (k_lbl, k_val) in enumerate(kpis[:4]):
        s1_shapes.append(
            _textbox_xml(
                10 + k_i,
                f"KPI_{k_i}",
                kpi_x + k_i * _in(0.98),
                _in(0.20),
                kpi_w,
                _in(0.62),
                [(k_lbl, 750, True, muted_hex), (k_val, 1150, True, "38BDF8" if dark_mode else "0284C7")],
                fill_hex=card_bg,
                border_hex=card_border,
                align="ctr",
                pad_lr=27432,
                pad_tb=18288,
                rounded=True,
            )
        )

    # Fit figure PNG strictly preserving aspect ratio inside (0.40, 0.96) -> (12.53 x 5.95 in)
    box_x, box_y = _in(0.40), _in(0.96)
    box_w, box_h = _in(12.53), _in(5.95)
    aspect = img_w / max(1, img_h)
    if box_w / box_h > aspect:
        draw_h = box_h
        draw_w = int(round(draw_h * aspect))
    else:
        draw_w = box_w
        draw_h = int(round(draw_w / aspect))
    draw_x = box_x + (box_w - draw_w) // 2
    draw_y = box_y + (box_h - draw_h) // 2
    s1_shapes.append(_picture_xml(20, "PublicationFigure", "rId2", draw_x, draw_y, draw_w, draw_h))

    # Footer
    s1_shapes.append(
        _textbox_xml(
            21,
            "Footer",
            _in(0.45),
            _in(7.02),
            _in(12.4),
            _in(0.32),
            [
                (
                    f"Generated locally by FigMOL v{__version__} · Speaker notes contain full Methods paragraph & reproducible CLI.",
                    850,
                    False,
                    muted_hex,
                )
            ],
            pad_lr=0,
            pad_tb=0,
        )
    )
    slide1_xml = _wrap_slide("".join(s1_shapes), bg_hex=bg_hex)
    notes1_xml = _notes_slide_xml(f"Methods:\n{methods_text}\n\nReproducible CLI:\n{equivalent_cli}")

    # --- Slide 2: Native Editable Supplementary Table S1 + Methods ---
    s2_shapes: list[str] = [
        _textbox_xml(2, "AccentBar2", 0, 0, SLIDE_W, _in(0.08), [], fill_hex="0284C7", pad_lr=0, pad_tb=0),
        _textbox_xml(
            3,
            "TableTitle",
            _in(0.45),
            _in(0.18),
            _in(12.4),
            _in(0.55),
            [
                (f"Supplementary Table S1 — Interface Contacts ({title})", 1700, True, "0F172A"),
                ("Native editable PowerPoint table synchronized with FigMOL detection thresholds.", 950, False, "475569"),
            ],
            pad_lr=0,
            pad_tb=0,
        ),
    ]
    tbl_headers = ["Type", "Partner", "Atom", "Receptor", "Atom", "Dist (Å)", "Angles (°)", "ΔSASA (Å²)", "Evidence"]
    shown_rows = contacts_rows[:12] if contacts_rows else [["—", "No interface contacts detected", "—", "—", "—", "—", "—", "—", "—"]]
    trunc_note = (
        f"Showing top {len(shown_rows)} of {len(contacts_rows)} contacts · Full table available via CSV / Markdown / A4 PDF Sheet."
        if len(contacts_rows) > len(shown_rows)
        else "Native editable PowerPoint table synchronized with FigMOL detection thresholds."
    )
    s2_shapes[1] = _textbox_xml(
        3,
        "TableTitle",
        _in(0.45),
        _in(0.18),
        _in(12.4),
        _in(0.55),
        [
            (f"Supplementary Table S1 — Interface Contacts ({title})", 1700, True, "0F172A"),
            (trunc_note, 950, False, "475569"),
        ],
        pad_lr=0,
        pad_tb=0,
    )
    s2_shapes.append(
        _table_xml(
            4,
            "ContactsTable",
            _in(0.45),
            _in(0.84),
            _in(12.43),
            _in(4.35),
            tbl_headers,
            shown_rows,
            [1.1, 1.3, 0.9, 1.3, 0.9, 0.85, 1.25, 0.95, 1.15],
        )
    )
    # Trim Methods on a clean word boundary so sentences never cut mid-word
    m_clip = methods_text
    if len(m_clip) > 520:
        cut = m_clip[:520].rsplit(" ", 1)[0]
        m_clip = cut + "… (full Methods in Slide 1 Speaker Notes)"
    s2_shapes.append(
        _textbox_xml(
            5,
            "MethodsBox",
            _in(0.45),
            _in(5.45),
            _in(12.43),
            _in(1.75),
            [
                ("Publication Methods & Reproducibility", 1000, True, "0F172A"),
                (m_clip, 840, False, "334155"),
                (f"CLI: {equivalent_cli}", 800, False, "0284C7"),
            ],
            fill_hex="F8FAFC",
            border_hex="CBD5E1",
            rounded=True,
        )
    )
    slide2_xml = _wrap_slide("".join(s2_shapes), bg_hex="FFFFFF")

    slides: list[tuple[str, str | None]] = [(slide1_xml, notes1_xml), (slide2_xml, None)]

    # --- Optional Slide 3: Native Editable Δ-Difference Table (WT vs Variant) ---
    if diff_summary and diff_rows:
        sc = diff_summary.get("status_counts", {})
        dd = diff_summary.get("delta_buried_area_a2", 0.0)
        sign = "+" if dd >= 0 else ""
        s3_shapes: list[str] = [
            _textbox_xml(2, "AccentBar3", 0, 0, SLIDE_W, _in(0.08), [], fill_hex="059669", pad_lr=0, pad_tb=0),
            _textbox_xml(
                3,
                "DiffTitle",
                _in(0.45),
                _in(0.18),
                _in(12.4),
                _in(0.58),
                [
                    (
                        f"Δ-Difference Interaction Analysis: {diff_summary.get('reference_name', 'WT')} → {diff_summary.get('variant_name', 'Variant')}",
                        1650,
                        True,
                        "0F172A",
                    ),
                    (
                        f"ΔΔSASA: {sign}{dd:.1f} Å²  ·  +{sc.get('gained', 0)} Gained  ·  −{sc.get('lost', 0)} Lost  ·  "
                        f"Δ{sc.get('mutated', 0)} Mutated  ·  ↑{sc.get('strengthened', 0)} Strengthened  ·  ↓{sc.get('weakened', 0)} Weakened",
                        1000,
                        False,
                        "334155",
                    ),
                ],
                pad_lr=0,
                pad_tb=0,
            ),
        ]
        diff_hi: list[str | None] = []
        for row in diff_rows[:16]:
            st = (row[0] or "").lower()
            if "gain" in st:
                diff_hi.append("ECFDF5")
            elif "lost" in st:
                diff_hi.append("FEF2F2")
            elif "mut" in st:
                diff_hi.append("F5F3FF")
            elif "stren" in st:
                diff_hi.append("F0F9FF")
            elif "weak" in st:
                diff_hi.append("FFFBEB")
            else:
                diff_hi.append(None)
        s3_shapes.append(
            _table_xml(
                4,
                "DiffTable",
                _in(0.45),
                _in(0.88),
                _in(12.43),
                _in(6.10),
                ["Status", "Kind", "Partner Site", "Receptor Site", "Ref (Å)", "Var (Å)", "Δd (Å)"],
                diff_rows[:16],
                [1.2, 1.1, 1.7, 1.7, 0.85, 0.85, 0.85],
                row_highlights=diff_hi,
            )
        )
        slides.append((_wrap_slide("".join(s3_shapes), bg_hex="FFFFFF"), None))

    # Assemble minimal, strictly valid ECMA-376 OOXML .pptx ZIP archive
    n_slides = len(slides)
    now_iso = datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    out_buf = io.BytesIO()
    has_notes = any(n is not None for _, n in slides)
    with zipfile.ZipFile(out_buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        # [Content_Types].xml
        ct_overrides = [
            '<Override PartName="/ppt/presentation.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.presentation.main+xml"/>',
            '<Override PartName="/ppt/slideMasters/slideMaster1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideMaster+xml"/>',
            '<Override PartName="/ppt/slideLayouts/slideLayout1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideLayout+xml"/>',
            '<Override PartName="/ppt/theme/theme1.xml" ContentType="application/vnd.openxmlformats-officedocument.theme+xml"/>',
            '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>',
            '<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>',
        ]
        if has_notes:
            ct_overrides.append(
                '<Override PartName="/ppt/notesMasters/notesMaster1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.notesMaster+xml"/>'
            )
        for idx, (_, notes_xml) in enumerate(slides, start=1):
            ct_overrides.append(
                f'<Override PartName="/ppt/slides/slide{idx}.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slide+xml"/>'
            )
            if notes_xml:
                ct_overrides.append(
                    f'<Override PartName="/ppt/notesSlides/notesSlide{idx}.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.notesSlide+xml"/>'
                )
        zf.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Default Extension="png" ContentType="image/png"/>'
            f'{"".join(ct_overrides)}</Types>',
        )

        # _rels/.rels
        zf.writestr(
            "_rels/.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="ppt/presentation.xml"/>'
            '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>'
            '<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/>'
            "</Relationships>",
        )

        # docProps/core.xml & app.xml
        zf.writestr(
            "docProps/core.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
            'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" '
            'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
            f"<dc:title>{_xml_esc(title)}</dc:title>"
            f"<dc:creator>FigMOL v{__version__}</dc:creator>"
            f'<dcterms:created xsi:type="dcterms:W3CDTF">{now_iso}</dcterms:created>'
            f'<dcterms:modified xsi:type="dcterms:W3CDTF">{now_iso}</dcterms:modified>'
            "</cp:coreProperties>",
        )
        zf.writestr(
            "docProps/app.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties">'
            f"<Application>FigMOL v{__version__}</Application><Slides>{n_slides}</Slides></Properties>",
        )

        # ppt/presentation.xml & ppt/_rels/presentation.xml.rels
        notes_master_rid = f"rId{n_slides + 2}"
        notes_master_lst = (
            f'<p:notesMasterIdLst><p:notesMasterId r:id="{notes_master_rid}"/></p:notesMasterIdLst>'
            if has_notes
            else ""
        )
        sld_ids = "".join(f'<p:sldId id="{255 + i}" r:id="rId{i + 1}"/>' for i in range(1, n_slides + 1))
        zf.writestr(
            "ppt/presentation.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<p:presentation xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
            'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" saveSubsetFonts="1">'
            '<p:sldMasterIdLst><p:sldMasterId id="2147483648" r:id="rId1"/></p:sldMasterIdLst>'
            f"{notes_master_lst}"
            f"<p:sldIdLst>{sld_ids}</p:sldIdLst>"
            f'<p:sldSz cx="{SLIDE_W}" cy="{SLIDE_H}"/>'
            '<p:notesSz cx="6858000" cy="9144000"/></p:presentation>',
        )
        pres_rels = [
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideMaster" Target="slideMasters/slideMaster1.xml"/>'
        ]
        for i in range(1, n_slides + 1):
            pres_rels.append(
                f'<Relationship Id="rId{i + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slide" Target="slides/slide{i}.xml"/>'
            )
        if has_notes:
            pres_rels.append(
                f'<Relationship Id="{notes_master_rid}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/notesMaster" Target="notesMasters/notesMaster1.xml"/>'
            )
        zf.writestr(
            "ppt/_rels/presentation.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">{"".join(pres_rels)}</Relationships>',
        )

        # Minimal SlideMaster, SlideLayout, Theme
        zf.writestr(
            "ppt/slideMasters/slideMaster1.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<p:sldMaster xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
            'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">'
            "<p:cSld><p:bg><p:bgPr><a:solidFill><a:srgbClr val=\"FFFFFF\"/></a:solidFill><a:effectLst/></p:bgPr></p:bg>"
            '<p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>'
            '<p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr></p:spTree></p:cSld>'
            '<p:clrMap bg1="lt1" tx1="dk1" bg2="lt2" tx2="dk2" accent1="accent1" accent2="accent2" accent3="accent3" accent4="accent4" accent5="accent5" accent6="accent6" hlink="hlink" folHlink="folHlink"/>'
            '<p:sldLayoutIdLst><p:sldLayoutId id="2147483649" r:id="rId1"/></p:sldLayoutIdLst></p:sldMaster>',
        )
        zf.writestr(
            "ppt/slideMasters/_rels/slideMaster1.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout" Target="../slideLayouts/slideLayout1.xml"/>'
            '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/theme" Target="../theme/theme1.xml"/>'
            "</Relationships>",
        )
        zf.writestr(
            "ppt/slideLayouts/slideLayout1.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<p:sldLayout xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
            'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" type="blank">'
            '<p:cSld name="Blank"><p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>'
            '<p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr></p:spTree></p:cSld>'
            '<p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sldLayout>',
        )
        zf.writestr(
            "ppt/slideLayouts/_rels/slideLayout1.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideMaster" Target="../slideMasters/slideMaster1.xml"/>'
            "</Relationships>",
        )
        zf.writestr(
            "ppt/theme/theme1.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<a:theme xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" name="FigMOL">'
            '<a:themeElements><a:clrScheme name="FigMOL">'
            '<a:dk1><a:srgbClr val="0F172A"/></a:dk1><a:lt1><a:srgbClr val="FFFFFF"/></a:lt1>'
            '<a:dk2><a:srgbClr val="334155"/></a:dk2><a:lt2><a:srgbClr val="F8FAFC"/></a:lt2>'
            '<a:accent1><a:srgbClr val="0284C7"/></a:accent1><a:accent2><a:srgbClr val="0D9488"/></a:accent2>'
            '<a:accent3><a:srgbClr val="D97706"/></a:accent3><a:accent4><a:srgbClr val="DC2626"/></a:accent4>'
            '<a:accent5><a:srgbClr val="7C3AED"/></a:accent5><a:accent6><a:srgbClr val="059669"/></a:accent6>'
            '<a:hlink><a:srgbClr val="0284C7"/></a:hlink><a:folHlink><a:srgbClr val="7C3AED"/></a:folHlink>'
            "</a:clrScheme>"
            '<a:fontScheme name="FigMOL"><a:majorFont><a:latin typeface="Arial"/><a:ea typeface="Microsoft YaHei"/><a:cs typeface="Arial"/></a:majorFont>'
            '<a:minorFont><a:latin typeface="Arial"/><a:ea typeface="Microsoft YaHei"/><a:cs typeface="Arial"/></a:minorFont></a:fontScheme>'
            # ECMA-376 dml-baseStylesheet.xsd mandates minOccurs="3" in fillStyleLst, lnStyleLst, effectStyleLst & bgFillStyleLst!
            '<a:fmtScheme name="FigMOL">'
            '<a:fillStyleLst>'
            '<a:solidFill><a:schemeClr val="phClr"/></a:solidFill>'
            '<a:solidFill><a:schemeClr val="phClr"/></a:solidFill>'
            '<a:solidFill><a:schemeClr val="phClr"/></a:solidFill>'
            "</a:fillStyleLst>"
            '<a:lnStyleLst>'
            '<a:ln w="9525"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln>'
            '<a:ln w="19050"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln>'
            '<a:ln w="28575"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln>'
            "</a:lnStyleLst>"
            '<a:effectStyleLst>'
            "<a:effectStyle><a:effectLst/></a:effectStyle>"
            "<a:effectStyle><a:effectLst/></a:effectStyle>"
            "<a:effectStyle><a:effectLst/></a:effectStyle>"
            "</a:effectStyleLst>"
            '<a:bgFillStyleLst>'
            '<a:solidFill><a:schemeClr val="phClr"/></a:solidFill>'
            '<a:solidFill><a:schemeClr val="phClr"/></a:solidFill>'
            '<a:solidFill><a:schemeClr val="phClr"/></a:solidFill>'
            "</a:bgFillStyleLst>"
            "</a:fmtScheme>"
            "</a:themeElements></a:theme>",
        )

        # NotesMaster (strictly required by Microsoft PowerPoint whenever any notesSlide exists!)
        if has_notes:
            zf.writestr(
                "ppt/notesMasters/notesMaster1.xml",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<p:notesMaster xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
                'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
                'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">'
                '<p:cSld><p:bg><p:bgPr><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill><a:effectLst/></p:bgPr></p:bg>'
                '<p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>'
                '<p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>'
                "</p:spTree></p:cSld>"
                '<p:clrMap bg1="lt1" tx1="dk1" bg2="lt2" tx2="dk2" accent1="accent1" accent2="accent2" accent3="accent3" accent4="accent4" accent5="accent5" accent6="accent6" hlink="hlink" folHlink="folHlink"/>'
                "</p:notesMaster>",
            )
            zf.writestr(
                "ppt/notesMasters/_rels/notesMaster1.xml.rels",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/theme" Target="../theme/theme1.xml"/>'
                "</Relationships>",
            )

        # Embedded figure PNG on slide 1
        zf.writestr("ppt/media/image1.png", clean_png)

        # Write slides & rels
        for idx, (s_xml, n_xml) in enumerate(slides, start=1):
            zf.writestr(f"ppt/slides/slide{idx}.xml", s_xml)
            s_rels = [
                '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout" Target="../slideLayouts/slideLayout1.xml"/>'
            ]
            if idx == 1:
                s_rels.append(
                    '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="../media/image1.png"/>'
                )
            if n_xml:
                s_rels.append(
                    f'<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/notesSlide" Target="../notesSlides/notesSlide{idx}.xml"/>'
                )
                zf.writestr(f"ppt/notesSlides/notesSlide{idx}.xml", n_xml)
                zf.writestr(
                    f"ppt/notesSlides/_rels/notesSlide{idx}.xml.rels",
                    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                    '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                    '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/notesMaster" Target="../notesMasters/notesMaster1.xml"/>'
                    f'<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slide" Target="../slides/slide{idx}.xml"/>'
                    "</Relationships>",
                )
            zf.writestr(
                f"ppt/slides/_rels/slide{idx}.xml.rels",
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                f'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">{"".join(s_rels)}</Relationships>',
            )

    return out_buf.getvalue()


def export_pptx_from_engine(
    engine: Any,
    figure_png_bytes: bytes,
    out_path: Path | None = None,
    *,
    background_override: str | None = None,
) -> bytes:
    """Build an editable FigMOL presentation deck directly from the active StudioEngine state."""
    cpx = engine.active_complex
    if cpx is None:
        raise RuntimeError("No structure loaded yet. Open a structure before exporting PPTX.")
    spec = engine.spec
    report = engine._compute_interactions(spec, cpx)
    from figmol.compiler.mvs_compiler import generate_methods_snippet

    active_diff = getattr(engine, "_active_diff", None)
    methods = generate_methods_snippet(
        spec, cpx, report, superposition_info=engine._active_superposition, active_diff=active_diff
    )
    cli_cmd = engine.build_equivalent_cli().replace(str(cpx.source_path), cpx.source_path.name)
    bg_hex = (background_override or spec.postprocessing.background or "#FFFFFF").lstrip("#")
    dark_mode = False
    if len(bg_hex) == 6:
        try:
            r, g, b = int(bg_hex[0:2], 16), int(bg_hex[2:4], 16), int(bg_hex[4:6], 16)
            dark_mode = (0.299 * r + 0.587 * g + 0.114 * b) < 110
        except ValueError:
            dark_mode = False

    counts = report.summary_counts
    kpis = [
        ("Buried ΔSASA", f"{report.buried_area_a2:.0f} Å²"),
        ("H-Bonds / Salt", f"{counts.get('HBond', 0)} / {counts.get('SaltBridge', 0)}"),
        ("Steric Clashes", str(len(report.steric_clashes))),
    ]
    cm = cpx.confidence_metrics or {}
    if isinstance(cm.get("ipsae"), (int, float)):
        kpis.append(("ipSAE", f"{float(cm['ipsae']):.2f}"))
    elif isinstance(cm.get("iptm"), (int, float)):
        kpis.append(("ipTM", f"{float(cm['iptm']):.2f}"))
    else:
        short_kind = {"cyclic_peptide": "Cyclic", "peptide": "Peptide", "protein": "PPI", "nucleic": "NA", "ligand": "Lig"}.get(cpx.partner_kind, cpx.partner_kind[:7])
        short_par = report.partner_resname[:6] if report.partner_resname else short_kind
        kpis.append(("Partner", f"{report.partner_chain or '?'}:{short_par}"))

    contacts_rows: list[list[str]] = []
    for c in report.contacts[:14]:
        d = c.to_dict(numbering=spec.numbering)
        ang_parts = []
        if d.get("donor_angle_deg") is not None:
            ang_parts.append(f"D:{d['donor_angle_deg']:.0f}")
        if d.get("acceptor_angle_deg") is not None:
            ang_parts.append(f"A:{d['acceptor_angle_deg']:.0f}")
        elif d.get("angle_deg") is not None:
            ang_parts.append(f"{d['angle_deg']:.0f}")
        contacts_rows.append(
            [
                str(d["kind"]),
                f"{d['partner_chain']}:{d['partner_label']}",
                str(d["partner_atom"]),
                f"{d['receptor_chain']}:{d['receptor_label']}",
                str(d["receptor_atom"]),
                f"{d['distance']:.2f}",
                " / ".join(ang_parts) if ang_parts else "—",
                f"{d['buried_sasa_a2']:.1f}" if d.get("buried_sasa_a2") is not None else "—",
                str(d.get("evidence_level") or "heavy_atom"),
            ]
        )

    diff_summary = None
    diff_rows = None
    if isinstance(active_diff, dict) and active_diff.get("summary"):
        diff_summary = active_diff["summary"]
        diff_rows = []
        for dc in active_diff.get("diff_contacts", [])[:16]:
            diff_rows.append(
                [
                    str(dc["status"]).upper(),
                    str(dc["kind"]),
                    f"{dc['partner_chain']}:{dc['partner_label']}.{dc['partner_atom']}",
                    f"{dc['receptor_chain']}:{dc['receptor_label']}.{dc['receptor_atom']}",
                    f"{dc['ref_distance']:.2f}" if dc.get("ref_distance") is not None else "—",
                    f"{dc['var_distance']:.2f}" if dc.get("var_distance") is not None else "—",
                    f"{dc['delta_distance']:+.2f}" if dc.get("delta_distance") is not None else "—",
                ]
            )

    pptx_bytes = build_editable_pptx_bytes(
        title=f"{cpx.source_path.stem} — Interface Analysis",
        subtitle=f"{cpx.experimental_method} · {spec.template_id} · {cpx.title[:90]}",
        figure_png_bytes=figure_png_bytes,
        kpis=kpis,
        contacts_rows=contacts_rows,
        methods_text=methods,
        equivalent_cli=cli_cmd,
        dark_mode=dark_mode,
        diff_summary=diff_summary,
        diff_rows=diff_rows,
    )
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(pptx_bytes)
    return pptx_bytes
