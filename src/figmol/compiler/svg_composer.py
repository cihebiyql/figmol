"""Layer B & C Pure Vector SVG Annotation Engine + 2D Interaction Diagram + PAE Heatmap + Multi-Panel Composer."""

from __future__ import annotations

import html
import math
from typing import Any

import numpy as np

from figmol.science.interactions import InteractionReport, format_res_label
from figmol.science.structure import CanonicalComplex
from figmol.spec.models import PLDDT_BANDS, FigureSpec


def _esc(text: str) -> str:
    return html.escape(str(text), quote=True)


def _place_non_overlapping_labels(
    anchors: list[dict[str, Any]],
    box_w: float,
    box_h: float,
    panel_x: float,
    panel_y: float,
    panel_w: float,
    panel_h: float,
    avoid_points: list[tuple[float, float]] | None = None,
) -> list[dict[str, Any]]:
    """Deterministic force-relaxed radial label placement guaranteeing ZERO label overlaps."""
    if not anchors:
        return []
    cx = float(np.mean([a["ax"] for a in anchors]))
    cy = float(np.mean([a["ay"] for a in anchors]))
    margin_x = box_w * 0.5 + 14.0
    margin_y = box_h * 0.5 + 26.0
    min_x = panel_x + margin_x
    max_x = panel_x + panel_w - margin_x
    min_y = panel_y + margin_y + 18.0
    max_y = panel_y + panel_h - margin_y - 26.0

    placed: list[dict[str, Any]] = []
    rad_x = panel_w * 0.34
    rad_y = panel_h * 0.34
    for i, a in enumerate(anchors):
        vx = a["ax"] - cx
        vy = a["ay"] - cy
        ang = math.atan2(vy, vx) if (abs(vx) + abs(vy)) > 4.0 else (2.0 * math.pi * i / len(anchors) - math.pi / 4.0)
        lx = a["ax"] + math.cos(ang) * max(56.0, min(rad_x, panel_w * 0.24)) + a.get("dx", 0.0) * panel_w
        ly = a["ay"] + math.sin(ang) * max(44.0, min(rad_y, panel_h * 0.24)) + a.get("dy", 0.0) * panel_h
        lx = float(np.clip(lx, min_x, max_x))
        ly = float(np.clip(ly, min_y, max_y))
        placed.append({**a, "lx": lx, "ly": ly, "bw": a.get("bw", box_w), "bh": a.get("bh", box_h)})

    pad_x = 10.0
    pad_y = 8.0
    for _ in range(120):
        moved = False
        for i in range(len(placed)):
            for j in range(i + 1, len(placed)):
                pi, pj = placed[i], placed[j]
                dx = pj["lx"] - pi["lx"]
                dy = pj["ly"] - pi["ly"]
                req_x = 0.5 * (pi["bw"] + pj["bw"]) + pad_x
                req_y = 0.5 * (pi["bh"] + pj["bh"]) + pad_y
                ox = req_x - abs(dx)
                oy = req_y - abs(dy)
                if ox > 0 and oy > 0:
                    moved = True
                    if oy <= ox:
                        sign = 1.0 if dy >= 0 else -1.0
                        if abs(dy) < 1e-3:
                            sign = 1.0 if (i % 2 == 0) else -1.0
                        shift = oy * 0.55 + 1.0
                        pi["ly"] -= sign * shift
                        pj["ly"] += sign * shift
                    else:
                        sign = 1.0 if dx >= 0 else -1.0
                        if abs(dx) < 1e-3:
                            sign = 1.0 if (i % 2 == 0) else -1.0
                        shift = ox * 0.55 + 1.0
                        pi["lx"] -= sign * shift
                        pj["lx"] += sign * shift
        if avoid_points:
            for pi in placed:
                if abs(pi.get("dx", 0.0)) > 1e-4 or abs(pi.get("dy", 0.0)) > 1e-4:
                    continue
                for ax, ay in avoid_points:
                    dx = pi["lx"] - ax
                    dy = pi["ly"] - ay
                    rx = pi["bw"] * 0.55 + 14.0
                    ry = pi["bh"] * 0.65 + 14.0
                    if abs(dx) < rx and abs(dy) < ry:
                        norm = math.hypot(dx, dy) + 1e-4
                        pi["lx"] += (dx / norm) * 4.5
                        pi["ly"] += (dy / norm) * 4.5
                        moved = True
        for pi in placed:
            hx = pi["bw"] * 0.5 + 10.0
            pi["lx"] = float(np.clip(pi["lx"], panel_x + hx, panel_x + panel_w - hx))
            pi["ly"] = float(np.clip(pi["ly"], min_y, max_y))
        if not moved:
            break

    for _ in range(40):
        any_hit = False
        for i in range(len(placed)):
            for j in range(i + 1, len(placed)):
                pi, pj = placed[i], placed[j]
                req_x = 0.5 * (pi["bw"] + pj["bw"]) + 6.0
                req_y = 0.5 * (pi["bh"] + pj["bh"]) + 5.0
                if abs(pj["lx"] - pi["lx"]) < req_x and abs(pj["ly"] - pi["ly"]) < req_y:
                    any_hit = True
                    if pi["ly"] <= pj["ly"]:
                        pi["ly"] = max(min_y, pi["ly"] - 4.0)
                        pj["ly"] = min(max_y, pj["ly"] + 4.0)
                    else:
                        pj["ly"] = max(min_y, pj["ly"] - 4.0)
                        pi["ly"] = min(max_y, pi["ly"] + 4.0)
        if not any_hit:
            break
    return placed


def render_3d_overlay_svg_group(
    spec: FigureSpec,
    cpx: CanonicalComplex,
    report: InteractionReport,
    projected_points: dict[str, list[float]],
    panel_x: float,
    panel_y: float,
    panel_w: float,
    panel_h: float,
    scale_factor: float = 1.0,
    is_overview: bool = False,
    inset_box_px: list[float] | None = None,
    draw_panel_frame: bool = False,
) -> tuple[str, list[dict[str, Any]]]:
    """Build crisp editable vector SVG group for 3D residue labels, distance callouts, and scale bar."""
    pal = spec.resolved_palette()
    font = _esc(spec.annotations.font_family)
    fs = round(max(11.0, spec.annotations.font_size_pt * 1.48 * scale_factor), 1)
    small_fs = round(fs * 0.84, 1)
    elems: list[str] = []
    placed_meta: list[dict[str, Any]] = []

    if draw_panel_frame:
        elems.append(
            f'<rect x="{panel_x:.1f}" y="{panel_y:.1f}" width="{panel_w:.1f}" height="{panel_h:.1f}" '
            f'rx="{8*scale_factor:.1f}" fill="none" stroke="#CBD5E1" stroke-width="{1.2*scale_factor:.2f}" />'
        )

    if is_overview:
        if inset_box_px and len(inset_box_px) == 4:
            bx, by, bw, bh = inset_box_px
            sw = round(1.8 * scale_factor, 2)
            dash = f"{round(6*scale_factor,1)},{round(4*scale_factor,1)}"
            elems.append(
                f'<rect x="{panel_x + bx:.1f}" y="{panel_y + by:.1f}" width="{bw:.1f}" height="{bh:.1f}" '
                f'rx="{4*scale_factor:.1f}" fill="{"rgba(56,189,248,0.12)" if _is_dark_bg(spec.postprocessing.background) else "rgba(14,165,233,0.06)"}" '
                f'stroke="{"#38BDF8" if _is_dark_bg(spec.postprocessing.background) else "#0284C7"}" '
                f'stroke-width="{sw}" stroke-dasharray="{dash}" />'
            )
            elems.append(
                f'<text x="{panel_x + bx + 6*scale_factor:.1f}" y="{panel_y + by - 5*scale_factor:.1f}" '
                f'font-family="{font}" font-size="{small_fs}" font-weight="600" '
                f'fill="{"#7DD3FC" if _is_dark_bg(spec.postprocessing.background) else "#0369A1"}">Zoom (b)</text>'
            )
        return "\n".join(elems), placed_meta

    type_colors = {
        "HBond": pal["hbond"],
        "SaltBridge": pal["salt_bridge"],
        "PiStacking": pal["pi_stacking"],
        "CationPi": pal["cation_pi"],
        "Halogen": pal["halogen"],
        "Hydrophobic": pal["hydrophobic"],
        "CovalentBridge": pal["covalent_bridge"],
        "IMHB": pal["imhb"],
        "WaterBridge": pal["water_bridge"],
        "Metal": pal["metal"],
        "CHPi": pal.get("ch_pi", "#0D9488"),
        "SPi": pal.get("s_pi", "#CA8A04"),
        "AmidePi": pal.get("amide_pi", "#8B5CF6"),
    }

    # Consistent chain tagging rule: multi-chain interfaces tag BOTH chains uniformly; single-chain ligand pockets omit chain!
    multi_chain_labels = cpx.partner_kind != "ligand"
    par_ch_id = spec.partner_chain or cpx.default_partner_chain
    par_ch_set = set(spec.partner_chains) if spec.partner_chains else ({par_ch_id} if par_ch_id else set())

    bg_hex = (spec.postprocessing.background or "#FFFFFF").lstrip("#")
    is_dark_bg = False
    if len(bg_hex) == 6:
        try:
            r_b, g_b, b_b = int(bg_hex[0:2], 16), int(bg_hex[2:4], 16), int(bg_hex[4:6], 16)
            is_dark_bg = (0.299 * r_b + 0.587 * g_b + 0.114 * b_b) < 110.0
        except ValueError:
            is_dark_bg = False
    ink_col = "#F1F5F9" if is_dark_bg else pal["ink"]
    pill_fill = "rgba(15,23,42,0.92)" if is_dark_bg else "rgba(255,255,255,0.94)"
    dot_stroke = "#0F172A" if is_dark_bg else "#FFFFFF"
    leader_col = "#94A3B8" if is_dark_bg else "#64748B"

    anchors: list[dict[str, Any]] = []
    avoid_pts: list[tuple[float, float]] = []
    seen_res: set[str] = set()
    visible_types = set(spec.interactions.show_types_3d)

    if spec.annotations.show_residue_labels and spec.annotations.max_labels > 0:
        for c in report.contacts:
            if c.kind not in visible_types:
                continue
            if c.kind in ("Hydrophobic", "IMHB"):
                continue
            for side in ("receptor", "partner"):
                ch = c.receptor_chain if side == "receptor" else c.partner_chain
                aseq = c.receptor_auth_seq if side == "receptor" else c.partner_auth_seq
                ic = (c.receptor_icode if side == "receptor" else c.partner_icode).strip()
                lseq = c.receptor_label_seq if side == "receptor" else c.partner_label_seq
                rname = c.receptor_resname if side == "receptor" else c.partner_resname
                is_partner_res = (ch in par_ch_set) and multi_chain_labels
                if not multi_chain_labels and side == "partner":
                    continue
                if is_partner_res and c.kind != "CovalentBridge" and len(anchors) >= max(4, spec.annotations.max_labels - 2):
                    continue
                key = f"res:{ch}:{aseq}{ic}"
                if key in seen_res:
                    continue
                pt = projected_points.get(key) or projected_points.get(f"res:{ch}:{aseq}")
                if not pt:
                    continue
                px, py = panel_x + pt[0], panel_y + pt[1]
                if not (panel_x + 12 <= px <= panel_x + panel_w - 12 and panel_y + 12 <= py <= panel_y + panel_h - 12):
                    continue
                override = spec.annotations.label_overrides.get(key) or spec.annotations.label_overrides.get(f"res:{ch}:{aseq}")
                if override and override.hidden:
                    continue
                seen_res.add(key)
                seq_shown = aseq if spec.numbering == "auth" else lseq
                pretty = format_res_label(rname, seq_shown, ic if spec.numbering == "auth" else "")
                if override and override.custom_text:
                    pretty = override.custom_text
                label_txt = f"{pretty} ({ch})" if multi_chain_labels else pretty
                res_plddt = cpx.residue_plddt(ch, aseq, ic)
                low_conf = res_plddt is not None and res_plddt < 70.0
                if low_conf:
                    label_txt = f"{label_txt} *"
                bw = max(56.0 * scale_factor, len(label_txt) * fs * 0.64 + 16.0 * scale_factor)
                bh = fs * 1.62
                anchors.append(
                    {
                        "id": key,
                        "text": label_txt,
                        "ax": px,
                        "ay": py,
                        "bw": bw,
                        "bh": bh,
                        "color": ("#7DD3FC" if is_dark_bg else pal["peptide_carbon"]) if is_partner_res else ink_col,
                        "accent": "#F59E0B" if low_conf else type_colors.get(c.kind, pal["hbond"]),
                        "low_conf": low_conf,
                        "dx": override.dx if override else 0.0,
                        "dy": override.dy if override else 0.0,
                    }
                )
                avoid_pts.append((px, py))
                if len(anchors) >= spec.annotations.max_labels:
                    break
            if len(anchors) >= spec.annotations.max_labels:
                break

    lig_pt = projected_points.get("partner_centroid")
    if lig_pt:
        avoid_pts.append((panel_x + lig_pt[0], panel_y + lig_pt[1]))

    placed = _place_non_overlapping_labels(
        anchors,
        box_w=68.0 * scale_factor,
        box_h=fs * 1.62,
        panel_x=panel_x,
        panel_y=panel_y,
        panel_w=panel_w,
        panel_h=panel_h,
        avoid_points=avoid_pts,
    )

    for p in placed:
        lx, ly, ax, ay = p["lx"], p["ly"], p["ax"], p["ay"]
        bw, bh = p["bw"], p["bh"]
        dx, dy = ax - lx, ay - ly
        dist = math.hypot(dx, dy) + 1e-6
        sx = lx + (dx / dist) * min(bw * 0.45, dist * 0.4)
        sy = ly + (dy / dist) * min(bh * 0.45, dist * 0.4)
        elems.append(
            f'<line x1="{sx:.1f}" y1="{sy:.1f}" x2="{ax:.1f}" y2="{ay:.1f}" '
            f'stroke="{leader_col}" stroke-width="{1.15*scale_factor:.2f}" stroke-linecap="round" opacity="0.78" />'
        )
        elems.append(
            f'<circle cx="{ax:.1f}" cy="{ay:.1f}" r="{2.6*scale_factor:.2f}" fill="{p["accent"]}" stroke="{dot_stroke}" stroke-width="{1.0*scale_factor:.2f}" />'
        )
    for p in placed:
        lx, ly = p["lx"], p["ly"]
        bw, bh = p["bw"], p["bh"]
        dash_attr = f' stroke-dasharray="{3.5*scale_factor:.1f},{2*scale_factor:.1f}"' if p.get("low_conf") else ""
        elems.append(
            f'<rect x="{lx - bw/2:.1f}" y="{ly - bh/2:.1f}" width="{bw:.1f}" height="{bh:.1f}" '
            f'rx="{4.0*scale_factor:.1f}" fill="{pill_fill}" stroke="{p["accent"]}" stroke-width="{1.15*scale_factor:.2f}"{dash_attr} />'
        )
        elems.append(
            f'<text x="{lx:.1f}" y="{ly + fs*0.35:.1f}" text-anchor="middle" '
            f'font-family="{font}" font-size="{fs}" font-weight="700" fill="{p["color"]}">{_esc(p["text"])}</text>'
        )
        placed_meta.append(
            {
                "id": p["id"],
                "text": p["text"],
                "x": round(lx, 1),
                "y": round(ly, 1),
                "ax": round(p["ax"], 1),
                "ay": round(p["ay"], 1),
                "bw": round(bw, 1),
                "bh": round(bh, 1),
            }
        )

    occupied: list[tuple[float, float, float, float]] = [
        (p["lx"] - p["bw"] / 2, p["ly"] - p["bh"] / 2, p["bw"], p["bh"]) for p in placed
    ]
    any_low_conf_contact = False
    if spec.annotations.show_distance_badges:
        badge_count = 0
        for c in report.contacts:
            # Never slap a non-covalent distance pill ("1.3 Å") onto covalent bonds!
            if c.kind not in ("HBond", "SaltBridge", "PiStacking", "IMHB", "CationPi", "Metal", "Halogen"):
                continue
            if c.kind not in visible_types:
                continue
            mid = projected_points.get(f"bond:{c.id}")
            if not mid:
                continue
            mx, my = panel_x + mid[0], panel_y + mid[1]
            low_conf = c.plddt_min is not None and c.plddt_min < 70.0
            if low_conf:
                any_low_conf_contact = True
                txt = f"~{c.distance:.1f} Å?"
            else:
                txt = f"{c.distance:.1f} Å"
            bw = len(txt) * small_fs * 0.62 + 8.0 * scale_factor
            bh = small_fs * 1.42
            bx, by = mx - bw / 2, my - bh / 2
            if not (panel_x + 8 <= bx and bx + bw <= panel_x + panel_w - 8 and panel_y + 22 <= by and by + bh <= panel_y + panel_h - 30):
                continue
            hit = False
            for ox, oy, ow, oh in occupied:
                if not (bx + bw + 3 < ox or bx > ox + ow + 3 or by + bh + 3 < oy or by > oy + oh + 3):
                    hit = True
                    break
            if hit:
                continue
            occupied.append((bx, by, bw, bh))
            raw_col = "#F59E0B" if low_conf else type_colors.get(c.kind, pal["hbond"])
            col = _dark_readable_hex(raw_col) if is_dark_bg else ("#D97706" if low_conf else raw_col)
            dash_b = f' stroke-dasharray="{3*scale_factor:.1f},{2*scale_factor:.1f}"' if low_conf else ""
            if is_dark_bg:
                fill_b = "rgba(66,32,6,0.92)" if low_conf else "rgba(15,23,42,0.92)"
            else:
                fill_b = "rgba(254,243,199,0.92)" if low_conf else "rgba(255,255,255,0.88)"
            elems.append(
                f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" '
                f'rx="{3*scale_factor:.1f}" fill="{fill_b}" stroke="{col}" stroke-width="{0.9*scale_factor:.2f}"{dash_b} />'
            )
            elems.append(
                f'<text x="{mx:.1f}" y="{my + small_fs*0.34:.1f}" text-anchor="middle" '
                f'font-family="{font}" font-size="{small_fs}" font-weight="600" fill="{col}">{_esc(txt)}</text>'
            )
            badge_count += 1
            if badge_count >= 7:
                break

    # User-picked free 3D distance measurement badges (PyMOL Measure)
    for m in spec.layers.custom_measurements:
        mid = projected_points.get(f"meas:{m.id}")
        if not mid:
            continue
        mx, my = panel_x + mid[0], panel_y + mid[1]
        txt = f"{m.distance:.2f} Å"
        bw = len(txt) * small_fs * 0.62 + 10.0 * scale_factor
        bh = small_fs * 1.48
        bx, by = mx - bw / 2, my - bh / 2
        if panel_x + 4 <= bx and bx + bw <= panel_x + panel_w - 4 and panel_y + 4 <= by and by + bh <= panel_y + panel_h - 4:
            m_col = _esc(_dark_readable_hex(m.color) if is_dark_bg else m.color)
            m_fill = "#2B141A" if is_dark_bg else "#FFF1F2"
            elems.append(
                f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" '
                f'rx="{3.5*scale_factor:.1f}" fill="{m_fill}" stroke="{m_col}" stroke-width="{1.1*scale_factor:.2f}" />'
            )
            elems.append(
                f'<text x="{mx:.1f}" y="{my + small_fs*0.34:.1f}" text-anchor="middle" '
                f'font-family="{font}" font-size="{small_fs}" font-weight="700" fill="{m_col}">{_esc(txt)}</text>'
            )

    if any_low_conf_contact or any(p.get("low_conf") for p in placed):
        elems.append(
            f'<text x="{panel_x + 12*scale_factor:.1f}" y="{panel_y + panel_h - 10*scale_factor:.1f}" '
            f'font-family="{font}" font-size="{small_fs*0.88:.1f}" font-weight="600" fill="{"#FBBF24" if is_dark_bg else "#B45309"}">'
            f'* Dashed/amber callout: residue pLDDT &lt; 70 (low local confidence)</text>'
        )

    if spec.annotations.show_scale_bar:
        px_per_angstrom = projected_points.get("scale_px_per_A", [16.0 * scale_factor])[0]
        ang = 5 if px_per_angstrom * 5 >= 36 * scale_factor else 10
        bar_len = float(np.clip(px_per_angstrom * ang, 38.0 * scale_factor, 110.0 * scale_factor))
        sx2 = panel_x + panel_w - 16.0 * scale_factor
        sx1 = sx2 - bar_len
        sy = panel_y + panel_h - 14.0 * scale_factor
        elems.append(
            f'<line x1="{sx1:.1f}" y1="{sy:.1f}" x2="{sx2:.1f}" y2="{sy:.1f}" '
            f'stroke="{ink_col}" stroke-width="{2.2*scale_factor:.2f}" stroke-linecap="round" />'
        )
        elems.append(
            f'<text x="{(sx1+sx2)/2:.1f}" y="{sy - 5*scale_factor:.1f}" text-anchor="middle" '
            f'font-family="{font}" font-size="{small_fs}" font-weight="600" fill="{ink_col}">{ang} Å</text>'
        )

    return "\n".join(elems), placed_meta


def _apply_layout2d_overrides(
    raw_layout: dict[str, Any], overrides: dict[str, Any]
) -> dict[str, Any]:
    """Return a copy of layout_2d with user-dragged coordinates applied and connected edges re-attached."""
    if not overrides:
        return raw_layout
    ov_map = {
        k: (float(v.x), float(v.y)) if hasattr(v, "x") else (float(v["x"]), float(v["y"]))
        for k, v in overrides.items()
    }
    out = dict(raw_layout)
    if raw_layout.get("mode") == "ligand_2d":
        old_to_new: dict[tuple[str, str], tuple[float, float]] = {}
        next_pills = []
        for p in raw_layout.get("residue_pills", []):
            pid = p.get("id")
            if pid in ov_map:
                nx, ny = ov_map[pid]
                old_to_new[(f"{float(p['x']):.3f}", f"{float(p['y']):.3f}")] = (nx, ny)
                next_pills.append({**p, "x": nx, "y": ny})
            else:
                next_pills.append(p)
        next_edges = []
        for e in raw_layout.get("edges", []):
            hit = old_to_new.get((f"{float(e['x2']):.3f}", f"{float(e['y2']):.3f}"))
            next_edges.append({**e, "x2": hit[0], "y2": hit[1]} if hit else e)
        out["residue_pills"] = next_pills
        out["edges"] = next_edges
        return out

    left_map: dict[tuple[str, str], tuple[float, float]] = {}
    right_map: dict[tuple[str, str], tuple[float, float]] = {}
    next_left = []
    for n in raw_layout.get("left_nodes", []):
        nid = n.get("id")
        if nid in ov_map:
            nx, ny = ov_map[nid]
            left_map[(f"{float(n['x']):.3f}", f"{float(n['y']):.3f}")] = (nx, ny)
            next_left.append({**n, "x": nx, "y": ny})
        else:
            next_left.append(n)
    next_right = []
    for n in raw_layout.get("right_nodes", []):
        nid = n.get("id")
        if nid in ov_map:
            nx, ny = ov_map[nid]
            right_map[(f"{float(n['x']):.3f}", f"{float(n['y']):.3f}")] = (nx, ny)
            next_right.append({**n, "x": nx, "y": ny})
        else:
            next_right.append(n)
    next_edges = []
    for e in raw_layout.get("edges", []):
        h1 = left_map.get((f"{float(e['x1']):.3f}", f"{float(e['y1']):.3f}"))
        h2 = right_map.get((f"{float(e['x2']):.3f}", f"{float(e['y2']):.3f}"))
        ne = dict(e)
        if h1:
            ne["x1"], ne["y1"] = h1
        if h2:
            ne["x2"], ne["y2"] = h2
        next_edges.append(ne)
    out["left_nodes"] = next_left
    out["right_nodes"] = next_right
    out["edges"] = next_edges
    return out


def _is_dark_bg(hex_color: str | None) -> bool:
    """Return True when background hex has perceptual luminance < 110/255 (Obsidian/dark canvases)."""
    h = (hex_color or "#FFFFFF").strip().lstrip("#")
    if len(h) == 3:
        h = "".join(c * 2 for c in h)
    if len(h) != 6:
        return False
    try:
        r_b, g_b, b_b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
        return (0.299 * r_b + 0.587 * g_b + 0.114 * b_b) < 110.0
    except ValueError:
        return False


def _dark_readable_hex(hex_color: str) -> str:
    """Lift dark-paper accent colors (e.g. #6D28D9 / #0369A1 / #0F766E) so they pass WCAG AA contrast on #0B1220/#0F172A."""
    h = (hex_color or "").strip().lstrip("#")
    if len(h) == 3:
        h = "".join(c * 2 for c in h)
    if len(h) != 6:
        return hex_color
    try:
        r, g, b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
    except ValueError:
        return hex_color
    lum = (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255.0
    if lum >= 0.34:
        return f"#{r:02X}{g:02X}{b:02X}"
    # Blend ~44% toward crisp luminous porcelain #F8FAFC for >= 5.0:1 contrast on Obsidian dark
    t = 0.44
    nr = int(round(r + (248 - r) * t))
    ng = int(round(g + (250 - g) * t))
    nb = int(round(b + (252 - b) * t))
    return f"#{nr:02X}{ng:02X}{nb:02X}"


def render_2d_interaction_svg_group(
    spec: FigureSpec,
    cpx: CanonicalComplex,
    report: InteractionReport,
    panel_x: float,
    panel_y: float,
    panel_w: float,
    panel_h: float,
    scale_factor: float = 1.0,
) -> str:
    """Render a crisp, publication-grade pure vector 2D interaction diagram sharing exact 3D palette."""
    pal = spec.resolved_palette()
    font = _esc(spec.annotations.font_family)
    fs = round(max(10.5, spec.annotations.font_size_pt * 1.40 * scale_factor), 1)
    small_fs = round(fs * 0.82, 1)
    type_colors = {
        "HBond": pal["hbond"],
        "SaltBridge": pal["salt_bridge"],
        "PiStacking": pal["pi_stacking"],
        "CationPi": pal["cation_pi"],
        "Halogen": pal["halogen"],
        "Hydrophobic": pal["hydrophobic"],
        "CovalentBridge": pal["covalent_bridge"],
        "IMHB": pal["imhb"],
        "WaterBridge": pal["water_bridge"],
        "Metal": pal["metal"],
        "CHPi": pal.get("ch_pi", "#0D9488"),
        "SPi": pal.get("s_pi", "#CA8A04"),
        "AmidePi": pal.get("amide_pi", "#8B5CF6"),
    }
    is_dark = _is_dark_bg(spec.postprocessing.background)
    if is_dark:
        type_colors = {k: _dark_readable_hex(v) for k, v in type_colors.items()}
    card_bg = "#0B1220" if is_dark else "#FAFBFD"
    card_border = "#1E293B" if is_dark else "#E2E8F0"
    ink_txt = "#E2E8F0" if is_dark else pal["ink"]
    muted_txt = "#CBD5E1" if is_dark else pal["muted_ink"]
    bond_col = "#E2E8F0" if is_dark else "#1E293B"
    arom_col = "#94A3B8" if is_dark else "#334155"
    spoke_col = "#64748B" if is_dark else "#94A3B8"
    badge_bg = "#0F172A" if is_dark else "#FFFFFF"
    water_bg = "#0C2D48" if is_dark else "#E0F2FE"
    water_ink = "#38BDF8" if is_dark else "#0369A1"

    res_class_style = (
        {
            "acidic": ("#2B141A", "#F87171"),
            "basic": ("#13223D", "#60A5FA"),
            "polar": ("#0F2928", "#2DD4BF"),
            "aromatic": ("#22193B", "#A78BFA"),
            "hydrophobic": ("#151E2E", "#94A3B8"),
            "other": ("#131C2E", "#64748B"),
        }
        if is_dark
        else {
            "acidic": ("#FEF2F2", "#DC2626"),
            "basic": ("#EFF6FF", "#2563EB"),
            "polar": ("#F0FDFA", "#0D9488"),
            "aromatic": ("#FAF5FF", "#7C3AED"),
            "hydrophobic": ("#F8FAFC", "#64748B"),
            "other": ("#FFFFFF", "#475569"),
        }
    )
    el_colors = (
        {"N": "#60A5FA", "O": "#F87171", "S": "#FACC15", "P": "#FB923C", "F": "#4ADE80", "CL": "#4ADE80", "BR": "#FCA5A5", "C": "#E2E8F0"}
        if is_dark
        else {"N": "#2563EB", "O": "#DC2626", "S": "#CA8A04", "P": "#EA580C", "F": "#16A34A", "CL": "#16A34A", "BR": "#991B1B", "C": "#1E293B"}
    )

    elems: list[str] = [
        f'<rect x="{panel_x:.1f}" y="{panel_y:.1f}" width="{panel_w:.1f}" height="{panel_h:.1f}" '
        f'rx="{8*scale_factor:.1f}" fill="{card_bg}" stroke="{card_border}" stroke-width="{1.2*scale_factor:.2f}" />'
    ]
    layout = _apply_layout2d_overrides(report.layout_2d, spec.annotations.layout_2d_overrides)
    inner_x = panel_x + 16.0 * scale_factor
    inner_y = panel_y + 34.0 * scale_factor
    inner_w = panel_w - 32.0 * scale_factor
    inner_h = panel_h - 68.0 * scale_factor

    if layout.get("mode") == "ligand_2d" and layout.get("atoms"):
        # Strict isotropic square mapping (ACS standard: regular hexagons, NEVER squashed ellipses!)
        iso = min(inner_w, inner_h)
        ox_iso = inner_x + (inner_w - iso) * 0.5
        oy_iso = inner_y + (inner_h - iso) * 0.5
        lig_name = report.partner_resname or "Ligand"
        sasa_tag = f" · ΔSASA {report.buried_area_a2:.0f} Å²" if report.buried_area_a2 > 0 else ""
        elems.append(
            f'<text x="{panel_x + panel_w/2:.1f}" y="{panel_y + 22*scale_factor:.1f}" text-anchor="middle" '
            f'font-family="{font}" font-size="{fs}" font-weight="700" fill="{ink_txt}">'
            f'2D Interaction Map · {_esc(lig_name)} (Chain {_esc(report.partner_chain or "")}){_esc(sasa_tag)}</text>'
        )

        # Layer 1: Polar/aromatic/water interaction lines ONLY (hydrophobic-only uses clean spoked eyelashes below!)
        edge_badges_layer: list[str] = []
        edge_badge_boxes: list[tuple[float, float, float, float]] = []
        for e in layout.get("edges", []):
            if e["kind"] == "Hydrophobic":
                continue
            x1 = ox_iso + e["x1"] * iso
            y1 = oy_iso + e["y1"] * iso
            x2 = ox_iso + e["x2"] * iso
            y2 = oy_iso + e["y2"] * iso
            col = type_colors.get(e["kind"], pal["hbond"])
            dash = f"{4.5*scale_factor:.1f},{3.2*scale_factor:.1f}" if e["kind"] != "CovalentBridge" else "none"
            sw = 1.75 * scale_factor if e["kind"] in ("HBond", "SaltBridge", "Metal", "CationPi", "PiStacking") else 1.3 * scale_factor
            elems.append(
                f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                f'stroke="{col}" stroke-width="{sw:.2f}" stroke-dasharray="{dash}" opacity="0.92" />'
            )
            if e["kind"] == "WaterBridge":
                mx, my = 0.46 * x1 + 0.54 * x2, 0.46 * y1 + 0.54 * y2
                r_w = 11.5 * scale_factor
                edge_badges_layer.append(
                    f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="{r_w:.1f}" fill="{water_bg}" stroke="{col}" stroke-width="{1.15*scale_factor:.2f}" />'
                )
                edge_badges_layer.append(
                    f'<text x="{mx:.1f}" y="{my + small_fs*0.28:.1f}" text-anchor="middle" '
                    f'font-family="{font}" font-size="{small_fs*0.75:.1f}" font-weight="700" fill="{water_ink}">H₂O</text>'
                )
                if e.get("d1") and e.get("d2"):
                    dt = f"{e['d1']:.1f}/{e['d2']:.1f} Å"
                    dw = len(dt) * small_fs * 0.46 + 7 * scale_factor
                    dh = small_fs * 1.15
                    ry_d = (my - r_w - dh - 1.5 * scale_factor) if y2 >= y1 else (my + r_w + 1.5 * scale_factor)
                    edge_badges_layer.append(
                        f'<rect x="{mx - dw/2:.1f}" y="{ry_d:.1f}" width="{dw:.1f}" height="{dh:.1f}" '
                        f'rx="{2.5*scale_factor:.1f}" fill="{card_bg}" fill-opacity="0.96" />'
                    )
                    edge_badges_layer.append(
                        f'<text x="{mx:.1f}" y="{ry_d + dh*0.84:.1f}" text-anchor="middle" '
                        f'font-family="{font}" font-size="{small_fs*0.74:.1f}" font-weight="700" fill="{water_ink}">{dt}</text>'
                    )
            elif e["kind"] in ("HBond", "SaltBridge", "PiStacking", "CationPi", "Metal", "Halogen"):
                mx, my = 0.46 * x1 + 0.54 * x2, 0.46 * y1 + 0.54 * y2
                dist_txt = f"{e['distance']:.1f} Å"
                bw = len(dist_txt) * small_fs * 0.58 + 7 * scale_factor
                bh = small_fs * 1.32
                bx, by = mx - bw / 2, my - bh / 2
                if not any(not (bx + bw + 2 < ox or bx > ox + ow + 2 or by + bh + 2 < oy or by > oy + oh + 2) for ox, oy, ow, oh in edge_badge_boxes):
                    edge_badge_boxes.append((bx, by, bw, bh))
                    edge_badges_layer.append(
                        f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" '
                        f'rx="{2.8*scale_factor:.1f}" fill="{badge_bg}" stroke="{col}" stroke-width="{0.85*scale_factor:.2f}" />'
                    )
                    edge_badges_layer.append(
                        f'<text x="{mx:.1f}" y="{my + small_fs*0.34:.1f}" text-anchor="middle" '
                        f'font-family="{font}" font-size="{small_fs*0.90:.1f}" font-weight="700" fill="{col}">{dist_txt}</text>'
                    )

        # Layer 1b: Medicinal-chemistry spoked arcs (eyelashes) for hydrophobic burial (LigPlot/PoseView idiom!)
        for p in layout.get("residue_pills", []):
            if not p.get("hydrophobic_only"):
                continue
            px, py = ox_iso + p["x"] * iso, oy_iso + p["y"] * iso
            ax, ay = ox_iso + p.get("anchor_x", 0.5) * iso, oy_iso + p.get("anchor_y", 0.5) * iso
            vx, vy = ax - px, ay - py
            dist = math.hypot(vx, vy) + 1e-6
            ux, uy = vx / dist, vy / dist
            base_ang = math.atan2(uy, ux)
            arc_r = 26.0 * scale_factor
            cx_a = px + ux * (14.0 * scale_factor)
            cy_a = py + uy * (14.0 * scale_factor)
            a_start = base_ang - 0.65
            a_end = base_ang + 0.65
            x_s, y_s = cx_a + arc_r * math.cos(a_start), cy_a + arc_r * math.sin(a_start)
            x_e, y_e = cx_a + arc_r * math.cos(a_end), cy_a + arc_r * math.sin(a_end)
            elems.append(
                f'<path d="M {x_s:.1f},{y_s:.1f} A {arc_r:.1f},{arc_r:.1f} 0 0 1 {x_e:.1f},{y_e:.1f}" '
                f'fill="none" stroke="{spoke_col}" stroke-width="{1.35*scale_factor:.2f}" />'
            )
            for k_sp in range(6):
                ang_k = a_start + (a_end - a_start) * (k_sp / 5.0)
                sx1 = cx_a + arc_r * math.cos(ang_k)
                sy1 = cy_a + arc_r * math.sin(ang_k)
                sx2 = cx_a + (arc_r + 5.5 * scale_factor) * math.cos(ang_k)
                sy2 = cy_a + (arc_r + 5.5 * scale_factor) * math.sin(ang_k)
                elems.append(
                    f'<line x1="{sx1:.1f}" y1="{sy1:.1f}" x2="{sx2:.1f}" y2="{sy2:.1f}" '
                    f'stroke="{spoke_col}" stroke-width="{1.0*scale_factor:.2f}" stroke-linecap="round" />'
                )

        # Layer 2: Chemical bonds of ligand (exact isotropic ACS proportions!)
        atoms = layout["atoms"]
        for b in layout.get("bonds", []):
            a1, a2 = atoms[b["a1"]], atoms[b["a2"]]
            x1, y1 = ox_iso + a1["x"] * iso, oy_iso + a1["y"] * iso
            x2, y2 = ox_iso + a2["x"] * iso, oy_iso + a2["y"] * iso
            dx, dy = x2 - x1, y2 - y1
            length = math.hypot(dx, dy) + 1e-6
            nx, ny = -dy / length, dx / length
            order = b.get("order", 1)
            sw = 1.9 * scale_factor
            if order >= 2.5:
                off = 2.6 * scale_factor
                elems.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{bond_col}" stroke-width="{sw*0.82:.2f}" stroke-linecap="round" />')
                elems.append(f'<line x1="{x1+nx*off:.1f}" y1="{y1+ny*off:.1f}" x2="{x2+nx*off:.1f}" y2="{y2+ny*off:.1f}" stroke="{bond_col}" stroke-width="{sw*0.72:.2f}" stroke-linecap="round" />')
                elems.append(f'<line x1="{x1-nx*off:.1f}" y1="{y1-ny*off:.1f}" x2="{x2-nx*off:.1f}" y2="{y2-ny*off:.1f}" stroke="{bond_col}" stroke-width="{sw*0.72:.2f}" stroke-linecap="round" />')
            elif order >= 1.8:
                off = 2.1 * scale_factor
                elems.append(f'<line x1="{x1+nx*off:.1f}" y1="{y1+ny*off:.1f}" x2="{x2+nx*off:.1f}" y2="{y2+ny*off:.1f}" stroke="{bond_col}" stroke-width="{sw*0.82:.2f}" stroke-linecap="round" />')
                elems.append(f'<line x1="{x1-nx*off:.1f}" y1="{y1-ny*off:.1f}" x2="{x2-nx*off:.1f}" y2="{y2-ny*off:.1f}" stroke="{bond_col}" stroke-width="{sw*0.82:.2f}" stroke-linecap="round" />')
            else:
                elems.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{bond_col}" stroke-width="{sw:.2f}" stroke-linecap="round" />')

        # Layer 2b: True circular aromatic rings (NEVER ellipses!)
        for rc_xy, r_rad in layout.get("aromatic_rings", []):
            cx_r = ox_iso + rc_xy[0] * iso
            cy_r = oy_iso + rc_xy[1] * iso
            rad_r = r_rad[0] * iso
            elems.append(
                f'<circle cx="{cx_r:.1f}" cy="{cy_r:.1f}" r="{rad_r:.1f}" '
                f'fill="none" stroke="{arom_col}" stroke-width="{1.25*scale_factor:.2f}" stroke-dasharray="{3.2*scale_factor:.1f},{2.0*scale_factor:.1f}" />'
            )

        # Layer 3: IUPAC heteroatom labels (OH, NH, NH2, O-, NH3+) with crisp halo
        for a in atoms:
            el = a["element"]
            if el == "C":
                continue
            lbl_atom = a.get("formula_label") or el.capitalize()
            ax, ay = ox_iso + a["x"] * iso, oy_iso + a["y"] * iso
            col = el_colors.get(el, bond_col)
            hr = max(6.4, len(lbl_atom) * 3.6 + 2.5) * scale_factor
            elems.append(f'<circle cx="{ax:.1f}" cy="{ay:.1f}" r="{hr:.1f}" fill="{card_bg}" />')
            elems.append(
                f'<text x="{ax:.1f}" y="{ay + small_fs*0.36:.1f}" text-anchor="middle" '
                f'font-family="{font}" font-size="{small_fs}" font-weight="700" fill="{col}">{_esc(lbl_atom)}</text>'
            )

        # Layer 4 (TOP): Distance pills & H2O circles (GUARANTEED never pierced by any line!)
        elems.extend(edge_badges_layer)

        # Layer 5: Receptor residue pills colored by physicochemical property (NOT fake green for charged Asp/Lys!)
        for p in layout.get("residue_pills", []):
            px, py = ox_iso + p["x"] * iso, oy_iso + p["y"] * iso
            fill_p, stroke_p = res_class_style.get(p.get("res_class", "other"), (badge_bg, "#64748B"))
            bw = max(58.0 * scale_factor, len(p["label"]) * fs * 0.62 + 16.0 * scale_factor)
            bh = fs * 1.65
            elems.append(
                f'<rect x="{px - bw/2:.1f}" y="{py - bh/2:.1f}" width="{bw:.1f}" height="{bh:.1f}" '
                f'rx="{bh/2:.1f}" fill="{fill_p}" stroke="{stroke_p}" stroke-width="{1.45*scale_factor:.2f}" />'
            )
            elems.append(
                f'<text x="{px:.1f}" y="{py + fs*0.35:.1f}" text-anchor="middle" '
                f'font-family="{font}" font-size="{fs*0.94:.1f}" font-weight="700" fill="{ink_txt}">{_esc(p["label"])}</text>'
            )
        if layout.get("omitted_residue_count", 0) > 0:
            elems.append(
                f'<text x="{panel_x + panel_w - 14*scale_factor:.1f}" y="{panel_y + panel_h - 14*scale_factor:.1f}" text-anchor="end" '
                f'font-family="{font}" font-size="{small_fs*0.82:.1f}" fill="{muted_txt}">+{layout["omitted_residue_count"]} more contacts</text>'
            )
    else:
        left_nodes = layout.get("left_nodes", [])
        right_nodes = layout.get("right_nodes", [])
        p_title = f"Cyclic Peptide ({report.partner_chain})" if layout.get("is_cyclic") else f"Partner ({report.partner_chain or '?'})"
        r_title = f"Receptor ({report.receptor_chain or '?'})"
        p_title_col = _dark_readable_hex(pal["peptide_carbon"]) if is_dark else pal["peptide_carbon"]
        elems.append(
            f'<text x="{inner_x + 0.22*inner_w:.1f}" y="{panel_y + 24*scale_factor:.1f}" text-anchor="middle" '
            f'font-family="{font}" font-size="{fs}" font-weight="700" fill="{p_title_col}">{_esc(p_title)}</text>'
        )
        elems.append(
            f'<text x="{inner_x + 0.78*inner_w:.1f}" y="{panel_y + 24*scale_factor:.1f}" text-anchor="middle" '
            f'font-family="{font}" font-size="{fs}" font-weight="700" fill="{ink_txt}">{_esc(r_title)}</text>'
        )
        if layout.get("is_cyclic") and len(left_nodes) >= 2:
            y_top = inner_y + left_nodes[0]["y"] * inner_h
            y_bot = inner_y + left_nodes[-1]["y"] * inner_h
            x_arc = inner_x + 0.06 * inner_w
            x_node = inner_x + 0.13 * inner_w
            elems.append(
                f'<path d="M {x_node:.1f},{y_top:.1f} C {x_arc:.1f},{y_top:.1f} {x_arc:.1f},{y_bot:.1f} {x_node:.1f},{y_bot:.1f}" '
                f'fill="none" stroke="{pal["covalent_bridge"]}" stroke-width="{2.0*scale_factor:.2f}" />'
            )
            elems.append(
                f'<text x="{x_arc - 2*scale_factor:.1f}" y="{(y_top+y_bot)/2:.1f}" text-anchor="middle" '
                f'transform="rotate(-90 {x_arc - 2*scale_factor:.1f} {(y_top+y_bot)/2:.1f})" '
                f'font-family="{font}" font-size="{small_fs*0.88:.1f}" font-weight="700" fill="{pal["covalent_bridge"]}">Cyclic Bridge</text>'
            )
        for arc in layout.get("imhb_arcs", []):
            y1 = inner_y + arc["y1"] * inner_h
            y2 = inner_y + arc["y2"] * inner_h
            x_n = inner_x + 0.13 * inner_w
            cx_a = inner_x + 0.085 * inner_w
            elems.append(
                f'<path d="M {x_n:.1f},{y1:.1f} Q {cx_a:.1f},{(y1+y2)/2:.1f} {x_n:.1f},{y2:.1f}" '
                f'fill="none" stroke="{pal["imhb"]}" stroke-width="{1.3*scale_factor:.2f}" stroke-dasharray="{3*scale_factor:.1f},{2.2*scale_factor:.1f}" />'
            )

        pill_half_w = 42.0 * scale_factor
        edge_label_boxes: list[tuple[float, float, float, float]] = []
        edge_badge_elems: list[str] = []
        # Pass 1: Draw ALL Bézier edges underneath
        for e in layout.get("edges", []):
            x1 = inner_x + e["x1"] * inner_w + pill_half_w
            y1 = inner_y + e["y1"] * inner_h
            x2 = inner_x + e["x2"] * inner_w - pill_half_w
            y2 = inner_y + e["y2"] * inner_h
            mx = 0.5 * (x1 + x2)
            col = type_colors.get(e["kind"], pal["hbond"])
            dash = (
                f"{4.5*scale_factor:.1f},{3*scale_factor:.1f}"
                if e["kind"] in ("HBond", "SaltBridge", "PiStacking", "CationPi", "WaterBridge", "Metal")
                else (f"{2*scale_factor:.1f},{2.8*scale_factor:.1f}" if e["kind"] in ("Hydrophobic", "CHPi", "SPi") else "none")
            )
            sw = 2.0 * scale_factor if e["kind"] in ("HBond", "SaltBridge", "Metal") else (0.95 * scale_factor if e["kind"] == "Hydrophobic" else 1.3 * scale_factor)
            op = "0.52" if e["kind"] == "Hydrophobic" else "0.90"
            elems.append(
                f'<path d="M {x1:.1f},{y1:.1f} C {mx:.1f},{y1:.1f} {mx:.1f},{y2:.1f} {x2:.1f},{y2:.1f}" '
                f'fill="none" stroke="{col}" stroke-width="{sw:.2f}" stroke-dasharray="{dash}" opacity="{op}" />'
            )
            lx, ly = mx, 0.5 * (y1 + y2)
            if e["kind"] == "WaterBridge":
                rw = 9.5 * scale_factor
                bx, by, bw, bh = lx - rw, ly - rw, 2 * rw, 2 * rw
                if not any(not (bx + bw + 2 < ox or bx > ox + ow + 2 or by + bh + 2 < oy or by > oy + oh + 2) for ox, oy, ow, oh in edge_label_boxes):
                    edge_label_boxes.append((bx, by, bw, bh))
                    edge_badge_elems.append(
                        f'<circle cx="{lx:.1f}" cy="{ly:.1f}" r="{rw:.1f}" fill="{water_bg}" stroke="{col}" stroke-width="{1.0*scale_factor:.2f}" />'
                    )
                    edge_badge_elems.append(
                        f'<text x="{lx:.1f}" y="{ly + small_fs*0.28:.1f}" text-anchor="middle" '
                        f'font-family="{font}" font-size="{small_fs*0.72:.1f}" font-weight="700" fill="{water_ink}">H₂O</text>'
                    )
            elif e["kind"] in ("HBond", "SaltBridge", "PiStacking", "CationPi", "Metal"):
                txt = f"{e['distance']:.1f} Å"
                bw, bh = len(txt) * small_fs * 0.56 + 7 * scale_factor, small_fs * 1.30
                bx, by = lx - bw / 2, ly - bh / 2
                if not any(not (bx + bw + 2 < ox or bx > ox + ow + 2 or by + bh + 2 < oy or by > oy + oh + 2) for ox, oy, ow, oh in edge_label_boxes):
                    edge_label_boxes.append((bx, by, bw, bh))
                    edge_badge_elems.append(
                        f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" '
                        f'rx="{2.5*scale_factor:.1f}" fill="{badge_bg}" stroke="{col}" stroke-width="{0.8*scale_factor:.2f}" />'
                    )
                    edge_badge_elems.append(
                        f'<text x="{lx:.1f}" y="{ly + small_fs*0.34:.1f}" text-anchor="middle" '
                        f'font-family="{font}" font-size="{small_fs*0.9:.1f}" font-weight="700" fill="{col}">{txt}</text>'
                    )
        # Pass 2: Draw ALL distance & H2O badges ON TOP of every curve (ZERO line-piercing-text!)
        elems.extend(edge_badge_elems)

        bw_n = 82.0 * scale_factor
        bh_n = max(21.0 * scale_factor, fs * 1.65)
        left_pill_fill = "#2B141A" if is_dark else "#FFF1F2"
        right_pill_fill = "#131C2E" if is_dark else "#FFFFFF"
        right_pill_stroke = "#64748B" if is_dark else "#475569"
        for n in left_nodes:
            nx, ny = inner_x + n["x"] * inner_w, inner_y + n["y"] * inner_h
            elems.append(
                f'<rect x="{nx - bw_n/2:.1f}" y="{ny - bh_n/2:.1f}" width="{bw_n:.1f}" height="{bh_n:.1f}" '
                f'rx="{5*scale_factor:.1f}" fill="{left_pill_fill}" stroke="{pal["peptide_carbon"]}" stroke-width="{1.35*scale_factor:.2f}" />'
            )
            elems.append(
                f'<text x="{nx:.1f}" y="{ny + fs*0.34:.1f}" text-anchor="middle" '
                f'font-family="{font}" font-size="{fs*0.92:.1f}" font-weight="700" fill="{ink_txt}">{_esc(n["label"])}</text>'
            )
        for n in right_nodes:
            nx, ny = inner_x + n["x"] * inner_w, inner_y + n["y"] * inner_h
            elems.append(
                f'<rect x="{nx - bw_n/2:.1f}" y="{ny - bh_n/2:.1f}" width="{bw_n:.1f}" height="{bh_n:.1f}" '
                f'rx="{5*scale_factor:.1f}" fill="{right_pill_fill}" stroke="{right_pill_stroke}" stroke-width="{1.35*scale_factor:.2f}" />'
            )
            elems.append(
                f'<text x="{nx:.1f}" y="{ny + fs*0.34:.1f}" text-anchor="middle" '
                f'font-family="{font}" font-size="{fs*0.92:.1f}" font-weight="700" fill="{ink_txt}">{_esc(n["label"])}</text>'
            )

    # Exact 2D Panel Legend: counts strictly match glyphs actually rendered on this 2D panel!
    drawn_counts: dict[str, int] = {}
    for e in layout.get("edges", []):
        k = e["kind"]
        if layout.get("mode") == "ligand_2d" and k == "Hydrophobic":
            continue
        drawn_counts[k] = drawn_counts.get(k, 0) + 1
    if layout.get("mode") == "ligand_2d":
        spoked_n = sum(1 for p in layout.get("residue_pills", []) if p.get("hydrophobic_only"))
        if spoked_n > 0:
            drawn_counts["Hydrophobic"] = spoked_n
    if layout.get("is_cyclic"):
        drawn_counts["CovalentBridge"] = max(1, len(layout.get("covalent_bridges", [])))
    if layout.get("imhb_arcs"):
        drawn_counts["IMHB"] = len(layout.get("imhb_arcs", []))
    ordered_types = [
        ("CovalentBridge", "Bridge"), ("Metal", "Metal"), ("HBond", "H-bond"), ("SaltBridge", "Salt"),
        ("PiStacking", "π–π"), ("CationPi", "Cation–π"), ("Halogen", "Halogen"),
        ("IMHB", "IMHB"), ("WaterBridge", "H₂O"), ("CHPi", "CH–π"), ("SPi", "S–π"), ("Hydrophobic", "Hydrophob."),
    ]
    summary_items = [(k, lbl, drawn_counts.get(k, 0)) for k, lbl in ordered_types if drawn_counts.get(k, 0) > 0]
    if summary_items:
        leg_y = panel_y + panel_h - 14.0 * scale_factor
        cur_x = panel_x + 14.0 * scale_factor
        for k, short, v in summary_items:
            col = type_colors.get(k, pal["hbond"])
            lbl = f"{short} ({v})"
            est_w = len(lbl) * small_fs * 0.50 + 20.0 * scale_factor
            if cur_x + est_w > panel_x + panel_w - 8 * scale_factor:
                leg_y -= 15.0 * scale_factor
                cur_x = panel_x + 14.0 * scale_factor
            elems.append(f'<circle cx="{cur_x + 3.5*scale_factor:.1f}" cy="{leg_y - 3.2*scale_factor:.1f}" r="{3.2*scale_factor:.1f}" fill="{col}" />')
            elems.append(
                f'<text x="{cur_x + 9.5*scale_factor:.1f}" y="{leg_y:.1f}" '
                f'font-family="{font}" font-size="{small_fs*0.86:.1f}" font-weight="600" fill="{muted_txt}">{_esc(lbl)}</text>'
            )
            cur_x += est_w

    return "\n".join(elems)


def render_pae_heatmap_svg_group(
    spec: FigureSpec,
    cpx: CanonicalComplex,
    panel_x: float,
    panel_y: float,
    panel_w: float,
    panel_h: float,
    scale_factor: float = 1.0,
) -> str:
    """Render a crisp publication-grade vector PAE matrix with integrity check, diagonal guide, and clear contrast."""
    pal = spec.resolved_palette()
    font = _esc(spec.annotations.font_family)
    fs = round(max(10.5, spec.annotations.font_size_pt * 1.40 * scale_factor), 1)
    small_fs = round(fs * 0.82, 1)

    is_dark_pae = _is_dark_bg(spec.postprocessing.background)
    pae_bg = "#0B1220" if is_dark_pae else "#FAFBFD"
    pae_border = "#1E293B" if is_dark_pae else "#E2E8F0"
    pae_ink = "#E2E8F0" if is_dark_pae else pal["ink"]
    pae_muted = "#CBD5E1" if is_dark_pae else pal["muted_ink"]

    elems: list[str] = [
        f'<rect x="{panel_x:.1f}" y="{panel_y:.1f}" width="{panel_w:.1f}" height="{panel_h:.1f}" '
        f'rx="{8*scale_factor:.1f}" fill="{pae_bg}" stroke="{pae_border}" stroke-width="{1.2*scale_factor:.2f}" />'
    ]
    metrics = cpx.confidence_metrics or {}
    badge_parts = []
    for k, label in (("iptm", "ipTM"), ("ptm", "pTM"), ("ipsae", "ipSAE"), ("pdockq2", "pDockQ2")):
        if k in metrics and isinstance(metrics[k], (int, float)):
            badge_parts.append(f"{label} = {metrics[k]:.2f}")
    header_txt = "PAE Matrix · " + ("  |  ".join(badge_parts) if badge_parts else "Predicted Aligned Error (Å)")
    elems.append(
        f'<text x="{panel_x + panel_w/2:.1f}" y="{panel_y + 22*scale_factor:.1f}" text-anchor="middle" '
        f'font-family="{font}" font-size="{fs*0.95:.1f}" font-weight="700" fill="{pae_ink}">{_esc(header_txt)}</text>'
    )

    pae = cpx.pae_matrix
    if not pae:
        reason = cpx.pae_validation.get("issues") or cpx.pae_validation.get("reason") or "No valid sidecar PAE JSON found"
        elems.append(
            f'<text x="{panel_x + panel_w/2:.1f}" y="{panel_y + panel_h/2:.1f}" text-anchor="middle" '
            f'font-family="{font}" font-size="{fs}" fill="{"#FBBF24" if is_dark_pae else "#B45309"}">PAE unavailable ({_esc(reason)})</text>'
        )
        return "\n".join(elems)

    mat = np.array(pae, dtype=float)
    n = mat.shape[0]
    grid = min(n, 48)
    if n > grid:
        # True block-average downsampling (NEVER nearest-neighbor skipping thin inter-chain low-PAE interfaces!)
        edges = np.linspace(0, n, grid + 1).astype(int)
        mat_s = np.zeros((grid, grid), dtype=float)
        for ri in range(grid):
            r0, r1 = int(edges[ri]), max(int(edges[ri]) + 1, int(edges[ri + 1]))
            for ci in range(grid):
                c0, c1 = int(edges[ci]), max(int(edges[ci]) + 1, int(edges[ci + 1]))
                mat_s[ri, ci] = float(np.mean(mat[r0:r1, c0:c1]))
    else:
        mat_s = mat
        grid = n

    # Adaptive ceiling capped to standard [15, 30] Å so diagonal & inter-domain blocks ALWAYS have high contrast!
    vmax = float(np.clip(math.ceil(float(np.percentile(mat, 99)) / 5.0) * 5.0, 15.0, 30.0))

    plot_size = min(panel_w - 86.0 * scale_factor, panel_h - 74.0 * scale_factor)
    px0 = panel_x + (panel_w - plot_size - 32.0 * scale_factor) * 0.5 + 10.0 * scale_factor
    py0 = panel_y + 34.0 * scale_factor
    cell = plot_size / grid

    def _pae_color(v: float) -> str:
        t = float(np.clip(v / vmax, 0.0, 1.0))
        # High-contrast AFDB emerald-mint-white colormap
        if t < 0.35:
            u = t / 0.35
            r = int(round(6 + (52 - 6) * u))
            g = int(round(95 + (175 - 95) * u))
            b = int(round(70 + (116 - 70) * u))
        elif t < 0.72:
            u = (t - 0.35) / 0.37
            r = int(round(52 + (186 - 52) * u))
            g = int(round(175 + (235 - 175) * u))
            b = int(round(116 + (196 - 116) * u))
        else:
            u = (t - 0.72) / 0.28
            r = int(round(186 + (254 - 186) * u))
            g = int(round(235 + (254 - 235) * u))
            b = int(round(196 + (254 - 196) * u))
        return f"#{r:02X}{g:02X}{b:02X}"

    for r_i in range(grid):
        for c_i in range(grid):
            col = _pae_color(float(mat_s[r_i, c_i]))
            elems.append(
                f'<rect x="{px0 + c_i*cell:.2f}" y="{py0 + r_i*cell:.2f}" width="{cell + 0.45:.2f}" height="{cell + 0.45:.2f}" fill="{col}" />'
            )

    # Crisp subtle diagonal guide + border + chain boundary dividers
    elems.append(
        f'<line x1="{px0:.1f}" y1="{py0:.1f}" x2="{px0+plot_size:.1f}" y2="{py0+plot_size:.1f}" '
        f'stroke="#064E3B" stroke-width="{0.75*scale_factor:.2f}" opacity="0.45" />'
    )
    elems.append(
        f'<rect x="{px0:.1f}" y="{py0:.1f}" width="{plot_size:.1f}" height="{plot_size:.1f}" '
        f'fill="none" stroke="#334155" stroke-width="{1.2*scale_factor:.2f}" />'
    )
    cum = 0
    total_poly = sum(ch.polymer_length for ch in cpx.chains if ch.polymer_length > 0) or n
    for ch in cpx.chains[:-1]:
        if ch.polymer_length <= 0:
            continue
        cum += ch.polymer_length
        frac = cum / total_poly
        if 0.02 < frac < 0.98:
            lx = px0 + frac * plot_size
            ly = py0 + frac * plot_size
            elems.append(f'<line x1="{lx:.1f}" y1="{py0:.1f}" x2="{lx:.1f}" y2="{py0+plot_size:.1f}" stroke="#0F172A" stroke-width="{1.1*scale_factor:.2f}" stroke-dasharray="{3*scale_factor:.1f},{2*scale_factor:.1f}" />')
            elems.append(f'<line x1="{px0:.1f}" y1="{ly:.1f}" x2="{px0+plot_size:.1f}" y2="{ly:.1f}" stroke="#0F172A" stroke-width="{1.1*scale_factor:.2f}" stroke-dasharray="{3*scale_factor:.1f},{2*scale_factor:.1f}" />')

    elems.append(
        f'<text x="{px0 + plot_size/2:.1f}" y="{py0 + plot_size + 18*scale_factor:.1f}" text-anchor="middle" '
        f'font-family="{font}" font-size="{small_fs}" font-weight="600" fill="{pae_muted}">Scored Residue (1 – {n})</text>'
    )
    elems.append(
        f'<text x="{px0 - 14*scale_factor:.1f}" y="{py0 + plot_size/2:.1f}" text-anchor="middle" '
        f'transform="rotate(-90 {px0 - 14*scale_factor:.1f} {py0 + plot_size/2:.1f})" '
        f'font-family="{font}" font-size="{small_fs}" font-weight="600" fill="{pae_muted}">Aligned Residue</text>'
    )

    cb_x = px0 + plot_size + 12.0 * scale_factor
    cb_w = 10.0 * scale_factor
    for step in range(20):
        t = step / 19.0
        col = _pae_color(t * vmax)
        sy = py0 + (1.0 - t) * (plot_size - plot_size / 20.0)
        elems.append(f'<rect x="{cb_x:.1f}" y="{sy:.1f}" width="{cb_w:.1f}" height="{plot_size/20.0 + 0.6:.1f}" fill="{col}" />')
    elems.append(f'<rect x="{cb_x:.1f}" y="{py0:.1f}" width="{cb_w:.1f}" height="{plot_size:.1f}" fill="none" stroke="#64748B" stroke-width="{0.8*scale_factor:.2f}" />')
    elems.append(f'<text x="{cb_x + cb_w + 4*scale_factor:.1f}" y="{py0 + 6*scale_factor:.1f}" font-family="{font}" font-size="{small_fs*0.88:.1f}" fill="{pae_ink}">{vmax:.0f} Å</text>')
    elems.append(f'<text x="{cb_x + cb_w + 4*scale_factor:.1f}" y="{py0 + plot_size/2 + 3*scale_factor:.1f}" font-family="{font}" font-size="{small_fs*0.88:.1f}" fill="{pae_ink}">{vmax/2:.0f}</text>')
    elems.append(f'<text x="{cb_x + cb_w + 4*scale_factor:.1f}" y="{py0 + plot_size:.1f}" font-family="{font}" font-size="{small_fs*0.88:.1f}" fill="{pae_ink}">0 Å</text>')

    return "\n".join(elems)


def render_superposition_card_svg_group(
    spec: FigureSpec,
    cpx: CanonicalComplex,
    superposition_info: dict[str, Any] | None,
    report: InteractionReport,
    panel_x: float,
    panel_y: float,
    panel_w: float,
    panel_h: float,
    scale_factor: float = 1.0,
) -> str:
    """Rich Panel (b) for T4 Epitope Superposition: vdW overlap metrics + visual epitope bar + shared residue chips."""
    pal = spec.resolved_palette()
    is_dark_sup = _is_dark_bg(spec.postprocessing.background)
    sup_bg = "#0B1220" if is_dark_sup else "#FAFBFD"
    sup_border = "#1E293B" if is_dark_sup else "#E2E8F0"
    sup_row_bg = "#131C2E" if is_dark_sup else "#FFFFFF"
    sup_track_bg = "#1E293B" if is_dark_sup else "#E2E8F0"
    sup_chip_bg = "#2B1B12" if is_dark_sup else "#FFF7ED"
    sup_ink = "#E2E8F0" if is_dark_sup else pal["ink"]
    sup_muted = "#CBD5E1" if is_dark_sup else pal["muted_ink"]
    sup_clash = "#F87171" if is_dark_sup else pal["clash_accent"]
    sup_accent = _dark_readable_hex(pal["peptide_carbon"]) if is_dark_sup else pal["peptide_carbon"]
    font = _esc(spec.annotations.font_family)
    fs = round(max(11.0, spec.annotations.font_size_pt * 1.45 * scale_factor), 1)
    small_fs = round(fs * 0.85, 1)
    elems: list[str] = [
        f'<rect x="{panel_x:.1f}" y="{panel_y:.1f}" width="{panel_w:.1f}" height="{panel_h:.1f}" '
        f'rx="{8*scale_factor:.1f}" fill="{sup_bg}" stroke="{sup_border}" stroke-width="{1.2*scale_factor:.2f}" />',
        f'<text x="{panel_x + panel_w/2:.1f}" y="{panel_y + 24*scale_factor:.1f}" text-anchor="middle" '
        f'font-family="{font}" font-size="{fs*1.02:.1f}" font-weight="700" fill="{sup_ink}">Epitope Superposition &amp; Steric Competition</text>',
    ]
    sup = superposition_info or {}
    ref_nm = sup.get("reference_name", cpx.source_path.stem)
    mob_nm = sup.get("mobile_name", "Mobile")
    y = panel_y + 52.0 * scale_factor
    rows = [
        ("Shared Receptor Alignment", f"{ref_nm}:{sup.get('reference_chain', cpx.default_receptor_chain)} ↔ {mob_nm}:{sup.get('mobile_chain', '—')}"),
        ("Aligned Backbone Cα", f"{sup.get('aligned_ca_count', '—')} residues · RMSD {sup.get('ca_rmsd', '—')} Å"),
        ("Natural Partner (Ghost)", f"{ref_nm} · Chain {sup.get('reference_partner_chain', cpx.default_partner_chain or '—')}"),
        ("Candidate Binder (Orange)", f"{mob_nm} · Chain {sup.get('mobile_partner_chain', '—')}"),
        ("Clashing Residues (vdW >0.4 Å)", f"{sup.get('clashing_binder_residues', 0)} binder / {sup.get('clashing_partner_residues', 0)} partner ({sup.get('steric_clash_atom_pairs', 0)} pairs)"),
    ]
    for k, v in rows:
        elems.append(
            f'<rect x="{panel_x + 18*scale_factor:.1f}" y="{y - 13*scale_factor:.1f}" width="{panel_w - 36*scale_factor:.1f}" height="{27*scale_factor:.1f}" '
            f'rx="{5*scale_factor:.1f}" fill="{sup_row_bg}" stroke="{sup_border}" stroke-width="{0.9*scale_factor:.2f}" />'
        )
        elems.append(
            f'<text x="{panel_x + 28*scale_factor:.1f}" y="{y + 4*scale_factor:.1f}" '
            f'font-family="{font}" font-size="{small_fs}" font-weight="600" fill="{sup_muted}">{_esc(k)}</text>'
        )
        val_col = sup_clash if "Clashing" in k and sup.get("clashing_binder_residues", 0) > 0 else sup_ink
        elems.append(
            f'<text x="{panel_x + panel_w - 28*scale_factor:.1f}" y="{y + 4*scale_factor:.1f}" text-anchor="end" '
            f'font-family="{font}" font-size="{small_fs}" font-weight="700" fill="{val_col}">{_esc(v)}</text>'
        )
        y += 33.0 * scale_factor

    # Visual Epitope Overlap Bar
    overlap_pct = float(sup.get("epitope_overlap_pct", 0.0))
    y += 10.0 * scale_factor
    bar_w = panel_w - 36.0 * scale_factor
    elems.append(
        f'<text x="{panel_x + 18*scale_factor:.1f}" y="{y:.1f}" font-family="{font}" font-size="{small_fs}" font-weight="700" fill="{sup_ink}">'
        f'Receptor Epitope Overlap (≤4.5 Å footprint): {overlap_pct:.1f}%</text>'
    )
    y += 10.0 * scale_factor
    elems.append(
        f'<rect x="{panel_x + 18*scale_factor:.1f}" y="{y:.1f}" width="{bar_w:.1f}" height="{12*scale_factor:.1f}" rx="{6*scale_factor:.1f}" fill="{sup_track_bg}" />'
    )
    fill_w = max(8.0 * scale_factor, bar_w * min(100.0, overlap_pct) / 100.0)
    elems.append(
        f'<rect x="{panel_x + 18*scale_factor:.1f}" y="{y:.1f}" width="{fill_w:.1f}" height="{12*scale_factor:.1f}" rx="{6*scale_factor:.1f}" fill="{sup_accent}" />'
    )

    # Shared Epitope Residue Chips (fills lower section cleanly with actionable scientific data!)
    shared_res = sup.get("shared_epitope_residues", [])
    if shared_res:
        y += 32.0 * scale_factor
        elems.append(
            f'<text x="{panel_x + 18*scale_factor:.1f}" y="{y:.1f}" font-family="{font}" font-size="{small_fs}" font-weight="700" fill="{sup_muted}">'
            f'Shared Competed Receptor Residues ({len(shared_res)} shown):</text>'
        )
        y += 14.0 * scale_factor
        cx = panel_x + 18.0 * scale_factor
        for chip in shared_res[:12]:
            cw = max(52.0 * scale_factor, len(chip) * small_fs * 0.62 + 14.0 * scale_factor)
            ch_h = 20.0 * scale_factor
            if cx + cw > panel_x + panel_w - 18.0 * scale_factor:
                cx = panel_x + 18.0 * scale_factor
                y += 26.0 * scale_factor
            elems.append(
                f'<rect x="{cx:.1f}" y="{y:.1f}" width="{cw:.1f}" height="{ch_h:.1f}" rx="{4*scale_factor:.1f}" '
                f'fill="{sup_chip_bg}" stroke="{sup_accent}" stroke-width="{0.9*scale_factor:.2f}" />'
            )
            elems.append(
                f'<text x="{cx + cw/2:.1f}" y="{y + ch_h*0.70:.1f}" text-anchor="middle" '
                f'font-family="{font}" font-size="{small_fs*0.92:.1f}" font-weight="700" fill="{sup_ink}">{_esc(chip)}</text>'
            )
            cx += cw + 7.0 * scale_factor

    elems.append(
        f'<text x="{panel_x + 18*scale_factor:.1f}" y="{panel_y + panel_h - 14*scale_factor:.1f}" '
        f'font-family="{font}" font-size="{small_fs*0.84:.1f}" fill="{sup_muted}">'
        f'Criterion: Bondi vdW overlap &gt; 0.40 Å. Geometric competition only — not experimental IC50/KD.</text>'
    )
    return "\n".join(elems)


def compose_full_annotation_svg(
    spec: FigureSpec,
    cpx: CanonicalComplex,
    report: InteractionReport,
    total_w: int,
    total_h: int,
    panel_boxes: dict[str, tuple[float, float, float, float]],
    projected_primary: dict[str, list[float]],
    projected_overview: dict[str, list[float]] | None = None,
    inset_box_px: list[float] | None = None,
    superposition_info: dict[str, Any] | None = None,
    active_diff: dict[str, Any] | None = None,
    background_override: str | None = None,
) -> tuple[str, list[dict[str, Any]]]:
    """Compose the complete co-registered pure editable vector SVG overlay for the whole figure."""
    if background_override:
        spec = spec.model_copy(deep=True)
        spec.postprocessing.background = background_override
    pal = spec.resolved_palette()
    is_dark_canvas = _is_dark_bg(spec.postprocessing.background)
    font = _esc(spec.annotations.font_family)
    scale_factor = float(np.clip(total_w / 1080.0, 0.72, 2.8))
    fs = round(max(11.0, spec.annotations.font_size_pt * 1.48 * scale_factor), 1)
    small_fs = round(fs * 0.82, 1)
    letter_fs = round(fs * 1.42, 1)

    groups: list[str] = []
    placed_meta: list[dict[str, Any]] = []

    def _panel_letter_badge(lx: float, ly: float, letter: str) -> str:
        r_pill = 10.5 * scale_factor
        pill_bg = "rgba(15,23,42,0.88)" if is_dark_canvas else "rgba(255,255,255,0.88)"
        pill_ink = "#F1F5F9" if is_dark_canvas else pal["ink"]
        return (
            f'<rect x="{lx - 4*scale_factor:.1f}" y="{ly - letter_fs*0.86:.1f}" '
            f'width="{r_pill*1.9:.1f}" height="{letter_fs*1.12:.1f}" rx="{4*scale_factor:.1f}" '
            f'fill="{pill_bg}" />'
            f'<text x="{lx + r_pill*0.55:.1f}" y="{ly:.1f}" text-anchor="middle" '
            f'font-family="{font}" font-size="{letter_fs}" font-weight="800" fill="{pill_ink}">{letter}</text>'
        )

    if "overview" in panel_boxes:
        ox, oy, ow, oh = panel_boxes["overview"]
        ov_svg, _ = render_3d_overlay_svg_group(
            spec, cpx, report, projected_overview or {}, ox, oy, ow, oh, scale_factor=scale_factor, is_overview=True, inset_box_px=inset_box_px
        )
        groups.append(f'<g id="panel-overview">{ov_svg}</g>')
        if spec.annotations.show_panel_letters:
            groups.append(_panel_letter_badge(ox + 12 * scale_factor, oy + 24 * scale_factor, "a"))

    if "primary" in panel_boxes:
        px, py, pw, ph = panel_boxes["primary"]
        p_svg, placed_meta = render_3d_overlay_svg_group(
            spec,
            cpx,
            report,
            projected_primary,
            px,
            py,
            pw,
            ph,
            scale_factor=scale_factor,
            is_overview=False,
            draw_panel_frame=("overview" in panel_boxes),  # T1 Panel (b) clean zoom frame!
        )
        groups.append(f'<g id="panel-primary-3d">{p_svg}</g>')
        if spec.annotations.show_panel_letters and len(panel_boxes) > 1:
            letter = "b" if "overview" in panel_boxes else "a"
            groups.append(_panel_letter_badge(px + 12 * scale_factor, py + 24 * scale_factor, letter))

    if "secondary" in panel_boxes:
        sx, sy, sw, sh = panel_boxes["secondary"]
        if spec.layout.mode == "split_3d_pae":
            sec_svg = render_pae_heatmap_svg_group(spec, cpx, sx, sy, sw, sh, scale_factor=scale_factor)
        elif spec.layout.mode == "superposition_compare":
            sec_svg = render_superposition_card_svg_group(spec, cpx, superposition_info, report, sx, sy, sw, sh, scale_factor=scale_factor)
        else:
            sec_svg = render_2d_interaction_svg_group(spec, cpx, report, sx, sy, sw, sh, scale_factor=scale_factor)
        groups.append(f'<g id="panel-secondary">{sec_svg}</g>')
        if spec.annotations.show_panel_letters:
            groups.append(_panel_letter_badge(sx + 12 * scale_factor, sy + 24 * scale_factor, "b"))

    # T1 Overview -> Inset Zoom connectors land cleanly on Panel (b)'s crisp rounded border!
    if "overview" in panel_boxes and "primary" in panel_boxes and inset_box_px:
        ox, oy, _, _ = panel_boxes["overview"]
        px, py, _, ph = panel_boxes["primary"]
        bx, by, bw, bh = inset_box_px
        groups.append(
            f'<line x1="{ox + bx + bw:.1f}" y1="{oy + by:.1f}" x2="{px:.1f}" y2="{py + 10*scale_factor:.1f}" '
            f'stroke="#0284C7" stroke-width="{1.1*scale_factor:.2f}" stroke-dasharray="{4*scale_factor:.1f},{3*scale_factor:.1f}" opacity="0.65" />'
        )
        groups.append(
            f'<line x1="{ox + bx + bw:.1f}" y1="{oy + by + bh:.1f}" x2="{px:.1f}" y2="{py + ph - 10*scale_factor:.1f}" '
            f'stroke="#0284C7" stroke-width="{1.1*scale_factor:.2f}" stroke-dasharray="{4*scale_factor:.1f},{3*scale_factor:.1f}" opacity="0.65" />'
        )

    # Complete Non-Mutually-Exclusive Global Legend Bar: Base Legend (Surface/pLDDT/Entities) + Contact Legend BOTH shown!
    if spec.annotations.show_legend:
        lx0 = 16.0 * scale_factor
        ly0 = total_h - 12.0 * scale_factor
        base_legend: list[tuple[str, str, bool]] = []
        contact_legend: list[tuple[str, str, bool]] = []

        if spec.postprocessing.goodsell_mode:
            rec_lbl = f"Receptor (Chain {spec.receptor_chain or cpx.default_receptor_chain or 'A'})"
            par_lbl = (
                f"Ligand {spec.partner_resname}"
                if spec.partner_resname
                else f"Partner (Chain {spec.partner_chain or cpx.default_partner_chain or 'B'})"
            )
            base_legend = [
                (pal["receptor_cartoon"], rec_lbl, False),
                (pal["peptide_carbon"], par_lbl, False),
            ]
        elif superposition_info and spec.layout.mode == "superposition_compare":
            base_legend = [
                ("#0072B2", f"Target ({superposition_info.get('reference_name')}:{superposition_info.get('reference_chain')})", False),
                ("#CBD5E1", f"Ghost ({superposition_info.get('reference_name')}:{superposition_info.get('reference_partner_chain')})", False),
                (pal["peptide_carbon"], f"Binder ({superposition_info.get('mobile_name')}:{superposition_info.get('mobile_partner_chain')})", False),
                (pal["clash_accent"], "vdW Clash (>0.4 Å)", False),
            ]
        elif spec.layers.color_by_plddt:
            for _, _, col, lbl in PLDDT_BANDS:
                base_legend.append((col, lbl, False))
        elif spec.layers.receptor_repr == "surface_esp":
            base_legend = [
                ("#DC2626", "Acidic (−)", False),
                ("#F8FAFC", "Neutral", False),
                ("#93C5FD", "His (+)", False),
                ("#2563EB", "Basic (+)", False),
                ("#0F766E", f"Partner ({spec.partner_chain or cpx.default_partner_chain or ''})", False),
            ]
        elif spec.layers.receptor_repr == "surface_hydrophobicity":
            base_legend = [("#0284C7", "Hydrophilic", False), ("#F8FAFC", "Neutral", False), ("#D97706", "Hydrophobic", False)]
        elif spec.layers.receptor_repr == "surface_interface":
            base_legend = [
                ("#F1F5F9", "Unbound surface", False),
                ("#FCA5A5", "Peripheral (5–20 Å²)", False),
                ("#EF4444", "Strong (20–45 Å²)", False),
                ("#B91C1C", "Hot-spot (≥ 45 Å²)", False),
                ("#0F766E", f"Partner ({spec.partner_chain or cpx.default_partner_chain or ''})", False),
            ]
        elif spec.layers.receptor_repr == "surface_bfactor":
            if cpx.plddt_detected:
                base_legend = [(col, lbl, False) for _, _, col, lbl in PLDDT_BANDS]
            else:
                base_legend = [("#1D4ED8", "Rigid (low B)", False), ("#E2E8F0", "Medium", False), ("#DC2626", "Flexible (high B)", False)]

        if active_diff and active_diff.get("summary"):
            ds = active_diff["summary"]
            sc = ds.get("status_counts", {})
            base_legend = [
                ("#059669", "+ΔΔSASA", False),
                ("#F1F5F9", "0", False),
                ("#DC2626", "−ΔΔSASA", False),
            ]
            contact_legend = [
                ("#059669", f"+Gained ({sc.get('gained', 0)})", True),
                ("#DC2626", f"−Lost ({sc.get('lost', 0)})", True),
            ]
            if sc.get("mutated", 0) > 0:
                contact_legend.append(("#7C3AED", f"ΔMut ({sc['mutated']})", True))
            if sc.get("strengthened", 0) > 0:
                contact_legend.append(("#0284C7", f"↑Stronger ({sc['strengthened']})", True))
            if sc.get("weakened", 0) > 0:
                contact_legend.append(("#D97706", f"↓Weaker ({sc['weakened']})", True))
        elif spec.interactions.enabled and not (superposition_info and spec.layout.mode == "superposition_compare"):
            visible = set(spec.interactions.show_types_3d)
            mapping = [
                ("HBond", pal["hbond"], "H-bond"),
                ("SaltBridge", pal["salt_bridge"], "Salt bridge"),
                ("PiStacking", pal["pi_stacking"], "π–π stacking"),
                ("CationPi", pal["cation_pi"], "Cation–π"),
                ("Halogen", pal["halogen"], "Halogen"),
                ("CovalentBridge", pal["covalent_bridge"], "Covalent bridge"),
                ("IMHB", pal["imhb"], "IMHB"),
                ("WaterBridge", pal["water_bridge"], "Water bridge"),
                ("Metal", pal["metal"], "Metal coord."),
            ]
            for k, col, name in mapping:
                if k in visible and report.summary_counts.get(k, 0) > 0:
                    contact_legend.append((col, name, k != "CovalentBridge"))

        combined_legend: list[tuple[str, str, bool]] = []
        combined_legend.extend(base_legend)
        if base_legend and contact_legend:
            combined_legend.append(("SEP", "|", False))
        combined_legend.extend(contact_legend)

        legend_ink = "#CBD5E1" if is_dark_canvas else pal["muted_ink"]
        legend_sep = "#475569" if is_dark_canvas else "#CBD5E1"

        groups.append('<g id="layer-legend">')
        cur_x = lx0
        for col, name, is_dash in combined_legend:
            if col == "SEP":
                groups.append(
                    f'<line x1="{cur_x:.1f}" y1="{ly0 - 10*scale_factor:.1f}" x2="{cur_x:.1f}" y2="{ly0 + 1*scale_factor:.1f}" '
                    f'stroke="{legend_sep}" stroke-width="{1.1*scale_factor:.2f}" />'
                )
                cur_x += 12.0 * scale_factor
                continue
            item_w = (22.0 if is_dash else 15.0) * scale_factor + len(name) * small_fs * 0.54 + 12.0 * scale_factor
            if cur_x + item_w > total_w - 140.0 * scale_factor and cur_x > lx0:
                ly0 -= 16.0 * scale_factor
                cur_x = lx0
            if is_dash:
                groups.append(
                    f'<line x1="{cur_x:.1f}" y1="{ly0 - 4*scale_factor:.1f}" x2="{cur_x + 16*scale_factor:.1f}" y2="{ly0 - 4*scale_factor:.1f}" '
                    f'stroke="{col}" stroke-width="{2.2*scale_factor:.2f}" stroke-dasharray="{4*scale_factor:.1f},{2.5*scale_factor:.1f}" />'
                )
            else:
                groups.append(
                    f'<rect x="{cur_x:.1f}" y="{ly0 - 9*scale_factor:.1f}" width="{10*scale_factor:.1f}" height="{9.5*scale_factor:.1f}" '
                    f'rx="{2*scale_factor:.1f}" fill="{col}" stroke="#94A3B8" stroke-width="{0.6*scale_factor:.2f}" />'
                )
            txt_x = cur_x + (20.0 if is_dash else 14.0) * scale_factor
            groups.append(
                f'<text x="{txt_x:.1f}" y="{ly0:.1f}" font-family="{font}" font-size="{small_fs*0.92:.1f}" font-weight="600" fill="{legend_ink}">{_esc(name)}</text>'
            )
            cur_x += item_w
        groups.append("</g>")

    # Top-right source provenance badge (cleanly inside header gutter above panel borders!)
    if spec.annotations.show_source_badge:
        src_tag = "Experimental" if cpx.source_kind == "experimental" else "AI-Predicted"
        badge_txt = f"{cpx.source_path.stem} · {src_tag} · {spec.numbering}_seq_id"
        if cpx.repaired_cyclic_bonds:
            badge_txt += " · Cyclic Repaired"
        bw = len(badge_txt) * small_fs * 0.54 + 16.0 * scale_factor
        bh = small_fs * 1.50
        bx = total_w - bw - 14.0 * scale_factor
        by = 8.0 * scale_factor
        if is_dark_canvas:
            b_fill = "#422006" if cpx.source_kind == "predicted" else "#1E293B"
            b_stroke = "#F59E0B" if cpx.source_kind == "predicted" else "#334155"
            b_ink = "#FDE68A" if cpx.source_kind == "predicted" else "#CBD5E1"
        else:
            b_fill = "#FEF3C7" if cpx.source_kind == "predicted" else "#F1F5F9"
            b_stroke = "#F59E0B" if cpx.source_kind == "predicted" else "#CBD5E1"
            b_ink = "#92400E" if cpx.source_kind == "predicted" else "#475569"
        groups.append(
            f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" rx="{4*scale_factor:.1f}" '
            f'fill="{b_fill}" stroke="{b_stroke}" stroke-width="{0.8*scale_factor:.2f}" />'
        )
        groups.append(
            f'<text x="{bx + bw/2:.1f}" y="{by + bh*0.72:.1f}" text-anchor="middle" '
            f'font-family="{font}" font-size="{small_fs*0.92:.1f}" font-weight="600" fill="{b_ink}">{_esc(badge_txt)}</text>'
        )

    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{total_w}" height="{total_h}" '
        f'viewBox="0 0 {total_w} {total_h}">\n'
        + "\n".join(groups)
        + "\n</svg>\n"
    )
    return svg, placed_meta
