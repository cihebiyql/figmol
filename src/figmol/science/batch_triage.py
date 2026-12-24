"""Batch Pose Triage & 2D Interaction Fingerprint (IFP) Heatmap generator for AF3/Boltz-2/RFdiffusion/BindCraft folders."""

from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Any
from xml.sax.saxutils import escape

from figmol.science.interactions import InteractionEngine, format_res_label
from figmol.science.structure import StructureStore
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


def _composite_triage_score(row: dict[str, Any], anchor_total: int = 0) -> float:
    """Compute a transparent, deterministic multi-factor triage score (incorporating hotspot anchor_hits when provided)."""
    ipsae = float(row.get("ipsae") or 0.0)
    iptm = float(row.get("iptm") or 0.0)
    plddt = float(row.get("mean_plddt") or 0.0) / 100.0
    buried = min(float(row.get("buried_area_a2") or 0.0), 1200.0) / 1200.0
    polar = min(int(row.get("hbonds", 0)) + 2 * int(row.get("salt_bridges", 0)) + int(row.get("pi_stacking", 0)), 14) / 14.0
    clash_pen = min(int(row.get("steric_clashes", 0)), 10) * 0.08
    anchor_frac = (int(row.get("anchor_hits", 0)) / float(anchor_total)) if anchor_total > 0 else 0.0
    if ipsae > 0 or iptm > 0:
        base = 0.35 * max(ipsae, iptm) + 0.20 * plddt + 0.25 * buried + 0.20 * polar
    else:
        base = 0.50 * buried + 0.50 * polar
    score = (0.75 * base + 0.25 * anchor_frac) if anchor_total > 0 else base
    return round(max(0.0, score - clash_pen), 3)


def triage_folder(
    folder: str | Path,
    store: StructureStore | None = None,
    interaction_engine: InteractionEngine | None = None,
    anchor_residues: list[str] | None = None,
    max_files: int = 200,
    recursive: bool = False,
) -> dict[str, Any]:
    """Scan a folder of .cif/.pdb complexes, compute ipSAE/pDockQ2/ΔSASA/Clashes/IFP, and rank candidates."""
    base = Path(folder).expanduser().resolve()
    if not base.exists() or not base.is_dir():
        raise FileNotFoundError(f"Triage folder does not exist: {base}")

    s_store = store or StructureStore()
    ix_eng = interaction_engine or InteractionEngine()
    rules = InteractionRuleSpec(show_imhb=True)

    patterns = ("*.cif", "*.mmcif", "*.pdb")
    found: list[Path] = []
    for pat in patterns:
        it = base.rglob(pat) if recursive else base.glob(pat)
        found.extend(sorted(it))
    # Deduplicate & cap cleanly
    unique_files = list(dict.fromkeys(found))[: max(1, min(max_files, 500))]

    anchor_norm = {a.strip().upper() for a in (anchor_residues or []) if a.strip()}
    rows: list[dict[str, Any]] = []
    hotspot_freq: dict[str, int] = {}
    errors: list[dict[str, str]] = []

    for fpath in unique_files:
        try:
            cpx = s_store.load(str(fpath))
            rep = ix_eng.analyze(cpx, rules)
        except Exception as exc:
            errors.append({"file": fpath.name, "error": str(exc)})
            continue

        # Build per-receptor-residue IFP map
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

        anchor_hits = sum(1 for r_lbl in ifp if r_lbl.upper() in anchor_norm) if anchor_norm else 0
        conf = cpx.confidence_metrics or {}
        poly_bfs = [c.mean_bfactor for c in cpx.chains if c.polymer_length > 0]
        mean_plddt = None
        if cpx.plddt_detected and poly_bfs:
            scale = 1.0 if cpx.plddt_scale_100 else 100.0
            mean_plddt = round(float(sum(poly_bfs) / len(poly_bfs)) * scale, 1)

        row: dict[str, Any] = {
            "name": fpath.stem,
            "filename": fpath.name,
            "path": str(fpath),
            "source_kind": cpx.source_kind,
            "partner_kind": cpx.partner_kind,
            "receptor_chain": rep.receptor_chain,
            "partner": rep.partner_resname or rep.partner_chain or "-",
            "iptm": conf.get("iptm"),
            "ptm": conf.get("ptm"),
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
            "ifp": ifp,
        }
        row["composite_score"] = _composite_triage_score(row, anchor_total=len(anchor_norm))
        row["scoring_scale"] = "ai_confidence_plus_interface" if (row["ipsae"] or row["iptm"]) else "interface_geometry"
        rows.append(row)

    rows.sort(key=lambda r: (-r["composite_score"], -r["buried_area_a2"], r["steric_clashes"]))
    for rank_i, r in enumerate(rows, start=1):
        r["rank"] = rank_i

    # Top 18 conserved hotspot columns across the scanned ensemble
    hotspots = [k for k, _ in sorted(hotspot_freq.items(), key=lambda kv: (-kv[1], kv[0]))[:18]]
    heatmap_svg = render_ifp_heatmap_svg(rows[:20], hotspots)

    return {
        "folder": str(base),
        "scanned_count": len(unique_files),
        "succeeded_count": len(rows),
        "error_count": len(errors),
        "errors": errors[:10],
        "hotspots": hotspots,
        "candidates": rows,
        "ifp_heatmap_svg": heatmap_svg,
    }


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

    # Column headers (rotated -42 deg)
    for ci, hs in enumerate(hotspots):
        cx = left_pad + ci * cell_w + cell_w * 0.5
        cy = top_pad - 8
        parts.append(
            f'<text x="{cx:.1f}" y="{cy:.1f}" transform="rotate(-42 {cx:.1f} {cy:.1f})" '
            f'font-family="Arial, Helvetica, sans-serif" font-size="9.5" font-weight="600" fill="#334155">{escape(hs)}</text>'
        )

    # Right metric column titles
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

        # ΔSASA bar
        sasa_v = float(row.get("buried_area_a2") or 0.0)
        bar_w = max(2.0, min(62.0, (sasa_v / max_sasa) * 62.0))
        parts.append(f'<rect x="{mx0}" y="{ry + 6}" width="62" height="12" rx="3" fill="#E2E8F0"/>')
        parts.append(f'<rect x="{mx0}" y="{ry + 6}" width="{bar_w:.1f}" height="12" rx="3" fill="#0EA5E9"/>')
        parts.append(
            f'<text x="{mx0 + 31}" y="{ry + 15:.1f}" text-anchor="middle" font-family="Arial, sans-serif" '
            f'font-size="8.5" font-weight="700" fill="#0F172A">{int(round(sasa_v))}</text>'
        )

        # Composite score / ipSAE + clash pill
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

    # Bottom compact legend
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
    """Serialize triage leaderboard cleanly to RFC 4180 CSV."""
    buf = io.StringIO()
    cols = [
        "rank", "name", "filename", "source_kind", "partner_kind", "receptor_chain", "partner",
        "composite_score", "ipsae", "pdockq2", "lis", "iptm", "ptm", "mean_plddt",
        "buried_area_a2", "apolar_buried_a2", "hbonds", "salt_bridges", "pi_stacking",
        "water_bridges", "hydrophobic", "steric_clashes", "exposed_nh", "anchor_hits",
    ]
    writer = csv.DictWriter(buf, fieldnames=cols, extrasaction="ignore")
    writer.writeheader()
    for row in triage_result.get("candidates", []):
        writer.writerow(row)
    return buf.getvalue()
