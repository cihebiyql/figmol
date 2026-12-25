"""3D/2D Δ-Difference Interaction Analysis (WT vs Variant / Modified Complex) & Publication Vector SVG.

Matches contacts by full (receptor + partner + atom + kind) signature so multi-contact hotspots
never cross-pair distinct partner residues, detects receptor point mutations (`mutated`), and retains cyclic IMHB diffs.
"""

from __future__ import annotations

import math
from typing import Any
from xml.sax.saxutils import escape

import gemmi
import numpy as np

from figmol.science.interactions import InteractionReport, format_res_label
from figmol.science.structure import CanonicalComplex

DELTA_COLORS = {
    "gained": "#059669",       # Emerald green (+)
    "lost": "#DC2626",         # Crimson red (-)
    "mutated": "#7C3AED",      # Violet (receptor residue mutated at conserved contact site)
    "strengthened": "#0284C7", # Deep sky blue (closer >= 0.25 A)
    "weakened": "#D97706",     # Amber (farther >= 0.25 A)
    "conserved": "#64748B",    # Slate (=)
}


def compute_kabsch_alignment(
    ref_cpx: CanonicalComplex,
    var_cpx: CanonicalComplex,
    ref_receptor_chain: str | None = None,
    var_receptor_chain: str | None = None,
    ref_partner_chain: str | None = None,
    var_partner_chain: str | None = None,
    ref_partner_resname: str | None = None,
    var_partner_resname: str | None = None,
) -> dict[str, Any]:
    """Compute Cα Kabsch rigid-body superposition (R, t) aligning var_cpx onto ref_cpx plus derived chain_map."""
    if ref_cpx is var_cpx or (
        ref_cpx.sha256 == var_cpx.sha256
        and ref_cpx.active_assembly_mode == var_cpx.active_assembly_mode
    ):
        return {
            "aligned": True,
            "same_frame": True,
            "ref_chain": ref_receptor_chain or ref_cpx.default_receptor_chain,
            "var_chain": var_receptor_chain or var_cpx.default_receptor_chain,
            "ca_rmsd": 0.0,
            "aligned_ca_count": 0,
            "rotation": None,
            "translation": None,
            "chain_map": {},
        }

    st_ref = ref_cpx._gemmi_structure
    st_var = var_cpx._gemmi_structure
    if st_ref is None or st_var is None or len(st_ref) == 0 or len(st_var) == 0:
        return {
            "aligned": False,
            "same_frame": False,
            "ref_chain": None,
            "var_chain": None,
            "ca_rmsd": None,
            "aligned_ca_count": 0,
            "rotation": None,
            "translation": None,
            "chain_map": {},
        }

    pref_ref = ref_receptor_chain or ref_cpx.default_receptor_chain
    pref_var = var_receptor_chain or var_cpx.default_receptor_chain

    ref_chains = [ch for ch in st_ref[0] if len(ch.get_polymer()) >= 6]
    var_chains = [ch for ch in st_var[0] if len(ch.get_polymer()) >= 6]

    best: tuple[gemmi.Chain, gemmi.Chain, float, gemmi.SupResult] | None = None
    for rc in ref_chains:
        r_poly = rc.get_polymer()
        pt_r = r_poly.check_polymer_type()
        if pt_r == gemmi.PolymerType.Unknown:
            continue
        for vc in var_chains:
            v_poly = vc.get_polymer()
            pt_v = v_poly.check_polymer_type()
            if pt_v != pt_r:
                continue
            sup = gemmi.calculate_superposition(r_poly, v_poly, pt_r, gemmi.SupSelect.CaP)
            min_len = min(len(r_poly), len(v_poly))
            min_ca = min(20, max(4, int(0.6 * min_len)))
            if (
                sup.count < min_ca
                or (sup.count / max(1, min_len)) < 0.30
                or not math.isfinite(sup.rmsd)
                or sup.rmsd > 8.0
            ):
                continue
            score = sup.count / (sup.rmsd + 0.5)
            if rc.name == pref_ref and vc.name == pref_var:
                score *= 1.35
            elif rc.name == pref_ref or vc.name == pref_var:
                score *= 1.10
            if best is None or score > best[2]:
                best = (rc, vc, score, sup)

    if best is None:
        return {
            "aligned": False,
            "same_frame": False,
            "ref_chain": None,
            "var_chain": None,
            "ca_rmsd": None,
            "aligned_ca_count": 0,
            "rotation": None,
            "translation": None,
            "chain_map": {},
        }

    rc, vc, _, sup = best
    rot = np.array(sup.transform.mat.tolist(), dtype=float)
    trans = np.array(sup.transform.vec.tolist(), dtype=float)

    auto_chain_map: dict[str, str] = {}
    if vc.name != rc.name:
        auto_chain_map[vc.name] = rc.name

    # Derive partner chain mapping only when receptors share the same role and partners are compatible
    if (
        rc.name == pref_ref
        and vc.name == pref_var
        and ref_partner_chain
        and var_partner_chain
        and var_partner_chain != ref_partner_chain
        and var_partner_chain not in auto_chain_map
    ):
        if ref_partner_resname is not None and var_partner_resname is not None:
            auto_chain_map[var_partner_chain] = ref_partner_chain
        else:
            ref_par_ch = next((ch for ch in st_ref[0] if ch.name == ref_partner_chain), None)
            var_par_ch = next((ch for ch in st_var[0] if ch.name == var_partner_chain), None)
            if ref_par_ch is not None and var_par_ch is not None:
                rp = ref_par_ch.get_polymer()
                vp = var_par_ch.get_polymer()
                if len(rp) > 0 and len(vp) > 0 and rp.check_polymer_type() == vp.check_polymer_type():
                    pt_p = rp.check_polymer_type()
                    min_p, max_p = min(len(rp), len(vp)), max(len(rp), len(vp))
                    if max_p <= 40 and (min_p / max(1, max_p)) >= 0.5:
                        auto_chain_map[var_partner_chain] = ref_partner_chain
                    elif min_p >= 6 and pt_p != gemmi.PolymerType.Unknown:
                        psup = gemmi.calculate_superposition(rp, vp, pt_p, gemmi.SupSelect.CaP)
                        if psup.count >= min(15, max(4, int(0.5 * min_p))) and math.isfinite(psup.rmsd) and psup.rmsd <= 8.0:
                            auto_chain_map[var_partner_chain] = ref_partner_chain

    return {
        "aligned": True,
        "same_frame": False,
        "ref_chain": rc.name,
        "var_chain": vc.name,
        "ca_rmsd": round(float(sup.rmsd), 3),
        "aligned_ca_count": int(sup.count),
        "rotation": rot,
        "translation": trans,
        "chain_map": auto_chain_map,
    }


def _full_contact_signature(
    c: Any,
    numbering: str,
    chain_map: dict[str, str] | None = None,
) -> tuple[str, int, str, str, str, int, str, str, str]:
    """Full contact identity including receptor site, partner site, atoms, and kind."""
    r_ch = (chain_map or {}).get(c.receptor_chain, c.receptor_chain)
    p_ch = (chain_map or {}).get(c.partner_chain, c.partner_chain)
    r_seq = c.receptor_auth_seq if numbering == "auth" else c.receptor_label_seq
    r_ic = c.receptor_icode.strip() if numbering == "auth" else ""
    p_seq = c.partner_auth_seq if numbering == "auth" else c.partner_label_seq
    p_ic = c.partner_icode.strip() if numbering == "auth" else ""
    return (r_ch, r_seq, r_ic, c.receptor_atom, p_ch, p_seq, p_ic, c.partner_atom, c.kind)


def compare_interactions(
    ref_cpx: CanonicalComplex,
    ref_report: InteractionReport,
    var_cpx: CanonicalComplex,
    var_report: InteractionReport,
    numbering: str = "auth",
    distance_change_threshold: float = 0.25,
    chain_map: dict[str, str] | None = None,
    include_imhb: bool = True,
    alignment: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compare Reference (WT) vs Variant (Mutant / Modified) interface interactions and ΔΔSASA."""
    align_info = (
        alignment
        if alignment is not None
        else compute_kabsch_alignment(
            ref_cpx,
            var_cpx,
            ref_receptor_chain=ref_report.receptor_chain,
            var_receptor_chain=var_report.receptor_chain,
            ref_partner_chain=ref_report.partner_chain,
            var_partner_chain=var_report.partner_chain,
            ref_partner_resname=ref_report.partner_resname,
            var_partner_resname=var_report.partner_resname,
        )
    )
    eff_chain_map: dict[str, str] = dict(align_info.get("chain_map") or {})
    if chain_map:
        eff_chain_map.update(chain_map)

    rot = align_info.get("rotation")
    trans = align_info.get("translation")

    def _tx_var_coord(coord: list[float]) -> list[float]:
        if rot is not None and trans is not None and len(coord) == 3:
            v = rot @ np.asarray(coord, dtype=float) + trans
            return [round(float(v[0]), 3), round(float(v[1]), 3), round(float(v[2]), 3)]
        return [round(float(x), 3) for x in coord]

    ref_map: dict[tuple[str, int, str, str, str, int, str, str, str], Any] = {}
    var_map: dict[tuple[str, int, str, str, str, int, str, str, str], Any] = {}

    for c in ref_report.contacts:
        if not include_imhb and c.kind == "IMHB":
            continue
        sig = _full_contact_signature(c, numbering, chain_map=None)
        if sig not in ref_map or c.distance < ref_map[sig].distance:
            ref_map[sig] = c
    for c in var_report.contacts:
        if not include_imhb and c.kind == "IMHB":
            continue
        sig = _full_contact_signature(c, numbering, chain_map=eff_chain_map)
        if sig not in var_map or c.distance < var_map[sig].distance:
            var_map[sig] = c

    # Two-stage matching:
    #   Stage 1: exact (receptor site + atom, partner site + atom, kind) match
    #   Stage 2: residue-level fallback (receptor site, partner site, kind) on unmatched contacts so real point
    #            mutations that change side-chain atom names (e.g. ASP30.OD1 -> GLU30.OE1) yield `mutated` instead of lost+gained!
    all_keys = sorted(set(ref_map.keys()) | set(var_map.keys()))
    unmatched_ref: dict[tuple[str, int, str, str, int, str, str], list[Any]] = {}
    unmatched_var: dict[tuple[str, int, str, str, int, str, str], list[Any]] = {}
    matched_pairs: list[tuple[Any | None, Any | None, tuple[str, int, str, str, int, str, str]]] = []

    for key in all_keys:
        r_chain, r_seq, r_ic, _r_atom, p_chain, p_seq, p_ic, _p_atom, kind = key
        res_key = (r_chain, r_seq, r_ic, p_chain, p_seq, p_ic, kind)
        rc = ref_map.get(key)
        vc = var_map.get(key)
        if rc is not None and vc is not None:
            matched_pairs.append((rc, vc, res_key))
        elif rc is not None:
            unmatched_ref.setdefault(res_key, []).append(rc)
        elif vc is not None:
            unmatched_var.setdefault(res_key, []).append(vc)

    # Stage 2: pair unmatched contacts on the same (receptor residue, partner residue, interaction kind)
    for res_key in sorted(set(unmatched_ref.keys()) | set(unmatched_var.keys())):
        r_list = sorted(unmatched_ref.get(res_key, []), key=lambda x: x.distance)
        v_list = sorted(unmatched_var.get(res_key, []), key=lambda x: x.distance)
        n_pair = min(len(r_list), len(v_list))
        for i in range(n_pair):
            matched_pairs.append((r_list[i], v_list[i], res_key))
        for rc in r_list[n_pair:]:
            matched_pairs.append((rc, None, res_key))
        for vc in v_list[n_pair:]:
            matched_pairs.append((None, vc, res_key))

    diffs: list[dict[str, Any]] = []
    status_counts = {"gained": 0, "lost": 0, "mutated": 0, "strengthened": 0, "weakened": 0, "conserved": 0}

    for rc, vc, res_key in matched_pairs:
        r_chain, r_seq, r_ic, p_chain, p_seq, p_ic, kind = res_key

        if rc is None and vc is not None:
            status = "gained"
            ref_d: float | None = None
            var_d: float | None = round(vc.distance, 2)
            delta_d: float | None = None
            resname = vc.receptor_resname
            ref_resname = None
            r_atom_lbl = vc.receptor_atom
            ref_r_atom: str | None = None
            var_r_atom: str | None = vc.receptor_atom
            p_atom_lbl = vc.partner_atom
            p_label = format_res_label(vc.partner_resname, p_seq, p_ic)
            r_coord = _tx_var_coord(vc.receptor_coord)
            p_coord = _tx_var_coord(vc.partner_coord)
        elif vc is None and rc is not None:
            status = "lost"
            ref_d = round(rc.distance, 2)
            var_d = None
            delta_d = None
            resname = rc.receptor_resname
            ref_resname = rc.receptor_resname
            r_atom_lbl = rc.receptor_atom
            ref_r_atom = rc.receptor_atom
            var_r_atom = None
            p_atom_lbl = rc.partner_atom
            p_label = format_res_label(rc.partner_resname, p_seq, p_ic)
            r_coord = list(rc.receptor_coord)
            p_coord = list(rc.partner_coord)
        else:
            assert rc is not None and vc is not None
            ref_d = round(rc.distance, 2)
            var_d = round(vc.distance, 2)
            delta_d = round(vc.distance - rc.distance, 2)
            resname = vc.receptor_resname
            ref_resname = rc.receptor_resname
            ref_r_atom = rc.receptor_atom
            var_r_atom = vc.receptor_atom
            r_atom_lbl = vc.receptor_atom if rc.receptor_atom == vc.receptor_atom else f"{rc.receptor_atom}→{vc.receptor_atom}"
            p_atom_lbl = vc.partner_atom if rc.partner_atom == vc.partner_atom else f"{rc.partner_atom}→{vc.partner_atom}"
            p_label = (
                f"{format_res_label(rc.partner_resname, p_seq, p_ic)}→{format_res_label(vc.partner_resname, p_seq, p_ic)}"
                if rc.partner_resname != vc.partner_resname
                else format_res_label(vc.partner_resname, p_seq, p_ic)
            )
            if rc.receptor_resname != vc.receptor_resname or rc.partner_resname != vc.partner_resname:
                status = "mutated"
                r_coord = _tx_var_coord(vc.receptor_coord)
                p_coord = _tx_var_coord(vc.partner_coord)
            elif delta_d <= -distance_change_threshold:
                status = "strengthened"
                r_coord = list(rc.receptor_coord)
                p_coord = list(rc.partner_coord)
            elif delta_d >= distance_change_threshold:
                status = "weakened"
                r_coord = list(rc.receptor_coord)
                p_coord = list(rc.partner_coord)
            else:
                status = "conserved"
                r_coord = list(rc.receptor_coord)
                p_coord = list(rc.partner_coord)

        status_counts[status] += 1
        rec_lbl = (
            f"{format_res_label(ref_resname, r_seq, r_ic)}→{format_res_label(resname, r_seq, r_ic)}"
            if status == "mutated" and ref_resname and ref_resname != resname
            else format_res_label(resname, r_seq, r_ic)
        )
        diffs.append(
            {
                "status": status,
                "kind": kind,
                "receptor_chain": r_chain,
                "receptor_auth_seq": r_seq,
                "receptor_icode": r_ic,
                "receptor_resname": resname,
                "ref_receptor_resname": ref_resname,
                "receptor_label": rec_lbl,
                "receptor_atom": r_atom_lbl,
                "ref_receptor_atom": ref_r_atom,
                "var_receptor_atom": var_r_atom,
                "receptor_coord": r_coord,
                "partner_chain": p_chain,
                "partner_auth_seq": p_seq,
                "partner_icode": p_ic,
                "partner_label": p_label,
                "partner_atom": p_atom_lbl,
                "partner_coord": p_coord,
                "ref_distance": ref_d,
                "var_distance": var_d,
                "delta_distance": delta_d,
            }
        )

    order = {"gained": 0, "lost": 1, "mutated": 2, "strengthened": 3, "weakened": 4, "conserved": 5}
    diffs.sort(key=lambda d: (order[d["status"]], d["receptor_chain"], d["receptor_auth_seq"], d["kind"]))

    ref_sasa = {
        (r["chain"], int(r["auth_seq_id"]), r.get("icode", "").strip()): float(r.get("buried_sasa_a2") or 0.0)
        for r in ref_report.interface_receptor_residues
    }
    var_sasa = {
        (eff_chain_map.get(r["chain"], r["chain"]), int(r["auth_seq_id"]), r.get("icode", "").strip()): float(
            r.get("buried_sasa_a2") or 0.0
        )
        for r in var_report.interface_receptor_residues
    }
    res_names = {
        (r["chain"], int(r["auth_seq_id"]), r.get("icode", "").strip()): r["resname"]
        for r in ref_report.interface_receptor_residues
    }
    for r in var_report.interface_receptor_residues:
        rk_v = (eff_chain_map.get(r["chain"], r["chain"]), int(r["auth_seq_id"]), r.get("icode", "").strip())
        res_names.setdefault(rk_v, r["resname"])
    residue_deltas: list[dict[str, Any]] = []
    for rk in sorted(set(ref_sasa.keys()) | set(var_sasa.keys())):
        rs = ref_sasa.get(rk, 0.0)
        vs = var_sasa.get(rk, 0.0)
        dd = round(vs - rs, 1)
        if abs(dd) >= 1.0:
            residue_deltas.append(
                {
                    "chain": rk[0],
                    "auth_seq_id": rk[1],
                    "icode": rk[2],
                    "label": format_res_label(res_names.get(rk, "RES"), rk[1], rk[2]),
                    "ref_sasa_a2": round(rs, 1),
                    "var_sasa_a2": round(vs, 1),
                    "delta_sasa_a2": dd,
                }
            )
    residue_deltas.sort(key=lambda x: -abs(x["delta_sasa_a2"]))

    summary = {
        "reference_name": ref_cpx.source_path.stem,
        "variant_name": var_cpx.source_path.stem,
        "ref_buried_area_a2": ref_report.buried_area_a2,
        "var_buried_area_a2": var_report.buried_area_a2,
        "delta_buried_area_a2": round(var_report.buried_area_a2 - ref_report.buried_area_a2, 1),
        "delta_apolar_area_a2": round(var_report.apolar_buried_area_a2 - ref_report.apolar_buried_area_a2, 1),
        "delta_polar_area_a2": round(var_report.polar_buried_area_a2 - ref_report.polar_buried_area_a2, 1),
        "ref_clashes": len(ref_report.steric_clashes),
        "var_clashes": len(var_report.steric_clashes),
        "delta_clashes": len(var_report.steric_clashes) - len(ref_report.steric_clashes),
        "status_counts": status_counts,
        "ref_type_counts": ref_report.summary_counts,
        "var_type_counts": var_report.summary_counts,
        "alignment": {
            "aligned": bool(align_info.get("aligned", False)),
            "same_frame": bool(align_info.get("same_frame", False)),
            "ref_chain": align_info.get("ref_chain"),
            "var_chain": align_info.get("var_chain"),
            "ca_rmsd": align_info.get("ca_rmsd"),
            "aligned_ca_count": int(align_info.get("aligned_ca_count") or 0),
            "chain_map": eff_chain_map,
        },
    }

    svg = render_delta_interaction_svg(summary, diffs[:24], residue_deltas[:10])
    return {
        "summary": summary,
        "diff_contacts": diffs,
        "residue_sasa_deltas": residue_deltas[:25],
        "delta_svg": svg,
    }


def render_delta_interaction_svg(
    summary: dict[str, Any],
    diffs: list[dict[str, Any]],
    residue_deltas: list[dict[str, Any]],
) -> str:
    """Render a clean publication-grade 2D Δ-Difference Interaction Diagram SVG."""
    w = 780
    row_h = 24
    n_rows = max(1, len(diffs))
    top_h = 84
    bottom_h = 46
    h = max(240, top_h + n_rows * row_h + bottom_h)

    sc = summary["status_counts"]
    dd_sasa = summary["delta_buried_area_a2"]
    sasa_sign = "+" if dd_sasa >= 0 else ""

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#FFFFFF"/>',
        '<text x="20" y="26" font-family="Arial, Helvetica, sans-serif" font-size="14" font-weight="700" fill="#0F172A">'
        f'Δ-Difference Interaction Map: {escape(summary["reference_name"])} → {escape(summary["variant_name"])}</text>',
        '<text x="20" y="46" font-family="Arial, Helvetica, sans-serif" font-size="10.5" fill="#475569">'
        f'ΔΔSASA: {sasa_sign}{dd_sasa:.1f} Å²  |  +{sc["gained"]} Gained  ·  -{sc["lost"]} Lost  ·  '
        f'Δ{sc.get("mutated", 0)} Mutated  ·  ↑{sc["strengthened"]} Strengthened  ·  ↓{sc["weakened"]} Weakened  ·  ={sc["conserved"]} Conserved</text>',
        '<line x1="20" y1="62" x2="760" y2="62" stroke="#E2E8F0" stroke-width="1"/>',
        '<text x="108" y="76" text-anchor="middle" font-family="Arial, sans-serif" font-size="10" font-weight="700" fill="#334155">Partner Site</text>',
        '<text x="295" y="76" text-anchor="middle" font-family="Arial, sans-serif" font-size="10" font-weight="700" fill="#334155">Δ Interaction / Distance</text>',
        '<text x="485" y="76" text-anchor="middle" font-family="Arial, sans-serif" font-size="10" font-weight="700" fill="#334155">Receptor Hotspot</text>',
        '<text x="648" y="76" text-anchor="middle" font-family="Arial, sans-serif" font-size="10" font-weight="700" fill="#334155">Top ΔΔSASA (Å²)</text>',
    ]

    if not diffs:
        parts.append(
            '<text x="300" y="130" text-anchor="middle" font-family="Arial, sans-serif" font-size="11" fill="#64748B">'
            "No differential interface contacts detected.</text>"
        )

    def _short_atom(atom_s: str) -> str:
        if atom_s.startswith("RING:"):
            return "Ring"
        if "→RING:" in atom_s:
            return "Ring→Ring"
        return atom_s[:10]

    for idx, d in enumerate(diffs):
        y = top_h + idx * row_h + 12
        col = DELTA_COLORS.get(d["status"], "#64748B")
        sym = {"gained": "+", "lost": "−", "mutated": "Δ", "strengthened": "↑", "weakened": "↓", "conserved": "="}[d["status"]]
        dash = 'stroke-dasharray="4,3"' if d["status"] in ("lost", "weakened") else ""

        p_pill = f"{d['partner_label']}.{_short_atom(str(d['partner_atom']))}"
        if len(p_pill) > 20:
            p_pill = p_pill[:19] + "…"
        r_pill = f"{d['receptor_label']}.{_short_atom(str(d['receptor_atom']))}"
        if len(r_pill) > 20:
            r_pill = r_pill[:19] + "…"

        parts.append(
            f'<rect x="34" y="{y - 9}" width="148" height="18" rx="9" fill="#F8FAFC" stroke="{col}" stroke-width="1.2"/>'
        )
        parts.append(
            f'<text x="108" y="{y + 3.5}" text-anchor="middle" font-family="Arial, sans-serif" font-size="9.5" font-weight="700" fill="#0F172A">'
            f"{escape(p_pill)}</text>"
        )

        parts.append(f'<line x1="184" y1="{y}" x2="408" y2="{y}" stroke="{col}" stroke-width="1.8" {dash}/>')
        if d["status"] == "gained":
            lbl = f"+ {d['kind']} ({d['var_distance']:.1f} Å)"
        elif d["status"] == "lost":
            lbl = f"− {d['kind']} (was {d['ref_distance']:.1f} Å)"
        else:
            dd = d["delta_distance"] or 0.0
            lbl = f"{sym} {d['kind']} ({d['ref_distance']:.1f}→{d['var_distance']:.1f} Å, {dd:+.2f})"

        parts.append(
            f'<rect x="210" y="{y - 8}" width="172" height="16" rx="4" fill="#FFFFFF" stroke="{col}" stroke-width="0.9"/>'
        )
        parts.append(
            f'<text x="296" y="{y + 3}" text-anchor="middle" font-family="Arial, sans-serif" font-size="8.5" font-weight="700" fill="{col}">{escape(lbl)}</text>'
        )

        parts.append(
            f'<rect x="410" y="{y - 9}" width="148" height="18" rx="9" fill="#FFFFFF" stroke="{col}" stroke-width="1.4"/>'
        )
        parts.append(
            f'<text x="484" y="{y + 3.5}" text-anchor="middle" font-family="Arial, sans-serif" font-size="9.5" font-weight="700" fill="#0F172A">'
            f"{escape(r_pill)}</text>"
        )

    max_abs = max([abs(r["delta_sasa_a2"]) for r in residue_deltas] + [20.0])
    zero_x = 665.0
    for idx, rd in enumerate(residue_deltas):
        y = top_h + idx * 22 + 12
        if y > h - bottom_h:
            break
        val = rd["delta_sasa_a2"]
        bw = max(2.0, min(68.0, abs(val) / max_abs * 68.0))
        bx = zero_x if val >= 0 else (zero_x - bw)
        bcol = "#059669" if val >= 0 else "#DC2626"
        parts.append(
            f'<text x="580" y="{y + 3}" font-family="Arial, sans-serif" font-size="8.5" font-weight="600" fill="#334155">{escape(rd["label"])}</text>'
        )
        parts.append(f'<rect x="{bx:.1f}" y="{y - 5}" width="{bw:.1f}" height="10" rx="2" fill="{bcol}" fill-opacity="0.85"/>')
        parts.append(
            f'<text x="{(zero_x + bw + 4 if val >= 0 else zero_x - bw - 4):.1f}" y="{y + 3}" '
            f'text-anchor="{"start" if val >= 0 else "end"}" font-family="Arial, sans-serif" font-size="8" font-weight="700" fill="{bcol}">'
            f'{val:+.0f}</text>'
        )
    parts.append(f'<line x1="{zero_x:.1f}" y1="{top_h}" x2="{zero_x:.1f}" y2="{min(h - bottom_h, top_h + max(1, len(residue_deltas)) * 22 + 8)}" stroke="#CBD5E1" stroke-width="1"/>')

    ly = h - 18
    lx = 22
    for status, label in (
        ("gained", "+ Gained"),
        ("lost", "− Lost"),
        ("mutated", "Δ Mutated"),
        ("strengthened", "↑ Stronger"),
        ("weakened", "↓ Weaker"),
        ("conserved", "= Conserved"),
    ):
        col = DELTA_COLORS[status]
        parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="10" rx="2" fill="{col}"/>')
        parts.append(
            f'<text x="{lx + 14}" y="{ly}" font-family="Arial, sans-serif" font-size="9.5" fill="#475569">{label}</text>'
        )
        lx += 112

    parts.append("</svg>")
    return "\n".join(parts)
