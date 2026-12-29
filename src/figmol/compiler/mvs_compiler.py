"""Deterministic compiler: FigureSpec -> MolViewSpec (MVSJ), Paper Methods, and PyMOL/ChimeraX escape hatches."""

from __future__ import annotations

import re
from datetime import UTC, datetime
from typing import Any

from figmol._version import MOLSTAR_VERSION, __version__
from figmol.science.interactions import InteractionReport
from figmol.science.structure import (
    GLYCANS,
    HYDROPHOBICITY_KD,
    METALS,
    RESIDUE_CHARGE,
    CanonicalComplex,
)
from figmol.spec.models import PLDDT_BANDS, CameraPose, FigureSpec

_RES_TOKEN_RE = re.compile(r"^([A-Za-z0-9]+):(-?\d+)([A-Za-z]?)(?:-(-?\d+)([A-Za-z]?))?$")


def _bridge_atom_label(numbering: str, resname: str, auth_seq: int, icode: str, label_seq: int, atom: str) -> str:
    number = f"{auth_seq}{icode}" if numbering == "auth" else str(label_seq)
    return f"{resname}{number}.{atom}"


def _res_sel(chain: str, auth_seq: int, icode: str = "") -> dict[str, Any]:
    d: dict[str, Any] = {"auth_asym_id": chain, "auth_seq_id": int(auth_seq)}
    ic = icode.strip()
    if ic:
        d["pdbx_PDB_ins_code"] = ic
    return d


def _parse_residue_tokens(tokens: list[str]) -> list[dict[str, Any]]:
    sels: list[dict[str, Any]] = []
    for tok in tokens:
        m = _RES_TOKEN_RE.match(tok.strip())
        if not m:
            continue
        ch, s1, ic1, s2, _ = m.groups()
        if s2 is not None:
            lo, hi = sorted((int(s1), int(s2)))
            sels.append({"auth_asym_id": ch, "beg_auth_seq_id": lo, "end_auth_seq_id": hi})
        else:
            sels.append(_res_sel(ch, int(s1), ic1 or ""))
    return sels

CPK_HETEROATOMS: list[tuple[str, str]] = [
    ("N", "#2563EB"),
    ("O", "#DC2626"),
    ("S", "#CA8A04"),
    ("P", "#EA580C"),
    ("F", "#16A34A"),
    ("CL", "#16A34A"),
    ("BR", "#991B1B"),
    ("I", "#7E22CE"),
]


def _cpk_color_children(carbon_hex: str) -> list[dict[str, Any]]:
    nodes: list[dict[str, Any]] = [{"kind": "color", "params": {"color": carbon_hex}}]
    for el, hex_c in CPK_HETEROATOMS:
        nodes.append({"kind": "color", "params": {"color": hex_c, "selector": {"type_symbol": el}}})
    return nodes


def _plddt_color_nodes(cpx: CanonicalComplex, chains: list[str] | None = None) -> list[dict[str, Any]]:
    """Build exact 4-band AF3/Boltz-2 pLDDT color selector arrays (never inverted!)."""
    buckets: dict[str, list[dict[str, Any]]] = {color: [] for _, _, color, _ in PLDDT_BANDS}
    scale = 1.0 if cpx.plddt_scale_100 else 100.0
    inserted = {(r.chain_auth, r.auth_seq_id) for r in cpx.residues if r.icode}
    for r in cpx.residues:
        if not r.is_polymer or r.b_factor_mean is None:
            continue
        if chains is not None and r.chain_auth not in chains:
            continue
        val = r.b_factor_mean * scale
        for lo, hi, color, _ in PLDDT_BANDS:
            if lo <= val < hi:
                sel = _res_sel(r.chain_auth, r.auth_seq_id, r.icode)
                if not r.icode and (r.chain_auth, r.auth_seq_id) in inserted:
                    # Omitting this field also matches the inserted residue, which may have no score.
                    sel["pdbx_PDB_ins_code"] = ""
                buckets[color].append(sel)
                break
    nodes: list[dict[str, Any]] = [{"kind": "color", "params": {"color": "#CBD5E1"}}]
    for _, _, color, _ in PLDDT_BANDS:
        sels = buckets[color]
        if sels:
            nodes.append({"kind": "color", "params": {"color": color, "selector": sels}})
    return nodes


def _physicochem_color_nodes(cpx: CanonicalComplex, chains: list[str], mode: str) -> list[dict[str, Any]]:
    """Color receptor surface by electrostatic formal charge (ESP proxy) or Kyte-Doolittle hydrophobicity."""
    ch_set = set(chains)
    buckets: dict[str, list[dict[str, Any]]] = {}
    for r in cpx.residues:
        if not r.is_polymer or r.chain_auth not in ch_set:
            continue
        if mode == "surface_esp":
            q = RESIDUE_CHARGE.get(r.resname, 0.0)
            if q >= 0.9:
                col = "#2563EB"  # basic positive -> deep blue
            elif q > 0.1:
                col = "#93C5FD"  # weak positive (His) -> soft blue
            elif q <= -0.9:
                col = "#DC2626"  # acidic negative -> crimson red (also DNA/RNA phosphate!)
            elif r.resname in {"ASN", "GLN", "SER", "THR", "TYR"}:
                col = "#F1F5F9"  # polar neutral -> clean porcelain
            else:
                col = "#F8FAFC"  # apolar neutral -> crisp white
        else:
            kd = HYDROPHOBICITY_KD.get(r.resname, 0.0)
            if kd >= 2.8:
                col = "#D97706"  # strongly hydrophobic -> warm amber-gold
            elif kd >= 1.5:
                col = "#FBBF24"  # moderately hydrophobic -> soft gold
            elif kd <= -3.0:
                col = "#0284C7"  # strongly hydrophilic -> sky blue
            elif kd <= -0.5:
                col = "#BAE6FD"  # mildly polar -> pale cyan
            else:
                col = "#F8FAFC"
        buckets.setdefault(col, []).append(_res_sel(r.chain_auth, r.auth_seq_id, r.icode))

    nodes: list[dict[str, Any]] = [{"kind": "color", "params": {"color": "#F8FAFC"}}]
    for col, sels in buckets.items():
        if sels:
            nodes.append({"kind": "color", "params": {"color": col, "selector": sels}})
    return nodes


INTERFACE_FOOTPRINT_BANDS: list[tuple[float, str, str]] = [
    (45.0, "#B91C1C", "Core hot-spot (ΔSASA ≥ 45 Å²)"),
    (20.0, "#EF4444", "Strong footprint (20–45 Å²)"),
    (5.0, "#FCA5A5", "Peripheral (5–20 Å²)"),
    (0.0, "#FED7D7", "Rim contact (< 5 Å²)"),
]

BFACTOR_BANDS: list[str] = ["#1D4ED8", "#60A5FA", "#E2E8F0", "#FB923C", "#DC2626"]


def _interface_footprint_color_nodes(
    cpx: CanonicalComplex,
    report: InteractionReport,
    chains: list[str],
) -> list[dict[str, Any]]:
    """Paint the receptor binding footprint (buried ΔSASA hot-patch) onto a porcelain surface."""
    ch_set = set(chains)
    graded: dict[str, list[dict[str, Any]]] = {color: [] for _, color, _ in INTERFACE_FOOTPRINT_BANDS}
    seen: set[tuple[str, int, str]] = set()

    for r in report.interface_receptor_residues:
        if r.get("chain") not in ch_set:
            continue
        key = (str(r["chain"]), int(r["auth_seq_id"]), str(r.get("icode", "")).strip())
        if key in seen:
            continue
        seen.add(key)
        burial = float(r.get("buried_sasa_a2") or 0.0)
        for lo, color, _ in INTERFACE_FOOTPRINT_BANDS:
            if burial >= lo:
                graded[color].append(_res_sel(key[0], key[1], key[2]))
                break

    rim_color = INTERFACE_FOOTPRINT_BANDS[-1][1]
    for c in report.contacts:
        if c.receptor_chain not in ch_set:
            continue
        key = (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode.strip())
        if key in seen:
            continue
        seen.add(key)
        graded[rim_color].append(_res_sel(key[0], key[1], key[2]))

    nodes: list[dict[str, Any]] = [{"kind": "color", "params": {"color": "#F1F5F9"}}]
    for _, color, _ in INTERFACE_FOOTPRINT_BANDS:
        if graded[color]:
            nodes.append({"kind": "color", "params": {"color": color, "selector": graded[color]}})
    return nodes


def _bfactor_color_nodes(cpx: CanonicalComplex, chains: list[str]) -> list[dict[str, Any]]:
    """Map crystallographic B-factor (or AI pLDDT) onto the surface as a flexibility/confidence view."""
    if cpx.plddt_detected:
        return _plddt_color_nodes(cpx, chains)

    ch_set = set(chains)
    values = [r.b_factor_mean for r in cpx.residues if r.is_polymer and r.chain_auth in ch_set and r.b_factor_mean is not None]
    if not values:
        return [{"kind": "color", "params": {"color": "#E2E8F0"}}]
    lo, hi = min(values), max(values)
    span = hi - lo
    buckets: dict[str, list[dict[str, Any]]] = {c: [] for c in BFACTOR_BANDS}
    n = len(BFACTOR_BANDS)
    for r in cpx.residues:
        if not r.is_polymer or r.chain_auth not in ch_set or r.b_factor_mean is None:
            continue
        frac = 0.5 if span <= 1e-6 else (r.b_factor_mean - lo) / span
        idx = min(n - 1, max(0, int(frac * n)))
        buckets[BFACTOR_BANDS[idx]].append(_res_sel(r.chain_auth, r.auth_seq_id, r.icode))

    nodes: list[dict[str, Any]] = [{"kind": "color", "params": {"color": "#E2E8F0"}}]
    for color in BFACTOR_BANDS:
        if buckets[color]:
            nodes.append({"kind": "color", "params": {"color": color, "selector": buckets[color]}})
    return nodes


def _polymer_chain_selector(cpx: CanonicalComplex, chain: str, split_from_ligand: bool = False) -> Any:
    """Compact MolViewSpec selector for a polymer chain (uses label_asym_id when clean, avoiding 3000-node bloat!)."""
    ch_sum = next((c for c in cpx.chains if c.auth_asym_id == chain), None)
    if ch_sum is not None and ch_sum.polymer_length > 0:
        # In mmCIF, polymer residues share one distinct label_asym_id separate from non-polymer ligands/waters!
        poly_labels = sorted({r.chain_label for r in cpx.residues if r.chain_auth == chain and r.is_polymer and r.chain_label})
        if len(poly_labels) == 1:
            return {"label_asym_id": poly_labels[0]}
        if len(poly_labels) > 1:
            return [{"label_asym_id": lid} for lid in poly_labels]
    if split_from_ligand:
        poly_sels = [_res_sel(r.chain_auth, r.auth_seq_id, r.icode) for r in cpx.residues if r.chain_auth == chain and r.is_polymer]
        return poly_sels if poly_sels else "protein"
    return {"auth_asym_id": chain}


def _delta_sasa_color_nodes(
    cpx: CanonicalComplex,
    active_diff: dict[str, Any],
    chains: list[str],
) -> list[dict[str, Any]]:
    """Paint receptor surface with diverging emerald (+ΔΔSASA) / porcelain (0) / crimson (-ΔΔSASA) heatmap."""
    ch_set = set(chains)
    buckets: dict[str, list[dict[str, Any]]] = {
        "#059669": [],  # Strong buried gain (>= +15 A^2)
        "#6EE7B7": [],  # Mild buried gain (+3..+15 A^2)
        "#FCA5A5": [],  # Mild buried loss (-15..-3 A^2)
        "#DC2626": [],  # Strong buried loss (<= -15 A^2)
    }
    for rd in active_diff.get("residue_sasa_deltas", []):
        ch = str(rd.get("chain") or "")
        if ch not in ch_set:
            continue
        dd = float(rd.get("delta_sasa_a2") or 0.0)
        sel = _res_sel(ch, int(rd["auth_seq_id"]), str(rd.get("icode", "")))
        if dd >= 15.0:
            buckets["#059669"].append(sel)
        elif dd >= 3.0:
            buckets["#6EE7B7"].append(sel)
        elif dd <= -15.0:
            buckets["#DC2626"].append(sel)
        elif dd <= -3.0:
            buckets["#FCA5A5"].append(sel)

    nodes: list[dict[str, Any]] = [{"kind": "color", "params": {"color": "#F1F5F9"}}]
    for col in ("#059669", "#6EE7B7", "#FCA5A5", "#DC2626"):
        if buckets[col]:
            nodes.append({"kind": "color", "params": {"color": col, "selector": buckets[col]}})
    return nodes


def compile_mvs(
    spec: FigureSpec,
    cpx: CanonicalComplex,
    report: InteractionReport,
    structure_url: str,
    camera: CameraPose | None = None,
    overview_mode: bool = False,
    aligned_mobile_url: str | None = None,
    superposition_info: dict[str, Any] | None = None,
    active_diff: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compile FigureSpec + CanonicalComplex + InteractionReport into a valid MolViewSpec v1.8 JSON."""
    pal = spec.resolved_palette()
    rec_chs = list(spec.receptor_chains) if spec.receptor_chains else (
        list(cpx.default_receptor_chains)
        if (not spec.receptor_chain or spec.receptor_chain == cpx.default_receptor_chain) and cpx.default_receptor_chains
        else ([spec.receptor_chain] if spec.receptor_chain else ([cpx.default_receptor_chain] if cpx.default_receptor_chain else []))
    )
    par_chs = list(spec.partner_chains) if spec.partner_chains else (
        list(cpx.default_partner_chains)
        if (not spec.partner_chain or spec.partner_chain == cpx.default_partner_chain)
        and (spec.partner_resname == cpx.default_partner_resname)
        and cpx.default_partner_chains
        else ([spec.partner_chain] if spec.partner_chain else ([cpx.default_partner_chain] if cpx.default_partner_chain else []))
    )
    rec_ch = rec_chs[0] if rec_chs else None
    par_ch = par_chs[0] if par_chs else None
    par_res = spec.partner_resname if spec.partner_resname is not None else cpx.default_partner_resname
    par_seq = spec.partner_auth_seq if spec.partner_auth_seq is not None else (
        cpx.default_partner_auth_seq if par_res == cpx.default_partner_resname and par_ch == cpx.default_partner_chain else None
    )
    par_ic = spec.partner_icode or (
        cpx.default_partner_icode if par_res == cpx.default_partner_resname and par_ch == cpx.default_partner_chain else ""
    )
    is_ligand_mode = par_res is not None

    is_superpose_mode = superposition_info is not None and aligned_mobile_url is not None
    hidden_set = set(spec.layers.hidden_chains)
    chain_cols = spec.layers.chain_colors
    surf_type = spec.layers.surface_type
    rec_cartoon_col = (
        chain_cols.get(rec_ch or "")
        or spec.layers.receptor_color
        or ("#0072B2" if is_superpose_mode else pal["receptor_cartoon"])
    )
    rec_surface_col = chain_cols.get(rec_ch or "") or ("#DBEAFE" if is_superpose_mode else pal["receptor_surface"])
    par_col = (
        chain_cols.get(par_ch or "")
        or spec.layers.partner_color
        or (pal["ligand_carbon"] if is_ligand_mode else pal["peptide_carbon"])
    )
    if cpx.partner_kind == "protein" and not spec.layers.partner_color and not chain_cols.get(par_ch or ""):
        par_col = pal["peptide_carbon"]
    if spec.layers.receptor_repr in ("surface_esp", "surface_interface", "surface_bfactor") and not spec.layers.partner_color and not chain_cols.get(par_ch or ""):
        par_col = "#0F766E"

    structure_children: list[dict[str, Any]] = []
    rec_secondary_palette = ["#94A3B8", "#64748B", "#7C93B2"]
    par_secondary_palette = ["#0284C7", "#6366F1", "#14B8A6"]
    context_palette = ["#CBD5E1", "#CBD5E1", "#D6D3D1", "#BFDBFE", "#DDD6FE"]

    # 1. Receptor representation (supports multi-chain receptors like PROTAC E3+Target or homodimers!)
    active_rec_chs = [c for c in rec_chs if c not in hidden_set]
    rec_repr = spec.layers.receptor_repr
    for r_idx, rch in enumerate(active_rec_chs):
        r_comp_sel = _polymer_chain_selector(cpx, rch, split_from_ligand=(is_ligand_mode and rch == par_ch))
        r_col_i = chain_cols.get(rch) or (rec_cartoon_col if r_idx == 0 else rec_secondary_palette[r_idx % len(rec_secondary_palette)])
        r_surf_i = chain_cols.get(rch) or (rec_surface_col if r_idx == 0 else "#E2E8F0")

        if rec_repr == "spacefill":
            color_children = _plddt_color_nodes(cpx, [rch]) if spec.layers.color_by_plddt else [{"kind": "color", "params": {"color": r_col_i}}]
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": r_comp_sel},
                    "children": [{"kind": "representation", "params": {"type": "spacefill"}, "children": color_children}],
                }
            )
        elif rec_repr in ("surface_esp", "surface_hydrophobicity", "surface_interface", "surface_bfactor", "surface"):
            if active_diff is not None and not overview_mode:
                surf_colors = _delta_sasa_color_nodes(cpx, active_diff, [rch])
            elif spec.layers.color_by_plddt:
                surf_colors = _plddt_color_nodes(cpx, [rch])
            elif rec_repr in ("surface_esp", "surface_hydrophobicity"):
                surf_colors = _physicochem_color_nodes(cpx, [rch], rec_repr)
            elif rec_repr == "surface_interface":
                surf_colors = _interface_footprint_color_nodes(cpx, report, [rch])
            elif rec_repr == "surface_bfactor":
                surf_colors = _bfactor_color_nodes(cpx, [rch])
            else:
                surf_colors = [{"kind": "color", "params": {"color": r_surf_i}}]
            surf_children = surf_colors + [{"kind": "opacity", "params": {"opacity": max(0.08, spec.layers.receptor_surface_opacity)}}]
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": r_comp_sel},
                    "children": [{"kind": "representation", "params": {"type": "surface", "surface_type": surf_type}, "children": surf_children}],
                }
            )
        elif rec_repr in ("cartoon", "cartoon_surface"):
            c_colors = _plddt_color_nodes(cpx, [rch]) if spec.layers.color_by_plddt else [{"kind": "color", "params": {"color": r_col_i}}]
            repr_nodes: list[dict[str, Any]] = [
                {"kind": "representation", "params": {"type": "cartoon", "size_factor": 0.92}, "children": c_colors}
            ]
            if active_diff is not None and not overview_mode:
                diff_surf_op = max(0.38, spec.layers.receptor_surface_opacity)
                repr_nodes.append(
                    {
                        "kind": "representation",
                        "params": {"type": "surface", "surface_type": surf_type},
                        "children": _delta_sasa_color_nodes(cpx, active_diff, [rch]) + [
                            {"kind": "opacity", "params": {"opacity": diff_surf_op}}
                        ],
                    }
                )
            elif rec_repr == "cartoon_surface" and spec.layers.receptor_surface_opacity > 0.01:
                surf_opacity = min(0.18, spec.layers.receptor_surface_opacity) if overview_mode else spec.layers.receptor_surface_opacity
                repr_nodes.append(
                    {
                        "kind": "representation",
                        "params": {"type": "surface", "surface_type": surf_type},
                        "children": [
                            {"kind": "color", "params": {"color": r_surf_i}},
                            {"kind": "opacity", "params": {"opacity": surf_opacity}},
                        ],
                    }
                )
            structure_children.append({"kind": "component", "params": {"selector": r_comp_sel}, "children": repr_nodes})

    # 2. Partner / Ligand / Cyclic Peptide / Fab H+L / dsDNA representation
    if is_ligand_mode and par_ch:
        lig_sel: dict[str, Any] = {"auth_asym_id": par_ch, "label_comp_id": par_res}
        if par_seq is not None:
            lig_sel["auth_seq_id"] = int(par_seq)
            if par_ic.strip():
                lig_sel["pdbx_PDB_ins_code"] = par_ic.strip()
        par_repr = spec.layers.partner_repr
        if par_repr == "spacefill":
            p_nodes: list[dict[str, Any]] = [{"kind": "representation", "params": {"type": "spacefill"}, "children": _cpk_color_children(par_col)}]
        elif par_repr == "licorice":
            p_nodes = [{"kind": "representation", "params": {"type": "ball_and_stick", "size_factor": 0.44, "ignore_hydrogens": True}, "children": _cpk_color_children(par_col)}]
        else:
            p_nodes = [{"kind": "representation", "params": {"type": "ball_and_stick", "size_factor": 0.96, "ignore_hydrogens": True}, "children": _cpk_color_children(par_col)}]
        structure_children.append({"kind": "component", "params": {"selector": lig_sel}, "children": p_nodes})
    else:
        active_par_chs = [c for c in par_chs if c not in hidden_set]
        par_repr = spec.layers.partner_repr
        is_superpose_ghost = superposition_info is not None and aligned_mobile_url is not None
        for p_idx, pch in enumerate(active_par_chs):
            p_sel = _polymer_chain_selector(cpx, pch)
            p_col_i = chain_cols.get(pch) or (par_col if p_idx == 0 else par_secondary_palette[(p_idx - 1) % len(par_secondary_palette)])
            par_repr_nodes: list[dict[str, Any]] = []
            if is_superpose_ghost:
                par_repr_nodes.append(
                    {
                        "kind": "representation",
                        "params": {"type": "cartoon", "size_factor": 0.85},
                        "children": [{"kind": "color", "params": {"color": "#CBD5E1"}}, {"kind": "opacity", "params": {"opacity": 0.30}}],
                    }
                )
                par_repr_nodes.append(
                    {
                        "kind": "representation",
                        "params": {"type": "surface", "surface_type": "molecular"},
                        "children": [{"kind": "color", "params": {"color": "#E2E8F0"}}, {"kind": "opacity", "params": {"opacity": 0.12}}],
                    }
                )
            elif par_repr == "spacefill":
                cols = _plddt_color_nodes(cpx, [pch]) if spec.layers.color_by_plddt else _cpk_color_children(p_col_i)
                par_repr_nodes.append({"kind": "representation", "params": {"type": "spacefill"}, "children": cols})
            elif par_repr == "licorice":
                stick_cols = _plddt_color_nodes(cpx, [pch]) if spec.layers.color_by_plddt else _cpk_color_children(p_col_i)
                par_repr_nodes.append({"kind": "representation", "params": {"type": "ball_and_stick", "size_factor": 0.44, "ignore_hydrogens": True}, "children": stick_cols})
            elif cpx.partner_kind in ("cyclic_peptide", "peptide") and not overview_mode:
                c_cols = _plddt_color_nodes(cpx, [pch]) if spec.layers.color_by_plddt else [{"kind": "color", "params": {"color": p_col_i}}]
                par_repr_nodes.append({"kind": "representation", "params": {"type": "cartoon", "size_factor": 0.55}, "children": c_cols + [{"kind": "opacity", "params": {"opacity": 0.72}}]})
                stick_cols = _plddt_color_nodes(cpx, [pch]) if spec.layers.color_by_plddt else _cpk_color_children(p_col_i)
                par_repr_nodes.append({"kind": "representation", "params": {"type": "ball_and_stick", "size_factor": 0.58, "ignore_hydrogens": True}, "children": stick_cols})
            else:
                c_cols = _plddt_color_nodes(cpx, [pch]) if spec.layers.color_by_plddt else [{"kind": "color", "params": {"color": p_col_i}}]
                par_repr_nodes.append({"kind": "representation", "params": {"type": "cartoon", "size_factor": 0.98}, "children": c_cols})
            structure_children.append({"kind": "component", "params": {"selector": p_sel}, "children": par_repr_nodes})

        if not overview_mode and not is_superpose_ghost and cpx.partner_kind not in ("cyclic_peptide", "peptide") and report.interface_partner_residues:
            p_iface_sels = [
                _res_sel(str(r["chain"]), int(r["auth_seq_id"]), str(r.get("icode", "")))
                for r in report.interface_partner_residues[:12]
                if r.get("chain") not in hidden_set
            ]
            if p_iface_sels:
                structure_children.append(
                    {
                        "kind": "component",
                        "params": {"selector": p_iface_sels},
                        "children": [
                            {
                                "kind": "representation",
                                "params": {"type": "ball_and_stick", "size_factor": 0.85, "ignore_hydrogens": True},
                                "children": _cpk_color_children(par_col),
                            }
                        ],
                    }
                )

    # 2b. Context / spectator polymer chains (NEVER silently drop chains 3+ in antibodies, oligomers, TCR-pMHC, Cryo-EM!)
    rendered_poly = set(rec_chs) | (set() if is_ligand_mode else set(par_chs))
    if spec.layers.show_context_chains:
        ctx_idx = 0
        for ch_sum in cpx.chains:
            cid = ch_sum.auth_asym_id
            if ch_sum.polymer_length <= 0 or cid in rendered_poly or cid in hidden_set:
                continue
            ctx_col = chain_cols.get(cid) or context_palette[ctx_idx % len(context_palette)]
            ctx_idx += 1
            ctx_sel = _polymer_chain_selector(cpx, cid)
            ctx_opacity = 0.85 if cid in chain_cols else 0.55
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": ctx_sel},
                    "children": [
                        {
                            "kind": "representation",
                            "params": {"type": "cartoon", "size_factor": 0.80},
                            "children": [
                                {"kind": "color", "params": {"color": ctx_col}},
                                {"kind": "opacity", "params": {"opacity": ctx_opacity}},
                            ],
                        }
                    ],
                }
            )

    # 3. Interface receptor sidechains (pocket detail only, clean top residues participating in contacts)
    if spec.layers.show_interface_sidechains and not overview_mode and not spec.postprocessing.goodsell_mode:
        visible_types = set(spec.interactions.show_types_3d)
        contact_rec_keys: list[tuple[str, int, str]] = []
        seen_rk: set[tuple[str, int, str]] = set()
        for c in report.contacts:
            if c.kind in visible_types and c.kind not in ("IMHB", "CovalentBridge"):
                rk = (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode.strip())
                if rk not in seen_rk and c.receptor_chain not in hidden_set:
                    seen_rk.add(rk)
                    contact_rec_keys.append(rk)
        if active_diff is not None:
            for dc in active_diff.get("diff_contacts", []):
                if dc.get("status") in ("gained", "lost", "mutated", "strengthened", "weakened"):
                    rk = (str(dc["receptor_chain"]), int(dc["receptor_auth_seq"]), str(dc.get("receptor_icode", "")).strip())
                    if rk not in seen_rk and rk[0] not in hidden_set:
                        seen_rk.add(rk)
                        contact_rec_keys.append(rk)
        for r in report.interface_receptor_residues:
            if len(contact_rec_keys) >= 8:
                break
            rk = (str(r["chain"]), int(r["auth_seq_id"]), str(r.get("icode", "")).strip())
            if rk not in seen_rk and rk[0] not in hidden_set:
                seen_rk.add(rk)
                contact_rec_keys.append(rk)

        if contact_rec_keys:
            rec_stick_sels = [_res_sel(ch, seq, ic) for ch, seq, ic in contact_rec_keys[:10]]
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": rec_stick_sels},
                    "children": [
                        {
                            "kind": "representation",
                            "params": {"type": "ball_and_stick", "size_factor": 0.62, "ignore_hydrogens": True},
                            "children": _cpk_color_children(pal["interface_carbon"]),
                        }
                    ],
                }
            )

    # 4. Highlighted explicit residues (supports icodes & ranges like H:100A or A:10-20!)
    if spec.layers.highlight_residues:
        hl_sels = _parse_residue_tokens(spec.layers.highlight_residues)
        if hl_sels:
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": hl_sels},
                    "children": [
                        {
                            "kind": "representation",
                            "params": {"type": "ball_and_stick", "size_factor": 1.15, "ignore_hydrogens": True},
                            "children": _cpk_color_children("#F59E0B"),
                        }
                    ],
                }
            )

    # 4b. PyMOL-style Named Custom Selections (independent repr, color, opacity & visibility!)
    for sel in spec.layers.custom_selections:
        if not sel.visible or not sel.residues:
            continue
        sel_items = _parse_residue_tokens(sel.residues)
        if not sel_items:
            continue
        if sel.representation == "surface":
            rep_node: dict[str, Any] = {
                "kind": "representation",
                "params": {"type": "surface", "surface_type": surf_type},
                "children": [{"kind": "color", "params": {"color": sel.color}}, {"kind": "opacity", "params": {"opacity": sel.opacity}}],
            }
        elif sel.representation == "cartoon":
            rep_node = {
                "kind": "representation",
                "params": {"type": "cartoon", "size_factor": 1.05},
                "children": [{"kind": "color", "params": {"color": sel.color}}, {"kind": "opacity", "params": {"opacity": sel.opacity}}],
            }
        elif sel.representation == "spacefill":
            rep_node = {
                "kind": "representation",
                "params": {"type": "spacefill"},
                "children": _cpk_color_children(sel.color) + [{"kind": "opacity", "params": {"opacity": sel.opacity}}],
            }
        else:
            sf = 0.48 if sel.representation == "licorice" else 0.92
            rep_node = {
                "kind": "representation",
                "params": {"type": "ball_and_stick", "size_factor": sf, "ignore_hydrogens": True},
                "children": _cpk_color_children(sel.color) + [{"kind": "opacity", "params": {"opacity": sel.opacity}}],
            }
        structure_children.append({"kind": "component", "params": {"selector": sel_items}, "children": [rep_node]})

    # 5. Glycans & Metals
    if spec.layers.show_metals:
        metal_sels = [{"label_comp_id": m} for m in METALS if any(m in ch.metals or any(m == x[:len(m)] for x in ch.metals) for ch in cpx.chains)]
        if metal_sels:
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": metal_sels},
                    "children": [
                        {
                            "kind": "representation",
                            "params": {"type": "spacefill", "size_factor": 0.85},
                            "children": [{"kind": "color", "params": {"color": pal["metal"]}}],
                        }
                    ],
                }
            )
    if spec.layers.show_glycans and any(ch.glycans for ch in cpx.chains):
        present_gly = sorted({g for g in GLYCANS if any(any(x.startswith(g) for x in ch.glycans) for ch in cpx.chains)})
        gly_sels: list[dict[str, Any]] = [{"label_comp_id": g} for g in present_gly]
        structure_children.append(
            {
                "kind": "component",
                "params": {"selector": gly_sels if gly_sels else "branched"},
                "children": [
                    {
                        "kind": "representation",
                        "params": {"type": "ball_and_stick", "size_factor": 0.72, "ignore_hydrogens": True},
                        "children": _cpk_color_children(pal["glycan"]),
                    }
                ],
            }
        )

    # 6. Bridging waters ONLY (clean, zero clutter)
    if spec.layers.show_waters and not overview_mode:
        water_sels = []
        seen_w: set[tuple[str, int]] = set()
        for c in report.contacts:
            if c.kind == "WaterBridge" and c.via_water:
                wk = (c.via_water["chain"], c.via_water["seq"])
                if wk not in seen_w:
                    seen_w.add(wk)
                    water_sels.append({"auth_asym_id": wk[0], "auth_seq_id": wk[1]})
        if water_sels:
            structure_children.append(
                {
                    "kind": "component",
                    "params": {"selector": water_sels[:6]},
                    "children": [
                        {
                            "kind": "representation",
                            "params": {"type": "spacefill", "size_factor": 0.36},
                            "children": [{"kind": "color", "params": {"color": pal["water_bridge"]}}],
                        }
                    ],
                }
            )

    root_children: list[dict[str, Any]] = [
        {
            "kind": "download",
            "params": {"url": structure_url},
            "children": [
                {
                    "kind": "parse",
                    "params": {"format": "mmcif"},
                    "children": [
                        {
                            "kind": "structure",
                            "params": {"type": "model"},
                            "children": structure_children,
                        }
                    ],
                }
            ],
        }
    ]

    # 7. Superposed mobile partner for T4 Epitope Superposition
    if aligned_mobile_url and superposition_info and superposition_info.get("mobile_partner_chain"):
        mob_par = superposition_info["mobile_partner_chain"]
        root_children.append(
            {
                "kind": "download",
                "params": {"url": aligned_mobile_url},
                "children": [
                    {
                        "kind": "parse",
                        "params": {"format": "mmcif"},
                        "children": [
                            {
                                "kind": "structure",
                                "params": {"type": "model"},
                                "children": [
                                    {
                                        "kind": "component",
                                        "params": {"selector": {"auth_asym_id": mob_par}},
                                        "children": [
                                            {
                                                "kind": "representation",
                                                "params": {"type": "cartoon", "size_factor": 1.05},
                                                "children": [{"kind": "color", "params": {"color": pal["peptide_carbon"]}}],
                                            }
                                        ],
                                    }
                                ],
                            }
                        ],
                    }
                ],
            }
        )

    # 8. 3D Cylindrical Dashed Interaction Tubes & Cyclic Covalent Closure Bridges (or 3D Δ-Diff Red-Lost/Green-Gained Overlay!)
    prim_children: list[dict[str, Any]] = []
    if active_diff is not None and not overview_mode and not is_superpose_mode:
        diff_palette = {
            "gained": ("#059669", 0.095, 0.16, "+ Gained"),
            "lost": ("#DC2626", 0.095, 0.26, "− Lost"),
            "mutated": ("#7C3AED", 0.090, 0.20, "Δ Mutated"),
            "strengthened": ("#0284C7", 0.080, 0.18, "↑ Stronger"),
            "weakened": ("#D97706", 0.080, 0.26, "↓ Weaker"),
            "conserved": ("#94A3B8", 0.045, 0.24, "= Conserved"),
        }
        conserved_drawn = 0
        for dc in active_diff.get("diff_contacts", []):
            p_coord = dc.get("partner_coord")
            r_coord = dc.get("receptor_coord")
            if not (isinstance(p_coord, list) and len(p_coord) == 3 and isinstance(r_coord, list) and len(r_coord) == 3):
                continue
            status = str(dc.get("status") or "conserved")
            if status == "conserved":
                if conserved_drawn >= 8:
                    continue
                conserved_drawn += 1
            col, rad, dlen, tag = diff_palette.get(status, diff_palette["conserved"])
            dist_txt = (
                f"{dc['var_distance']:.2f} Å"
                if status == "gained" and dc.get("var_distance") is not None
                else (
                    f"was {dc['ref_distance']:.2f} Å"
                    if status == "lost" and dc.get("ref_distance") is not None
                    else f"{dc.get('ref_distance', 0):.2f}→{dc.get('var_distance', 0):.2f} Å"
                )
            )
            prim_children.append(
                {
                    "kind": "primitive",
                    "params": {
                        "kind": "tube",
                        "start": p_coord,
                        "end": r_coord,
                        "radius": rad,
                        "dash_length": dlen,
                        "color": col,
                        "tooltip": f"{tag} {dc.get('kind', '')}: {dc.get('partner_label', '')}.{dc.get('partner_atom', '')} — {dc.get('receptor_label', '')}.{dc.get('receptor_atom', '')} ({dist_txt})",
                    },
                }
            )
    elif spec.interactions.enabled and not overview_mode and not is_superpose_mode:
        type_to_color = {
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
        visible_types = set(spec.interactions.show_types_3d)
        shown = 0
        for c in report.contacts:
            if c.kind not in visible_types:
                continue
            if shown >= spec.interactions.max_3d_contacts and c.kind != "CovalentBridge":
                continue
            col = type_to_color.get(c.kind, pal["hbond"])
            if c.kind == "CovalentBridge":
                partner = _bridge_atom_label(
                    spec.numbering, c.partner_resname, c.partner_auth_seq, c.partner_icode, c.partner_label_seq, c.partner_atom
                )
                receptor = _bridge_atom_label(
                    spec.numbering, c.receptor_resname, c.receptor_auth_seq, c.receptor_icode, c.receptor_label_seq, c.receptor_atom
                )
                prim_children.append(
                    {
                        "kind": "primitive",
                        "params": {
                            "kind": "tube",
                            "start": c.partner_coord,
                            "end": c.receptor_coord,
                            "radius": 0.14,
                            "color": col,
                            "tooltip": f"Covalent Bridge: {partner} — {receptor} ({c.distance:.2f} Å)",
                        },
                    }
                )
            elif c.kind == "WaterBridge" and c.via_water:
                wc = c.via_water["coord"]
                prim_children.append(
                    {
                        "kind": "primitive",
                        "params": {
                            "kind": "tube",
                            "start": c.partner_coord,
                            "end": wc,
                            "radius": spec.interactions.dash_radius * 0.9,
                            "dash_length": spec.interactions.dash_length,
                            "color": col,
                        },
                    }
                )
                prim_children.append(
                    {
                        "kind": "primitive",
                        "params": {
                            "kind": "tube",
                            "start": wc,
                            "end": c.receptor_coord,
                            "radius": spec.interactions.dash_radius * 0.9,
                            "dash_length": spec.interactions.dash_length,
                            "color": col,
                        },
                    }
                )
                shown += 1
            else:
                prim_children.append(
                    {
                        "kind": "primitive",
                        "params": {
                            "kind": "tube",
                            "start": c.partner_coord,
                            "end": c.receptor_coord,
                            "radius": spec.interactions.dash_radius,
                            "dash_length": spec.interactions.dash_length,
                            "color": col,
                            "tooltip": f"{c.kind}: {c.partner_resname}{c.partner_auth_seq}.{c.partner_atom} — {c.receptor_resname}{c.receptor_auth_seq}.{c.receptor_atom} ({c.distance:.2f} Å)",
                        },
                    }
                )
                shown += 1

    # 8b. User-picked Free 3D Distance Measurements (PyMOL Measurement Wizard)
    for meas in spec.layers.custom_measurements:
        prim_children.append(
            {
                "kind": "primitive",
                "params": {
                    "kind": "tube",
                    "start": meas.coord1,
                    "end": meas.coord2,
                    "radius": 0.065,
                    "dash_length": 0.22,
                    "color": meas.color,
                    "tooltip": f"Measure: {meas.label1} — {meas.label2} ({meas.distance:.2f} Å)",
                },
            }
        )

    # Add clash markers for T4 superposition
    if superposition_info and superposition_info.get("clash_points") and not overview_mode:
        for pt in superposition_info["clash_points"][:16]:
            prim_children.append(
                {
                    "kind": "primitive",
                    "params": {
                        "kind": "ellipsoid",
                        "center": pt,
                        "radius": [0.75, 0.75, 0.75],
                        "color": pal["clash_accent"],
                        "tooltip": "Steric overlap (<2.2 Å heavy-atom clash)",
                    },
                }
            )

    if prim_children:
        root_children.append({"kind": "primitives", "params": {"opacity": 0.92}, "children": prim_children})

    # 9. Canvas & Camera
    root_children.append({"kind": "canvas", "params": {"background_color": spec.postprocessing.background}})
    cam = camera or spec.camera
    if cam is not None:
        root_children.append(
            {
                "kind": "camera",
                "params": {
                    "target": cam.target,
                    "position": cam.position,
                    "up": cam.up,
                },
            }
        )

    return {
        "kind": "single",
        "metadata": {
            "version": "1.8",
            "title": spec.layout.title or cpx.title,
            "timestamp": datetime.now(UTC).isoformat(timespec="seconds"),
        },
        "root": {"kind": "root", "children": root_children},
    }


def generate_methods_snippet(
    spec: FigureSpec,
    cpx: CanonicalComplex,
    report: InteractionReport,
    superposition_info: dict[str, Any] | None = None,
    active_diff: dict[str, Any] | None = None,
) -> str:
    """Auto-generate a strictly accurate Methods paragraph driven ONLY by criteria actually used in the figure."""
    src_desc = (
        f"experimental structure ({cpx.experimental_method})"
        if cpx.source_kind == "experimental"
        else f"AI-predicted structural model ({cpx.experimental_method})"
    )
    numbering_desc = "author residue numbering (auth_seq_id)" if spec.numbering == "auth" else "sequential mmCIF numbering (label_seq_id)"
    r = spec.interactions
    parts = [
        f"Molecular visualization and figure composition were performed with FigMOL v{__version__} (Mol* v{MOLSTAR_VERSION} WebGL2 engine, MolViewSpec v1.8 declarative scene; template '{spec.template_id}', palette '{spec.palette}') using the {src_desc} of {cpx.source_path.name} with {numbering_desc}."
    ]

    # Visual / surface rendering specifics actually active on this figure
    if spec.postprocessing.goodsell_mode:
        parts.append(
            "Molecular surfaces were rendered in Goodsell-inspired matte flat-shaded spacefill style (zero directional specular light, pure ambient illumination with multi-scale SSAO crevices and ink contour outlines)."
        )
    elif spec.layers.receptor_repr == "surface_esp":
        parts.append(
            "The receptor molecular surface was colored by residue formal charge at pH 7.4 (Asp/Glu negative red, Lys/Arg positive blue, His weakly positive pale blue, neutral porcelain; residue-level formal charge mapping rather than Poisson–Boltzmann electrostatic potential)."
        )
    elif spec.layers.receptor_repr == "surface_hydrophobicity":
        parts.append(
            "The receptor molecular surface was colored by Kyte–Doolittle residue hydrophobicity (amber hydrophobic patches to sky-blue hydrophilic patches)."
        )
    elif spec.layers.receptor_repr == "surface_interface":
        parts.append(
            "The receptor molecular surface was rendered in porcelain white with the binding footprint tinted by per-residue buried surface area "
            "(Shrake–Rupley, 1.4 Å probe; ≥ 45 Å² core hot-spot, 20–45 Å² strong, 5–20 Å² peripheral, < 5 Å² rim contact)."
        )
    elif spec.layers.receptor_repr == "surface_bfactor":
        parts.append(
            "The receptor molecular surface was colored by per-residue mean atomic displacement parameter (B-factor) on a rigid-blue to flexible-red ramp."
            if not cpx.plddt_detected
            else "The receptor molecular surface was colored by the standard 4-band AlphaFold/Boltz pLDDT confidence scale."
        )

    # Interaction criteria: STRICTLY driven by contact kinds actually rendered in 3D or 2D!
    displayed_kinds: set[str] = set()
    if spec.interactions.enabled:
        vis_3d = set(spec.interactions.show_types_3d)
        vis_2d = set(spec.interactions.show_types_2d) if spec.layout.mode in ("split_3d_2d", "cyclic_detail") else set()
        active_set = vis_3d | vis_2d
        displayed_kinds = {c.kind for c in report.contacts if c.kind in active_set}

    if displayed_kinds:
        crit_clauses: list[str] = []
        if "HBond" in displayed_kinds:
            h_desc = (
                "Baker–Hubbard explicit-H geometry (H···A ≤ 2.6 Å, D–H···A ≥ 120°)"
                if report.engine_meta.get("explicit_hydrogens_used")
                else f"CCD/hybridization lone-pair cone heavy-atom geometry (D···A ≤ {r.hbond_cutoff:.1f} Å, donor ≥ 92°, sp² acceptor ≥ 74° / aromatic N in-plane lone-pair cone, excluding Pro/N-methylated backbone N)"
            )
            crit_clauses.append(f"hydrogen bonds ({h_desc})")
        if "SaltBridge" in displayed_kinds:
            his_note = "His protonated" if r.protonate_his else "His neutral at pH 7.4"
            crit_clauses.append(
                f"salt bridges (minimum charged heavy-atom pair distance ≤ {r.salt_bridge_cutoff:.1f} Å, deduplicated per residue pair, {his_note}; charged-pair H-bonds are classified under salt bridges while backbone H-bonds are preserved)"
            )
        if "Metal" in displayed_kinds:
            crit_clauses.append("metal coordination (1.70–2.75 Å to N/O/S donors, ≤6 ligands)")
        if "PiStacking" in displayed_kinds:
            crit_clauses.append(f"π–π stacking (aromatic ring centroids ≤ {r.pi_stacking_cutoff:.1f} Å, parallel ≤ 30° / offset ≤ 2.2 Å or T-shaped 60–90° / offset ≤ 2.5 Å)")
        if "CationPi" in displayed_kinds:
            crit_clauses.append(f"cation–π interactions (≤ {r.cation_pi_cutoff:.1f} Å, ring-plane elevation ≥ 45°, lateral offset ≤ 2.2 Å)")
        if "Halogen" in displayed_kinds:
            crit_clauses.append(f"halogen σ-hole bonds (≤ {r.halogen_cutoff:.1f} Å, C–X···A ≥ 140°, X···A–Y ≥ 85°)")
        if "WaterBridge" in displayed_kinds:
            crit_clauses.append("water bridges (ordered HOH ≤ 3.5 Å per leg, 72° ≤ ∠P···Ow···R ≤ 155°)")
        if "CHPi" in displayed_kinds or "SPi" in displayed_kinds or "AmidePi" in displayed_kinds:
            crit_clauses.append("weak aromatic contacts (CH–π / S–π / Amide–π)")
        if "IMHB" in displayed_kinds:
            crit_clauses.append("intramolecular hydrogen bonds (IMHB; |i − j| ≥ 3, ≤ 3.45 Å)")
        if "Hydrophobic" in displayed_kinds:
            crit_clauses.append(f"apolar hydrophobic contacts (C–C ≤ {r.hydrophobic_cutoff:.1f} Å excluding polar/carbonyl carbons, ranked by Shrake–Rupley ΔSASA)")
        if "CovalentBridge" in displayed_kinds:
            crit_clauses.append("covalent macrocycle/warhead bridges")
        if crit_clauses:
            sasa_clause = (
                f" Interface buried surface area (Shrake–Rupley, 1.4 Å probe) was {report.buried_area_a2:.1f} Å² (apolar {report.apolar_buried_area_a2:.1f} Å²)."
                if report.buried_area_a2 > 0
                else ""
            )
            parts.append(
                f"Alternate conformers (altloc) were filtered to the highest-occupancy conformer. Displayed interface contacts between partner ({report.partner_chain}:{report.partner_resname or 'polymer'}) and receptor (chain {report.receptor_chain}) were computed within an 8.5 Å KD-tree pre-filter using: "
                + "; ".join(crit_clauses)
                + "."
                + sasa_clause
            )

    if spec.layout.mode in ("split_3d_2d", "cyclic_detail"):
        if report.layout_2d.get("mode") == "ligand_2d":
            parts.append(
                "The 2D ligand diagram was laid out with RDKit (rdDepictor CoordGen) using SSSR planar aromatic ring and geometric bond-order perception."
            )
        else:
            parts.append(
                "The 2D interface map displays sequence-ordered partner residues linked by crossing-minimized Bézier ribbons to interacting receptor hotspots."
            )

    if active_diff and active_diff.get("summary"):
        ds = active_diff["summary"]
        sc = ds.get("status_counts", {})
        parts.append(
            f"A 3D Δ-difference contact overlay comparing {ds.get('reference_name')} (reference) versus {ds.get('variant_name')} (variant) "
            f"was projected onto the interface (+{sc.get('gained', 0)} gained in emerald, −{sc.get('lost', 0)} lost in crimson, "
            f"Δ{sc.get('mutated', 0)} mutated in violet, ↑{sc.get('strengthened', 0)} strengthened in blue, ↓{sc.get('weakened', 0)} weakened in amber) "
            f"alongside a diverging per-residue ΔΔSASA surface heatmap (net ΔΔSASA = {ds.get('delta_buried_area_a2', 0.0):+.1f} Å²)."
        )

    if cpx.active_assembly_mode == "bioassembly" and cpx.bioassembly_id:
        parts.append(
            f"The biological assembly (BioAssembly {cpx.bioassembly_id}, {cpx.bioassembly_chain_count} polymer chains) was reconstructed from crystallographic symmetry operators via gemmi."
        )

    if superposition_info and spec.layout.mode == "superposition_compare":
        parts.append(
            f"Complexes were superposed on shared receptor chain {superposition_info.get('reference_chain')}↔{superposition_info.get('mobile_chain')} "
            f"({superposition_info.get('aligned_ca_count')} Cα atoms, RMSD = {superposition_info.get('ca_rmsd')} Å); steric overlap between natural partner and candidate binder "
            f"was quantified by Bondi van der Waals overlap > 0.40 Å ({superposition_info.get('steric_clash_atom_pairs', 0)} atom pairs across {superposition_info.get('clashing_binder_residues', 0)} binder residues, "
            f"{superposition_info.get('epitope_overlap_pct', 0)}% receptor epitope overlap), representing geometric competition rather than experimental binding affinity."
        )

    if cpx.repaired_cyclic_bonds:
        repairs = []
        for b in cpx.repaired_cyclic_bonds:
            left = _bridge_atom_label(spec.numbering, b.resname1, b.auth_seq1, b.icode1, b.label_seq1, b.atom1)
            right = _bridge_atom_label(spec.numbering, b.resname2, b.auth_seq2, b.icode2, b.label_seq2, b.atom2)
            repairs.append(f"{b.chain1}:{left}–{right} ({b.distance:.2f} Å)")
        rep_str = ", ".join(repairs)
        parts.append(
            f"Missing covalent macrocycle closure record(s) absent from _struct_conn were geometrically restored in an internal display copy without modifying the source file: {rep_str}."
        )

    if cpx.source_kind == "predicted":
        annotated_plddts = [c.plddt_min for c in report.contacts if c.kind in displayed_kinds and c.plddt_min is not None]
        if annotated_plddts:
            lo_p, hi_p = min(annotated_plddts), max(annotated_plddts)
            warn = " Contacts involving residues with pLDDT < 70 are flagged as low-confidence." if lo_p < 70.0 else ""
            parts.append(
                f"Per-residue confidence uses the standard 4-band AlphaFold/Boltz pLDDT scale (>90 very high, 70–90 confident, 50–70 low, <50 very low); annotated contact residues span pLDDT {lo_p:.1f}–{hi_p:.1f}.{warn} Geometric contacts represent structural hypotheses rather than experimental binding affinity."
            )
        else:
            parts.append(
                "Per-residue confidence uses the standard 4-band AlphaFold/Boltz pLDDT scale (>90 very high, 70–90 confident, 50–70 low, <50 very low); predicted coordinates represent structural hypotheses rather than experimental structures."
            )

    w_px, h_px = spec.pixel_dimensions()
    parts.append(
        f"Publication panels were exported at {spec.layout.width_mm:.0f} × {spec.layout.height_mm:.0f} mm ({spec.layout.dpi} DPI; {w_px} × {h_px} px) with co-registered editable SVG vector annotations."
    )
    return " ".join(parts)


def compile_pymol_escape_hatch(spec: FigureSpec, cpx: CanonicalComplex, report: InteractionReport) -> str:
    """Export an equivalent PyMOL (.pml) script for collaborators who insist on desktop PyMOL."""
    rec = spec.receptor_chain or cpx.default_receptor_chain or "A"
    par = spec.partner_chain or cpx.default_partner_chain or "B"
    par_res = spec.partner_resname if spec.partner_resname is not None else cpx.default_partner_resname
    pal = spec.resolved_palette()
    par_sel = f"chain {par} and resn {par_res}" if par_res else f"chain {par}"
    lines = [
        f"# Generated by FigMOL v{__version__} (template: {spec.template_id})",
        f"load {cpx.source_path.name}, complex",
        "bg_color white",
        "set ray_opaque_background, 0",
        "set antialias, 2",
        "set cartoon_fancy_helices, 1",
        "hide everything",
        f"select receptor, chain {rec} and polymer.protein",
        f"select partner, {par_sel}",
        "show cartoon, receptor",
        f"color 0x{pal['receptor_cartoon'].lstrip('#')}, receptor",
        "show surface, receptor" if "surface" in spec.layers.receptor_repr else "# surface off",
        f"set transparency, {1.0 - spec.layers.receptor_surface_opacity:.2f}, receptor",
        "show sticks, partner",
        f"color 0x{(pal['ligand_carbon'] if par_res else pal['peptide_carbon']).lstrip('#')}, partner and elem C",
        "util.cnc partner",
    ]
    for idx, c in enumerate(report.contacts[:12], start=1):
        if c.kind in ("HBond", "SaltBridge"):
            lines.append(
                f"distance c_{idx}, (chain {c.partner_chain} and resi {c.partner_auth_seq} and name {c.partner_atom}), "
                f"(chain {c.receptor_chain} and resi {c.receptor_auth_seq} and name {c.receptor_atom})"
            )
    lines.extend(["zoom partner, 6", "set dash_gap, 0.25", "set dash_radius, 0.06"])
    return "\n".join(lines) + "\n"


def compile_chimerax_escape_hatch(spec: FigureSpec, cpx: CanonicalComplex, report: InteractionReport) -> str:
    """Export an equivalent UCSF ChimeraX (.cxc) script."""
    rec = spec.receptor_chain or cpx.default_receptor_chain or "A"
    par = spec.partner_chain or cpx.default_partner_chain or "B"
    par_res = spec.partner_resname if spec.partner_resname is not None else cpx.default_partner_resname
    pal = spec.resolved_palette()
    par_sel = f"/{par}:{par_res}" if par_res else f"/{par}"
    lines = [
        f"# Generated by FigMOL v{__version__} (template: {spec.template_id})",
        f"open {cpx.source_path.name}",
        "set bgColor white",
        "lighting soft",
        "graphics silhouettes true width 1.2",
        "hide atoms",
        f"show /{rec} cartoons",
        f"color /{rec} {pal['receptor_cartoon']}",
        f"surface /{rec}" if "surface" in spec.layers.receptor_repr else "# surface off",
        f"transparency /{rec} {int((1.0 - spec.layers.receptor_surface_opacity)*100)} surfaces",
        f"show {par_sel} atoms",
        f"style {par_sel} stick",
        f"color {par_sel} & C {pal['ligand_carbon'] if par_res else pal['peptide_carbon']}",
        f"hbonds {par_sel} restrict /{rec} reveal true color {pal['hbond']} dashes 6",
        f"view {par_sel} pad 0.35",
    ]
    return "\n".join(lines) + "\n"
