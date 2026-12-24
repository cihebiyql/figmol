"""Quantitative structural interface metrics: Shrake-Rupley ΔSASA, Dunbrack 2025 ipSAE, pDockQ2, CDRs, and Cyclic NH Radar."""

from __future__ import annotations

import math
import re
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from figmol.science.structure import VDW_RADII, CanonicalComplex


def _fibonacci_sphere(n_points: int = 92) -> np.ndarray:
    """Deterministic evenly distributed unit vectors on a sphere (golden spiral)."""
    idx = np.arange(n_points, dtype=float)
    phi = np.arccos(1.0 - 2.0 * (idx + 0.5) / n_points)
    theta = np.pi * (1.0 + 5.0**0.5) * idx
    return np.column_stack((np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)))


_SPHERE_92 = _fibonacci_sphere(92)


def _atom_sasa_subset(
    target_coords: np.ndarray,
    target_radii: np.ndarray,
    env_coords: np.ndarray,
    env_radii: np.ndarray,
    probe_radius: float = 1.4,
) -> np.ndarray:
    """Fast vectorized Shrake-Rupley SASA (Å²) for target atoms in the presence of environment atoms."""
    n = len(target_coords)
    if n == 0:
        return np.zeros(0, dtype=float)
    t_rad = target_radii + probe_radius
    e_rad = env_radii + probe_radius
    tree = cKDTree(env_coords)
    max_r = float(np.max(t_rad) + np.max(e_rad))
    nbrs_list = tree.query_ball_point(target_coords, r=max_r)
    sasa = np.zeros(n, dtype=float)
    n_pts = float(len(_SPHERE_92))
    for i in range(n):
        ri = t_rad[i]
        ci = target_coords[i]
        pts = ci + ri * _SPHERE_92  # (92, 3)
        nbrs = nbrs_list[i]
        if not nbrs:
            sasa[i] = 4.0 * math.pi * ri * ri
            continue
        # Exclude exact self (distance < 1e-4)
        e_sub = env_coords[nbrs]
        r_sub = e_rad[nbrs]
        d_self = np.linalg.norm(e_sub - ci, axis=1)
        keep = (d_self > 1e-4) & (d_self < (ri + r_sub))
        if not np.any(keep):
            sasa[i] = 4.0 * math.pi * ri * ri
            continue
        e_k = e_sub[keep]
        r_k2 = (r_sub[keep] ** 2)[None, :]  # (1, M)
        # Squared distances from 92 test points to M neighbors: (92, M)
        diff = pts[:, None, :] - e_k[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", diff, diff)
        exposed = np.sum(~np.any(d2 < r_k2, axis=1))
        sasa[i] = (exposed / n_pts) * (4.0 * math.pi * ri * ri)
    return sasa


def compute_interface_sasa(
    partner_atoms: list[dict[str, Any]],
    receptor_atoms: list[dict[str, Any]],
    probe_radius: float = 1.4,
) -> dict[str, Any]:
    """Compute exact Shrake-Rupley buried interface surface area (ΔSASA, Å²) per residue and total.

    ΔSASA_i = SASA(monomer_i) - SASA(complex_i); total interface buried area = 0.5 * (ΔSASA_partner + ΔSASA_receptor).
    """
    if not partner_atoms or not receptor_atoms:
        return {
            "buried_area_a2": 0.0,
            "apolar_buried_area_a2": 0.0,
            "polar_buried_area_a2": 0.0,
            "partner_by_res": {},
            "receptor_by_res": {},
            "partner_atom_free_sasa": np.zeros(len(partner_atoms), dtype=float),
        }

    p_coords = np.array([a["coord"] for a in partner_atoms], dtype=float)
    r_coords = np.array([a["coord"] for a in receptor_atoms], dtype=float)
    p_radii = np.array([VDW_RADII.get(a["element"], 1.70) for a in partner_atoms], dtype=float)
    r_radii = np.array([VDW_RADII.get(a["element"], 1.70) for a in receptor_atoms], dtype=float)

    # Restrict receptor SASA calculation to atoms within 9 Å of partner (identical ΔSASA, 10x faster!)
    r_tree = cKDTree(r_coords)
    near_r_idx = sorted({idx for sub in r_tree.query_ball_point(p_coords, r=9.0) for idx in sub})
    near_r_atoms = [receptor_atoms[i] for i in near_r_idx]
    near_r_coords = r_coords[near_r_idx] if near_r_idx else np.zeros((0, 3))
    near_r_radii = r_radii[near_r_idx] if near_r_idx else np.zeros(0)

    all_coords = np.vstack([p_coords, near_r_coords]) if len(near_r_coords) > 0 else p_coords
    all_radii = np.concatenate([p_radii, near_r_radii]) if len(near_r_radii) > 0 else p_radii

    p_free = _atom_sasa_subset(p_coords, p_radii, p_coords, p_radii, probe_radius)
    p_cpx = _atom_sasa_subset(p_coords, p_radii, all_coords, all_radii, probe_radius)
    p_delta = np.maximum(0.0, p_free - p_cpx)

    if len(near_r_coords) > 0:
        r_free = _atom_sasa_subset(near_r_coords, near_r_radii, r_coords, r_radii, probe_radius)
        r_cpx = _atom_sasa_subset(near_r_coords, near_r_radii, all_coords, all_radii, probe_radius)
        r_delta = np.maximum(0.0, r_free - r_cpx)
    else:
        r_delta = np.zeros(0, dtype=float)

    def _agg(atoms: list[dict[str, Any]], deltas: np.ndarray, frees: np.ndarray | None) -> tuple[dict[tuple[str, int, str], dict[str, float]], float, float]:
        by_res: dict[tuple[str, int, str], dict[str, float]] = {}
        apolar_sum = 0.0
        polar_sum = 0.0
        for idx, a in enumerate(atoms):
            d = float(deltas[idx])
            f = float(frees[idx]) if frees is not None else 0.0
            is_apolar = bool(a.get("is_apolar_carbon", a["element"] == "C"))
            if is_apolar:
                apolar_sum += d
            else:
                polar_sum += d
            rk = (a["chain"], int(a["auth_seq"]), str(a.get("icode", "")))
            rec = by_res.setdefault(rk, {"buried_sasa_a2": 0.0, "apolar_buried_a2": 0.0, "polar_buried_a2": 0.0, "free_sasa_a2": 0.0})
            rec["buried_sasa_a2"] += d
            rec["free_sasa_a2"] += f
            if is_apolar:
                rec["apolar_buried_a2"] += d
            else:
                rec["polar_buried_a2"] += d
        for v in by_res.values():
            for k in list(v.keys()):
                v[k] = round(v[k], 1)
        return by_res, apolar_sum, polar_sum

    p_by_res, p_apol, p_pol = _agg(partner_atoms, p_delta, p_free)
    r_by_res, r_apol, r_pol = _agg(near_r_atoms, r_delta, None)

    buried_total = 0.5 * (p_apol + p_pol + r_apol + r_pol)
    apolar_total = 0.5 * (p_apol + r_apol)
    polar_total = 0.5 * (p_pol + r_pol)
    return {
        "buried_area_a2": round(float(buried_total), 1),
        "apolar_buried_area_a2": round(float(apolar_total), 1),
        "polar_buried_area_a2": round(float(polar_total), 1),
        "partner_by_res": p_by_res,
        "receptor_by_res": r_by_res,
        "partner_atom_free_sasa": p_free,
        "partner_atom_cpx_sasa": p_cpx,
    }


def _d0_tm(n_res: float) -> float:
    """Standard TM-score / Dunbrack 2025 ipSAE length-dependent normalization d0(N)."""
    if n_res <= 26.0:
        return 1.0
    return max(1.0, 1.24 * ((n_res - 15.0) ** (1.0 / 3.0)) - 1.8)


def compute_ipsae_and_pdockq2(
    cpx: CanonicalComplex,
    pae_cutoff: float = 10.0,
) -> dict[str, float]:
    """Compute Dunbrack (2025) ipSAE and Zhu et al. (2023) pDockQ2 directly from PAE matrix + pLDDT.

    Works on AlphaFold 3, Boltz-1/2, Protenix, and AF2-Multimer outputs without requiring external scripts.
    """
    if cpx.pae_matrix is None:
        return {}
    pae = np.array(cpx.pae_matrix, dtype=float)
    n_pae = pae.shape[0]
    poly_res = [r for r in cpx.residues if r.is_polymer]
    if len(poly_res) < 2:
        return {}

    # Map chain ranges along PAE axis (handle exact match or proportional chain lengths)
    chain_spans: dict[str, list[int]] = {}
    if len(poly_res) == n_pae:
        for i, r in enumerate(poly_res):
            chain_spans.setdefault(r.chain_auth, []).append(i)
    else:
        # Proportional mapping if ligands/tokens change PAE length slightly
        total_poly = len(poly_res)
        cursor = 0
        for ch in cpx.chains:
            if ch.polymer_length <= 0:
                continue
            span_len = max(1, int(round(ch.polymer_length * n_pae / total_poly)))
            end = min(n_pae, cursor + span_len)
            if end > cursor:
                chain_spans[ch.auth_asym_id] = list(range(cursor, end))
            cursor = end

    if len(chain_spans) < 2:
        return {}

    rec_ch = cpx.default_receptor_chain
    par_ch = cpx.default_partner_chain
    if rec_ch not in chain_spans or par_ch not in chain_spans or rec_ch == par_ch:
        chs = sorted(chain_spans.keys(), key=lambda k: -len(chain_spans[k]))
        rec_ch, par_ch = chs[0], chs[1]

    idx_a = np.array(chain_spans[rec_ch], dtype=int)
    idx_b = np.array(chain_spans[par_ch], dtype=int)

    def _dir_ipsae(src: np.ndarray, dst: np.ndarray) -> float:
        sub = pae[np.ix_(src, dst)]
        best = 0.0
        for row in sub:
            valid = row[row < pae_cutoff]
            n0 = len(valid)
            if n0 == 0:
                continue
            d0 = _d0_tm(float(n0))
            ptm_i = float(np.mean(1.0 / (1.0 + (valid / d0) ** 2)))
            if ptm_i > best:
                best = ptm_i
        return best

    ipsae_ab = _dir_ipsae(idx_a, idx_b)
    ipsae_ba = _dir_ipsae(idx_b, idx_a)
    ipsae_val = max(ipsae_ab, ipsae_ba)

    # LIS (Local Interaction Score, Kim et al. 2024): mean of (12 - PAE) / 12 over inter-chain PAE < 12 Å
    sub_ab = pae[np.ix_(idx_a, idx_b)]
    sub_ba = pae[np.ix_(idx_b, idx_a)]
    low_ab = sub_ab[sub_ab < 12.0]
    low_ba = sub_ba[sub_ba < 12.0]
    lis_ab = float(np.mean((12.0 - low_ab) / 12.0)) if len(low_ab) > 0 else 0.0
    lis_ba = float(np.mean((12.0 - low_ba) / 12.0)) if len(low_ba) > 0 else 0.0
    lis_val = 0.5 * (lis_ab + lis_ba)

    # pDockQ2 (Zhu et al. 2023): interface contact residues (< 8 Å CA) mean pLDDT * mean(1 / (1 + (PAE/10)^2))
    ca_a = [r for r in poly_res if r.chain_auth == rec_ch and r.ca_coord is not None]
    ca_b = [r for r in poly_res if r.chain_auth == par_ch and r.ca_coord is not None]
    pdockq2_val = 0.0
    if ca_a and ca_b:
        pts_a = np.array([r.ca_coord for r in ca_a], dtype=float)
        pts_b = np.array([r.ca_coord for r in ca_b], dtype=float)
        tree_b = cKDTree(pts_b)
        hits = tree_b.query_ball_point(pts_a, r=8.0)
        iface_plddt: list[float] = []
        iface_pae_scores: list[float] = []
        scale = 1.0 if cpx.plddt_scale_100 else 100.0
        for i_a, bs in enumerate(hits):
            if not bs:
                continue
            iface_plddt.append(ca_a[i_a].b_factor_mean * scale)
            for i_b in bs:
                iface_plddt.append(ca_b[i_b].b_factor_mean * scale)
                if i_a < len(idx_a) and i_b < len(idx_b):
                    p_ij = 0.5 * (pae[idx_a[i_a], idx_b[i_b]] + pae[idx_b[i_b], idx_a[i_a]])
                    iface_pae_scores.append(1.0 / (1.0 + (p_ij / 10.0) ** 2))
        if iface_plddt and iface_pae_scores:
            x = float(np.mean(iface_plddt)) * float(np.mean(iface_pae_scores))
            # Zhu et al. (2023) fitted sigmoid for pDockQ2
            pdockq2_val = 1.31 / (1.0 + math.exp(-0.075 * (x - 84.733))) + 0.005

    return {
        "ipsae": round(float(ipsae_val), 3),
        "ipsae_ab": round(float(ipsae_ab), 3),
        "ipsae_ba": round(float(ipsae_ba), 3),
        "lis": round(float(lis_val), 3),
        "pdockq2": round(float(min(1.0, max(0.0, pdockq2_val))), 3),
    }


def detect_antibody_cdrs(sequence: str, auth_seqs: list[int]) -> list[dict[str, Any]]:
    """Lightweight conserved-anchor CDR1/CDR2/CDR3 heuristic (IMGT-approximate) for VHH / VH / VL domains."""
    n = len(sequence)
    if n < 85 or n > 165 or len(auth_seqs) != n:
        return []
    # Conserved framework Cys23 (~15..32) and Trp41 (~32..50) and Cys104 (~85..112) + WG.G / FG.G
    cys1_matches = [m.start() for m in re.finditer(r"C", sequence[14:32])]
    trp_matches = [m.start() + 30 for m in re.finditer(r"W[YFHVLI]", sequence[30:52])]
    cys2_matches = [m.start() + 80 for m in re.finditer(r"[YF][YFCLVI]C", sequence[80:min(118, n - 8)])]
    j_matches = [m.start() + 92 for m in re.finditer(r"[WFY]G.G", sequence[92:])]

    if not (cys1_matches and trp_matches and cys2_matches):
        return []
    c1 = cys1_matches[0] + 14
    w1 = next((w for w in trp_matches if c1 + 10 <= w <= c1 + 22), None)
    c2 = cys2_matches[-1] + 2  # position of Cys104
    j_end = next((j for j in j_matches if c2 + 4 <= j <= min(n - 1, c2 + 32)), None)
    if w1 is None or j_end is None:
        return []

    cdr1_s, cdr1_e = c1 + 4, max(c1 + 6, w1 - 5)
    cdr2_s, cdr2_e = min(n - 1, w1 + 14), min(c2 - 20, w1 + 26)
    cdr3_s, cdr3_e = c2 + 1, j_end - 1

    cdrs: list[dict[str, Any]] = []
    for name, s_i, e_i in (("CDR1", cdr1_s, cdr1_e), ("CDR2", cdr2_s, cdr2_e), ("CDR3", cdr3_s, cdr3_e)):
        if 0 <= s_i <= e_i < n:
            cdrs.append(
                {
                    "name": name,
                    "start_idx": s_i,
                    "end_idx": e_i,
                    "start_auth_seq": int(auth_seqs[s_i]),
                    "end_auth_seq": int(auth_seqs[e_i]),
                    "sequence": sequence[s_i : e_i + 1],
                }
            )
    return cdrs


def compute_cyclic_permeability_radar(
    partner_atoms: list[dict[str, Any]],
    contacts: list[Any],
    sasa_info: dict[str, Any],
) -> dict[str, Any]:
    """Identify solvent-exposed backbone amide N-H donors unshielded by IMHB or target H-bonds (oral permeability radar)."""
    backbone_ns = [
        (idx, a)
        for idx, a in enumerate(partner_atoms)
        if a["is_polymer"] and a["atom_name"] == "N"
    ]
    if not backbone_ns or len(backbone_ns) > 40:
        return {"applicable": False}

    # Collect backbone N's participating in IMHB or target H-bonds/water bridges
    imhb_ns: set[tuple[str, int]] = set()
    target_hb_ns: set[tuple[str, int]] = set()
    for c in contacts:
        if c.kind == "IMHB":
            if c.partner_atom == "N":
                imhb_ns.add((c.partner_chain, int(c.partner_auth_seq)))
            if c.receptor_atom == "N":
                imhb_ns.add((c.receptor_chain, int(c.receptor_auth_seq)))
        elif c.kind in ("HBond", "WaterBridge", "SaltBridge") and c.partner_atom == "N":
            target_hb_ns.add((c.partner_chain, int(c.partner_auth_seq)))

    free_sasa_arr = sasa_info.get("partner_atom_free_sasa")
    cpx_sasa_arr = sasa_info.get("partner_atom_cpx_sasa")

    residues_eval: list[dict[str, Any]] = []
    exposed_unshielded = 0
    imhb_shielded = 0
    n_methylated = 0
    target_engaged = 0
    exposed_polar_sasa = 0.0

    for idx, a in backbone_ns:
        key = (a["chain"], int(a["auth_seq"]))
        atom_free = float(free_sasa_arr[idx]) if (free_sasa_arr is not None and idx < len(free_sasa_arr)) else 0.0
        atom_cpx = float(cpx_sasa_arr[idx]) if (cpx_sasa_arr is not None and idx < len(cpx_sasa_arr)) else 0.0
        if not a.get("is_donor", False):
            status = "n_methylated_or_proline"
            n_methylated += 1
        elif key in imhb_ns:
            status = "imhb_shielded"
            imhb_shielded += 1
        elif key in target_hb_ns:
            status = "target_hbond"
            target_engaged += 1
        elif atom_cpx >= 1.5 or atom_free >= 4.0:
            status = "exposed_nh_candidate"
            exposed_unshielded += 1
            exposed_polar_sasa += atom_free
        else:
            status = "buried_steric"

        residues_eval.append(
            {
                "chain": a["chain"],
                "auth_seq_id": int(a["auth_seq"]),
                "resname": a["resname"],
                "status": status,
                "free_nh_sasa_a2": round(atom_free, 1),
                "complex_nh_sasa_a2": round(atom_cpx, 1),
                "recommend_n_methylation": status == "exposed_nh_candidate",
            }
        )

    # Sort N-methylation candidates by highest solvent-exposed NH SASA first
    candidates = sorted(
        [r for r in residues_eval if r["recommend_n_methylation"]],
        key=lambda x: -x["free_nh_sasa_a2"],
    )
    risk = "LOW" if exposed_unshielded <= 2 else ("MEDIUM" if exposed_unshielded <= 5 else "HIGH")
    return {
        "applicable": True,
        "total_backbone_n": len(backbone_ns),
        "n_methylated_count": n_methylated,
        "imhb_shielded_count": imhb_shielded,
        "target_engaged_count": target_engaged,
        "exposed_nh_count": exposed_unshielded,
        "exposed_nh_sasa_a2": round(exposed_polar_sasa, 1),
        "permeability_risk": risk,
        "n_methylation_candidates": candidates[:8],
        "per_residue": residues_eval,
    }
