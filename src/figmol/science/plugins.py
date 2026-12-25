"""Optional green-light plugin adapters for Pocket Detection (fpocket/P2Rank MIT + geometric fallback) and ΔΔG Scanning (ThermoMPNN MIT / Pythia Apache)."""

from __future__ import annotations

import importlib.util
import shutil
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from figmol.science.developability import KD_1
from figmol.science.interactions import InteractionReport
from figmol.science.structure import AA_3_TO_1, HYDROPHOBICITY_KD, CanonicalComplex, select_primary_atoms


def plugin_status() -> dict[str, dict[str, Any]]:
    """Probe optional green-light external structural plugins (current release executes built-in engines; external CLIs are detection-only)."""
    return {
        "fpocket": {
            "installed": shutil.which("fpocket") is not None,
            "invoked": False,
            "license": "MIT (v4+; verify local version)",
            "active_engine": "builtin_geometric_cavity",
        },
        "p2rank": {
            "installed": shutil.which("prank") is not None,
            "invoked": False,
            "license": "MIT",
            "active_engine": "builtin_geometric_cavity",
        },
        "thermompnn": {
            "installed": importlib.util.find_spec("thermompnn") is not None,
            "invoked": False,
            "license": "MIT",
            "active_engine": "interface_packing_disruption_index",
        },
        "pythia": {
            "installed": importlib.util.find_spec("pythia") is not None,
            "invoked": False,
            "license": "Apache-2.0",
            "active_engine": "interface_packing_disruption_index",
        },
    }


def detect_pockets(
    cpx: CanonicalComplex,
    receptor_chain: str | None = None,
    max_pockets: int = 5,
) -> dict[str, Any]:
    """Detect candidate druggable pockets + AutoDock/Boltz docking box coordinates (fpocket/P2Rank optional + built-in geometric cleft detector)."""
    st = cpx._gemmi_structure
    if st is None or len(st) == 0:
        raise ValueError("Missing loaded Gemmi structure.")

    rec_id = receptor_chain or cpx.default_receptor_chain
    if not rec_id:
        poly_ch = next((c.auth_asym_id for c in cpx.chains if c.polymer_length > 0), None)
        rec_id = poly_ch
    if not rec_id:
        return {"receptor_chain": None, "method": "none", "pockets": []}

    model = st[0]
    gemmi_ch = next((ch for ch in model if ch.name == rec_id), None)
    if gemmi_ch is None:
        return {"receptor_chain": rec_id, "method": "none", "pockets": []}

    atom_pts: list[list[float]] = []
    res_meta: list[tuple[int, str, float]] = []
    for r in gemmi_ch.get_polymer():
        kd = HYDROPHOBICITY_KD.get(r.name, 0.0)
        for a in select_primary_atoms(r):
            atom_pts.append([a.pos.x, a.pos.y, a.pos.z])
            res_meta.append((int(r.seqid.num), r.name, kd))

    if len(atom_pts) < 12:
        return {"receptor_chain": rec_id, "method": "builtin_geometric_cavity", "pockets": []}

    pts = np.array(atom_pts, dtype=float)
    tree = cKDTree(pts)

    # Sample coarse 2.5 Å 3D grid inside bounding box to identify concave buried solvent clefts
    mn = pts.min(axis=0) - 2.0
    mx = pts.max(axis=0) + 2.0
    step = 2.6
    xs = np.arange(mn[0], mx[0], step)
    ys = np.arange(mn[1], mx[1], step)
    zs = np.arange(mn[2], mx[2], step)
    # Cap grid density for huge assemblies so detection stays <200 ms
    while len(xs) * len(ys) * len(zs) > 45000:
        step *= 1.2
        xs = np.arange(mn[0], mx[0], step)
        ys = np.arange(mn[1], mx[1], step)
        zs = np.arange(mn[2], mx[2], step)

    grid = np.stack(np.meshgrid(xs, ys, zs, indexing="ij"), axis=-1).reshape(-1, 3)
    dists, _ = tree.query(grid, k=1)
    # Candidate pocket grid points: free of protein clash (>=2.4 Å) yet tightly enclosed (<=4.8 Å)
    shell = grid[(dists >= 2.4) & (dists <= 4.8)]
    if len(shell) == 0:
        return {"receptor_chain": rec_id, "method": "builtin_geometric_cavity", "pockets": []}

    # Burial count: points surrounded by >=14 heavy protein atoms within 7.5 Å are true concave pockets
    nbrs = tree.query_ball_point(shell, r=7.5)
    buried_mask = np.array([len(n) >= 14 for n in nbrs], dtype=bool)
    cavity_pts = shell[buried_mask]
    cavity_nbrs = [n for n, keep in zip(nbrs, buried_mask, strict=True) if keep]
    if len(cavity_pts) == 0:
        return {"receptor_chain": rec_id, "method": "builtin_geometric_cavity", "pockets": []}

    # Connected-component clustering of cavity grid points (radius = step * 1.8)
    c_tree = cKDTree(cavity_pts)
    adj = c_tree.query_ball_point(cavity_pts, r=step * 1.8)
    visited = [False] * len(cavity_pts)
    clusters: list[list[int]] = []
    for i in range(len(cavity_pts)):
        if visited[i]:
            continue
        comp: list[int] = []
        stack = [i]
        visited[i] = True
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj[cur]:
                if not visited[nb]:
                    visited[nb] = True
                    stack.append(nb)
        if len(comp) >= 4:
            clusters.append(comp)

    pockets: list[dict[str, Any]] = []
    voxel_vol = step**3
    for comp in clusters:
        cpts = cavity_pts[comp]
        center = cpts.mean(axis=0)
        span = np.maximum(cpts.max(axis=0) - cpts.min(axis=0) + 6.0, 12.0)
        lining_set: dict[int, tuple[str, float]] = {}
        for idx in comp:
            for atom_i in cavity_nbrs[idx]:
                snum, rname, kd = res_meta[atom_i]
                lining_set[snum] = (rname, kd)
        vol = round(float(len(comp) * voxel_vol), 1)
        mean_kd = float(np.mean([v[1] for v in lining_set.values()])) if lining_set else 0.0
        # Druggability heuristic in [0, 1]: favors 200-1200 Å³ enclosed apolar-balanced clefts
        vol_score = min(1.0, vol / 450.0) if vol <= 1400 else max(0.3, 1.0 - (vol - 1400) / 3000.0)
        apol_score = max(0.0, min(1.0, (mean_kd + 2.5) / 5.0))
        drug_score = round(min(0.99, 0.55 * vol_score + 0.45 * apol_score), 3)
        pockets.append(
            {
                "volume_a3": vol,
                "druggability_score": drug_score,
                "mean_hydrophobicity_kd": round(mean_kd, 2),
                "center": [round(float(x), 2) for x in center],
                "docking_box_size": [round(float(x), 1) for x in span],
                "lining_residues": [f"{rec_id}:{rn}{sn}" for sn, (rn, _) in sorted(lining_set.items())[:18]],
            }
        )

    pockets.sort(key=lambda p: (-p["druggability_score"], -p["volume_a3"]))
    for rank, p in enumerate(pockets[:max_pockets], start=1):
        p["pocket_id"] = f"P{rank}"

    return {
        "receptor_chain": rec_id,
        "method": "builtin_geometric_cavity",
        "optional_plugins": plugin_status(),
        "pockets": pockets[:max_pockets],
    }


def scan_interface_ddg_proxy(
    cpx: CanonicalComplex,
    report: InteractionReport,
    max_positions: int = 12,
) -> dict[str, Any]:
    """Fast local non-negative interface packing disruption index (dimensionless heuristic, NOT neural kcal/mol ΔΔG)."""
    aas = list("ACDEFGHIKLMNPQRSTVWY")
    rows: list[dict[str, Any]] = []
    targets = report.interface_partner_residues[:max_positions] or report.interface_receptor_residues[:max_positions]
    for res in targets:
        wt_3 = res["resname"]
        wt_1 = AA_3_TO_1.get(wt_3.upper(), "")
        wt_kd = HYDROPHOBICITY_KD.get(wt_3, 0.0)
        buried = float(res.get("buried_sasa_a2") or 20.0)
        scores: dict[str, float] = {}
        for aa in aas:
            if wt_1 == aa:
                scores[aa] = 0.0
                continue
            mut_kd = KD_1.get(aa, 0.0)
            disruption = (abs(mut_kd - wt_kd) * 0.35 + (1.4 if aa == "P" else 0.0)) * min(2.0, buried / 40.0)
            scores[aa] = round(disruption, 2)
        rows.append(
            {
                "chain": res["chain"],
                "auth_seq_id": res["auth_seq_id"],
                "resname": wt_3,
                "wt_aa1": wt_1,
                "buried_sasa_a2": buried,
                "packing_disruption_index": scores,
            }
        )
    return {
        "method": "interface_packing_disruption_index",
        "units": "dimensionless_nonnegative_heuristic",
        "note": "Deterministic packing-disruption index (not true ΔΔG energy in kcal/mol); install ThermoMPNN (MIT) or Pythia (Apache-2.0) for signed neural ΔΔG.",
        "alphabet": aas,
        "positions": rows,
    }
