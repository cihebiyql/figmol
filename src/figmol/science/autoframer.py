"""Deterministic AutoFramer camera solver minimizing occlusion & maximizing bond clarity."""

from __future__ import annotations

import math

import numpy as np

from figmol.science.interactions import InteractionReport
from figmol.science.structure import CanonicalComplex
from figmol.spec.models import CameraPose


def _fibonacci_sphere(n: int = 48) -> np.ndarray:
    """Generate n evenly distributed unit vectors on the sphere."""
    idx = np.arange(n, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    x = np.sin(phi) * np.cos(theta)
    y = np.sin(phi) * np.sin(theta)
    z = np.cos(phi)
    return np.stack([x, y, z], axis=1)


def _normalize(v: np.ndarray) -> np.ndarray:
    norm = float(np.linalg.norm(v))
    if norm < 1e-8:
        return np.array([0.0, 1.0, 0.0], dtype=float)
    return v / norm


def _build_up_vector(view_dir: np.ndarray, principal_axis: np.ndarray | None = None) -> np.ndarray:
    """Choose a camera 'up' vector aligning the structure's principal axis horizontally."""
    if principal_axis is not None:
        # Project principal_axis onto camera plane -> make it horizontal (right), so up = cross(view_dir, right)
        proj = principal_axis - np.dot(principal_axis, view_dir) * view_dir
        if np.linalg.norm(proj) > 0.15:
            right = _normalize(proj)
            up = _normalize(np.cross(right, view_dir))
            # Keep consistent global polarity
            if up[1] < 0 and abs(up[1]) > 0.2:
                up = -up
            return up
    world_up = np.array([0.0, 1.0, 0.0], dtype=float)
    if abs(float(np.dot(view_dir, world_up))) > 0.92:
        world_up = np.array([0.0, 0.0, 1.0], dtype=float)
    right = _normalize(np.cross(world_up, view_dir))
    return _normalize(np.cross(view_dir, right))


def compute_optimal_cameras(
    cpx: CanonicalComplex,
    report: InteractionReport,
    receptor_chain: str | None = None,
    partner_chain: str | None = None,
    partner_resname: str | None = None,
    fov_deg: float = 36.0,
    tight_single_col: bool = False,
    receptor_chains: list[str] | None = None,
    partner_chains: list[str] | None = None,
    partner_auth_seq: int | None = None,
    partner_icode: str = "",
) -> tuple[CameraPose, CameraPose]:
    """Compute (inset_camera, overview_camera) deterministically in <20 ms."""
    st = cpx._gemmi_structure
    assert st is not None
    model = st[0]
    rec_chs = list(receptor_chains) if receptor_chains else (
        [receptor_chain] if receptor_chain else (list(cpx.default_receptor_chains) or ([cpx.default_receptor_chain] if cpx.default_receptor_chain else []))
    )
    par_chs = list(partner_chains) if partner_chains else (
        [partner_chain] if partner_chain else (list(cpx.default_partner_chains) or ([cpx.default_partner_chain] if cpx.default_partner_chain else []))
    )
    rec_set = set(rec_chs)
    par_set = set(par_chs)
    par_res = partner_resname if partner_resname is not None else cpx.default_partner_resname
    if partner_auth_seq is None and par_res is not None and par_res == cpx.default_partner_resname:
        partner_auth_seq = cpx.default_partner_auth_seq
        partner_icode = cpx.default_partner_icode

    all_pts: list[list[float]] = []
    rec_ca_pts: list[list[float]] = []
    partner_pts: list[list[float]] = []

    for ch in model:
        poly_set = {(r.seqid.num, r.seqid.icode.strip(), r.name) for r in ch.get_polymer()}
        for r in ch:
            if r.is_water():
                continue
            ic = r.seqid.icode.strip()
            is_poly = (r.seqid.num, ic, r.name) in poly_set
            is_target_par_res = (
                ch.name in par_set
                and (
                    (par_res is None and is_poly)
                    or (
                        par_res is not None
                        and r.name == par_res
                        and (partner_auth_seq is None or (int(r.seqid.num) == int(partner_auth_seq) and ic == partner_icode.strip()))
                    )
                )
            )
            for a in r:
                if a.element.is_hydrogen:
                    continue
                pt = [a.pos.x, a.pos.y, a.pos.z]
                if is_poly or is_target_par_res:
                    all_pts.append(pt)
                if ch.name in rec_set and a.name in ("CA", "P", "C4'"):
                    rec_ca_pts.append(pt)
                if is_target_par_res:
                    partner_pts.append(pt)

    all_arr = np.array(all_pts, dtype=float) if all_pts else np.zeros((1, 3))
    rec_arr = np.array(rec_ca_pts, dtype=float) if rec_ca_pts else all_arr
    par_arr = np.array(partner_pts, dtype=float) if partner_pts else all_arr

    # Focus target = blend of partner/interface center and key non-covalent interaction midpoints
    key_contacts = [c for c in report.contacts if c.kind in ("HBond", "SaltBridge", "PiStacking", "CationPi", "CovalentBridge", "WaterBridge", "Metal")][:14]
    bond_vecs = []
    bond_mids = []
    for c in key_contacts:
        p1 = np.array(c.partner_coord, dtype=float)
        p2 = np.array(c.receptor_coord, dtype=float)
        bond_vecs.append(p2 - p1)
        bond_mids.append(0.5 * (p1 + p2))

    # For large protein/antibody/nucleic partners (>250 atoms), frame squarely on the INTERFACE, never the non-binding core!
    iface_r_pts = [np.array(r["coord"], dtype=float) for r in report.interface_receptor_residues[:16]]
    iface_p_pts = [np.array(r["coord"], dtype=float) for r in report.interface_partner_residues[:16]]
    if tight_single_col and len(par_arr) > 0 and len(par_arr) <= 250:
        polar_pts = [np.array(c.receptor_coord, dtype=float) for c in key_contacts[:8]]
        pocket_cloud = np.vstack([par_arr] + ([np.array(polar_pts)] if polar_pts else []))
        pocket_center = pocket_cloud.mean(axis=0)
    elif len(par_arr) > 250 and (iface_p_pts or iface_r_pts or bond_mids):
        cloud_parts = [np.array(pts) for pts in (iface_p_pts, iface_r_pts, bond_mids) if pts]
        pocket_cloud = np.vstack(cloud_parts)
        pocket_center = pocket_cloud.mean(axis=0)
    else:
        pocket_cloud = np.vstack([par_arr] + ([np.array(iface_r_pts)] if iface_r_pts else []))
        pocket_center = pocket_cloud.mean(axis=0)
        if bond_mids:
            pocket_center = 0.65 * pocket_center + 0.35 * np.mean(bond_mids, axis=0)

    # Principal axis of pocket for pleasant landscape horizontal alignment
    centered_pocket = pocket_cloud - pocket_center
    if len(centered_pocket) >= 3:
        _, _, vh = np.linalg.svd(centered_pocket)
        pocket_major = vh[0]
    else:
        pocket_major = np.array([1.0, 0.0, 0.0])

    # Outward interface normal (from receptor core toward partner; zero weight for buried pockets/monomers!)
    rec_center = rec_arr.mean(axis=0)
    outward_vec = pocket_center - rec_center
    outward_len = float(np.linalg.norm(outward_vec))
    outward_normal = _normalize(outward_vec)
    outward_weight = 2.2 if outward_len >= 3.0 else 0.0

    # Receptor atoms OUTSIDE the immediate pocket (potential foreground occluders)
    rec_dists = np.linalg.norm(rec_arr - pocket_center, axis=1)
    pocket_rad = float(np.percentile(np.linalg.norm(pocket_cloud - pocket_center, axis=1), 92)) + 2.0
    pocket_rad = float(np.clip(pocket_rad, 6.5, 24.0))
    occluders = rec_arr[rec_dists > max(4.5, pocket_rad * 0.55)]

    dirs = _fibonacci_sphere(48)
    best_score = -1e9
    best_dir = outward_normal

    for d_vec in dirs:
        outward_bonus = outward_weight * float(np.dot(d_vec, outward_normal))

        occlusion_penalty = 0.0
        if len(occluders) > 0:
            rel = occluders - pocket_center
            depth = rel @ d_vec
            in_front = depth > 2.5
            if np.any(in_front):
                rel_f = rel[in_front]
                depth_f = depth[in_front]
                lateral = np.linalg.norm(rel_f - np.outer(depth_f, d_vec), axis=1)
                hits_core = np.sum(lateral < pocket_rad * 0.65)
                hits_rim = np.sum((lateral >= pocket_rad * 0.65) & (lateral < pocket_rad * 1.05))
                occlusion_penalty = 1.6 * float(hits_core) + 0.35 * float(hits_rim)

        bond_bonus = 0.0
        if bond_vecs:
            for bv in bond_vecs:
                blen = float(np.linalg.norm(bv))
                if blen > 1e-4:
                    sin_proj = float(np.linalg.norm(np.cross(bv / blen, d_vec)))
                    bond_bonus += sin_proj
            bond_bonus = 2.5 * (bond_bonus / len(bond_vecs))

        major_vis = 1.2 * float(np.linalg.norm(np.cross(pocket_major, d_vec)))

        score = outward_bonus + bond_bonus + major_vis - occlusion_penalty
        if score > best_score:
            best_score = score
            best_dir = d_vec

    half_fov_rad = math.radians(fov_deg * 0.5)
    zoom_mult = 0.92 if tight_single_col else 1.12
    min_dist = 10.5 if tight_single_col else 13.0
    inset_dist = max(min_dist, (pocket_rad * zoom_mult) / math.tan(half_fov_rad))
    inset_pos = pocket_center + best_dir * inset_dist
    inset_up = _build_up_vector(best_dir, pocket_major)

    full_center = all_arr.mean(axis=0)
    full_rad = float(np.percentile(np.linalg.norm(all_arr - full_center, axis=1), 97)) + 1.2
    full_rad = max(full_rad, 11.0)
    overview_dir = _normalize(0.78 * best_dir + 0.22 * outward_normal) if outward_len >= 3.0 else best_dir
    overview_dist = (full_rad * 1.08) / math.tan(half_fov_rad)
    overview_pos = full_center + overview_dir * overview_dist
    overview_up = _build_up_vector(overview_dir, None)

    overview_camera = CameraPose(
        position=[round(float(x), 3) for x in overview_pos],
        target=[round(float(x), 3) for x in full_center],
        up=[round(float(x), 3) for x in overview_up],
        mode="perspective",
        fov=fov_deg,
        auto_framed=True,
    )

    if not par_chs and not key_contacts:
        return overview_camera.model_copy(deep=True), overview_camera

    inset_camera = CameraPose(
        position=[round(float(x), 3) for x in inset_pos],
        target=[round(float(x), 3) for x in pocket_center],
        up=[round(float(x), 3) for x in inset_up],
        mode="perspective",
        fov=fov_deg,
        auto_framed=True,
    )
    return inset_camera, overview_camera
