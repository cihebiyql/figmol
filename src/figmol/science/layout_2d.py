"""2D interaction diagram layout engines: RDKit CoordGen ligand 2D layout & crossing-minimized PPI/peptide ribbon."""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor

from figmol.science.ccd_chemistry import format_2d_atom_label
from figmol.science.nucleic_chemistry import RESIDUE_PHYS_CLASS, format_res_label


def _build_ligand_2d_layout(
    partner_atoms: list[dict[str, Any]],
    mol: Chem.Mol | None,
    contacts: Sequence[Any],
    sasa_rec: dict[tuple[str, int, str], dict[str, float]],
    numbering: str,
) -> dict[str, Any]:
    """Compute ACS-proportional RDKit 2D coordinates with IUPAC formula labels, aromatic rings & ΔSASA-ranked pills."""
    if mol is None or mol.GetNumAtoms() < 3:
        return _build_ppi_ribbon_2d_layout(contacts, sasa_rec, numbering, is_cyclic=False)

    mol2d = Chem.Mol(mol)
    rdDepictor.SetPreferCoordGen(True)
    try:
        rdDepictor.Compute2DCoords(mol2d)
        conf2d = mol2d.GetConformer()
        raw_pts = np.array(
            [[conf2d.GetAtomPosition(i).x, conf2d.GetAtomPosition(i).y] for i in range(mol2d.GetNumAtoms())],
            dtype=float,
        )
    except Exception:
        # Deterministic PCA 3D->2D fallback for unusual macrocycles / organometallics
        coords3d = np.array(
            [
                [mol.GetConformer().GetAtomPosition(i).x, mol.GetConformer().GetAtomPosition(i).y, mol.GetConformer().GetAtomPosition(i).z]
                for i in range(mol.GetNumAtoms())
            ],
            dtype=float,
        )
        centered = coords3d - coords3d.mean(axis=0)
        _, _, vh = np.linalg.svd(centered, full_matrices=False)
        raw_pts = centered @ vh[:2].T

    min_xy = raw_pts.min(axis=0)
    max_xy = raw_pts.max(axis=0)
    span = np.maximum(max_xy - min_xy, 1e-3)
    # Single isotropic scale in normalized square coordinates [0..1]x[0..1] (renderers enforce min(w,h)!)
    scale = 0.44 / float(max(span[0], span[1]))
    center = 0.5 * (min_xy + max_xy)
    norm_pts = (raw_pts - center) * scale + np.array([0.50, 0.50])

    # Map strictly by atom_name (NEVER positional index!) so metal-containing ligands (HEM, Fe-S, Pt drugs) NEVER crash!
    partner_by_name = {a["atom_name"]: a for a in partner_atoms}
    atom_name_to_xy: dict[str, list[float]] = {}
    nodes: list[dict[str, Any]] = []
    mol_atom_names: list[str] = []
    for idx in range(mol2d.GetNumAtoms()):
        at = mol2d.GetAtomWithIdx(idx)
        aname = at.GetProp("atom_name") if at.HasProp("atom_name") else f"A{idx}"
        mol_atom_names.append(aname)
        xy = [round(float(norm_pts[idx, 0]), 4), round(float(norm_pts[idx, 1]), 4)]
        atom_name_to_xy[aname] = xy
        a = partner_by_name.get(aname)
        el = a["element"] if a is not None else at.GetSymbol().upper()
        lbl = format_2d_atom_label(a) if a is not None else ("" if el == "C" else el.capitalize())
        nodes.append(
            {
                "index": idx,
                "atom_name": aname,
                "element": el,
                "formula_label": lbl,
                "x": xy[0],
                "y": xy[1],
            }
        )

    # Project any omitted metal atoms (e.g. FE in HEM) onto the 2D centroid of their 3D coordinated ligand atoms
    bonds: list[dict[str, Any]] = []
    for a in partner_atoms:
        if a["atom_name"] in atom_name_to_xy:
            continue
        nbr_xys: list[list[float]] = []
        nbr_node_idxs: list[int] = []
        for idx, nm in enumerate(mol_atom_names):
            pa = partner_by_name.get(nm)
            if pa is not None and float(np.linalg.norm(pa["coord"] - a["coord"])) <= 2.65:
                nbr_xys.append(atom_name_to_xy[nm])
                nbr_node_idxs.append(idx)
        m_xy = np.mean(nbr_xys, axis=0).tolist() if nbr_xys else [0.50, 0.50]
        m_xy_r = [round(float(m_xy[0]), 4), round(float(m_xy[1]), 4)]
        m_idx = len(nodes)
        atom_name_to_xy[a["atom_name"]] = m_xy_r
        nodes.append(
            {
                "index": m_idx,
                "atom_name": a["atom_name"],
                "element": a["element"],
                "formula_label": a["element"].capitalize(),
                "x": m_xy_r[0],
                "y": m_xy_r[1],
            }
        )
        for ni in nbr_node_idxs[:4]:
            bonds.append({"a1": m_idx, "a2": ni, "order": 1.0})

    aromatic_rings_2d: list[list[list[float]]] = []
    for b in mol2d.GetBonds():
        btype = b.GetBondType()
        if btype == Chem.BondType.AROMATIC or b.GetIsAromatic():
            order = 1.5
        elif btype == Chem.BondType.TRIPLE:
            order = 3.0
        elif btype == Chem.BondType.DOUBLE:
            order = 2.0
        else:
            order = 1.0
        bonds.append({"a1": b.GetBeginAtomIdx(), "a2": b.GetEndAtomIdx(), "order": order})

    for ring in Chem.GetSymmSSSR(mol2d):
        ring_list = list(ring)
        if len(ring_list) in (5, 6) and all(mol2d.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring_list):
            rpts = norm_pts[ring_list]
            rc = rpts.mean(axis=0)
            rr = float(np.mean(np.linalg.norm(rpts - rc, axis=1))) * 0.56
            aromatic_rings_2d.append([[round(float(rc[0]), 4), round(float(rc[1]), 4)], [round(rr, 4)]])

    def _resolve_anchor(atom_spec: str) -> list[float]:
        if atom_spec.startswith("RING:"):
            names = [s.strip() for s in atom_spec[5:].split(",") if s.strip()]
            pts = [atom_name_to_xy[nm] for nm in names if nm in atom_name_to_xy]
            if pts:
                arr = np.mean(pts, axis=0)
                return [round(float(arr[0]), 4), round(float(arr[1]), 4)]
        return atom_name_to_xy.get(atom_spec, [0.5, 0.5])

    res_groups: dict[tuple[str, int, str, str], list[Any]] = {}
    for c in contacts:
        if c.kind == "IMHB":
            continue
        res_groups.setdefault((c.receptor_chain, c.receptor_auth_seq, c.receptor_icode, c.receptor_resname), []).append(c)

    priority = {
        "CovalentBridge": 0, "SaltBridge": 0, "Metal": 0, "HBond": 1, "PiStacking": 2,
        "CationPi": 2, "Halogen": 2, "WaterBridge": 3, "CHPi": 4, "SPi": 4, "AmidePi": 4, "Hydrophobic": 5,
    }

    def _group_rank(kv: tuple[tuple[str, int, str, str], list[Any]]) -> tuple[int, float, float]:
        (rch, rseq, ric, _), clist = kv
        best_p = min(priority.get(c.kind, 6) for c in clist)
        sasa_v = sasa_rec.get((rch, rseq, ric), {}).get("buried_sasa_a2", 0.0)
        return (best_p, -sasa_v if best_p >= 5 else 0.0, min(c.distance for c in clist))

    all_ranked = sorted(res_groups.items(), key=_group_rank)
    ranked_groups = all_ranked[:12]
    omitted_count = max(0, len(all_ranked) - len(ranked_groups))

    lig_half_w = float(0.5 * (norm_pts[:, 0].max() - norm_pts[:, 0].min()))
    lig_half_h = float(0.5 * (norm_pts[:, 1].max() - norm_pts[:, 1].min()))
    orbit_rx = float(np.clip(lig_half_w + 0.17, 0.31, 0.40))
    orbit_ry = float(np.clip(lig_half_h + 0.17, 0.31, 0.39))

    pills: list[dict[str, Any]] = []
    for (rch, rseq, ric, rname), clist in ranked_groups:
        primary_c = sorted(clist, key=lambda c: (priority.get(c.kind, 6), c.distance))[0]
        anchor = _resolve_anchor(primary_c.partner_atom)
        vx, vy = anchor[0] - 0.5, anchor[1] - 0.5
        angle = math.atan2(vy, vx) if (abs(vx) + abs(vy)) > 1e-4 else (len(pills) * 2.0 * math.pi / max(len(ranked_groups), 1))
        lbl_seq = primary_c.receptor_auth_seq if numbering == "auth" else primary_c.receptor_label_seq
        pretty = format_res_label(rname, lbl_seq, ric if numbering == "auth" else "")
        sasa_v = sasa_rec.get((rch, rseq, ric), {}).get("buried_sasa_a2", 0.0)
        pills.append(
            {
                "id": f"res_{rch}_{rseq}{ric}",
                "chain": rch,
                "auth_seq": rseq,
                "icode": ric,
                "resname": rname,
                "res_class": RESIDUE_PHYS_CLASS.get(rname.upper(), "other"),
                "buried_sasa_a2": round(float(sasa_v), 1),
                "label": pretty,
                "angle": angle,
                "anchor": anchor,
                "contacts": clist,
                "primary_kind": primary_c.kind,
                "hydrophobic_only": all(c.kind == "Hydrophobic" for c in clist),
            }
        )

    pills.sort(key=lambda p: p["angle"])
    n_p = len(pills)
    if n_p > 1:
        min_gap = max(0.38, (2.0 * math.pi) / max(n_p + 1, 6))
        angles = [p["angle"] for p in pills]
        for _ in range(60):
            for i in range(n_p):
                j = (i + 1) % n_p
                diff = angles[j] - angles[i]
                if j == 0:
                    diff += 2.0 * math.pi
                if diff < min_gap:
                    push = 0.5 * (min_gap - diff)
                    angles[i] -= push
                    angles[j] += push
        for p, ang in zip(pills, angles, strict=True):
            p["angle"] = ang

    pill_out: list[dict[str, Any]] = []
    for p in pills:
        px = float(np.clip(0.50 + orbit_rx * math.cos(p["angle"]), 0.13, 0.87))
        py = float(np.clip(0.50 + orbit_ry * math.sin(p["angle"]), 0.11, 0.89))
        pill_out.append(
            {
                "id": p["id"],
                "chain": p["chain"],
                "auth_seq": p["auth_seq"],
                "icode": p["icode"],
                "resname": p["resname"],
                "res_class": p["res_class"],
                "buried_sasa_a2": p["buried_sasa_a2"],
                "label": p["label"],
                "x": px,
                "y": py,
                "primary_kind": p["primary_kind"],
                "hydrophobic_only": p["hydrophobic_only"],
                "anchor_x": p["anchor"][0],
                "anchor_y": p["anchor"][1],
                "_contacts": p["contacts"],
            }
        )

    # Post-clamp 2D AABB repulsion so residue pills near top/bottom borders NEVER overlap each other!
    pw_half, ph_half = 0.095, 0.044
    for _ in range(32):
        moved = False
        for i in range(len(pill_out)):
            for j in range(i + 1, len(pill_out)):
                a, b = pill_out[i], pill_out[j]
                dx = b["x"] - a["x"]
                dy = b["y"] - a["y"]
                ox = (pw_half * 2.0) - abs(dx)
                oy = (ph_half * 2.0) - abs(dy)
                if ox > 0 and oy > 0:
                    moved = True
                    if oy <= ox:
                        sy = 1.0 if dy >= 0 else -1.0
                        a["y"] = float(np.clip(a["y"] - sy * oy * 0.52, 0.09, 0.91))
                        b["y"] = float(np.clip(b["y"] + sy * oy * 0.52, 0.09, 0.91))
                    else:
                        sx = 1.0 if dx >= 0 else -1.0
                        a["x"] = float(np.clip(a["x"] - sx * ox * 0.52, 0.12, 0.88))
                        b["x"] = float(np.clip(b["x"] + sx * ox * 0.52, 0.12, 0.88))
        if not moved:
            break

    edges_out: list[dict[str, Any]] = []
    for po in pill_out:
        po["x"] = round(float(po["x"]), 4)
        po["y"] = round(float(po["y"]), 4)
        clist = po.pop("_contacts")
        seen_kinds: set[str] = set()
        for c in sorted(clist, key=lambda x: (priority.get(x.kind, 6), x.distance)):
            if c.kind in seen_kinds and c.kind == "Hydrophobic":
                continue
            seen_kinds.add(c.kind)
            anc = _resolve_anchor(c.partner_atom)
            edge_d: dict[str, Any] = {
                "contact_id": c.id,
                "kind": c.kind,
                "distance": round(c.distance, 2),
                "x1": anc[0],
                "y1": anc[1],
                "x2": po["x"],
                "y2": po["y"],
                "partner_atom": c.partner_atom,
                "receptor_atom": c.receptor_atom,
                "evidence_level": c.evidence_level,
            }
            if c.kind == "WaterBridge" and c.via_water:
                edge_d["d1"] = c.via_water.get("d1")
                edge_d["d2"] = c.via_water.get("d2")
            edges_out.append(edge_d)
            if len(seen_kinds) >= 2:
                break

    return {
        "mode": "ligand_2d",
        "atoms": nodes,
        "bonds": bonds,
        "aromatic_rings": aromatic_rings_2d,
        "residue_pills": pill_out,
        "edges": edges_out,
        "omitted_residue_count": omitted_count,
    }


def _build_ppi_ribbon_2d_layout(
    contacts: Sequence[Any],
    sasa_rec: dict[tuple[str, int, str], dict[str, float]],
    numbering: str,
    is_cyclic: bool = False,
) -> dict[str, Any]:
    """Dual-column ranked interface interaction diagram for PPI, VHH, and cyclic/linear peptide complexes."""
    priority = {
        "CovalentBridge": 0, "SaltBridge": 1, "Metal": 1, "HBond": 2,
        "PiStacking": 3, "CationPi": 3, "Halogen": 3, "WaterBridge": 4,
        "CHPi": 4, "SPi": 4, "AmidePi": 4, "IMHB": 4, "Hydrophobic": 5,
    }
    inter_contacts = [c for c in contacts if c.kind not in ("IMHB", "CovalentBridge")]
    imhb_contacts = [c for c in contacts if c.kind == "IMHB"]
    cov_contacts = [c for c in contacts if c.kind == "CovalentBridge"]

    p_scores: dict[tuple[str, int, str, str, int], float] = {}
    r_scores: dict[tuple[str, int, str, str, int], float] = {}
    for c in inter_contacts:
        w = 3.5 if c.kind in ("SaltBridge", "Metal", "HBond") else (
            2.2 if c.kind in ("PiStacking", "CationPi", "WaterBridge", "Halogen") else 1.0
        )
        pk = (c.partner_chain, c.partner_auth_seq, c.partner_icode, c.partner_resname, c.partner_label_seq)
        rk = (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode, c.receptor_resname, c.receptor_label_seq)
        p_scores[pk] = p_scores.get(pk, 0.0) + w
        r_scores[rk] = r_scores.get(rk, 0.0) + w

    top_p = sorted(p_scores.items(), key=lambda kv: (-kv[1], kv[0][1]))[:10]
    top_r = sorted(r_scores.items(), key=lambda kv: (-kv[1], kv[0][1]))[:10]
    left_keys = sorted([k for k, _ in top_p], key=lambda k: (k[1], k[2]))
    left_pos = {k: (i + 1) / (len(left_keys) + 1) for i, k in enumerate(left_keys)}

    right_key_set = {k for k, _ in top_r}
    bary: dict[tuple[str, int, str, str, int], float] = {}
    for rk in right_key_set:
        ys = [
            left_pos[(c.partner_chain, c.partner_auth_seq, c.partner_icode, c.partner_resname, c.partner_label_seq)]
            for c in inter_contacts
            if (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode, c.receptor_resname, c.receptor_label_seq) == rk
            and (c.partner_chain, c.partner_auth_seq, c.partner_icode, c.partner_resname, c.partner_label_seq) in left_pos
        ]
        bary[rk] = float(np.mean(ys)) if ys else 0.5
    right_keys = sorted(right_key_set, key=lambda k: (bary[k], k[1], k[2]))
    right_pos = {k: (i + 1) / (len(right_keys) + 1) for i, k in enumerate(right_keys)}

    def _fmt(k: tuple[str, int, str, str, int]) -> str:
        _, aseq, ic, rname, lseq = k
        s = aseq if numbering == "auth" else lseq
        return format_res_label(rname, s, ic if numbering == "auth" else "")

    left_nodes = [
        {
            "id": f"p_{k[0]}_{k[1]}{k[2]}",
            "chain": k[0],
            "auth_seq": k[1],
            "icode": k[2],
            "resname": k[3],
            "res_class": RESIDUE_PHYS_CLASS.get(k[3].upper(), "other"),
            "label": _fmt(k),
            "score": round(p_scores[k], 1),
            "x": 0.22,
            "y": round(0.11 + 0.78 * left_pos[k], 4),
        }
        for k in left_keys
    ]
    right_nodes = [
        {
            "id": f"r_{k[0]}_{k[1]}{k[2]}",
            "chain": k[0],
            "auth_seq": k[1],
            "icode": k[2],
            "resname": k[3],
            "res_class": RESIDUE_PHYS_CLASS.get(k[3].upper(), "other"),
            "buried_sasa_a2": round(float(sasa_rec.get((k[0], k[1], k[2]), {}).get("buried_sasa_a2", 0.0)), 1),
            "label": _fmt(k),
            "score": round(r_scores[k], 1),
            "x": 0.78,
            "y": round(0.11 + 0.78 * right_pos[k], 4),
        }
        for k in right_keys
    ]
    left_xy = {(n["chain"], n["auth_seq"], n["icode"]): (n["x"], n["y"]) for n in left_nodes}
    right_xy = {(n["chain"], n["auth_seq"], n["icode"]): (n["x"], n["y"]) for n in right_nodes}

    edges: list[dict[str, Any]] = []
    seen_pair: set[tuple[str, int, str, str, int, str, str]] = set()
    for c in sorted(inter_contacts, key=lambda x: (priority.get(x.kind, 6), x.distance)):
        pk2 = (c.partner_chain, c.partner_auth_seq, c.partner_icode)
        rk2 = (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode)
        if pk2 not in left_xy or rk2 not in right_xy:
            continue
        dedup = (c.partner_chain, c.partner_auth_seq, c.partner_icode, c.receptor_chain, c.receptor_auth_seq, c.receptor_icode, c.kind)
        if dedup in seen_pair:
            continue
        seen_pair.add(dedup)
        x1, y1 = left_xy[pk2]
        x2, y2 = right_xy[rk2]
        ed: dict[str, Any] = {
            "contact_id": c.id,
            "kind": c.kind,
            "distance": round(c.distance, 2),
            "x1": x1,
            "y1": y1,
            "x2": x2,
            "y2": y2,
            "partner_atom": c.partner_atom,
            "receptor_atom": c.receptor_atom,
            "evidence_level": c.evidence_level,
        }
        if c.kind == "WaterBridge" and c.via_water:
            ed["d1"] = c.via_water.get("d1")
            ed["d2"] = c.via_water.get("d2")
        edges.append(ed)

    imhb_arcs = []
    for c in imhb_contacts[:8]:
        p1 = (c.partner_chain, c.partner_auth_seq, c.partner_icode)
        p2 = (c.receptor_chain, c.receptor_auth_seq, c.receptor_icode)
        if p1 in left_xy and p2 in left_xy:
            imhb_arcs.append(
                {"contact_id": c.id, "y1": left_xy[p1][1], "y2": left_xy[p2][1], "distance": round(c.distance, 2)}
            )

    return {
        "mode": "ppi_ribbon_2d",
        "is_cyclic": is_cyclic,
        "left_nodes": left_nodes,
        "right_nodes": right_nodes,
        "edges": edges[:22],
        "imhb_arcs": imhb_arcs,
        "covalent_bridges": [c.to_dict(numbering) for c in cov_contacts[:6]],
    }
