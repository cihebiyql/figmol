"""StructLint & StructFixer: zero-GPL macromolecular hygiene linter (SARIF v2.1.0 + JSON) and deterministic fixer.

Executes built-in Gemmi (MPL-2.0) + RDKit (BSD-3) + SciPy (BSD-3) checks; also probes availability of optional
green-light packages (PoseBusters MIT, PDBFixer MIT, PDB2PQR >=3.0.0 BSD-3, Reduce/Probe Apache-2.0, Hydride BSD-3)
as detection-only metadata in this release.
"""

from __future__ import annotations

import importlib.util
import math
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from figmol.science.ccd_chemistry import build_rdkit_mol_with_ccd
from figmol.science.structure import (
    METALS,
    SOLVENT_AND_BUFFERS,
    STANDARD_AA,
    VDW_RADII,
    CanonicalComplex,
    StructureStore,
    select_primary_atoms,
)

_METAL_VDW: dict[str, float] = {
    "ZN": 1.39, "MG": 1.30, "CA": 1.40, "FE": 1.32, "MN": 1.35, "CU": 1.40, "NI": 1.35, "CO": 1.35,
}
for _m in METALS:
    _METAL_VDW.setdefault(_m, 1.40)

# Expected heavy atom counts for canonical 20 L-amino acids (excluding terminal OXT)
EXPECTED_HEAVY_ATOMS: dict[str, set[str]] = {
    "ALA": {"N", "CA", "C", "O", "CB"},
    "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"},
    "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"},
    "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"},
    "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"},
    "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"},
    "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"},
    "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"},
    "SER": {"N", "CA", "C", "O", "CB", "OG"},
    "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"},
    "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}


@dataclass
class LintDiagnostic:
    rule_id: str
    level: str  # error | warning | note
    category: str
    message: str
    chain: str = ""
    auth_seq: int | None = None
    resname: str = ""
    coord: list[float] | None = None
    extra: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "rule_id": self.rule_id,
            "level": self.level,
            "category": self.category,
            "message": self.message,
            "chain": self.chain,
            "auth_seq": self.auth_seq,
            "resname": self.resname,
            "coord": self.coord,
            "extra": self.extra,
        }


def detect_available_lint_backends() -> dict[str, Any]:
    """Probe installed green-light structural hygiene tools (optional tools are detection-only in current release)."""
    return {
        "gemmi": True,
        "rdkit": True,
        "posebusters": importlib.util.find_spec("posebusters") is not None,
        "pdbfixer": importlib.util.find_spec("pdbfixer") is not None,
        "pdb2pqr": importlib.util.find_spec("pdb2pqr") is not None,
        "hydride": importlib.util.find_spec("hydride") is not None,
        "reduce_cli": shutil.which("reduce") is not None,
        "probe_cli": shutil.which("probe") is not None,
        "active_engines": ["gemmi", "rdkit", "scipy"],
        "optional_invoked": False,
    }


def _dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    norm_b1 = np.linalg.norm(b1)
    if norm_b1 < 1e-6:
        return 0.0
    b1 = b1 / norm_b1
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1, v), w))
    return math.degrees(math.atan2(y, x))


def _classify_ramachandran(resname: str, phi: float, psi: float) -> str:
    """Richardson-inspired Ramachandran zone classifier (favored | allowed | outlier)."""
    if resname == "GLY":
        # Glycine is symmetric and much more permissive
        if (-180 <= phi <= -35 and (-90 <= psi <= 180 or -180 <= psi <= -135)) or (
            35 <= phi <= 180 and (-180 <= psi <= 90 or 135 <= psi <= 180)
        ):
            return "favored"
        if abs(phi) < 25 and abs(psi) < 25:
            return "outlier"
        return "allowed"
    if resname == "PRO":
        if -100 <= phi <= -35 and ((-60 <= psi <= 10) or (105 <= psi <= 180) or (-180 <= psi <= -160)):
            return "favored"
        if -115 <= phi <= -20 and (-80 <= psi <= 40 or 85 <= psi <= 180 or -180 <= psi <= -140):
            return "allowed"
        return "outlier"
    # General L-amino acid favored basins: alpha-helix, beta-sheet/PPII, left-handed alpha
    in_alpha = -105 <= phi <= -35 and -68 <= psi <= -5
    in_beta = -175 <= phi <= -45 and (90 <= psi <= 180 or -180 <= psi <= -145)
    in_lalpha = 35 <= phi <= 85 and 5 <= psi <= 65
    if in_alpha or in_beta or in_lalpha:
        return "favored"
    in_allowed_left = -180 <= phi <= -25 and (-95 <= psi <= 180 or -180 <= psi <= -120)
    in_allowed_right = 20 <= phi <= 115 and (-30 <= psi <= 90)
    if in_allowed_left or in_allowed_right:
        return "allowed"
    return "outlier"


def lint_structure(
    cpx: CanonicalComplex,
    clash_overlap_threshold: float = 0.40,
    max_diagnostics: int = 200,
) -> dict[str, Any]:
    """Run full StructLint checkup on a CanonicalComplex and return structured JSON + SARIF v2.1.0."""
    st = cpx._gemmi_structure
    if st is None or len(st) == 0:
        raise ValueError("CanonicalComplex has no loaded Gemmi structure.")

    model = st[0]
    diags: list[LintDiagnostic] = []
    stats: dict[str, Any] = {
        "total_heavy_atoms": 0,
        "altloc_residues": 0,
        "missing_heavy_atoms": 0,
        "backbone_breaks": 0,
        "cis_non_pro": 0,
        "chirality_inversions": len(cpx.chirality_warnings),
        "rama_evaluated": 0,
        "rama_favored": 0,
        "rama_allowed": 0,
        "rama_outliers": 0,
        "steric_clashes": 0,
        "clashscore": 0.0,
        "ligand_issues": 0,
        "low_plddt_residues": 0,
    }

    # 1. Chirality warnings from T0 normalization
    for cw in cpx.chirality_warnings:
        parts = cw.split(":", 1)
        ch_id = parts[0] if len(parts) > 1 else ""
        diags.append(
            LintDiagnostic(
                rule_id="SL001",
                level="error",
                category="chirality",
                message=cw,
                chain=ch_id,
            )
        )

    # Collect heavy atoms for clash detection & walk polymer chains for backbone/dihedral/missing-atom audits
    atom_coords: list[list[float]] = []
    atom_radii: list[float] = []
    atom_meta: list[tuple[str, int, str, str, str, str, int]] = []  # (chain, seq, icode, resname, atom_name, element, poly_index)

    for ch in model:
        poly = list(ch.get_polymer())
        poly_index_map = {(r.seqid.num, r.seqid.icode.strip(), r.name): idx for idx, r in enumerate(poly)}

        # Polymer dihedral + break + missing atom + pLDDT checks
        for idx, r in enumerate(poly):
            atoms_all = list(r)
            altlocs = {a.altloc for a in atoms_all if a.altloc not in ("\x00", "", " ")}
            if len(altlocs) > 1:
                stats["altloc_residues"] += 1
                ca = next((a for a in atoms_all if a.name == "CA"), atoms_all[0])
                diags.append(
                    LintDiagnostic(
                        rule_id="SL002",
                        level="note",
                        category="altloc",
                        message=f"{ch.name}:{r.name}{r.seqid.num} contains multiple conformers ({','.join(sorted(altlocs))}).",
                        chain=ch.name,
                        auth_seq=int(r.seqid.num),
                        resname=r.name,
                        coord=[round(ca.pos.x, 3), round(ca.pos.y, 3), round(ca.pos.z, 3)],
                    )
                )

            prim = select_primary_atoms(r)
            by_name = {a.name: a for a in prim}

            # Missing canonical heavy atoms
            expected = EXPECTED_HEAVY_ATOMS.get(r.name)
            if expected is not None:
                missing = sorted(expected - set(by_name.keys()))
                if missing:
                    stats["missing_heavy_atoms"] += len(missing)
                    ref_a = by_name.get("CA") or (prim[0] if prim else None)
                    diags.append(
                        LintDiagnostic(
                            rule_id="SL003",
                            level="warning",
                            category="missing_atoms",
                            message=f"{ch.name}:{r.name}{r.seqid.num} missing {len(missing)} heavy atom(s): {', '.join(missing[:6])}.",
                            chain=ch.name,
                            auth_seq=int(r.seqid.num),
                            resname=r.name,
                            coord=[round(ref_a.pos.x, 3), round(ref_a.pos.y, 3), round(ref_a.pos.z, 3)] if ref_a else None,
                            extra={"missing_atoms": missing},
                        )
                    )

            # Low pLDDT check for AI-predicted models
            if cpx.plddt_detected and prim:
                scale = 1.0 if cpx.plddt_scale_100 else 100.0
                plddt_val = float(np.mean([a.b_iso for a in prim])) * scale
                if plddt_val < 50.0:
                    stats["low_plddt_residues"] += 1

            # Backbone connectivity (C(i-1) - N(i)) & cis-omega check
            if idx > 0:
                prev_r = poly[idx - 1]
                prev_atoms = {a.name: a for a in select_primary_atoms(prev_r)}
                c_prev = prev_atoms.get("C")
                ca_prev = prev_atoms.get("CA")
                n_cur = by_name.get("N")
                ca_cur = by_name.get("CA")
                if c_prev and n_cur:
                    d_cn = float(c_prev.pos.dist(n_cur.pos))
                    if d_cn > 1.85 or d_cn < 1.05:
                        stats["backbone_breaks"] += 1
                        diags.append(
                            LintDiagnostic(
                                rule_id="SL004",
                                level="error",
                                category="backbone_break",
                                message=f"Abnormal peptide C–N distance ({d_cn:.2f} Å) between {ch.name}:{prev_r.name}{prev_r.seqid.num} and {r.name}{r.seqid.num}.",
                                chain=ch.name,
                                auth_seq=int(r.seqid.num),
                                resname=r.name,
                                coord=[round(n_cur.pos.x, 3), round(n_cur.pos.y, 3), round(n_cur.pos.z, 3)],
                                extra={"distance_a": round(d_cn, 3)},
                            )
                        )
                    elif ca_prev and ca_cur and r.name != "PRO" and r.name in STANDARD_AA:
                        omega = _dihedral_deg(
                            np.array([ca_prev.pos.x, ca_prev.pos.y, ca_prev.pos.z]),
                            np.array([c_prev.pos.x, c_prev.pos.y, c_prev.pos.z]),
                            np.array([n_cur.pos.x, n_cur.pos.y, n_cur.pos.z]),
                            np.array([ca_cur.pos.x, ca_cur.pos.y, ca_cur.pos.z]),
                        )
                        if abs(omega) < 30.0:
                            stats["cis_non_pro"] += 1
                            diags.append(
                                LintDiagnostic(
                                    rule_id="SL005",
                                    level="warning",
                                    category="cis_non_pro",
                                    message=f"Cis non-Pro peptide bond (ω={omega:.1f}°) at {ch.name}:{r.name}{r.seqid.num}.",
                                    chain=ch.name,
                                    auth_seq=int(r.seqid.num),
                                    resname=r.name,
                                    coord=[round(ca_cur.pos.x, 3), round(ca_cur.pos.y, 3), round(ca_cur.pos.z, 3)],
                                    extra={"omega_deg": round(omega, 1)},
                                )
                            )

            # Ramachandran φ/ψ check (requires continuous prev C and next N)
            if 0 < idx < len(poly) - 1 and r.name in STANDARD_AA:
                prev_atoms = {a.name: a for a in select_primary_atoms(poly[idx - 1])}
                next_atoms = {a.name: a for a in select_primary_atoms(poly[idx + 1])}
                c_prev = prev_atoms.get("C")
                n_cur = by_name.get("N")
                ca_cur = by_name.get("CA")
                c_cur = by_name.get("C")
                n_next = next_atoms.get("N")
                if (
                    c_prev
                    and n_cur
                    and ca_cur
                    and c_cur
                    and n_next
                    and c_prev.pos.dist(n_cur.pos) <= 1.85
                    and c_cur.pos.dist(n_next.pos) <= 1.85
                ):
                        phi = _dihedral_deg(
                            np.array([c_prev.pos.x, c_prev.pos.y, c_prev.pos.z]),
                            np.array([n_cur.pos.x, n_cur.pos.y, n_cur.pos.z]),
                            np.array([ca_cur.pos.x, ca_cur.pos.y, ca_cur.pos.z]),
                            np.array([c_cur.pos.x, c_cur.pos.y, c_cur.pos.z]),
                        )
                        psi = _dihedral_deg(
                            np.array([n_cur.pos.x, n_cur.pos.y, n_cur.pos.z]),
                            np.array([ca_cur.pos.x, ca_cur.pos.y, ca_cur.pos.z]),
                            np.array([c_cur.pos.x, c_cur.pos.y, c_cur.pos.z]),
                            np.array([n_next.pos.x, n_next.pos.y, n_next.pos.z]),
                        )
                        zone = _classify_ramachandran(r.name, phi, psi)
                        stats["rama_evaluated"] += 1
                        if zone == "favored":
                            stats["rama_favored"] += 1
                        elif zone == "allowed":
                            stats["rama_allowed"] += 1
                        else:
                            stats["rama_outliers"] += 1
                            diags.append(
                                LintDiagnostic(
                                    rule_id="SL006",
                                    level="warning",
                                    category="ramachandran",
                                    message=f"Ramachandran outlier at {ch.name}:{r.name}{r.seqid.num} (φ={phi:.1f}°, ψ={psi:.1f}°).",
                                    chain=ch.name,
                                    auth_seq=int(r.seqid.num),
                                    resname=r.name,
                                    coord=[round(ca_cur.pos.x, 3), round(ca_cur.pos.y, 3), round(ca_cur.pos.z, 3)],
                                    extra={"phi": round(phi, 1), "psi": round(psi, 1)},
                                )
                            )

        # Gather all non-water heavy atoms for fast KD-tree clashscore & audit ligands (PoseBusters-style)
        for r in ch:
            if r.is_water():
                continue
            prim = select_primary_atoms(r)
            ic_r = r.seqid.icode.strip()
            pidx = poly_index_map.get((r.seqid.num, ic_r, r.name), -100)
            for a in prim:
                el = a.element.name.upper()
                atom_coords.append([a.pos.x, a.pos.y, a.pos.z])
                atom_radii.append(_METAL_VDW.get(el, VDW_RADII.get(el, 1.70)))
                atom_meta.append((ch.name, int(r.seqid.num), ic_r, r.name, a.name, el, pidx))

            # PoseBusters-style ligand sanitization & valence check
            if pidx == -100 and r.name not in SOLVENT_AND_BUFFERS and len(prim) >= 5:
                ratoms = [
                    {
                        "atom_name": a.name,
                        "element": a.element.name.upper(),
                        "coord": [a.pos.x, a.pos.y, a.pos.z],
                        "resname": r.name,
                    }
                    for a in prim
                ]
                mol = build_rdkit_mol_with_ccd(ratoms, resname=r.name, embedded_ccd=cpx.embedded_ccd_bonds)
                if mol is None:
                    stats["ligand_issues"] += 1
                    diags.append(
                        LintDiagnostic(
                            rule_id="SL007",
                            level="warning",
                            category="ligand_geometry",
                            message=f"Ligand {ch.name}:{r.name}{r.seqid.num} failed RDKit valence/sanitization audit.",
                            chain=ch.name,
                            auth_seq=int(r.seqid.num),
                            resname=r.name,
                            coord=[round(prim[0].pos.x, 3), round(prim[0].pos.y, 3), round(prim[0].pos.z, 3)],
                        )
                    )
                else:
                    # Check internal covalent bond lengths (PoseBusters bond-length sanity: 0.9–2.35 Å)
                    conf = mol.GetConformer()
                    bad_bonds = 0
                    for b in mol.GetBonds():
                        p1 = conf.GetAtomPosition(b.GetBeginAtomIdx())
                        p2 = conf.GetAtomPosition(b.GetEndAtomIdx())
                        bl = float(p1.Distance(p2))
                        if bl < 0.85 or bl > 2.35:
                            bad_bonds += 1
                    if bad_bonds > 0:
                        stats["ligand_issues"] += bad_bonds
                        diags.append(
                            LintDiagnostic(
                                rule_id="SL008",
                                level="error",
                                category="ligand_geometry",
                                message=f"Ligand {ch.name}:{r.name}{r.seqid.num} has {bad_bonds} strained bond(s) outside [0.85, 2.35] Å.",
                                chain=ch.name,
                                auth_seq=int(r.seqid.num),
                                resname=r.name,
                                coord=[round(prim[0].pos.x, 3), round(prim[0].pos.y, 3), round(prim[0].pos.z, 3)],
                            )
                        )

    # 2. Fast KD-Tree all-heavy-atom steric clashscore (skip intra-residue, adjacent polymer, and annotated covalent bonds)
    stats["total_heavy_atoms"] = len(atom_coords)
    cov_pairs: set[tuple[tuple[str, int, str], tuple[str, int, str]]] = set()
    for cb in cpx.covalent_bonds + cpx.repaired_cyclic_bonds:
        k1 = (cb.chain1, cb.auth_seq1, cb.icode1.strip())
        k2 = (cb.chain2, cb.auth_seq2, cb.icode2.strip())
        cov_pairs.add((k1, k2))
        cov_pairs.add((k2, k1))

    # Chemically incompatible same-polarity atom sets (cannot form an H-bond -> never exempt from clash checks!)
    _POS_DONOR_ONLY = {("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2")}
    _NEG_ACCEPTOR_ONLY = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}

    def _is_plausible_hbond_pair(ri: str, ai: str, eli: str, rj: str, aj: str, elj: str, d_val: float) -> bool:
        if eli not in {"N", "O"} or elj not in {"N", "O"} or d_val < 2.35:
            return False
        # Like-charged donor-only vs donor-only or acceptor-only vs acceptor-only cannot H-bond
        if (ri, ai) in _POS_DONOR_ONLY and (rj, aj) in _POS_DONOR_ONLY:
            return False
        if (ri, ai) in _NEG_ACCEPTOR_ONLY and (rj, aj) in _NEG_ACCEPTOR_ONLY:
            return False
        # Two backbone carbonyl oxygens (O...O) or two backbone amide nitrogens (N...N) cannot H-bond
        return not ((ai == "O" and aj == "O") or (ai == "N" and aj == "N"))

    def _is_valid_metal_coord(eli: str, elj: str, d_val: float) -> bool:
        if (eli in METALS and elj in {"N", "O", "S"}) or (elj in METALS and eli in {"N", "O", "S"}):
            return 1.80 <= d_val <= 2.65
        return False

    if len(atom_coords) >= 2:
        pts = np.array(atom_coords, dtype=float)
        rads = np.array(atom_radii, dtype=float)
        tree = cKDTree(pts)
        pairs = tree.query_pairs(r=3.2, output_type="ndarray")
        clash_list: list[tuple[float, int, int, float]] = []
        for i_idx, j_idx in pairs:
            i, j = int(i_idx), int(j_idx)
            ci, si, ici, ri, ai, eli, pi = atom_meta[i]
            cj, sj, icj, rj, aj, elj, pj = atom_meta[j]
            # Include insertion code (ici == icj) so antibody CDR-H3 H100 vs H100A clashes are NEVER silently dropped!
            if ci == cj and si == sj and ici == icj:
                continue
            if ci == cj and pi >= 0 and pj >= 0 and abs(pi - pj) <= 1:
                continue
            if ((ci, si, ici), (cj, sj, icj)) in cov_pairs:
                continue
            # Disulfide S-S proximity check (already covalent even if unannotated)
            if ai == "SG" and aj == "SG" and ri == "CYS" and rj == "CYS":
                continue
            d = float(np.linalg.norm(pts[i] - pts[j]))
            # Exclude chemically valid inner-sphere metal coordination (metal...N/O/S in 1.80-2.65 A)
            if _is_valid_metal_coord(eli, elj, d):
                continue
            # Polar H-bond / salt-bridge tolerance: only relax for chemically compatible donor/acceptor pairs >= 2.35 A
            eff_thresh = max(clash_overlap_threshold, 0.75) if _is_plausible_hbond_pair(ri, ai, eli, rj, aj, elj, d) else clash_overlap_threshold
            overlap = float(rads[i] + rads[j] - d)
            if overlap >= eff_thresh:
                clash_list.append((overlap, i, j, d))

        clash_list.sort(key=lambda t: -t[0])
        stats["steric_clashes"] = len(clash_list)
        stats["heavy_atom_clash_per_1k"] = round((len(clash_list) / max(1, len(atom_coords))) * 1000.0, 2)
        stats["clashscore"] = stats["heavy_atom_clash_per_1k"]  # Heavy-atom clash/1k (note: without Reduce explicit H)
        stats["clashscore_note"] = "Heavy-atom Bondi vdW clashes per 1,000 heavy atoms (polar H-bonds & metal coordination excluded)"
        stats["ramachandran_note"] = "Coarse Richardson-inspired rectangular zone classifier"
        for ov, i, j, d in clash_list[:35]:
            ci, si, ici, ri, ai, _, _ = atom_meta[i]
            cj, sj, icj, rj, aj, _, _ = atom_meta[j]
            mid = [round(float(0.5 * (pts[i][k] + pts[j][k])), 3) for k in range(3)]
            diags.append(
                LintDiagnostic(
                    rule_id="SL009",
                    level="error" if ov >= 0.75 else "warning",
                    category="clash",
                    message=f"Steric clash {ci}:{ri}{si}{ici}.{ai} ↔ {cj}:{rj}{sj}{icj}.{aj} ({d:.2f} Å, overlap {ov:.2f} Å).",
                    chain=ci,
                    auth_seq=si,
                    resname=ri,
                    coord=mid,
                    extra={"distance_a": round(d, 2), "overlap_a": round(ov, 2), "partner": f"{cj}:{rj}{sj}{icj}.{aj}"},
                )
            )

    # 3. Cyclic ring-closure audit
    for cb in cpx.repaired_cyclic_bonds:
        if cb.distance > 2.35:
            diags.append(
                LintDiagnostic(
                    rule_id="SL010",
                    level="warning",
                    category="cyclic_closure",
                    message=f"Strained cyclic closure {cb.chain1}:{cb.resname1}{cb.auth_seq1}.{cb.atom1}–{cb.resname2}{cb.auth_seq2}.{cb.atom2} ({cb.distance:.2f} Å).",
                    chain=cb.chain1,
                    auth_seq=cb.auth_seq1,
                    resname=cb.resname1,
                    coord=cb.coord1,
                )
            )

    # Compute overall hygiene grade (0..100)
    rama_fav_pct = (
        round(100.0 * stats["rama_favored"] / stats["rama_evaluated"], 1) if stats["rama_evaluated"] > 0 else 100.0
    )
    stats["rama_favored_pct"] = rama_fav_pct
    penalty = (
        min(40.0, stats["clashscore"] * 1.2)
        + stats["chirality_inversions"] * 15.0
        + stats["backbone_breaks"] * 8.0
        + stats["rama_outliers"] * 2.5
        + stats["cis_non_pro"] * 3.0
        + stats["ligand_issues"] * 5.0
        + min(10.0, stats["missing_heavy_atoms"] * 0.5)
    )
    score = round(max(0.0, 100.0 - penalty), 1)
    grade = "A" if score >= 90 else ("B" if score >= 75 else ("C" if score >= 55 else "D"))

    err_cnt = sum(1 for d in diags if d.level == "error")
    warn_cnt = sum(1 for d in diags if d.level == "warning")
    note_cnt = sum(1 for d in diags if d.level == "note")

    sarif = _build_sarif(cpx.source_path.name, diags[:max_diagnostics])
    return {
        "source_name": cpx.source_path.name,
        "score": score,
        "grade": grade,
        "counts": {"error": err_cnt, "warning": warn_cnt, "note": note_cnt, "total": len(diags)},
        "stats": stats,
        "backends": detect_available_lint_backends(),
        "diagnostics": [d.to_dict() for d in diags[:max_diagnostics]],
        "sarif": sarif,
    }


def _build_sarif(artifact_uri: str, diagnostics: list[LintDiagnostic]) -> dict[str, Any]:
    """Emit standard SARIF v2.1.0 report consumable by GitHub Code Scanning / CI / IDEs."""
    results = []
    for d in diagnostics:
        results.append(
            {
                "ruleId": d.rule_id,
                "level": d.level,
                "message": {"text": d.message},
                "locations": [
                    {
                        "physicalLocation": {
                            "artifactLocation": {"uri": artifact_uri},
                        },
                        "logicalLocations": [
                            {
                                "name": f"{d.chain}:{d.resname}{d.auth_seq}" if d.auth_seq is not None else d.chain,
                                "kind": d.category,
                            }
                        ],
                    }
                ],
                "properties": {"coord": d.coord, **d.extra},
            }
        )
    return {
        "$schema": "https://json.schemastore.org/sarif-2.1.0.json",
        "version": "2.1.0",
        "runs": [
            {
                "tool": {
                    "driver": {
                        "name": "FigMOL StructLint",
                        "informationUri": "https://github.com/cihebiyql/figmol",
                    }
                },
                "results": results,
            }
        ],
    }


def fix_structure(
    input_path: str | Path,
    out_path: str | Path,
    strip_waters: bool = False,
    strip_buffers: bool = True,
    strip_altlocs: bool = True,
    repair_cyclic_conn: bool = True,
    store: StructureStore | None = None,
) -> dict[str, Any]:
    """Deterministic zero-GPL StructFixer: cleans altlocs/buffers/waters, repairs cyclic bonds, writes fixed mmCIF + Diff."""
    s_store = store or StructureStore()
    before_cpx = s_store.load(str(input_path))
    before_lint = lint_structure(before_cpx)

    st = gemmi.read_structure(str(before_cpx.served_cif_path))
    while len(st) > 1:
        del st[1]
    model = st[0]
    actions: list[str] = []
    removed_altloc_atoms = 0
    removed_waters = 0
    removed_buffers = 0

    for ch in model:
        to_remove_indices: list[int] = []
        for idx, r in enumerate(ch):
            if strip_waters and r.is_water():
                to_remove_indices.append(idx)
                removed_waters += 1
                continue
            if strip_buffers and (not r.is_water()) and r.name in SOLVENT_AND_BUFFERS:
                to_remove_indices.append(idx)
                removed_buffers += 1
                continue
            if strip_altlocs:
                prim = select_primary_atoms(r, include_h=True)
                keep_ids = {id(a) for a in prim}
                for ai in range(len(r) - 1, -1, -1):
                    if id(r[ai]) not in keep_ids:
                        del r[ai]
                        removed_altloc_atoms += 1
                    else:
                        r[ai].altloc = "\x00"
        for idx in reversed(to_remove_indices):
            del ch[idx]

    if removed_altloc_atoms:
        actions.append(f"Removed {removed_altloc_atoms} secondary altloc atom(s) keeping highest-occupancy conformer")
    if removed_waters:
        actions.append(f"Removed {removed_waters} crystallographic water molecule(s)")
    if removed_buffers:
        actions.append(f"Removed {removed_buffers} crystallization buffer/solvent molecule(s)")
    if repair_cyclic_conn and before_cpx.repaired_cyclic_bonds:
        actions.append(f"Persisted {len(before_cpx.repaired_cyclic_bonds)} repaired cyclic/covalent _struct_conn record(s)")

    out_file = Path(out_path).expanduser().resolve()
    out_file.parent.mkdir(parents=True, exist_ok=True)
    st.setup_entities()
    st.make_mmcif_document().write_file(str(out_file))

    after_cpx = s_store.load(str(out_file))
    after_lint = lint_structure(after_cpx)
    return {
        "input_path": str(before_cpx.source_path),
        "output_path": str(out_file),
        "actions": actions,
        "before": {"score": before_lint["score"], "grade": before_lint["grade"], "counts": before_lint["counts"], "stats": before_lint["stats"]},
        "after": {"score": after_lint["score"], "grade": after_lint["grade"], "counts": after_lint["counts"], "stats": after_lint["stats"]},
        "delta_score": round(after_lint["score"] - before_lint["score"], 1),
    }
