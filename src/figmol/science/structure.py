"""T0 Structure Normalization, Dual-Numbering, Strict Cyclic Closure Repair, PAE Validation & Caching."""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import gemmi
import httpx
import numpy as np

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "SEC", "PYL",
}

SOLVENT_AND_BUFFERS = {
    "HOH", "WAT", "DOD", "GOL", "EDO", "PEG", "PGE", "PE4", "PG4", "MPD",
    "DMS", "DMSO", "ACT", "ACE", "SO4", "PO4", "CIT", "FMT", "TRS", "MES",
    "EPE", "IMD", "CL", "NA", "K", "BR", "IOD", "NH4", "NO3", "BOG", "LDA",
    "UNX", "UNL", "BCT", "TAR", "MAL", "SUC",
}

GLYCANS = {"NAG", "NDG", "BMA", "MAN", "FUC", "FUL", "GAL", "SIA", "NGA", "GLC", "BGC"}

METALS = {
    "ZN", "MG", "CA", "MN", "FE", "FE2", "CU", "CU1", "CO", "NI", "CD", "HG", "PT", "AU",
}

COFACTORS = {
    "HEM", "HEC", "HEA", "NAD", "NAP", "NDP", "FAD", "FMN", "ATP", "ADP", "AMP", "GTP", "GDP",
    "SAM", "SAH", "PLP", "COA", "ACO", "BTN", "FES", "SF4", "F3S",
}


def select_primary_atoms(res: gemmi.Residue, include_h: bool = False) -> list[gemmi.Atom]:
    """Return one canonical conformer per atom name (filters altloc duplicates by highest occupancy / 'A' tiebreak)."""
    chosen: dict[str, gemmi.Atom] = {}
    for a in res:
        if not include_h and a.element.name == "H":
            continue
        aname = a.name
        alt = a.altloc
        if aname not in chosen:
            chosen[aname] = a
            continue
        prev = chosen[aname]
        # Prefer blank altloc, then higher occupancy, then alphabetically earlier altloc ('A' before 'B')
        prev_blank = prev.altloc in ("\x00", "", " ")
        cur_blank = alt in ("\x00", "", " ")
        if (cur_blank and not prev_blank) or (
            cur_blank == prev_blank
            and (a.occ > prev.occ + 1e-4 or (abs(a.occ - prev.occ) <= 1e-4 and alt < prev.altloc))
        ):
            chosen[aname] = a
    return list(chosen.values())

AA_3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}

# Kyte-Doolittle hydrophobicity and formal residue charge at pH 7.4 (NOT Poisson-Boltzmann ESP)
HYDROPHOBICITY_KD = {
    "ILE": 4.5, "VAL": 4.2, "LEU": 3.8, "PHE": 2.8, "CYS": 2.5, "MET": 1.9, "ALA": 1.8,
    "GLY": -0.4, "THR": -0.7, "SER": -0.8, "TRP": -0.9, "TYR": -1.3, "PRO": -1.6,
    "HIS": -3.2, "GLU": -3.5, "GLN": -3.5, "ASP": -3.5, "ASN": -3.5, "LYS": -3.9, "ARG": -4.5,
}
RESIDUE_CHARGE = {
    "LYS": 1.0, "ARG": 1.0, "HIS": 0.25, "ASP": -1.0, "GLU": -1.0,
}

# Bondi van der Waals radii (Å) for standardized steric overlap clash analysis (>0.4 Å overlap)
VDW_RADII = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "SE": 1.90,
}


@dataclass
class ResidueRecord:
    chain_auth: str
    chain_label: str
    auth_seq_id: int
    icode: str
    label_seq_id: int
    resname: str
    is_polymer: bool
    is_nonstandard: bool
    b_factor_mean: float
    ca_coord: list[float] | None
    centroid: list[float]
    chirality: str = "L"  # L | D | achiral | unknown


@dataclass
class CovalentBondRecord:
    name: str
    bond_type: str  # Disulf | Covale | CyclicClosure
    chain1: str
    resname1: str
    auth_seq1: int
    label_seq1: int
    atom1: str
    coord1: list[float]
    chain2: str
    resname2: str
    auth_seq2: int
    label_seq2: int
    atom2: str
    coord2: list[float]
    distance: float
    repaired: bool = False
    confidence: str = "annotated"  # annotated | high


@dataclass
class ChainSummary:
    auth_asym_id: str
    label_asym_ids: list[str]
    role: str
    polymer_length: int
    nonstandard_residues: list[str]
    ligands: list[dict[str, Any]]
    glycans: list[str]
    metals: list[str]
    water_count: int
    is_cyclic: bool
    cyclic_bonds: list[dict[str, Any]]
    mean_bfactor: float
    sequence: str
    cdr_regions: list[dict[str, Any]] = field(default_factory=list)
    sequence_residues: list[dict[str, Any]] = field(default_factory=list)


@dataclass
class CanonicalComplex:
    """Normalized macromolecular complex with dual numbering, roles, and diagnostics."""

    sha256: str
    source_path: Path
    served_cif_path: Path
    title: str
    source_kind: str  # experimental | predicted
    experimental_method: str
    chains: list[ChainSummary]
    residues: list[ResidueRecord]
    covalent_bonds: list[CovalentBondRecord]
    repaired_cyclic_bonds: list[CovalentBondRecord]
    chirality_warnings: list[str]
    glycosylation_sequons: list[dict[str, Any]]
    default_receptor_chain: str | None
    default_partner_chain: str | None
    default_partner_resname: str | None
    partner_kind: str  # ligand | cyclic_peptide | peptide | protein | none
    plddt_detected: bool
    plddt_scale_100: bool
    confidence_metrics: dict[str, Any] = field(default_factory=dict)
    pae_matrix: list[list[float]] | None = None
    pae_validation: dict[str, Any] = field(default_factory=dict)
    superposition_info: dict[str, Any] | None = None
    embedded_ccd_bonds: dict[str, tuple[list[tuple[str, str, float]], dict[str, int]]] = field(default_factory=dict, repr=False)
    _gemmi_structure: gemmi.Structure | None = field(default=None, repr=False)
    _residue_index: dict[tuple[str, int, str], ResidueRecord] = field(default_factory=dict, repr=False)
    _residue_index_no_icode: dict[tuple[str, int], ResidueRecord] = field(default_factory=dict, repr=False)

    def __post_init__(self) -> None:
        if not self._residue_index and self.residues:
            for r in self.residues:
                ic = r.icode.strip()
                self._residue_index[(r.chain_auth, r.auth_seq_id, ic)] = r
                if (r.chain_auth, r.auth_seq_id) not in self._residue_index_no_icode or ic == "":
                    self._residue_index_no_icode[(r.chain_auth, r.auth_seq_id)] = r

    def to_inspect_dict(self) -> dict[str, Any]:
        return {
            "sha256": self.sha256[:16],
            "source_name": self.source_path.name,
            "source_path": str(self.source_path),
            "title": self.title,
            "source_kind": self.source_kind,
            "experimental_method": self.experimental_method,
            "default_receptor_chain": self.default_receptor_chain,
            "default_partner_chain": self.default_partner_chain,
            "default_partner_resname": self.default_partner_resname,
            "partner_kind": self.partner_kind,
            "plddt_detected": self.plddt_detected,
            "confidence_metrics": self.confidence_metrics,
            "has_pae": self.pae_matrix is not None,
            "pae_validation": self.pae_validation,
            "chains": [
                {
                    "auth_asym_id": c.auth_asym_id,
                    "label_asym_ids": c.label_asym_ids,
                    "role": c.role,
                    "polymer_length": c.polymer_length,
                    "nonstandard_residues": c.nonstandard_residues,
                    "ligands": c.ligands,
                    "glycans": c.glycans,
                    "metals": c.metals,
                    "water_count": c.water_count,
                    "is_cyclic": c.is_cyclic,
                    "cyclic_bonds": c.cyclic_bonds,
                    "mean_bfactor": round(c.mean_bfactor, 2),
                    "cdr_regions": c.cdr_regions,
                    "sequence_residues": c.sequence_residues,
                }
                for c in self.chains
            ],
            "repaired_cyclic_bonds": [
                {
                    "chain1": b.chain1,
                    "res1": f"{b.resname1}{b.auth_seq1}",
                    "atom1": b.atom1,
                    "chain2": b.chain2,
                    "res2": f"{b.resname2}{b.auth_seq2}",
                    "atom2": b.atom2,
                    "distance_angstrom": round(b.distance, 2),
                    "repaired": b.repaired,
                    "confidence": b.confidence,
                }
                for b in self.repaired_cyclic_bonds
            ],
            "chirality_warnings": self.chirality_warnings,
            "glycosylation_sequons": self.glycosylation_sequons,
            "superposition_info": self.superposition_info,
            "numbering_note": "Supports both auth_seq_id (paper numbering) and label_seq_id (AF3/Boltz sequential numbering).",
        }

    def lookup_residue(self, chain: str, auth_seq: int, icode: str = "") -> ResidueRecord | None:
        ic = icode.strip()
        hit = self._residue_index.get((chain, auth_seq, ic))
        if hit is not None:
            return hit
        if ic == "":
            return self._residue_index_no_icode.get((chain, auth_seq))
        return None

    def residue_plddt(self, chain: str, auth_seq: int, icode: str = "") -> float | None:
        if not self.plddt_detected:
            return None
        r = self.lookup_residue(chain, auth_seq, icode=icode)
        if r is None:
            return None
        return r.b_factor_mean * (1.0 if self.plddt_scale_100 else 100.0)


def validate_pae_matrix(pae: list[list[float]] | None) -> dict[str, Any]:
    """Verify PAE matrix integrity: square, finite, non-negative, near-zero diagonal."""
    if pae is None:
        return {"valid": False, "reason": "absent"}
    try:
        mat = np.array(pae, dtype=float)
    except Exception as exc:
        return {"valid": False, "reason": f"non-numeric: {exc}"}
    if mat.ndim != 2 or mat.shape[0] != mat.shape[1] or mat.shape[0] < 2:
        return {"valid": False, "reason": f"expected square matrix, got shape {mat.shape}"}
    if not np.all(np.isfinite(mat)):
        return {"valid": False, "reason": "contains NaN/Inf"}
    if float(np.min(mat)) < -0.01:
        return {"valid": False, "reason": f"negative PAE value {float(np.min(mat)):.2f}"}
    diag = np.diag(mat)
    diag_med = float(np.median(diag))
    diag_max = float(np.max(diag))
    asym_max = float(np.max(np.abs(mat - mat.T)))
    issues: list[str] = []
    if diag_max > 2.5 or diag_med > 1.5:
        issues.append(f"non-zero PAE diagonal (median={diag_med:.2f} Å, max={diag_max:.2f} Å)")
    valid = len(issues) == 0
    return {
        "valid": valid,
        "size": int(mat.shape[0]),
        "min": round(float(np.min(mat)), 2),
        "max": round(float(np.max(mat)), 2),
        "p99": round(float(np.percentile(mat, 99)), 2),
        "diag_median": round(diag_med, 2),
        "diag_max": round(diag_max, 2),
        "max_asymmetry": round(asym_max, 2),
        "issues": issues,
    }


def _check_chirality(res: gemmi.Residue) -> str:
    if res.name == "GLY":
        return "achiral"
    n_atom = res.find_atom("N", "*")
    ca_atom = res.find_atom("CA", "*")
    c_atom = res.find_atom("C", "*")
    cb_atom = res.find_atom("CB", "*")
    if not (n_atom and ca_atom and c_atom and cb_atom):
        return "unknown"
    ca = np.array([ca_atom.pos.x, ca_atom.pos.y, ca_atom.pos.z])
    v1 = np.array([n_atom.pos.x, n_atom.pos.y, n_atom.pos.z]) - ca
    v2 = np.array([c_atom.pos.x, c_atom.pos.y, c_atom.pos.z]) - ca
    v3 = np.array([cb_atom.pos.x, cb_atom.pos.y, cb_atom.pos.z]) - ca
    vol = float(np.dot(np.cross(v1, v2), v3))
    if vol < -0.5:
        return "L"
    if vol > 0.5:
        return "D"
    return "unknown"


def _detect_sidecar_confidence(path: Path) -> tuple[dict[str, Any], list[list[float]] | None]:
    """Look for sibling AF3/Boltz-2 confidence and PAE JSON files."""
    metrics: dict[str, Any] = {}
    pae: list[list[float]] | None = None
    stem = path.stem
    parent = path.parent
    candidates = [
        parent / f"{stem}_confidence.json",
        parent / f"{stem}_confidences.json",
        parent / f"{stem}_summary_confidences.json",
        parent / f"confidence_{stem}.json",
        parent / f"{stem}_pae.json",
        parent / "summary_confidences.json",
    ]
    for cand in candidates:
        if not cand.exists():
            continue
        try:
            data = json.loads(cand.read_text(encoding="utf-8"))
        except Exception:
            continue
        if isinstance(data, dict):
            for k in (
                "iptm", "ptm", "ipsae", "ranking_score", "confidence_score",
                "fraction_disordered", "has_clash", "chain_iptm", "chain_ptm", "model_name",
            ):
                if k in data:
                    metrics[k] = data[k]
            if "pae" in data and isinstance(data["pae"], list):
                pae = data["pae"]
            elif "predicted_aligned_error" in data and isinstance(data["predicted_aligned_error"], list):
                pae = data["predicted_aligned_error"]
    return metrics, pae


def _is_valid_macrocycle_atom_pair(
    r1: gemmi.Residue, a1: gemmi.Atom, idx1: int, r2: gemmi.Residue, a2: gemmi.Atom, idx2: int, n_poly: int
) -> tuple[bool, float, str]:
    """Strictly check chemistry-valid macrocyclization bond pairs (no generic CA/CB false positives)."""
    e1, e2 = a1.element.name.upper(), a2.element.name.upper()
    n1, n2 = a1.name.upper(), a2.name.upper()
    # 1. Disulfide bridge (SG–SG)
    if e1 == "S" and e2 == "S" and n1 == "SG" and n2 == "SG":
        return True, 2.25, "Disulf"
    # 2. Thioether / acetyl-Cys macrocycle (SG–C/CE/CB/CD or N-term N – acetyl CE/CZ on CCS/modified Cys)
    if {e1, e2} == {"S", "C"} and ("SG" in {n1, n2}):
        return True, 1.95, "CyclicClosure"
    # 3. Head-to-tail backbone amide (N-terminal N to C-terminal C)
    if (idx1 == 0 and idx2 == n_poly - 1 and n1 == "N" and n2 == "C") or (
        idx2 == 0 and idx1 == n_poly - 1 and n2 == "N" and n1 == "C"
    ):
        return True, 1.60, "CyclicClosure"
    # 4. N-terminal amide to modified thioether/chloroacetyl linker carbon (e.g. PHE1.N – CCS13.CE)
    if (idx1 == 0 and n1 == "N" and e2 == "C" and r2.name not in STANDARD_AA) or (
        idx2 == 0 and n2 == "N" and e1 == "C" and r1.name not in STANDARD_AA
    ):
        return True, 1.60, "CyclicClosure"
    # 5. Sidechain lactam bridge (Lys/Orn NZ to Asp CG / Glu CD)
    if (n1 == "NZ" and n2 in {"CG", "CD"} and r2.name in {"ASP", "GLU"}) or (
        n2 == "NZ" and n1 in {"CG", "CD"} and r1.name in {"ASP", "GLU"}
    ):
        return True, 1.60, "CyclicClosure"
    return False, 0.0, ""


def _detect_repaired_cyclic_bonds(
    st: gemmi.Structure,
    existing_pairs: set[tuple[str, int, str, str, str, int, str, str]],
    label_map: dict[tuple[str, int, str], int],
) -> list[CovalentBondRecord]:
    """Scan short peptide chains (|i-j| >= 3) for chemistry-specific cyclic closures missing from _struct_conn."""
    repaired: list[CovalentBondRecord] = []
    model = st[0]
    for ch in model:
        poly = list(ch.get_polymer())
        n_poly = len(poly)
        if n_poly < 4 or n_poly > 40:
            continue
        for i in range(n_poly):
            r1 = poly[i]
            ic1 = r1.seqid.icode.strip()
            a1_list = select_primary_atoms(r1)
            for j in range(i + 3, n_poly):
                r2 = poly[j]
                ic2 = r2.seqid.icode.strip()
                a2_list = select_primary_atoms(r2)
                for a1 in a1_list:
                    for a2 in a2_list:
                        ok_pair, thresh, btype = _is_valid_macrocycle_atom_pair(r1, a1, i, r2, a2, j, n_poly)
                        if not ok_pair:
                            continue
                        dist = float(a1.pos.dist(a2.pos))
                        if 0.9 < dist <= thresh:
                            k1 = (ch.name, r1.seqid.num, ic1, a1.name, ch.name, r2.seqid.num, ic2, a2.name)
                            k2 = (ch.name, r2.seqid.num, ic2, a2.name, ch.name, r1.seqid.num, ic1, a1.name)
                            if k1 in existing_pairs or k2 in existing_pairs:
                                continue
                            existing_pairs.add(k1)
                            repaired.append(
                                CovalentBondRecord(
                                    name=f"repaired_{len(repaired)+1}",
                                    bond_type=btype,
                                    chain1=ch.name,
                                    resname1=r1.name,
                                    auth_seq1=r1.seqid.num,
                                    label_seq1=label_map.get((ch.name, r1.seqid.num, ic1), i + 1),
                                    atom1=a1.name,
                                    coord1=[round(a1.pos.x, 3), round(a1.pos.y, 3), round(a1.pos.z, 3)],
                                    chain2=ch.name,
                                    resname2=r2.name,
                                    auth_seq2=r2.seqid.num,
                                    label_seq2=label_map.get((ch.name, r2.seqid.num, ic2), j + 1),
                                    atom2=a2.name,
                                    coord2=[round(a2.pos.x, 3), round(a2.pos.y, 3), round(a2.pos.z, 3)],
                                    distance=dist,
                                    repaired=True,
                                    confidence="high",
                                )
                            )
    return repaired


def _detect_covalent_warheads(
    st: gemmi.Structure,
    existing_pairs: set[tuple[str, int, str, str, str, int, str, str]],
    label_map: dict[tuple[str, int, str], int],
) -> list[CovalentBondRecord]:
    """Detect unannotated covalent ligand-protein warhead adducts (Cys SG-C, Lys NZ-C, Ser/Thr OG-C/P)."""
    warheads: list[CovalentBondRecord] = []
    model = st[0]
    nucleophiles: list[tuple[str, gemmi.Residue, gemmi.Atom]] = []
    lig_atoms: list[tuple[str, gemmi.Residue, gemmi.Atom]] = []
    for ch in model:
        poly_keys = {(r.seqid.num, r.seqid.icode.strip(), r.name) for r in ch.get_polymer()}
        for r in ch:
            if r.is_water():
                continue
            ic = r.seqid.icode.strip()
            if (r.seqid.num, ic, r.name) in poly_keys:
                if r.name in {"CYS", "LYS", "SER", "THR", "TYR"}:
                    for a in select_primary_atoms(r):
                        if (r.name == "CYS" and a.name == "SG") or (r.name == "LYS" and a.name == "NZ") or (
                            r.name in {"SER", "THR"} and a.name in {"OG", "OG1"}
                        ) or (r.name == "TYR" and a.name == "OH"):
                            nucleophiles.append((ch.name, r, a))
            elif r.name not in SOLVENT_AND_BUFFERS and r.name not in METALS:
                for a in select_primary_atoms(r):
                    if a.element.name.upper() in {"C", "P", "B", "S"}:
                        lig_atoms.append((ch.name, r, a))
    if not nucleophiles or not lig_atoms:
        return warheads
    from scipy.spatial import cKDTree

    nuc_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for _, _, a in nucleophiles], dtype=float)
    lig_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for _, _, a in lig_atoms], dtype=float)
    tree = cKDTree(lig_pts)
    hits = tree.query_ball_point(nuc_pts, r=1.98)
    for n_i, l_list in enumerate(hits):
        if not l_list:
            continue
        n_ch, n_r, n_a = nucleophiles[n_i]
        n_ic = n_r.seqid.icode.strip()
        n_el = n_a.element.name.upper()
        for l_i in l_list:
            l_ch, l_r, l_a = lig_atoms[l_i]
            l_ic = l_r.seqid.icode.strip()
            l_el = l_a.element.name.upper()
            d = float(n_a.pos.dist(l_a.pos))
            max_d = 1.95 if (n_el == "S" or l_el in {"S", "P"}) else 1.62
            if not (1.15 <= d <= max_d):
                continue
            k1 = (n_ch, n_r.seqid.num, n_ic, n_a.name, l_ch, l_r.seqid.num, l_ic, l_a.name)
            k2 = (l_ch, l_r.seqid.num, l_ic, l_a.name, n_ch, n_r.seqid.num, n_ic, n_a.name)
            if k1 in existing_pairs or k2 in existing_pairs:
                continue
            existing_pairs.add(k1)
            warheads.append(
                CovalentBondRecord(
                    name=f"warhead_{len(warheads)+1}",
                    bond_type="Covale",
                    chain1=l_ch,
                    resname1=l_r.name,
                    auth_seq1=int(l_r.seqid.num),
                    label_seq1=label_map.get((l_ch, int(l_r.seqid.num), l_ic), int(l_r.seqid.num)),
                    atom1=l_a.name,
                    coord1=[round(l_a.pos.x, 3), round(l_a.pos.y, 3), round(l_a.pos.z, 3)],
                    chain2=n_ch,
                    resname2=n_r.name,
                    auth_seq2=int(n_r.seqid.num),
                    label_seq2=label_map.get((n_ch, int(n_r.seqid.num), n_ic), int(n_r.seqid.num)),
                    atom2=n_a.name,
                    coord2=[round(n_a.pos.x, 3), round(n_a.pos.y, 3), round(n_a.pos.z, 3)],
                    distance=d,
                    repaired=True,
                    confidence="high",
                )
            )
    return warheads


def _inject_repaired_connections(st: gemmi.Structure, repaired: list[CovalentBondRecord]) -> gemmi.Structure:
    """Clone structure and inject repaired covalent links into the internal Mol* display copy only (never mutates user file)."""
    clone = st.clone()
    for idx, b in enumerate(repaired, start=1):
        conn = gemmi.Connection()
        conn.name = f"ps_cov_{idx}"
        conn.type = gemmi.ConnectionType.Disulf if b.bond_type == "Disulf" else gemmi.ConnectionType.Covale
        conn.partner1 = gemmi.AtomAddress(b.chain1, gemmi.SeqId(b.auth_seq1, " "), b.resname1, b.atom1)
        conn.partner2 = gemmi.AtomAddress(b.chain2, gemmi.SeqId(b.auth_seq2, " "), b.resname2, b.atom2)
        conn.reported_distance = b.distance
        clone.connections.append(conn)
    return clone


class StructureStore:
    """Content-addressed T0 structure parser, cache, optional RCSB fetcher (respecting offline mode), and superposition."""

    def __init__(self, cache_dir: Path | None = None, offline: bool | None = None) -> None:
        self.cache_dir = cache_dir or (Path.home() / ".figmol" / "cache")
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.offline = bool(offline) if offline is not None else (os.environ.get("FIGMOL_OFFLINE", "0") == "1")
        self._mem: dict[str, CanonicalComplex] = {}

    def resolve_source(self, path_or_id: str) -> Path:
        raw = path_or_id.strip()
        p = Path(raw)
        if p.exists() and p.is_file():
            return p.resolve()
        # 4-character PDB ID
        if len(raw) == 4 and raw[0].isdigit() and raw.isalnum():
            pdb_id = raw.upper()
            cached = self.cache_dir / f"{pdb_id}.cif"
            if cached.exists():
                return cached.resolve()
            bundled = Path(__file__).resolve().parent.parent / "samples" / f"{pdb_id}.cif"
            if bundled.exists():
                return bundled.resolve()
            if self.offline:
                raise RuntimeError(
                    f"Offline mode is enabled (FIGMOL_OFFLINE=1); refused network download for PDB ID '{pdb_id}'."
                )
            url = f"https://files.rcsb.org/download/{pdb_id}.cif"
            resp = httpx.get(url, timeout=30.0, follow_redirects=True)
            resp.raise_for_status()
            cached.write_bytes(resp.content)
            return cached.resolve()
        # AlphaFold DB prefix AF-<UniProt> (query official EBI prediction API dynamically so v6+ never breaks!)
        if raw.upper().startswith("AF-"):
            uid = raw.upper().split("-")[1]
            cached = self.cache_dir / f"AF-{uid}.cif"
            if cached.exists():
                return cached.resolve()
            if self.offline:
                raise RuntimeError(
                    f"Offline mode is enabled (FIGMOL_OFFLINE=1); refused network download for AlphaFold ID '{raw}'."
                )
            api_resp = httpx.get(f"https://alphafold.ebi.ac.uk/api/prediction/{uid}", timeout=25.0, follow_redirects=True)
            api_resp.raise_for_status()
            entries = api_resp.json()
            if not isinstance(entries, list) or not entries or "cifUrl" not in entries[0]:
                raise FileNotFoundError(f"AlphaFold DB API returned no cifUrl for UniProt ID '{uid}'.")
            cif_resp = httpx.get(entries[0]["cifUrl"], timeout=30.0, follow_redirects=True)
            cif_resp.raise_for_status()
            cached.write_bytes(cif_resp.content)
            return cached.resolve()
        raise FileNotFoundError(f"Structure not found locally and not a recognized PDB/AF ID: {path_or_id}")

    def load(self, path_or_id: str) -> CanonicalComplex:
        path = self.resolve_source(path_or_id)
        data = path.read_bytes()
        sha = hashlib.sha256(data).hexdigest()
        if sha in self._mem:
            return self._mem[sha]

        st = gemmi.read_structure(str(path))
        st.setup_entities()
        model = st[0]

        title = st.info["_struct.title"] if "_struct.title" in st.info else path.stem  # noqa: SIM401
        exptl = st.info["_exptl.method"] if "_exptl.method" in st.info else ""  # noqa: SIM401
        conf_metrics, pae_matrix = _detect_sidecar_confidence(path)
        pae_val = validate_pae_matrix(pae_matrix)

        # Check explicit mmCIF ModelCIF QA metric presence (gemmi find_loop returns empty Column when absent!)
        has_ma_qa = False
        try:
            doc = gemmi.cif.read_file(str(path))
            blk = doc.sole_block()
            col = blk.find_loop("_ma_qa_metric_local.metric_value")
            has_ma_qa = len(col) > 0
        except Exception:
            has_ma_qa = False

        residues: list[ResidueRecord] = []
        label_map: dict[tuple[str, int, str], int] = {}
        chirality_warnings: list[str] = []
        glycosylation_sequons: list[dict[str, Any]] = []
        bfactors_all: list[float] = []

        for ch in model:
            poly = list(ch.get_polymer())
            poly_keys = {(r.seqid.num, r.seqid.icode.strip(), r.name) for r in poly}
            poly_seq_chars: list[tuple[str, int, int, str]] = []
            for p_idx, r in enumerate(poly, start=1):
                lbl = r.label_seq if r.label_seq is not None else p_idx
                label_map[(ch.name, r.seqid.num, r.seqid.icode.strip())] = int(lbl)
                poly_seq_chars.append((AA_3_TO_1.get(r.name, "X"), r.seqid.num, int(lbl), r.name))
            for idx in range(len(poly_seq_chars) - 2):
                a0, seq0, lbl0, _ = poly_seq_chars[idx]
                a1 = poly_seq_chars[idx + 1][0]
                a2 = poly_seq_chars[idx + 2][0]
                if a0 == "N" and a1 != "P" and a2 in {"S", "T"}:
                    glycosylation_sequons.append(
                        {"chain": ch.name, "auth_seq_id": seq0, "label_seq_id": lbl0, "motif": f"N{a1}{a2}"}
                    )

            for r in ch:
                if r.is_water():
                    continue
                ic = r.seqid.icode.strip()
                is_poly = (r.seqid.num, ic, r.name) in poly_keys
                prim_atoms = select_primary_atoms(r)
                coords = [[a.pos.x, a.pos.y, a.pos.z] for a in prim_atoms]
                if not coords:
                    continue
                centroid = np.mean(coords, axis=0).tolist()
                ca = next((a for a in prim_atoms if a.name == "CA"), None)
                ca_coord = [round(ca.pos.x, 3), round(ca.pos.y, 3), round(ca.pos.z, 3)] if ca else None
                bfs = [a.b_iso for a in prim_atoms]
                bf_mean = float(np.mean(bfs)) if bfs else 0.0
                if is_poly:
                    bfactors_all.append(bf_mean)
                lbl_seq = label_map.get((ch.name, r.seqid.num, ic), r.label_seq or r.seqid.num)
                chir = _check_chirality(r) if is_poly else "unknown"
                if is_poly and r.name in STANDARD_AA and chir == "D":
                    chirality_warnings.append(f"{ch.name}:{r.name}{r.seqid.num}{ic} has D-chirality despite standard L-residue name")
                residues.append(
                    ResidueRecord(
                        chain_auth=ch.name,
                        chain_label=r.subchain or ch.name,
                        auth_seq_id=int(r.seqid.num),
                        icode=ic,
                        label_seq_id=int(lbl_seq),
                        resname=r.name,
                        is_polymer=is_poly,
                        is_nonstandard=(is_poly and r.name not in STANDARD_AA),
                        b_factor_mean=bf_mean,
                        ca_coord=ca_coord,
                        centroid=[round(x, 3) for x in centroid],
                        chirality=chir,
                    )
                )

        # Parse existing covalent/disulfide connections
        covalent_bonds: list[CovalentBondRecord] = []
        existing_pairs: set[tuple[str, int, str, str, str, int, str, str]] = set()
        for conn in st.connections:
            if conn.type not in (gemmi.ConnectionType.Covale, gemmi.ConnectionType.Disulf):
                continue
            p1, p2 = conn.partner1, conn.partner2
            try:
                cra1 = model.find_cra(p1)
                cra2 = model.find_cra(p2)
            except Exception:
                continue
            if not (cra1.atom and cra2.atom):
                continue
            dist = float(cra1.atom.pos.dist(cra2.atom.pos))
            ic1 = p1.res_id.seqid.icode.strip()
            ic2 = p2.res_id.seqid.icode.strip()
            k = (p1.chain_name, p1.res_id.seqid.num, ic1, p1.atom_name, p2.chain_name, p2.res_id.seqid.num, ic2, p2.atom_name)
            existing_pairs.add(k)
            is_nonseq_intra = (
                p1.chain_name == p2.chain_name and abs(p1.res_id.seqid.num - p2.res_id.seqid.num) >= 2
            )
            btype = "Disulf" if conn.type == gemmi.ConnectionType.Disulf else ("CyclicClosure" if is_nonseq_intra else "Covale")
            covalent_bonds.append(
                CovalentBondRecord(
                    name=conn.name,
                    bond_type=btype,
                    chain1=p1.chain_name,
                    resname1=p1.res_id.name,
                    auth_seq1=int(p1.res_id.seqid.num),
                    label_seq1=label_map.get((p1.chain_name, int(p1.res_id.seqid.num), ic1), int(p1.res_id.seqid.num)),
                    atom1=p1.atom_name,
                    coord1=[round(cra1.atom.pos.x, 3), round(cra1.atom.pos.y, 3), round(cra1.atom.pos.z, 3)],
                    chain2=p2.chain_name,
                    resname2=p2.res_id.name,
                    auth_seq2=int(p2.res_id.seqid.num),
                    label_seq2=label_map.get((p2.chain_name, int(p2.res_id.seqid.num), ic2), int(p2.res_id.seqid.num)),
                    atom2=p2.atom_name,
                    coord2=[round(cra2.atom.pos.x, 3), round(cra2.atom.pos.y, 3), round(cra2.atom.pos.z, 3)],
                    distance=dist,
                    repaired=False,
                    confidence="annotated",
                )
            )

        repaired_cyclic = _detect_repaired_cyclic_bonds(st, existing_pairs, label_map)
        repaired_warheads = _detect_covalent_warheads(st, existing_pairs, label_map)
        all_covalent = covalent_bonds + repaired_cyclic + repaired_warheads

        # Write normalized/repaired mmCIF strictly to internal cache (original user file is NEVER modified)
        served_cif = self.cache_dir / f"{sha[:16]}_served.cif"
        if repaired_cyclic:
            repaired_st = _inject_repaired_connections(st, repaired_cyclic)
            repaired_st.make_mmcif_document().write_file(str(served_cif))
            st_for_use = repaired_st
        elif path.suffix.lower() not in {".cif", ".mmcif"}:
            st.make_mmcif_document().write_file(str(served_cif))
            st_for_use = st
        else:
            served_cif.write_bytes(data)
            st_for_use = st

        # Build chain summaries (with CDR annotation & compact 1D sequence strip entries)
        from figmol.science.ccd_chemistry import extract_embedded_chem_comp_bonds
        from figmol.science.metrics import compute_ipsae_and_pdockq2, detect_antibody_cdrs

        embedded_ccd = extract_embedded_chem_comp_bonds(path)

        chains: list[ChainSummary] = []
        for ch in model:
            poly = list(ch.get_polymer())
            ligs_raw = list(ch.get_ligands())
            waters = list(ch.get_waters())
            label_ids = sorted({r.subchain for r in ch if r.subchain})
            nonstd = sorted({r.name for r in poly if r.name not in STANDARD_AA})
            glycans = [f"{r.name}{r.seqid.num}" for r in ligs_raw if r.name in GLYCANS]
            metals = [f"{r.name}{r.seqid.num}" for r in ligs_raw if r.name in METALS]
            lig_items = []
            for r in ligs_raw:
                if r.name in GLYCANS or r.name in METALS or r.name in SOLVENT_AND_BUFFERS:
                    continue
                heavy = len(select_primary_atoms(r))
                if heavy >= 5:
                    lig_items.append(
                        {"resname": r.name, "auth_seq_id": int(r.seqid.num), "icode": r.seqid.icode.strip(), "chain": ch.name, "heavy_atoms": heavy}
                    )
            cyclic_for_ch = [
                b for b in all_covalent
                if b.chain1 == ch.name and b.chain2 == ch.name and abs(b.auth_seq1 - b.auth_seq2) >= 2 and len(poly) <= 40
            ]
            is_cyclic = len(cyclic_for_ch) > 0
            seq_str = "".join(AA_3_TO_1.get(r.name, "X") for r in poly)
            poly_auth_seqs = [int(r.seqid.num) for r in poly]
            cdrs = detect_antibody_cdrs(seq_str, poly_auth_seqs)
            if len(poly) == 0:
                role = "ligand_holder"
            elif is_cyclic:
                role = "cyclic_peptide"
            elif len(poly) <= 35:
                role = "peptide"
            elif cdrs or (95 <= len(poly) <= 155 and ("nanobody" in title.lower() or "sybody" in title.lower() or "vhh" in title.lower())):
                role = "antibody_vhh"
            else:
                role = "receptor"
            ch_bfs = [a.b_iso for r in poly for a in select_primary_atoms(r)]
            seq_res_entries = []
            for r in poly:
                pa = select_primary_atoms(r)
                bf = float(np.mean([a.b_iso for a in pa])) if pa else 0.0
                seq_res_entries.append(
                    {
                        "auth_seq_id": int(r.seqid.num),
                        "icode": r.seqid.icode.strip(),
                        "resname": r.name,
                        "aa1": AA_3_TO_1.get(r.name, "X"),
                        "bfactor": round(bf, 1),
                    }
                )
            chains.append(
                ChainSummary(
                    auth_asym_id=ch.name,
                    label_asym_ids=label_ids,
                    role=role,
                    polymer_length=len(poly),
                    nonstandard_residues=nonstd,
                    ligands=lig_items,
                    glycans=glycans,
                    metals=metals,
                    water_count=len(waters),
                    is_cyclic=is_cyclic,
                    cyclic_bonds=[
                        {
                            "res1": f"{b.resname1}{b.auth_seq1}.{b.atom1}",
                            "res2": f"{b.resname2}{b.auth_seq2}.{b.atom2}",
                            "type": b.bond_type,
                            "distance": round(b.distance, 2),
                            "repaired": b.repaired,
                            "confidence": b.confidence,
                        }
                        for b in cyclic_for_ch
                    ],
                    mean_bfactor=float(np.mean(ch_bfs)) if ch_bfs else 0.0,
                    sequence=seq_str,
                    cdr_regions=cdrs,
                    sequence_residues=seq_res_entries,
                )
            )

        # Strict experimental vs predicted classification (never misclassify unannotated crystals by B-factor alone!)
        has_pred_keywords = any(
            k in title.lower() or k in path.name.lower()
            for k in ("alphafold", "boltz", "protenix", "af3", "openfold", "predicted", "_pred")
        )
        explicit_predicted = bool(conf_metrics or pae_matrix is not None or has_ma_qa or has_pred_keywords)
        if explicit_predicted:
            source_kind = "predicted"
            plddt_detected = True
            if not exptl or has_pred_keywords:
                exptl = str(conf_metrics.get("model_name") or "AI structure prediction")
        else:
            source_kind = "experimental"
            plddt_detected = False
            if not exptl:
                exptl = "Experimental / Unannotated"
        plddt_scale_100 = bool(bfactors_all and max(bfactors_all) > 1.5)

        # Auto-select default receptor & partner
        poly_chains = [c for c in chains if c.polymer_length > 0]
        poly_sorted = sorted(poly_chains, key=lambda c: c.polymer_length, reverse=True)
        default_receptor = poly_sorted[0].auth_asym_id if poly_sorted else None
        default_partner_chain: str | None = None
        default_partner_resname: str | None = None
        partner_kind = "none"

        peptides = [c for c in poly_sorted if c.role in ("cyclic_peptide", "peptide")]
        if peptides:
            p_ch = peptides[0]
            default_partner_chain = p_ch.auth_asym_id
            partner_kind = p_ch.role
            if default_receptor == default_partner_chain and len(poly_sorted) > 1:
                default_receptor = poly_sorted[1].auth_asym_id
        else:
            all_ligs = [lig for c in chains for lig in c.ligands]
            if all_ligs:
                best_lig = sorted(all_ligs, key=lambda lig: lig["heavy_atoms"], reverse=True)[0]
                default_partner_chain = best_lig["chain"]
                default_partner_resname = best_lig["resname"]
                partner_kind = "ligand"
            elif len(poly_sorted) >= 2:
                default_partner_chain = poly_sorted[1].auth_asym_id
                partner_kind = "protein"

        cpx = CanonicalComplex(
            sha256=sha,
            source_path=path,
            served_cif_path=served_cif,
            title=title,
            source_kind=source_kind,
            experimental_method=exptl,
            chains=chains,
            residues=residues,
            covalent_bonds=all_covalent,
            repaired_cyclic_bonds=repaired_cyclic,
            chirality_warnings=chirality_warnings,
            glycosylation_sequons=glycosylation_sequons,
            default_receptor_chain=default_receptor,
            default_partner_chain=default_partner_chain,
            default_partner_resname=default_partner_resname,
            partner_kind=partner_kind,
            plddt_detected=plddt_detected,
            plddt_scale_100=plddt_scale_100,
            confidence_metrics=conf_metrics,
            pae_matrix=pae_matrix if pae_val.get("valid") else None,
            pae_validation=pae_val,
            embedded_ccd_bonds=embedded_ccd,
            _gemmi_structure=st_for_use,
        )
        # Auto-compute Dunbrack 2025 ipSAE, LIS, and pDockQ2 directly from valid PAE matrix!
        if cpx.pae_matrix is not None:
            computed = compute_ipsae_and_pdockq2(cpx)
            if computed:
                cpx.confidence_metrics.setdefault("ipsae", computed["ipsae"])
                cpx.confidence_metrics["ipsae_computed"] = computed["ipsae"]
                cpx.confidence_metrics["lis"] = computed["lis"]
                cpx.confidence_metrics["pdockq2"] = computed["pdockq2"]
        self._mem[sha] = cpx
        return cpx

    def superpose_onto_primary(
        self,
        primary: CanonicalComplex,
        mobile_path_or_id: str,
        primary_align_chain: str | None = None,
        mobile_align_chain: str | None = None,
    ) -> dict[str, Any]:
        """Superpose a second complex onto primary via shared receptor chain and compute vdW overlap clashes (>0.4 Å)."""
        mobile = self.load(mobile_path_or_id)
        if primary._gemmi_structure is None or mobile._gemmi_structure is None:
            raise RuntimeError("Missing gemmi structure for superposition.")
        st_ref = primary._gemmi_structure
        st_mob = mobile._gemmi_structure.clone()

        ref_chains = [ch for ch in st_ref[0] if len(ch.get_polymer()) >= 30]
        mob_chains = [ch for ch in st_mob[0] if len(ch.get_polymer()) >= 30]
        best_pair: tuple[gemmi.Chain, gemmi.Chain, float, gemmi.SupResult] | None = None

        for rc in ref_chains:
            if primary_align_chain and rc.name != primary_align_chain:
                continue
            r_poly = rc.get_polymer()
            for mc in mob_chains:
                if mobile_align_chain and mc.name != mobile_align_chain:
                    continue
                m_poly = mc.get_polymer()
                sup = gemmi.calculate_superposition(
                    r_poly, m_poly, r_poly.check_polymer_type(), gemmi.SupSelect.CaP
                )
                if sup.count >= 25:
                    score = sup.count / (sup.rmsd + 0.5)
                    if best_pair is None or score > best_pair[2]:
                        best_pair = (rc, mc, score, sup)

        if best_pair is None:
            raise ValueError("Could not find homologous chains (>=25 C-alpha atoms) to superpose.")

        rc, mc, _, sup = best_pair
        for ch in st_mob[0]:
            for res in ch:
                for atom in res:
                    atom.pos = gemmi.Position(sup.transform.apply(atom.pos))

        out_key = hashlib.sha256(f"{primary.sha256}:{mobile.sha256}:{rc.name}:{mc.name}".encode()).hexdigest()[:16]
        aligned_cif = self.cache_dir / f"aligned_{out_key}.cif"
        st_mob.make_mmcif_document().write_file(str(aligned_cif))

        # Standardized vdW overlap clash criterion: overlap = (vdw_i + vdw_j - d) > 0.4 Å (MolProbity / ChimeraX standard)
        ref_partner_chains = [ch for ch in st_ref[0] if ch.name != rc.name and len(ch.get_polymer()) > 0]
        mob_partner_chains = [ch for ch in st_mob[0] if ch.name != mc.name and len(ch.get_polymer()) > 0]
        clash_points: list[list[float]] = []
        clash_pairs = 0
        clashing_mob_residues: set[tuple[str, int]] = set()
        clashing_ref_residues: set[tuple[str, int]] = set()
        shared_epitope_residues: list[str] = []

        if ref_partner_chains and mob_partner_chains:
            from scipy.spatial import cKDTree

            ref_atoms = [
                (ch.name, r.seqid.num, r.name, a.element.name.upper(), [a.pos.x, a.pos.y, a.pos.z])
                for ch in ref_partner_chains for r in ch.get_polymer() for a in r if a.element.name != "H"
            ]
            mob_atoms = [
                (ch.name, r.seqid.num, r.name, a.element.name.upper(), [a.pos.x, a.pos.y, a.pos.z])
                for ch in mob_partner_chains for r in ch.get_polymer() for a in r if a.element.name != "H"
            ]
            if ref_atoms and mob_atoms:
                pts_ref = np.array([x[4] for x in ref_atoms], dtype=float)
                pts_mob = np.array([x[4] for x in mob_atoms], dtype=float)
                tree = cKDTree(pts_ref)
                # Search up to max possible vdW clash distance (1.98 + 1.98 - 0.4 = 3.56 A)
                hits = tree.query_ball_point(pts_mob, r=3.5)
                for idx_m, ref_idxs in enumerate(hits):
                    if not ref_idxs:
                        continue
                    m_ch, m_seq, _, m_el, m_pt = mob_atoms[idx_m]
                    rm_vdw = VDW_RADII.get(m_el, 1.70)
                    for idx_r in ref_idxs:
                        r_ch, r_seq, _, r_el, r_pt = ref_atoms[idx_r]
                        rr_vdw = VDW_RADII.get(r_el, 1.70)
                        d = float(np.linalg.norm(pts_mob[idx_m] - pts_ref[idx_r]))
                        if (rm_vdw + rr_vdw - d) > 0.40:
                            clash_pairs += 1
                            clashing_mob_residues.add((m_ch, m_seq))
                            clashing_ref_residues.add((r_ch, r_seq))
                            if len(clash_points) < 60:
                                mid = 0.5 * (pts_mob[idx_m] + pts_ref[idx_r])
                                clash_points.append([round(float(x), 3) for x in mid])

            # Compute shared receptor epitope residues (within 4.5 A of BOTH natural partner and candidate binder!)
            rec_pts_meta = [
                (r.seqid.num, r.name, [a.pos.x, a.pos.y, a.pos.z])
                for r in rc.get_polymer() for a in r if a.element.name != "H"
            ]
            if rec_pts_meta and ref_atoms and mob_atoms:
                rec_arr = np.array([x[2] for x in rec_pts_meta], dtype=float)
                t_ref = cKDTree(np.array([x[4] for x in ref_atoms], dtype=float))
                t_mob = cKDTree(np.array([x[4] for x in mob_atoms], dtype=float))
                d_ref, _ = t_ref.query(rec_arr)
                d_mob, _ = t_mob.query(rec_arr)
                ep_ref = {rec_pts_meta[i][0] for i in range(len(rec_pts_meta)) if d_ref[i] <= 4.5}
                ep_mob = {rec_pts_meta[i][0] for i in range(len(rec_pts_meta)) if d_mob[i] <= 4.5}
                shared_ids = sorted(ep_ref & ep_mob)
                res_name_map = {r.seqid.num: r.name for r in rc.get_polymer()}
                shared_epitope_residues = [f"{res_name_map[s].capitalize()}{s}" for s in shared_ids]
                epitope_overlap_pct = round(100.0 * len(shared_ids) / max(1, len(ep_ref)), 1)
            else:
                epitope_overlap_pct = 0.0
        else:
            epitope_overlap_pct = 0.0

        clash_center = np.mean(clash_points, axis=0).tolist() if clash_points else None
        return {
            "aligned_cif_path": str(aligned_cif),
            "reference_name": primary.source_path.stem,
            "mobile_name": mobile.source_path.stem,
            "reference_chain": rc.name,
            "mobile_chain": mc.name,
            "mobile_partner_chain": mob_partner_chains[0].name if mob_partner_chains else None,
            "reference_partner_chain": ref_partner_chains[0].name if ref_partner_chains else None,
            "ca_rmsd": round(float(sup.rmsd), 3),
            "aligned_ca_count": int(sup.count),
            "steric_clash_atom_pairs": clash_pairs,
            "clashing_binder_residues": len(clashing_mob_residues),
            "clashing_partner_residues": len(clashing_ref_residues),
            "epitope_overlap_pct": epitope_overlap_pct,
            "shared_epitope_residues": shared_epitope_residues[:12],
            "clash_criterion": "vdW overlap > 0.40 Å (Bondi radii)",
            "clash_center": [round(float(x), 3) for x in clash_center] if clash_center else None,
            "clash_points": clash_points[:40],
        }
