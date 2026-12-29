"""T0 Structure Normalization, Dual-Numbering, Strict Cyclic Closure Repair, PAE Validation & Caching."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
from collections import OrderedDict
from copy import deepcopy
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import gemmi
import httpx
import numpy as np
from scipy.spatial import cKDTree

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "SEC", "PYL",
}

NUCLEIC_DNA = {"DA", "DT", "DG", "DC", "DI", "DU"}
NUCLEIC_RNA = {"A", "U", "G", "C", "I", "PSU", "M2G", "H2U", "5MU", "7MG", "1MA", "OMG", "OMC"}
NUCLEIC_RESNAMES = NUCLEIC_DNA | NUCLEIC_RNA
NUCLEIC_3_TO_1 = {
    "DA": "A", "DT": "T", "DG": "G", "DC": "C", "DI": "I", "DU": "U",
    "A": "A", "U": "U", "G": "G", "C": "C", "I": "I",
}

SOLVENT_AND_BUFFERS = {
    # Water & common ions / salts
    "HOH", "WAT", "DOD", "CL", "NA", "K", "BR", "IOD", "F", "NH4", "NO3", "SCN",
    "SO4", "PO4", "PI", "POP", "SO3", "SUL", "AZI", "CAC", "ARS", "VO4", "BO3",
    "BCT", "CO3", "CS", "RB", "LI", "TL",
    # Cryoprotectants, PEGs, polyols, solvents
    "GOL", "EDO", "PEG", "PGE", "PE4", "PG4", "1PE", "2PE", "P6G", "P33", "12P",
    "PE5", "PE7", "PE8", "7PE", "P4G", "PG0", "PG5", "PG6", "EPE", "MPD", "MRD",
    "DMS", "DMSO", "ACT", "ACY", "ACE", "NH2", "CIT", "FLC", "FMT", "TRS", "MES",
    "MOPS", "MPO", "NHE", "HEP", "TES", "BTB", "B3P", "BIS", "IMD", "TAR", "TLA",
    "MAL", "MLI", "SIN", "SUC", "TRE", "DIO", "BME", "DTT", "DTU", "TCEP", "HEZ",
    "IPA", "EOH", "MOH", "ACN", "ETF", "UNX", "UNL", "BCN", "C8E", "CXE", "FES_BUF",
    # Detergents commonly added to membrane protein crystals
    "BOG", "LDA", "LMT", "DMU", "OGM", "DDM", "C10", "C12", "HTG", "OCT", "SDS",
    "CHAPS", "CPS", "DAO", "UMQ", "BNG", "NGZ", "SQD",
}

# Membrane lipids (kept accessible in UI, but down-ranked below drug-like ligands & cofactors!)
MEMBRANE_LIPIDS = {"CLR", "PLM", "MYR", "STE", "OLA", "OLC", "PC1", "P1O", "LHG", "CDL", "Y01", "7PH", "POV", "P6L"}

GLYCANS = {
    "NAG", "NDG", "BMA", "MAN", "FUC", "FUL", "GAL", "SIA", "NGA", "GLC", "BGC",
    "BGL", "A2G", "XYS", "RAM", "KDN", "XYP", "GLA",
}

METALS = {
    "ZN", "MG", "CA", "MN", "FE", "FE2", "CU", "CU1", "CO", "NI", "CD", "HG", "PT", "AU",
    "MO", "W", "V", "RU", "PD", "AG", "GA", "SR", "BA", "AL", "PB",
}

COFACTORS = {
    "HEM", "HEC", "HEA", "NAD", "NAP", "NDP", "FAD", "FMN", "ATP", "ADP", "AMP", "GTP", "GDP",
    "ANP", "ACP", "GNP", "GCP", "SAM", "SAH", "PLP", "COA", "ACO", "BTN", "FES", "SF4", "F3S",
}


def _is_buffer_or_solvent(resname: str) -> bool:
    code = resname.strip().upper()
    if code in SOLVENT_AND_BUFFERS:
        return True
    try:
        tr = gemmi.find_tabulated_residue(code)
        if tr.found() and tr.kind in (gemmi.ResidueKind.HOH, gemmi.ResidueKind.BUF):
            return True
    except Exception:
        pass
    return False


def select_primary_atoms(res: gemmi.Residue, include_h: bool = False) -> list[gemmi.Atom]:
    """Return one canonical conformer per atom name (filters altloc duplicates by highest occupancy / 'A' tiebreak)."""
    chosen: dict[str, gemmi.Atom] = {}
    for a in res:
        if not include_h and a.element.is_hydrogen:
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
    **NUCLEIC_3_TO_1,
}

# Kyte-Doolittle hydrophobicity and formal residue charge at pH 7.4 (NOT Poisson-Boltzmann ESP)
HYDROPHOBICITY_KD = {
    "ILE": 4.5, "VAL": 4.2, "LEU": 3.8, "PHE": 2.8, "CYS": 2.5, "MET": 1.9, "ALA": 1.8,
    "GLY": -0.4, "THR": -0.7, "SER": -0.8, "TRP": -0.9, "TYR": -1.3, "PRO": -1.6,
    "HIS": -3.2, "GLU": -3.5, "GLN": -3.5, "ASP": -3.5, "ASN": -3.5, "LYS": -3.9, "ARG": -4.5,
}
RESIDUE_CHARGE = {
    "LYS": 1.0, "ARG": 1.0, "HIS": 0.25, "ASP": -1.0, "GLU": -1.0,
    "DA": -1.0, "DT": -1.0, "DG": -1.0, "DC": -1.0, "A": -1.0, "U": -1.0, "G": -1.0, "C": -1.0,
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
    b_factor_mean: float | None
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
    icode1: str = ""
    icode2: str = ""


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
    mean_bfactor: float | None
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
    partner_kind: str  # ligand | cyclic_peptide | peptide | protein | nucleic | none
    plddt_detected: bool
    plddt_scale_100: bool
    default_receptor_chains: list[str] = field(default_factory=list)
    default_partner_chains: list[str] = field(default_factory=list)
    default_partner_auth_seq: int | None = None
    default_partner_icode: str = ""
    model_count: int = 1
    has_bioassembly: bool = False
    bioassembly_id: str | None = None
    bioassembly_chain_count: int = 0
    active_assembly_mode: str = "asu"  # asu | bioassembly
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
        # Copy the public fields only. Parsed chains, residues and Gemmi objects stay cached.
        return deepcopy({
            "sha256": self.sha256[:16],
            "source_name": self.source_path.name,
            "source_path": str(self.source_path),
            "title": self.title,
            "source_kind": self.source_kind,
            "experimental_method": self.experimental_method,
            "default_receptor_chain": self.default_receptor_chain,
            "default_receptor_chains": self.default_receptor_chains or ([self.default_receptor_chain] if self.default_receptor_chain else []),
            "default_partner_chain": self.default_partner_chain,
            "default_partner_chains": self.default_partner_chains or ([self.default_partner_chain] if self.default_partner_chain else []),
            "default_partner_resname": self.default_partner_resname,
            "default_partner_auth_seq": self.default_partner_auth_seq,
            "partner_kind": self.partner_kind,
            "model_count": self.model_count,
            "has_bioassembly": self.has_bioassembly,
            "bioassembly_id": self.bioassembly_id,
            "bioassembly_chain_count": self.bioassembly_chain_count,
            "active_assembly_mode": self.active_assembly_mode,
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
                    "mean_bfactor": round(c.mean_bfactor, 2) if c.mean_bfactor is not None else None,
                    "cdr_regions": c.cdr_regions,
                    "sequence_residues": c.sequence_residues,
                }
                for c in self.chains
            ],
            "repaired_cyclic_bonds": [
                {
                    "chain1": b.chain1,
                    "res1": f"{b.resname1}{b.auth_seq1}{b.icode1}",
                    "atom1": b.atom1,
                    "chain2": b.chain2,
                    "res2": f"{b.resname2}{b.auth_seq2}{b.icode2}",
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
        })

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
        if r is None or r.b_factor_mean is None:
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
    # Right-handed CORN rule: det([N-CA, C-CA, CB-CA]) > 0 (~+2.4 A^3) for L-amino acids, < 0 (~-2.4 A^3) for D-amino acids.
    if vol > 0.5:
        return "L"
    if vol < -0.5:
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
                "fraction_disordered",
            ):
                if k in data and not isinstance(data[k], bool):
                    try:
                        fv = float(data[k])
                        if np.isfinite(fv):
                            metrics[k] = fv
                    except Exception:
                        pass
            if "has_clash" in data:
                hc = data["has_clash"]
                if isinstance(hc, bool):
                    metrics["has_clash"] = hc
                elif isinstance(hc, (int, float)) and np.isfinite(float(hc)) and float(hc) in (0.0, 1.0):
                    metrics["has_clash"] = bool(int(hc))
            for k in ("chain_iptm", "chain_ptm", "model_name"):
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
                                    icode1=ic1,
                                    label_seq1=label_map.get((ch.name, r1.seqid.num, ic1), i + 1),
                                    atom1=a1.name,
                                    coord1=[round(a1.pos.x, 3), round(a1.pos.y, 3), round(a1.pos.z, 3)],
                                    chain2=ch.name,
                                    resname2=r2.name,
                                    auth_seq2=r2.seqid.num,
                                    icode2=ic2,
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
                    icode1=l_ic,
                    label_seq1=label_map.get((l_ch, int(l_r.seqid.num), l_ic), int(l_r.seqid.num)),
                    atom1=l_a.name,
                    coord1=[round(l_a.pos.x, 3), round(l_a.pos.y, 3), round(l_a.pos.z, 3)],
                    chain2=n_ch,
                    resname2=n_r.name,
                    auth_seq2=int(n_r.seqid.num),
                    icode2=n_ic,
                    label_seq2=label_map.get((n_ch, int(n_r.seqid.num), n_ic), int(n_r.seqid.num)),
                    atom2=n_a.name,
                    coord2=[round(n_a.pos.x, 3), round(n_a.pos.y, 3), round(n_a.pos.z, 3)],
                    distance=d,
                    repaired=True,
                    confidence="high",
                )
            )
    return warheads


def _ensure_blank_chain_entity(st: gemmi.Structure) -> None:
    """Give Mol* a nonempty polymer entity ID without changing the PDB author chain ID."""
    chain = st[0].find_chain("")
    if chain is None or not (polymer := chain.get_polymer()):
        return
    # Gemmi normally derives the entity ID from the chain name. For a blank chain
    # it may omit the entity entirely or retain an unnamed entity from SEQRES.
    entity = st.get_entity_of(polymer)
    entity_id = f"polymer_{polymer.subchain_id()}"
    if entity is None:
        entity = gemmi.Entity(entity_id)
        entity.entity_type = gemmi.EntityType.Polymer
        entity.polymer_type = polymer.check_polymer_type()
        entity.subchains = [polymer.subchain_id()]
        st.entities.append(entity)
    elif not entity.name:
        entity.name = entity_id


def _inject_repaired_connections(st: gemmi.Structure, repaired: list[CovalentBondRecord]) -> gemmi.Structure:
    """Clone structure and inject repaired covalent links into the internal Mol* display copy only (never mutates user file)."""
    clone = st.clone()
    for idx, b in enumerate(repaired, start=1):
        conn = gemmi.Connection()
        conn.name = f"ps_cov_{idx}"
        conn.type = gemmi.ConnectionType.Disulf if b.bond_type == "Disulf" else gemmi.ConnectionType.Covale
        conn.partner1 = gemmi.AtomAddress(b.chain1, gemmi.SeqId(b.auth_seq1, b.icode1 or " "), b.resname1, b.atom1)
        conn.partner2 = gemmi.AtomAddress(b.chain2, gemmi.SeqId(b.auth_seq2, b.icode2 or " "), b.resname2, b.atom2)
        conn.reported_distance = b.distance
        clone.connections.append(conn)
    return clone


def _mark_missing_b(st: gemmi.Structure, doc: gemmi.cif.Document, data: bytes) -> bool:
    """Keep raw B-field presence through chain merging, altloc selection and assembly copies.

    Gemmi fills absent B values with 20 (or 0 for padded PDB blanks). Only for
    incomplete inputs, parse a mask with the same reader so atom IDs, order and
    repeated serials across models need no assumptions. Leave the original B's intact.
    """
    if st.input_format == gemmi.CoorFormat.Mmcif:
        col = doc[0].find_values("_atom_site.B_iso_or_equiv")
        if not col:
            for cra in st[0].all():
                cra.atom.flag = "?"
            return True
        missing = [i for i, value in enumerate(col) if not math.isfinite(gemmi.cif.as_number(value))]
        if not missing:
            return False
        for i in missing:
            col[i] = "nan"
        mask = gemmi.make_structure_from_block(doc[0])
    elif st.input_format == gemmi.CoorFormat.Pdb:
        lines = (gzip.decompress(data) if data.startswith(b"\x1f\x8b") else data).splitlines()
        changed = False
        for i, line in enumerate(lines):
            if line.startswith((b"ATOM  ", b"HETATM")) and line[60:66].strip() in (b"", b"?", b"."):
                lines[i] = line[:60].ljust(60) + b"   nan" + line[66:]
                changed = True
        if not changed:
            return False
        mask = gemmi.read_pdb_string(b"\n".join(lines))
    else:
        return False
    mask.merge_chain_parts()
    for original, marked in zip(st[0].all(), mask[0].all(), strict=True):
        if not math.isfinite(marked.atom.b_iso):
            original.atom.flag = "?"
    return True


def _write_display_cif(st: gemmi.Structure, path: Path) -> None:
    doc = st.make_mmcif_document()
    col = doc.sole_block().find_values("_atom_site.B_iso_or_equiv")
    for i, cra in enumerate(st[0].all()):
        if cra.atom.flag == "?":
            col[i] = "?"
    doc.write_file(str(path))


def _uses_100_scale(residues: list[ResidueRecord]) -> bool:
    return any(r.is_polymer and r.b_factor_mean is not None and r.b_factor_mean > 1.5 for r in residues)


@dataclass
class _GeomCacheEntry:
    """Path-independent parsed geometry cached by `(sha256, assembly_mode, name_hint)`.

    Sidecar confidence metrics, PAE matrices, and path-derived metadata are intentionally excluded
    so two identical-byte structures at different paths never bleed confidence sidecars and in-place
    edits to sibling `*_confidence.json` files take effect immediately on the next `load()`.
    """

    base_complex: CanonicalComplex
    raw_struct_title: str | None
    raw_exptl: str
    has_ma_qa: bool
    observed_complex: CanonicalComplex | None = None


class StructureStore:
    """Content-addressed T0 structure parser, cache, optional RCSB fetcher (respecting offline mode), and superposition."""

    def __init__(self, cache_dir: Path | None = None, offline: bool | None = None) -> None:
        self.cache_dir = cache_dir or (Path.home() / ".figmol" / "cache")
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.offline = bool(offline) if offline is not None else (os.environ.get("FIGMOL_OFFLINE", "0") == "1")
        self._mem: OrderedDict[str, _GeomCacheEntry] = OrderedDict()
        self._max_mem = 8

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
        # AlphaFold DB prefix AF-<UniProt> (strict regex + official EBI host verification prevents path traversal / SSRF!)
        if raw.upper().startswith("AF-"):
            import re
            from urllib.parse import urlparse

            parts = raw.upper().split("-")
            uid = parts[1] if len(parts) >= 2 else ""
            if not re.fullmatch(r"[A-Z0-9]{4,16}", uid):
                raise ValueError(f"Invalid AlphaFold UniProt ID format: '{raw}'. Expected AF-<UniProtAccession>.")
            cached = (self.cache_dir / f"AF-{uid}.cif").resolve()
            if cached.parent != self.cache_dir.resolve():
                raise ValueError(f"Refused cache path escape for AlphaFold ID '{raw}'.")
            if cached.exists():
                return cached
            if self.offline:
                raise RuntimeError(
                    f"Offline mode is enabled (FIGMOL_OFFLINE=1); refused network download for AlphaFold ID '{raw}'."
                )
            api_resp = httpx.get(f"https://alphafold.ebi.ac.uk/api/prediction/{uid}", timeout=25.0, follow_redirects=True)
            api_resp.raise_for_status()
            entries = api_resp.json()
            if not isinstance(entries, list) or not entries or "cifUrl" not in entries[0]:
                raise FileNotFoundError(f"AlphaFold DB API returned no cifUrl for UniProt ID '{uid}'.")
            cif_url = str(entries[0]["cifUrl"])
            parsed_url = urlparse(cif_url)
            if parsed_url.scheme != "https" or parsed_url.hostname not in {"alphafold.ebi.ac.uk", "www.alphafold.ebi.ac.uk"}:
                raise ValueError(f"Refused untrusted AlphaFold download host: {cif_url}")
            cif_resp = httpx.get(cif_url, timeout=30.0, follow_redirects=False)
            cif_resp.raise_for_status()
            cached.write_bytes(cif_resp.content)
            return cached
        raise FileNotFoundError(f"Structure not found locally and not a recognized PDB/AF ID: {path_or_id}")

    def _attach_path_sidecar_metadata(self, entry: _GeomCacheEntry, path: Path) -> CanonicalComplex:
        """Bind path-specific title, classification, and freshly read sidecar confidence/PAE onto cached geometry."""
        from figmol.science.metrics import compute_ipsae_and_pdockq2

        title = entry.raw_struct_title if entry.raw_struct_title is not None else path.stem
        conf_metrics, pae_matrix = _detect_sidecar_confidence(path)
        pae_val = validate_pae_matrix(pae_matrix)

        # Strict experimental vs predicted classification (never misclassify unannotated crystals by B-factor alone!)
        has_pred_keywords = any(
            k in title.lower() or k in path.name.lower()
            for k in ("alphafold", "boltz", "protenix", "af3", "openfold", "predicted", "_pred")
        )
        explicit_predicted = bool(conf_metrics or pae_matrix is not None or entry.has_ma_qa or has_pred_keywords)
        exptl = entry.raw_exptl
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

        cpx = replace(
            entry.observed_complex if explicit_predicted and entry.observed_complex else entry.base_complex,
            source_path=path,
            default_receptor_chains=list(entry.base_complex.default_receptor_chains),
            default_partner_chains=list(entry.base_complex.default_partner_chains),
            title=title,
            source_kind=source_kind,
            experimental_method=exptl,
            plddt_detected=plddt_detected,
            confidence_metrics=dict(conf_metrics),
            pae_matrix=pae_matrix if pae_val.get("valid") else None,
            pae_validation=pae_val,
        )
        # Auto-compute Dunbrack 2025 ipSAE, LIS, and pDockQ2 directly from valid PAE matrix!
        if cpx.pae_matrix is not None:
            computed = compute_ipsae_and_pdockq2(cpx)
            if computed:
                cpx.confidence_metrics.setdefault("ipsae", computed["ipsae"])
                cpx.confidence_metrics["ipsae_computed"] = computed["ipsae"]
                cpx.confidence_metrics["lis"] = computed["lis"]
                if "pdockq2" in computed:
                    cpx.confidence_metrics["pdockq2"] = computed["pdockq2"]
        return cpx

    def load(self, path_or_id: str, assembly_mode: str = "asu") -> CanonicalComplex:
        mode_norm = "bioassembly" if str(assembly_mode).strip().lower() in ("bioassembly", "bio", "assembly", "1") else "asu"
        path = self.resolve_source(path_or_id)
        data = path.read_bytes()
        sha = hashlib.sha256(data).hexdigest()
        name_hint = any(k in path.stem.lower() for k in ("nanobody", "sybody", "vhh"))
        cache_key = f"{sha}:{mode_norm}:{int(name_hint)}"
        if cache_key in self._mem:
            self._mem.move_to_end(cache_key)
            return self._attach_path_sidecar_metadata(self._mem[cache_key], path)

        doc = gemmi.cif.Document()
        st = gemmi.read_structure(str(path), save_doc=doc)
        if st.input_format == gemmi.CoorFormat.Pdb:
            # Gemmi derives the PDB block name from the filename. The served CIF is shared by SHA.
            st.name = sha[:16]
        if len(st) == 0:
            raise ValueError(f"Structure '{path.name}' contains zero atomic models.")
        has_ma_qa = bool(len(doc) and len(doc[0].find_loop("_ma_qa_metric_local.metric_value")))
        missing_b = _mark_missing_b(st, doc, data)
        model_count = len(st)
        # Trim multi-model NMR ensembles to Model 1 for deterministic display & 20x lower RAM/serve size
        while len(st) > 1:
            del st[1]
        st.setup_entities()
        if st.input_format == gemmi.CoorFormat.Pdb:
            _ensure_blank_chain_entity(st)

        # Inspect crystallographic Biological Assembly 1 metadata before optional expansion
        has_bioassembly = False
        bioassembly_id: str | None = None
        bioassembly_chain_count = 0
        chosen_asm: gemmi.Assembly | None = None
        asu_poly_chains = [ch for ch in st[0] if len(ch.get_polymer()) > 0]
        if st.assemblies:
            chosen_asm = next((a for a in st.assemblies if a.name == "1"), st.assemblies[0])
            bioassembly_id = str(chosen_asm.name or "1")
            poly_subchains = {
                ch.name: {r.subchain for r in ch.get_polymer() if r.subchain}
                for ch in asu_poly_chains
            }
            max_ops = 1
            est_chains = 0
            for g in chosen_asm.generators:
                n_ops = max(1, len(g.operators))
                max_ops = max(max_ops, n_ops)
                if g.chains:
                    matched = [c for c in asu_poly_chains if c.name in g.chains]
                elif g.subchains:
                    g_sub = set(g.subchains)
                    matched = [c for c in asu_poly_chains if (poly_subchains.get(c.name) or set()) & g_sub]
                else:
                    matched = asu_poly_chains
                est_chains += len(matched) * n_ops
            bioassembly_chain_count = est_chains
            asu_heavy = sum(
                1 for ch in st[0] for r in ch if not r.is_water() for a in r if not a.element.is_hydrogen
            )
            # Only offer BioAssembly toggle when it genuinely differs from ASU and stays within interactive atom budget
            if (max_ops > 1 or (est_chains > 0 and est_chains != len(asu_poly_chains))) and (asu_heavy * max_ops <= 60_000):
                has_bioassembly = True

        active_assembly_mode = "asu"
        if mode_norm == "bioassembly":
            if chosen_asm is None or not has_bioassembly:
                active_assembly_mode = "asu"
            else:
                expanded_model = gemmi.make_assembly(chosen_asm, st[0], gemmi.HowToNameCopiedChain.AddNumber)
                exp_heavy = sum(
                    1 for ch in expanded_model for r in ch if not r.is_water() for a in r if not a.element.is_hydrogen
                )
                if exp_heavy > 60_000:
                    raise ValueError(
                        f"BioAssembly {bioassembly_id} exceeds interactive 60,000-atom cap ({exp_heavy:,} heavy atoms)."
                    )
                st[0] = expanded_model
                st.connections.clear()
                st.assign_label_seq_id()
                st.setup_entities()
                st.assign_subchains()
                active_assembly_mode = "bioassembly"

        model = st[0]

        raw_struct_title: str | None = st.info["_struct.title"] if "_struct.title" in st.info else None  # noqa: SIM401
        title = raw_struct_title if raw_struct_title is not None else path.stem
        raw_exptl = st.info["_exptl.method"] if "_exptl.method" in st.info else ""  # noqa: SIM401

        residues: list[ResidueRecord] = []
        observed_residues: list[ResidueRecord] = []
        label_map: dict[tuple[str, int, str], int] = {}
        chirality_warnings: list[str] = []
        glycosylation_sequons: list[dict[str, Any]] = []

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
                if ca is None and r.name in NUCLEIC_RESNAMES:
                    ca = next((a for a in prim_atoms if a.name == "P"), None) or next((a for a in prim_atoms if a.name == "C4'"), None)
                ca_coord = [round(ca.pos.x, 3), round(ca.pos.y, 3), round(ca.pos.z, 3)] if ca else None
                bfs = [a.b_iso for a in prim_atoms]
                bf_mean = float(np.mean(bfs)) if bfs else 0.0
                lbl_seq = label_map.get((ch.name, r.seqid.num, ic), r.label_seq or r.seqid.num)
                chir = _check_chirality(r) if (is_poly and r.name not in NUCLEIC_RESNAMES) else "unknown"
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
                        is_nonstandard=(is_poly and r.name not in STANDARD_AA and r.name not in NUCLEIC_RESNAMES),
                        b_factor_mean=bf_mean,
                        ca_coord=ca_coord,
                        centroid=[round(x, 3) for x in centroid],
                        chirality=chir,
                    )
                )
                if missing_b:
                    values = [a.b_iso for a in prim_atoms if a.flag != "?"]
                    record = residues[-1]
                    if len(values) != len(prim_atoms):
                        record = replace(record, b_factor_mean=float(np.mean(values)) if values else None)
                    observed_residues.append(record)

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
                    icode1=ic1,
                    icode2=ic2,
                )
            )

        repaired_cyclic = _detect_repaired_cyclic_bonds(st, existing_pairs, label_map)
        repaired_warheads = _detect_covalent_warheads(st, existing_pairs, label_map)
        all_covalent = covalent_bonds + repaired_cyclic + repaired_warheads

        # Write normalized/repaired mmCIF strictly to internal cache (original user file is NEVER modified)
        cif_tag = "_bioasm_served.cif" if active_assembly_mode == "bioassembly" else "_served.cif"
        served_cif = self.cache_dir / f"{sha[:16]}{cif_tag}"
        repaired_all = repaired_cyclic + repaired_warheads
        if repaired_all:
            repaired_st = _inject_repaired_connections(st, repaired_all)
            _write_display_cif(repaired_st, served_cif)
            st_for_use = repaired_st
        elif active_assembly_mode == "bioassembly" or path.suffix.lower() not in {".cif", ".mmcif"} or model_count > 1:
            _write_display_cif(st, served_cif)
            st_for_use = st
        else:
            if not served_cif.exists():
                served_cif.write_bytes(data)
            st_for_use = st

        # Build chain summaries (with CDR annotation & compact 1D sequence strip entries)
        from figmol.science.ccd_chemistry import extract_embedded_chem_comp_bonds
        from figmol.science.metrics import detect_antibody_cdrs

        embedded_ccd = extract_embedded_chem_comp_bonds(path)

        chains: list[ChainSummary] = []
        observed_chains: list[ChainSummary] = []
        chain_poly_coords: dict[str, np.ndarray] = {}
        lig_coords_map: dict[tuple[str, str, int, str], np.ndarray] = {}
        for ch in model:
            poly = list(ch.get_polymer())
            ligs_raw = list(ch.get_ligands())
            waters = list(ch.get_waters())
            label_ids = sorted({r.subchain for r in ch if r.subchain})
            nuc_count = sum(1 for r in poly if r.name in NUCLEIC_RESNAMES)
            is_nucleic_chain = bool(poly and nuc_count >= max(1, int(0.6 * len(poly))))
            dna_count = sum(1 for r in poly if r.name in NUCLEIC_DNA)
            nonstd = sorted({r.name for r in poly if r.name not in STANDARD_AA and r.name not in NUCLEIC_RESNAMES})
            glycans = [f"{r.name}{r.seqid.num}" for r in ligs_raw if r.name in GLYCANS]
            metals = [f"{r.name}{r.seqid.num}" for r in ligs_raw if r.name in METALS]
            lig_items = []
            for r in ligs_raw:
                if r.name in GLYCANS or r.name in METALS or _is_buffer_or_solvent(r.name):
                    continue
                pa_lig = select_primary_atoms(r)
                heavy = len(pa_lig)
                if heavy >= 5:
                    ic_lig = r.seqid.icode.strip()
                    tier = 1 if r.name in MEMBRANE_LIPIDS else (2 if r.name in COFACTORS else 3)
                    lig_items.append(
                        {
                            "resname": r.name,
                            "auth_seq_id": int(r.seqid.num),
                            "icode": ic_lig,
                            "chain": ch.name,
                            "heavy_atoms": heavy,
                            "tier": tier,
                        }
                    )
                    lig_coords_map[(ch.name, r.name, int(r.seqid.num), ic_lig)] = np.array(
                        [[a.pos.x, a.pos.y, a.pos.z] for a in pa_lig], dtype=float
                    )
            cyclic_for_ch = [
                b for b in all_covalent
                if b.chain1 == ch.name and b.chain2 == ch.name and abs(b.auth_seq1 - b.auth_seq2) >= 2 and len(poly) <= 40 and not is_nucleic_chain
            ]
            is_cyclic = len(cyclic_for_ch) > 0
            seq_str = "".join(AA_3_TO_1.get(r.name, "X") for r in poly)
            poly_auth_seqs = [int(r.seqid.num) for r in poly]
            cdrs = [] if is_nucleic_chain else detect_antibody_cdrs(seq_str, poly_auth_seqs)
            if len(poly) == 0:
                role = "ligand_holder"
            elif is_nucleic_chain:
                role = "dna" if dna_count >= max(1, nuc_count // 2) else "rna"
            elif is_cyclic:
                role = "cyclic_peptide"
            elif len(poly) <= 35:
                role = "peptide"
            elif cdrs:
                dom = cdrs[0].get("domain", "VH/VHH")
                if len(poly) <= 165:
                    role = "antibody_vhh"
                elif dom == "VL":
                    role = "antibody_vl"
                else:
                    role = "antibody_vh"
            elif 95 <= len(poly) <= 155 and ("nanobody" in title.lower() or "sybody" in title.lower() or "vhh" in title.lower()):
                role = "antibody_vhh"
            else:
                role = "receptor"

            # Collect polymer heavy-atom coordinates once for both mean B-factor, sequence strip, and proximity matrix
            ch_bfs: list[float] = []
            observed_bfs: list[float] = []
            observed_seq = []
            poly_pts: list[list[float]] = []
            seq_res_entries = []
            for r in poly:
                pa = select_primary_atoms(r)
                if pa:
                    ch_bfs.extend(a.b_iso for a in pa)
                    poly_pts.extend([a.pos.x, a.pos.y, a.pos.z] for a in pa)
                    bf = float(np.mean([a.b_iso for a in pa]))
                else:
                    bf = 0.0
                seq_res_entries.append(
                    {
                        "auth_seq_id": int(r.seqid.num),
                        "icode": r.seqid.icode.strip(),
                        "resname": r.name,
                        "aa1": AA_3_TO_1.get(r.name, "X"),
                        "bfactor": round(bf, 1),
                    }
                )
                if missing_b:
                    values = [a.b_iso for a in pa if a.flag != "?"]
                    observed_bfs.extend(values)
                    observed_seq.append({
                        **seq_res_entries[-1], "bfactor": round(float(np.mean(values)), 1) if values else None,
                    })
            if poly_pts:
                chain_poly_coords[ch.name] = np.array(poly_pts, dtype=float)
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
                            "res1": f"{b.resname1}{b.auth_seq1}{b.icode1}.{b.atom1}",
                            "res2": f"{b.resname2}{b.auth_seq2}{b.icode2}.{b.atom2}",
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
            if missing_b:
                observed_chains.append(replace(
                    chains[-1],
                    mean_bfactor=float(np.mean(observed_bfs)) if observed_bfs else None,
                    sequence_residues=observed_seq,
                ))

        # Proximity-verified smart biological default receptor & partner selection (Fab H+L, PROTAC, DNA/RNA, PPI, Peptide)
        poly_chains = [c for c in chains if c.polymer_length > 0]
        chain_by_id = {c.auth_asym_id: c for c in chains}
        poly_sorted = sorted(poly_chains, key=lambda c: c.polymer_length, reverse=True)
        chain_trees: dict[str, cKDTree] = {
            cid: cKDTree(pts) for cid, pts in chain_poly_coords.items() if len(pts) > 0
        }

        # Pairwise inter-chain contact count matrix (atom pairs <= 4.5 Å, subsampled for huge chains)
        contact_mat: dict[tuple[str, str], int] = {}
        poly_ids_list = [c.auth_asym_id for c in poly_sorted if c.auth_asym_id in chain_trees]
        for i in range(len(poly_ids_list)):
            ci = poly_ids_list[i]
            pts_i = chain_poly_coords[ci]
            if len(pts_i) > 6000:
                pts_i = pts_i[::2]
            for j in range(i + 1, len(poly_ids_list)):
                cj = poly_ids_list[j]
                hits = chain_trees[cj].query_ball_point(pts_i, r=4.5)
                cnt = sum(1 for h in hits if h)
                if cnt > 0:
                    contact_mat[(ci, cj)] = cnt
                    contact_mat[(cj, ci)] = cnt

        def _pair_contacts(a: str, b: str) -> int:
            return contact_mat.get((a, b), 0)

        default_receptor_chains: list[str] = [poly_sorted[0].auth_asym_id] if poly_sorted else []
        default_partner_chains: list[str] = []
        default_partner_resname: str | None = None
        default_partner_auth_seq: int | None = None
        default_partner_icode: str = ""
        partner_kind = "none"

        ab_roles = {"antibody_vh", "antibody_vl", "antibody_vhh"}
        ab_chains = [c for c in poly_sorted if c.role in ab_roles]
        non_ab_poly = [c for c in poly_sorted if c.role not in ab_roles and c.role not in ("dna", "rna")]
        peptides = [c for c in poly_sorted if c.role in ("cyclic_peptide", "peptide")]
        nucleics = [c for c in poly_sorted if c.role in ("dna", "rna")]
        prot_only = [c for c in poly_sorted if c.role not in ("dna", "rna")]

        # Evaluate candidate ligands with real polymer proximity (never pick unbound buffer or distant chain!)
        scored_ligs: list[tuple[tuple[int, int, int, int], dict[str, Any], list[str]]] = []
        for c in chains:
            for lig in c.ligands:
                lpts = lig_coords_map.get((lig["chain"], lig["resname"], lig["auth_seq_id"], lig["icode"]))
                if lpts is None or len(lpts) == 0:
                    continue
                touching: list[tuple[int, str]] = []
                for pid in poly_ids_list:
                    hits = chain_trees[pid].query_ball_point(lpts, r=5.0)
                    cnt = sum(len(h) for h in hits)
                    if cnt >= 3:
                        touching.append((cnt, pid))
                if not touching:
                    continue
                touching.sort(reverse=True)
                total_cnt = sum(t[0] for t in touching)
                rec_list = [pid for _, pid in touching[:3]]  # supports PROTACs & dimer-interface drugs!
                tier = int(lig.get("tier", 3))
                # Strongly prefer drug-like (tier 3) > cofactor (tier 2) > membrane lipid (tier 1)
                score = (tier, min(len(rec_list), 2), min(total_cnt, 200), int(lig["heavy_atoms"]))
                scored_ligs.append((score, lig, rec_list))
        scored_ligs.sort(key=lambda x: x[0], reverse=True)

        # Priority 1: Cyclic or linear peptide bound to a contacting protein receptor
        selected_done = False
        if peptides and len(poly_sorted) >= 2:
            pep_pairs: list[tuple[tuple[int, int, int], str, str, str]] = []
            for p_ch in peptides:
                is_cyc_p = 1 if p_ch.role == "cyclic_peptide" else 0
                for r_ch in poly_sorted:
                    if r_ch.auth_asym_id == p_ch.auth_asym_id or r_ch.role in ("cyclic_peptide", "peptide"):
                        continue
                    cnt = _pair_contacts(r_ch.auth_asym_id, p_ch.auth_asym_id)
                    if cnt >= 5:
                        pep_pairs.append(((is_cyc_p, cnt, r_ch.polymer_length), r_ch.auth_asym_id, p_ch.auth_asym_id, p_ch.role))
            if pep_pairs:
                pep_pairs.sort(reverse=True)
                _, r_id, p_id, p_role = pep_pairs[0]
                default_receptor_chains = [r_id]
                default_partner_chains = [p_id]
                partner_kind = p_role
                selected_done = True

        # Priority 2: Fab Antibody (VH+VL) or Nanobody (VHH) bound to a contacting non-antibody Antigen
        # (unless a Tier-3 drug small molecule is specifically bound in a GPCR+Nanobody complex like 3P0G / 4MQS!)
        has_tier3_drug = bool(scored_ligs and scored_ligs[0][0][0] == 3)
        if not selected_done and ab_chains and non_ab_poly and not (has_tier3_drug and all(c.role == "antibody_vhh" for c in ab_chains)):
            # Pair each VH/VHH with its contacting VL partner (if Fab), then score against contacting antigens
            best_ab_hit: tuple[tuple[int, int, int], list[str], list[str]] | None = None
            for ab in ab_chains:
                fab_group = [ab.auth_asym_id]
                if ab.role in ("antibody_vh", "antibody_vl"):
                    # Find strongest contacting complementary antibody chain (Fab H+L partner)
                    mate_role = "antibody_vl" if ab.role == "antibody_vh" else "antibody_vh"
                    mates = [
                        (_pair_contacts(ab.auth_asym_id, m.auth_asym_id), m.auth_asym_id)
                        for m in ab_chains
                        if m.auth_asym_id != ab.auth_asym_id and m.role in (mate_role, "antibody_vh", "antibody_vl")
                    ]
                    mates = [m for m in mates if m[0] >= 15]
                    if mates:
                        mates.sort(reverse=True)
                        mate_id = mates[0][1]
                        if ab.role == "antibody_vh":
                            fab_group = [ab.auth_asym_id, mate_id]
                        else:
                            fab_group = [mate_id, ab.auth_asym_id]
                for ag in non_ab_poly:
                    ag_cnt = sum(_pair_contacts(fc, ag.auth_asym_id) for fc in fab_group)
                    if ag_cnt >= 5:
                        sc = (len(fab_group), ag_cnt, ag.polymer_length)
                        if best_ab_hit is None or sc > best_ab_hit[0]:
                            best_ab_hit = (sc, [ag.auth_asym_id], fab_group)
            if best_ab_hit is not None:
                _, default_receptor_chains, default_partner_chains = best_ab_hit
                partner_kind = "protein"
                selected_done = True

        # Priority 3: Bound Drug-Like Small Molecule / PROTAC / Cofactor (with proximity-verified receptor_chains!)
        if not selected_done and scored_ligs:
            best_score, best_lig, rec_list = scored_ligs[0]
            # Only let a Tier-1 lipid win if there is NO contacting protein-protein / nucleic interface!
            has_strong_ppi = any(v >= 15 for v in contact_mat.values())
            if best_score[0] >= 2 or not has_strong_ppi:
                default_receptor_chains = rec_list
                default_partner_chains = [best_lig["chain"]]
                default_partner_resname = best_lig["resname"]
                default_partner_auth_seq = int(best_lig["auth_seq_id"])
                default_partner_icode = str(best_lig.get("icode", ""))
                partner_kind = "ligand"
                selected_done = True

        # Priority 4: Protein-DNA / Protein-RNA complex (group base-paired nucleic strands together!)
        if not selected_done and nucleics and prot_only:
            best_pn: tuple[int, str, list[str]] | None = None
            for p_ch in prot_only:
                touching_nucs = [n_ch.auth_asym_id for n_ch in nucleics if _pair_contacts(p_ch.auth_asym_id, n_ch.auth_asym_id) >= 4]
                if not touching_nucs:
                    continue
                # Expand with base-paired complementary strand(s)
                nuc_group = list(touching_nucs)
                for nid in list(nuc_group):
                    for n2 in nucleics:
                        if n2.auth_asym_id not in nuc_group and _pair_contacts(nid, n2.auth_asym_id) >= 10:
                            nuc_group.append(n2.auth_asym_id)
                total_c = sum(_pair_contacts(p_ch.auth_asym_id, nid) for nid in nuc_group)
                if best_pn is None or total_c > best_pn[0]:
                    best_pn = (total_c, p_ch.auth_asym_id, nuc_group)
            if best_pn is not None:
                _, rec_id, nuc_grp = best_pn
                default_receptor_chains = [rec_id]
                default_partner_chains = nuc_grp
                partner_kind = "nucleic"
                selected_done = True

        # Priority 5: General contacting Protein-Protein or Nucleic-Nucleic pair (never pair non-touching chains!)
        if not selected_done and len(poly_sorted) >= 2:
            ppi_cands: list[tuple[tuple[int, int, int], str, str]] = []
            for i in range(len(poly_sorted)):
                ch_i = poly_sorted[i]
                for j in range(i + 1, len(poly_sorted)):
                    ch_j = poly_sorted[j]
                    cnt = _pair_contacts(ch_i.auth_asym_id, ch_j.auth_asym_id)
                    if cnt < 4:
                        continue
                    # Prefer heteromeric pairs (different lengths / different sequences) over crystal homodimers,
                    # and never prefer Fab H<->L if any other contacting pair exists!
                    is_hl_pair = {ch_i.role, ch_j.role} == {"antibody_vh", "antibody_vl"} or {
                        ch_i.auth_asym_id.upper(), ch_j.auth_asym_id.upper()
                    } == {"H", "L"}
                    hetero = 1 if (abs(ch_i.polymer_length - ch_j.polymer_length) > 3 or ch_i.sequence[:30] != ch_j.sequence[:30]) else 0
                    sc = (0 if is_hl_pair else 1, hetero, cnt)
                    # Put longer chain as receptor, shorter as partner
                    r_id, p_id = (ch_i.auth_asym_id, ch_j.auth_asym_id) if ch_i.polymer_length >= ch_j.polymer_length else (ch_j.auth_asym_id, ch_i.auth_asym_id)
                    ppi_cands.append((sc, r_id, p_id))
            if ppi_cands:
                ppi_cands.sort(reverse=True)
                _, r_id, p_id = ppi_cands[0]
                default_receptor_chains = [r_id]
                default_partner_chains = [p_id]
                partner_kind = "nucleic" if chain_by_id[p_id].role in ("dna", "rna") else "protein"
                selected_done = True

        default_receptor = default_receptor_chains[0] if default_receptor_chains else None
        default_partner_chain = default_partner_chains[0] if default_partner_chains else None

        base_cpx = CanonicalComplex(
            sha256=sha,
            source_path=served_cif,
            served_cif_path=served_cif,
            title=raw_struct_title or st.name,
            source_kind="experimental",
            experimental_method=raw_exptl,
            chains=chains,
            residues=residues,
            covalent_bonds=all_covalent,
            repaired_cyclic_bonds=repaired_cyclic,
            chirality_warnings=chirality_warnings,
            glycosylation_sequons=glycosylation_sequons,
            default_receptor_chain=default_receptor,
            default_partner_chain=default_partner_chain,
            default_partner_resname=default_partner_resname,
            default_receptor_chains=default_receptor_chains,
            default_partner_chains=default_partner_chains,
            default_partner_auth_seq=default_partner_auth_seq,
            default_partner_icode=default_partner_icode,
            model_count=model_count,
            has_bioassembly=has_bioassembly,
            bioassembly_id=bioassembly_id,
            bioassembly_chain_count=bioassembly_chain_count,
            active_assembly_mode=active_assembly_mode,
            partner_kind=partner_kind,
            plddt_detected=False,
            plddt_scale_100=_uses_100_scale(residues),
            confidence_metrics={},
            pae_matrix=None,
            pae_validation={"valid": False, "reason": "absent"},
            embedded_ccd_bonds=embedded_ccd,
            _gemmi_structure=st_for_use,
        )
        entry = _GeomCacheEntry(
            base_complex=base_cpx,
            raw_struct_title=raw_struct_title,
            raw_exptl=raw_exptl,
            has_ma_qa=has_ma_qa,
        )
        if missing_b:
            # Same bytes may be reopened with or without a prediction sidecar.
            # Keep experimental summaries intact and rebuild both indexes for the observed subset.
            entry.observed_complex = replace(
                base_cpx, residues=observed_residues, chains=observed_chains,
                plddt_scale_100=_uses_100_scale(observed_residues),
                _residue_index={}, _residue_index_no_icode={},
            )
        self._mem[cache_key] = entry
        while len(self._mem) > self._max_mem:
            self._mem.popitem(last=False)
        return self._attach_path_sidecar_metadata(entry, path)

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
        _write_display_cif(st_mob, aligned_cif)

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
