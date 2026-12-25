"""T1 Interaction Detection v2: CCD chemistry, hybridization lone-pair geometry, optional explicit H, ΔSASA & 2D layout."""

from __future__ import annotations

import math
from collections import OrderedDict
from dataclasses import dataclass, field
from typing import Any

import gemmi
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDepictor
from scipy.spatial import cKDTree

from figmol.science.ccd_chemistry import (
    build_rdkit_mol_with_ccd,
    classify_ligand_atom_chemistry,
    format_2d_atom_label,
)
from figmol.science.metrics import compute_cyclic_permeability_radar, compute_interface_sasa
from figmol.science.structure import (
    COFACTORS,
    GLYCANS,
    METALS,
    NUCLEIC_RESNAMES,
    SOLVENT_AND_BUFFERS,
    STANDARD_AA,
    VDW_RADII,
    CanonicalComplex,
    select_primary_atoms,
)
from figmol.spec.models import InteractionRuleSpec

RDLogger.DisableLog("rdApp.*")

# Residue physicochemical classes for clean 2D pill styling (independent of interaction line color!)
RESIDUE_PHYS_CLASS: dict[str, str] = {
    "ASP": "acidic", "GLU": "acidic",
    "LYS": "basic", "ARG": "basic", "HIS": "basic",
    "PHE": "aromatic", "TYR": "aromatic", "TRP": "aromatic",
    "SER": "polar", "THR": "polar", "ASN": "polar", "GLN": "polar", "CYS": "polar",
    "ALA": "hydrophobic", "VAL": "hydrophobic", "LEU": "hydrophobic", "ILE": "hydrophobic",
    "MET": "hydrophobic", "PRO": "hydrophobic", "GLY": "hydrophobic", "NLE": "hydrophobic",
    "DA": "acidic", "DT": "acidic", "DG": "acidic", "DC": "acidic",
    "A": "acidic", "U": "acidic", "G": "acidic", "C": "acidic",
}

# Static canonical DNA/RNA H-bond roles, negative phosphates, and nucleobase aromatic rings (zero RDKit overhead!)
NUCLEIC_NEG_ATOMS = {"OP1", "OP2", "O1P", "O2P", "OP3"}
NUCLEIC_BASE_HBOND: dict[str, dict[str, tuple[bool, bool, str]]] = {
    "A": {"N1": (False, True, "sp2_arom"), "N3": (False, True, "sp2_arom"), "N7": (False, True, "sp2_arom"), "N6": (True, False, "sp2")},
    "DA": {"N1": (False, True, "sp2_arom"), "N3": (False, True, "sp2_arom"), "N7": (False, True, "sp2_arom"), "N6": (True, False, "sp2")},
    "G": {"N1": (True, False, "sp2_arom"), "N2": (True, False, "sp2"), "N3": (False, True, "sp2_arom"), "N7": (False, True, "sp2_arom"), "O6": (False, True, "sp2")},
    "DG": {"N1": (True, False, "sp2_arom"), "N2": (True, False, "sp2"), "N3": (False, True, "sp2_arom"), "N7": (False, True, "sp2_arom"), "O6": (False, True, "sp2")},
    "C": {"N3": (False, True, "sp2_arom"), "N4": (True, False, "sp2"), "O2": (False, True, "sp2")},
    "DC": {"N3": (False, True, "sp2_arom"), "N4": (True, False, "sp2"), "O2": (False, True, "sp2")},
    "T": {"N3": (True, False, "sp2_arom"), "O2": (False, True, "sp2"), "O4": (False, True, "sp2")},
    "DT": {"N3": (True, False, "sp2_arom"), "O2": (False, True, "sp2"), "O4": (False, True, "sp2")},
    "U": {"N3": (True, False, "sp2_arom"), "O2": (False, True, "sp2"), "O4": (False, True, "sp2")},
    "DU": {"N3": (True, False, "sp2_arom"), "O2": (False, True, "sp2"), "O4": (False, True, "sp2")},
}
NUCLEIC_AROMATIC_RINGS: dict[str, list[list[str]]] = {
    "A": [["N1", "C2", "N3", "C4", "C5", "C6"], ["N7", "C8", "N9", "C4", "C5"]],
    "DA": [["N1", "C2", "N3", "C4", "C5", "C6"], ["N7", "C8", "N9", "C4", "C5"]],
    "G": [["N1", "C2", "N3", "C4", "C5", "C6"], ["N7", "C8", "N9", "C4", "C5"]],
    "DG": [["N1", "C2", "N3", "C4", "C5", "C6"], ["N7", "C8", "N9", "C4", "C5"]],
    "C": [["N1", "C2", "N3", "C4", "C5", "C6"]],
    "DC": [["N1", "C2", "N3", "C4", "C5", "C6"]],
    "T": [["N1", "C2", "N3", "C4", "C5", "C6"]],
    "DT": [["N1", "C2", "N3", "C4", "C5", "C6"]],
    "U": [["N1", "C2", "N3", "C4", "C5", "C6"]],
    "DU": [["N1", "C2", "N3", "C4", "C5", "C6"]],
}


def format_res_label(resname: str, seq_num: int, icode: str = "") -> str:
    """Title-case canonical 20 amino acids (Met769); preserve UPPERCASE for non-standard CCD codes (CCS13, MEA2)."""
    up = resname.upper()
    pretty = up.capitalize() if up in STANDARD_AA else up
    ic = icode.strip()
    return f"{pretty}{seq_num}{ic}"


# Charged heavy-atom groups (NO carbon ARG.CZ! HIS only charged when protonate_his=True)
POS_GROUPS: dict[str, set[str]] = {
    "ARG": {"NE", "NH1", "NH2"},
    "LYS": {"NZ"},
}
NEG_GROUPS: dict[str, set[str]] = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
}

AROMATIC_RES: dict[str, list[str]] = {
    "PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TRP": ["CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
    "HIS": ["CG", "ND1", "CD2", "CE1", "NE2"],
}

# Standard amino-acid donor/acceptor + hybridization roles: (is_donor, is_acceptor, hybridization)
SIDECHAIN_HBOND_ROLES: dict[tuple[str, str], tuple[bool, bool, str]] = {
    ("ARG", "NE"): (True, False, "sp2"),
    ("ARG", "NH1"): (True, False, "sp2"),
    ("ARG", "NH2"): (True, False, "sp2"),
    ("ASN", "ND2"): (True, False, "sp2"),
    ("ASN", "OD1"): (False, True, "sp2"),
    ("ASP", "OD1"): (False, True, "sp2"),
    ("ASP", "OD2"): (False, True, "sp2"),
    ("CYS", "SG"): (True, True, "sp3"),  # free thiol only (excluded if covalently bridged)
    ("GLN", "NE2"): (True, False, "sp2"),
    ("GLN", "OE1"): (False, True, "sp2"),
    ("GLU", "OE1"): (False, True, "sp2"),
    ("GLU", "OE2"): (False, True, "sp2"),
    ("HIS", "ND1"): (True, True, "sp2_arom"),
    ("HIS", "NE2"): (True, True, "sp2_arom"),
    ("LYS", "NZ"): (True, False, "sp3"),
    ("SER", "OG"): (True, True, "sp3"),
    ("THR", "OG1"): (True, True, "sp3"),
    ("TRP", "NE1"): (True, False, "sp2_arom"),
    ("TYR", "OH"): (True, True, "sp3"),
}

# True N-methylated / imino residues lacking a backbone N-H (NOTE: NLE = Norleucine HAS a normal backbone NH!)
NO_BACKBONE_NH_RES = {"PRO", "HYP", "MLE", "MVA", "SAR", "MEA", "NME", "MGN", "MGL"}


@dataclass
class ContactRecord:
    id: str
    kind: str
    partner_chain: str
    partner_resname: str
    partner_auth_seq: int
    partner_label_seq: int
    partner_atom: str
    partner_coord: list[float]
    receptor_chain: str
    receptor_resname: str
    receptor_auth_seq: int
    receptor_label_seq: int
    receptor_atom: str
    receptor_coord: list[float]
    distance: float
    partner_icode: str = ""
    receptor_icode: str = ""
    donor_angle_deg: float | None = None
    acceptor_angle_deg: float | None = None
    angle_deg: float | None = None  # ONLY populated for physical ring-plane / σ-hole / explicit D-H...A angles!
    evidence_level: str = "heavy_atom"  # explicit_H | heavy_atom | ambiguous_flip | annotated
    via_water: dict[str, Any] | None = None
    plddt_min: float | None = None
    buried_sasa_a2: float | None = None

    def to_dict(self, numbering: str = "auth") -> dict[str, Any]:
        p_seq = self.partner_auth_seq if numbering == "auth" else self.partner_label_seq
        r_seq = self.receptor_auth_seq if numbering == "auth" else self.receptor_label_seq
        p_ic = self.partner_icode if numbering == "auth" else ""
        r_ic = self.receptor_icode if numbering == "auth" else ""
        out: dict[str, Any] = {
            "id": self.id,
            "kind": self.kind,
            "partner_chain": self.partner_chain,
            "partner_resname": self.partner_resname,
            "partner_auth_seq": self.partner_auth_seq,
            "partner_icode": self.partner_icode,
            "partner_label_seq": self.partner_label_seq,
            "partner_label": format_res_label(self.partner_resname, p_seq, p_ic),
            "partner_atom": self.partner_atom,
            "partner_coord": self.partner_coord,
            "receptor_chain": self.receptor_chain,
            "receptor_resname": self.receptor_resname,
            "receptor_auth_seq": self.receptor_auth_seq,
            "receptor_icode": self.receptor_icode,
            "receptor_label_seq": self.receptor_label_seq,
            "receptor_label": format_res_label(self.receptor_resname, r_seq, r_ic),
            "receptor_atom": self.receptor_atom,
            "receptor_coord": self.receptor_coord,
            "distance": round(self.distance, 2),
            "donor_angle_deg": round(self.donor_angle_deg, 1) if self.donor_angle_deg is not None else None,
            "acceptor_angle_deg": round(self.acceptor_angle_deg, 1) if self.acceptor_angle_deg is not None else None,
            "angle_deg": round(self.angle_deg, 1) if self.angle_deg is not None else None,
            "evidence_level": self.evidence_level,
            "via_water": self.via_water,
            "plddt_min": round(self.plddt_min, 1) if self.plddt_min is not None else None,
            "buried_sasa_a2": round(self.buried_sasa_a2, 1) if self.buried_sasa_a2 is not None else None,
        }
        if self.kind == "WaterBridge" and self.via_water:
            out["d1_angstrom"] = self.via_water.get("d1")
            out["d2_angstrom"] = self.via_water.get("d2")
        return out


@dataclass
class InteractionReport:
    partner_chain: str | None
    partner_resname: str | None
    receptor_chain: str | None
    partner_kind: str
    contacts: list[ContactRecord]
    interface_receptor_residues: list[dict[str, Any]]
    interface_partner_residues: list[dict[str, Any]]
    summary_counts: dict[str, int]
    layout_2d: dict[str, Any]
    engine_meta: dict[str, Any] = field(default_factory=dict)
    buried_area_a2: float = 0.0
    apolar_buried_area_a2: float = 0.0
    polar_buried_area_a2: float = 0.0
    steric_clashes: list[dict[str, Any]] = field(default_factory=list)
    permeability_radar: dict[str, Any] = field(default_factory=dict)

    def to_dict(self, numbering: str = "auth") -> dict[str, Any]:
        return {
            "partner_chain": self.partner_chain,
            "partner_resname": self.partner_resname,
            "receptor_chain": self.receptor_chain,
            "partner_kind": self.partner_kind,
            "summary_counts": self.summary_counts,
            "buried_area_a2": self.buried_area_a2,
            "apolar_buried_area_a2": self.apolar_buried_area_a2,
            "polar_buried_area_a2": self.polar_buried_area_a2,
            "steric_clashes": self.steric_clashes,
            "permeability_radar": self.permeability_radar,
            "contacts": [c.to_dict(numbering=numbering) for c in self.contacts],
            "interface_receptor_residues": self.interface_receptor_residues,
            "interface_partner_residues": self.interface_partner_residues,
            "layout_2d": self.layout_2d,
            "engine_meta": self.engine_meta,
        }


def _infer_atom_graph(atoms: list[dict[str, Any]]) -> list[list[int]]:
    """Build heavy-atom covalent neighbor adjacency list (intra-residue + inter-residue peptide C(i-1)-N(i) links)."""
    n = len(atoms)
    adj: list[list[int]] = [[] for _ in range(n)]
    if n == 0:
        return adj
    pt = Chem.GetPeriodicTable()
    by_res: dict[tuple[str, int, str], list[int]] = {}
    backbone_c: list[int] = []
    backbone_n: list[int] = []
    for idx, a in enumerate(atoms):
        by_res.setdefault((a["chain"], a["auth_seq"], a["icode"]), []).append(idx)
        if a["is_polymer"]:
            if a["atom_name"] == "C":
                backbone_c.append(idx)
            elif a["atom_name"] == "N":
                backbone_n.append(idx)
    for idxs in by_res.values():
        k = len(idxs)
        for i in range(k):
            ai = atoms[idxs[i]]
            try:
                ri = pt.GetRcovalent(ai["element"].capitalize())
            except Exception:
                ri = 0.77
            for j in range(i + 1, k):
                aj = atoms[idxs[j]]
                try:
                    rj = pt.GetRcovalent(aj["element"].capitalize())
                except Exception:
                    rj = 0.77
                d = float(np.linalg.norm(ai["coord"] - aj["coord"]))
                if 0.6 < d <= (ri + rj) * 1.24:
                    adj[idxs[i]].append(idxs[j])
                    adj[idxs[j]].append(idxs[i])
    # Link peptide bonds C(i-1)-N(i) across adjacent polymer residues (accurate backbone N-H cone geometry!)
    if backbone_c and backbone_n:
        c_arr = np.array([atoms[i]["coord"] for i in backbone_c], dtype=float)
        n_arr = np.array([atoms[i]["coord"] for i in backbone_n], dtype=float)
        c_tree = cKDTree(c_arr)
        for ni_local, hits in enumerate(c_tree.query_ball_point(n_arr, r=1.58)):
            n_idx = backbone_n[ni_local]
            na = atoms[n_idx]
            for ci_local in hits:
                c_idx = backbone_c[ci_local]
                ca = atoms[c_idx]
                if ca["chain"] == na["chain"] and (ca["auth_seq"], ca["icode"]) != (na["auth_seq"], na["icode"]):
                    adj[n_idx].append(c_idx)
                    adj[c_idx].append(n_idx)
    return adj


def _collect_atoms(
    model: gemmi.Model,
    cpx: CanonicalComplex,
    chain_name: str,
    resname_filter: str | None = None,
    include_polymer_only: bool = False,
    include_hetero_cofactors: bool = False,
    target_ligand_seq: tuple[int, str] | None = None,
    exclude_res_keys: set[tuple[str, int, str]] | None = None,
) -> tuple[list[dict[str, Any]], list[np.ndarray]]:
    """Collect altloc-deduplicated heavy atoms + optional explicit H coordinates for Baker-Hubbard geometry."""
    label_lookup = {(r.chain_auth, r.auth_seq_id, r.icode): r.label_seq_id for r in cpx.residues}
    out: list[dict[str, Any]] = []
    explicit_hs: list[np.ndarray] = []
    ch = model[chain_name]
    poly_list = list(ch.get_polymer())
    poly_ids = {(r.seqid.num, r.seqid.icode.strip(), r.name) for r in poly_list}
    first_poly_key = (poly_list[0].seqid.num, poly_list[0].seqid.icode.strip()) if poly_list else None

    # Disambiguate duplicate ligand copies in the same chain by picking the single primary copy!
    chosen_lig_key = target_ligand_seq
    if resname_filter is not None and chosen_lig_key is None:
        for r in ch:
            if r.name == resname_filter:
                chosen_lig_key = (int(r.seqid.num), r.seqid.icode.strip())
                break

    for r in ch:
        if r.is_water():
            continue
        ic = r.seqid.icode.strip()
        if exclude_res_keys and (chain_name, int(r.seqid.num), ic) in exclude_res_keys:
            continue
        is_poly = (r.seqid.num, ic, r.name) in poly_ids
        if resname_filter is not None:
            if r.name != resname_filter:
                continue
            if chosen_lig_key is not None and (int(r.seqid.num), ic) != chosen_lig_key:
                continue
        else:
            if include_polymer_only:
                if not is_poly:
                    if include_hetero_cofactors and (r.name in METALS or r.name in COFACTORS or r.name in GLYCANS):
                        pass
                    else:
                        continue
            elif r.name in SOLVENT_AND_BUFFERS:
                continue

        lbl = label_lookup.get((chain_name, int(r.seqid.num), ic), int(r.seqid.num))
        prim_all = select_primary_atoms(r, include_h=True)
        for a in prim_all:
            el = a.element.name.upper()
            coord = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
            if a.element.is_hydrogen:
                explicit_hs.append(coord)
                continue
            out.append(
                {
                    "chain": chain_name,
                    "resname": r.name,
                    "auth_seq": int(r.seqid.num),
                    "icode": ic,
                    "label_seq": int(lbl),
                    "atom_name": a.name,
                    "element": el,
                    "coord": coord,
                    "is_polymer": is_poly,
                    "is_metal": (r.name in METALS or el in METALS),
                    "is_n_terminus": bool(is_poly and first_poly_key == (r.seqid.num, ic) and a.name == "N"),
                }
            )
    return out, explicit_hs


def _attach_explicit_hydrogens(atoms: list[dict[str, Any]], h_coords: list[np.ndarray]) -> bool:
    """Attach explicit H atoms (0.75-1.25 Å) to their parent donor atoms when present in the structure."""
    if not atoms or not h_coords:
        return False
    h_arr = np.array(h_coords, dtype=float)
    a_arr = np.array([a["coord"] for a in atoms], dtype=float)
    tree = cKDTree(a_arr)
    dists, idxs = tree.query(h_arr)
    attached = 0
    for h_i, (d, a_i) in enumerate(zip(dists, idxs, strict=True)):
        if 0.72 <= float(d) <= 1.28:
            atoms[int(a_i)].setdefault("attached_hs", []).append(h_arr[h_i])
            attached += 1
    return attached > 0


def _assign_chemistry_and_roles(
    atoms: list[dict[str, Any]],
    adj: list[list[int]],
    covalent_bonded_atoms: set[tuple[str, int, str, str]],
    allow_ccd_network: bool = False,
    embedded_ccd: dict[str, tuple[list[tuple[str, str, float]], dict[str, int]]] | None = None,
) -> dict[tuple[str, int, str], Chem.Mol]:
    """Assign chemically accurate donor/acceptor, hybridization, formal charge, and apolar-carbon flags."""
    # Group non-standard / ligand residues to run embedded _chem_comp_bond / CCD + RDKit chemical perception
    nonstd_groups: dict[tuple[str, int, str], list[int]] = {}
    for idx, a in enumerate(atoms):
        a["nbr_coords"] = [atoms[j]["coord"] for j in adj[idx]]
        a["nbr_elements"] = [atoms[j]["element"] for j in adj[idx]]
        a["is_donor"] = False
        a["is_acceptor"] = False
        a["hybridization"] = "sp3"
        a["is_apolar_carbon"] = False
        a["is_positive_center"] = False
        a["is_negative_center"] = False
        if (not a["is_polymer"] or (a["resname"] not in STANDARD_AA and a["resname"] not in NUCLEIC_RESNAMES)) and not a.get("is_metal"):
            nonstd_groups.setdefault((a["chain"], a["auth_seq"], a["icode"]), []).append(idx)

    rdkit_mols: dict[tuple[str, int, str], Chem.Mol] = {}
    for gkey, idxs in nonstd_groups.items():
        sub_atoms = [atoms[i] for i in idxs]
        mol = build_rdkit_mol_with_ccd(
            sub_atoms,
            resname=sub_atoms[0]["resname"],
            allow_ccd_network=allow_ccd_network,
            embedded_ccd=embedded_ccd,
        )
        classify_ligand_atom_chemistry(sub_atoms, mol)
        if mol is not None:
            rdkit_mols[gkey] = mol

    # Standard polymer amino acids + peptide backbone chemistry
    for idx, a in enumerate(atoms):
        if a.get("is_metal"):
            continue
        el = a["element"]
        rname = a["resname"]
        aname = a["atom_name"]
        nbrs = adj[idx]
        nbr_els = a["nbr_elements"]

        # Exclude covalently bonded sulfur (disulfide/thioether) from H-bonding
        if el == "S" and (a["chain"], a["auth_seq"], a["icode"], aname) in covalent_bonded_atoms:
            a["is_donor"] = False
            a["is_acceptor"] = False
            continue

        if a["is_polymer"]:
            if rname in NUCLEIC_RESNAMES:
                # Static canonical DNA/RNA backbone & nucleobase chemistry (zero RDKit overhead!)
                if aname in NUCLEIC_NEG_ATOMS:
                    a["is_acceptor"] = True
                    a["is_negative_center"] = True
                    a["hybridization"] = "sp2"
                elif aname in {"O3'", "O5'", "O4'"}:
                    a["is_acceptor"] = True
                    a["hybridization"] = "sp3"
                elif aname == "O2'":
                    a["is_donor"] = True
                    a["is_acceptor"] = True
                    a["hybridization"] = "sp3"
                elif rname in NUCLEIC_BASE_HBOND and aname in NUCLEIC_BASE_HBOND[rname]:
                    d_flag, a_flag, hyb = NUCLEIC_BASE_HBOND[rname][aname]
                    a["is_donor"] = d_flag
                    a["is_acceptor"] = a_flag
                    a["hybridization"] = hyb
                elif el == "C" and aname in {"C5", "C6", "C7", "C5M", "C2'", "C3'"} and not any(ne in {"N", "O"} for ne in nbr_els):
                    a["is_apolar_carbon"] = True
                continue
            if aname == "N":
                a["is_positive_center"] = False
                a["is_negative_center"] = False
                has_n_methyl = any(
                    atoms[j]["element"] == "C" and atoms[j]["atom_name"] not in {"CA", "C"} for j in nbrs
                )
                if rname in NO_BACKBONE_NH_RES or has_n_methyl:
                    a["is_donor"] = False
                    a["is_acceptor"] = False
                else:
                    a["is_donor"] = True
                    a["is_acceptor"] = False
                    a["hybridization"] = "sp3" if a.get("is_n_terminus") else "sp2"
                    if a.get("is_n_terminus") and (a["chain"], a["auth_seq"], a["icode"], aname) not in covalent_bonded_atoms:
                        a["is_positive_center"] = True
                continue
            if aname in {"O", "OXT"}:
                a["is_positive_center"] = False
                a["is_negative_center"] = (aname == "OXT")
                a["is_donor"] = False
                a["is_acceptor"] = True
                a["hybridization"] = "sp2"
                continue
            if rname in STANDARD_AA:
                if (rname, aname) in SIDECHAIN_HBOND_ROLES:
                    d_flag, a_flag, hyb = SIDECHAIN_HBOND_ROLES[(rname, aname)]
                    a["is_donor"] = d_flag
                    a["is_acceptor"] = a_flag
                    a["hybridization"] = hyb
                if rname in POS_GROUPS and aname in POS_GROUPS[rname]:
                    a["is_positive_center"] = True
                if rname in NEG_GROUPS and aname in NEG_GROUPS[rname]:
                    a["is_negative_center"] = True
                if el == "C" and aname not in {"C", "CA"} and not any(ne in {"N", "O"} for ne in nbr_els):
                    # Strict PLIP/ProLIF apolar carbon rule: carbon bonded ONLY to C / S (never bonded to N/O!)
                    a["is_apolar_carbon"] = True
                continue
            # Non-standard polymer residue (e.g. MEA, CCS, 9KK, MLE): keep CCD-typed sidechain but enforce backbone C/CA rule
            if el == "C" and aname in {"C", "CA"}:
                a["is_apolar_carbon"] = False
    return rdkit_mols


def _evaluate_hbond_geometry(
    donor: dict[str, Any],
    acceptor: dict[str, Any],
    hbond_cutoff: float,
) -> tuple[bool, float | None, float | None, float | None, str]:
    """Evaluate H-bond geometry using Baker-Hubbard (when explicit H present) or Mol*-style hybridization lone-pair cones.

    Returns: (is_valid, donor_angle_deg, acceptor_angle_deg, explicit_dha_angle_deg, evidence_level)
    """
    v_da = acceptor["coord"] - donor["coord"]
    d_da = float(np.linalg.norm(v_da))
    if d_da < 1.8 or d_da > hbond_cutoff:
        return False, None, None, None, "heavy_atom"
    u_da = v_da / d_da
    u_ad = -u_da

    # 1. Explicit Hydrogen path (Baker-Hubbard: H...A <= 2.55 Å, D-H...A >= 120°)
    attached_hs = donor.get("attached_hs") or []
    if attached_hs:
        best_dha = 0.0
        for hc in attached_hs:
            v_hd = donor["coord"] - hc
            v_ha = acceptor["coord"] - hc
            d_ha = float(np.linalg.norm(v_ha))
            d_hd = float(np.linalg.norm(v_hd))
            if d_ha <= 2.60 and d_hd > 0.5:
                ang = math.degrees(math.acos(float(np.clip(np.dot(v_hd / d_hd, v_ha / d_ha), -1.0, 1.0))))
                if ang > best_dha:
                    best_dha = ang
        if best_dha >= 120.0:
            return True, None, None, best_dha, "explicit_H"
        return False, None, None, best_dha, "explicit_H"

    # 2. Heavy-atom hybridization-aware lone-pair cone path (ported from Mol* MIT geometry principles)
    d_angles: list[float] = []
    for nc in donor.get("nbr_coords", []):
        v = nc - donor["coord"]
        nv = float(np.linalg.norm(v))
        if nv > 1e-4:
            d_angles.append(math.degrees(math.acos(float(np.clip(np.dot(v / nv, u_da), -1.0, 1.0)))))
    donor_min = min(d_angles) if d_angles else None
    if donor_min is not None and donor_min < 92.0:
        return False, donor_min, None, None, "heavy_atom"

    a_nbrs = acceptor.get("nbr_coords", [])
    a_angles: list[float] = []
    for nc in a_nbrs:
        v = nc - acceptor["coord"]
        nv = float(np.linalg.norm(v))
        if nv > 1e-4:
            a_angles.append(math.degrees(math.acos(float(np.clip(np.dot(v / nv, u_ad), -1.0, 1.0)))))
    acc_min = min(a_angles) if a_angles else None
    acc_hyb = acceptor.get("hybridization", "sp3")

    if acc_hyb == "sp2_arom" and len(a_nbrs) == 2:
        # Pyridine/quinazoline/imidazole =N-: lone pair points strictly in ring plane opposite bisector of the 2 ring bonds!
        u1 = a_nbrs[0] - acceptor["coord"]
        u2 = a_nbrs[1] - acceptor["coord"]
        u1 = u1 / max(float(np.linalg.norm(u1)), 1e-4)
        u2 = u2 / max(float(np.linalg.norm(u2)), 1e-4)
        bisector = -(u1 + u2)
        bn = float(np.linalg.norm(bisector))
        ring_normal = np.cross(u1, u2)
        rn = float(np.linalg.norm(ring_normal))
        if bn > 1e-4 and rn > 1e-4:
            lp_dir = bisector / bn
            rn_u = ring_normal / rn
            lp_ang = math.degrees(math.acos(float(np.clip(np.dot(lp_dir, u_ad), -1.0, 1.0))))
            out_of_plane = math.degrees(math.asin(min(1.0, abs(float(np.dot(u_ad, rn_u))))))
            # Reject donors hovering vertically over the aromatic π-cloud!
            if lp_ang > 68.0 or out_of_plane > 50.0:
                return False, donor_min, acc_min, None, "heavy_atom"
    elif acc_hyb == "sp2":
        # sp2 carbonyl/amide/carboxylate lone pairs lie at ±120° in plane -> allow 74° antecedent window
        if acc_min is not None and acc_min < 74.0:
            return False, donor_min, acc_min, None, "heavy_atom"
    elif acc_hyb == "sp":
        # Cyano -C#N linear lone pair -> require >= 100°
        if acc_min is not None and acc_min < 100.0:
            return False, donor_min, acc_min, None, "heavy_atom"
    else:
        # sp3 hydroxyl/ether/amine tetrahedral lone pairs
        if acc_min is not None and acc_min < 82.0:
            return False, donor_min, acc_min, None, "heavy_atom"

    # Transparent NQH-flip ambiguity flag on Asn/Gln/His sidechains with tight acceptor angles
    evidence = "heavy_atom"
    if (
        (donor["resname"] in {"ASN", "GLN", "HIS"} and donor["atom_name"] not in {"N", "O"})
        or (acceptor["resname"] in {"ASN", "GLN", "HIS"} and acceptor["atom_name"] not in {"N", "O"})
    ) and ((acc_min is not None and acc_min < 90.0) or (donor_min is not None and donor_min < 100.0)):
        evidence = "ambiguous_flip"

    return True, donor_min, acc_min, None, evidence


def _halogen_sigma_hole_ok(hal_atom: dict[str, Any], acc_atom: dict[str, Any]) -> tuple[bool, float]:
    """Enforce asymmetric halogen-bond σ-hole geometry: C-X···A >= 140° and X···A-Y >= 85°."""
    v_xa = acc_atom["coord"] - hal_atom["coord"]
    d = float(np.linalg.norm(v_xa))
    if d < 1e-4:
        return False, 0.0
    u_xa = v_xa / d
    u_ax = -u_xa
    hal_nbrs = hal_atom.get("nbr_coords", [])
    if not hal_nbrs:
        return False, 0.0
    v_xc = hal_nbrs[0] - hal_atom["coord"]
    nc = float(np.linalg.norm(v_xc))
    if nc < 1e-4:
        return False, 0.0
    theta_cxa = math.degrees(math.acos(float(np.clip(np.dot(v_xc / nc, u_xa), -1.0, 1.0))))
    if theta_cxa < 140.0:
        return False, theta_cxa
    for anc in acc_atom.get("nbr_coords", []):
        va = anc - acc_atom["coord"]
        na = float(np.linalg.norm(va))
        if na > 1e-4:
            theta_xay = math.degrees(math.acos(float(np.clip(np.dot(va / na, u_ax), -1.0, 1.0))))
            if theta_xay < 85.0:
                return False, theta_cxa
    return True, theta_cxa


def _residue_aromatic_rings(
    atoms: list[dict[str, Any]],
    rdkit_mols: dict[tuple[str, int, str], Chem.Mol],
) -> list[dict[str, Any]]:
    """Extract aromatic ring centroids, normals, and member atom names keyed by (chain, auth_seq, icode)."""
    by_res: dict[tuple[str, int, str, str], list[dict[str, Any]]] = {}
    for a in atoms:
        by_res.setdefault((a["chain"], a["auth_seq"], a["icode"], a["resname"]), []).append(a)
    rings: list[dict[str, Any]] = []
    for (ch, seq, ic, rname), ratoms in by_res.items():
        if rname in AROMATIC_RES:
            wanted = set(AROMATIC_RES[rname])
            pts = np.array([a["coord"] for a in ratoms if a["atom_name"] in wanted], dtype=float)
            if len(pts) >= 5:
                center = pts.mean(axis=0)
                _, _, vh = np.linalg.svd(pts - center)
                rings.append(
                    {
                        "chain": ch,
                        "auth_seq": seq,
                        "icode": ic,
                        "label_seq": ratoms[0]["label_seq"],
                        "resname": rname,
                        "atom_name": "RING",
                        "ring_atoms": [a["atom_name"] for a in ratoms if a["atom_name"] in wanted],
                        "center": center,
                        "normal": vh[-1],
                    }
                )
        elif rname in NUCLEIC_AROMATIC_RINGS:
            for ring_names in NUCLEIC_AROMATIC_RINGS[rname]:
                wset = set(ring_names)
                r_sub = [a for a in ratoms if a["atom_name"] in wset]
                if len(r_sub) >= 5:
                    pts = np.array([a["coord"] for a in r_sub], dtype=float)
                    center = pts.mean(axis=0)
                    _, _, vh = np.linalg.svd(pts - center)
                    rings.append(
                        {
                            "chain": ch,
                            "auth_seq": seq,
                            "icode": ic,
                            "label_seq": ratoms[0]["label_seq"],
                            "resname": rname,
                            "atom_name": "RING",
                            "ring_atoms": [a["atom_name"] for a in r_sub],
                            "center": center,
                            "normal": vh[-1],
                        }
                    )
        else:
            mol = rdkit_mols.get((ch, seq, ic))
            if mol is not None:
                sssr = [list(r) for r in Chem.GetSymmSSSR(mol)]
                conf = mol.GetConformer()
                for ring_idxs in sssr:
                    if len(ring_idxs) not in (5, 6):
                        continue
                    pts = np.array(
                        [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in ring_idxs]
                    )
                    center = pts.mean(axis=0)
                    _, s, vh = np.linalg.svd(pts - center)
                    if s[-1] < 0.14 or all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring_idxs):
                        r_atom_names = [
                            mol.GetAtomWithIdx(i).GetProp("atom_name")
                            if mol.GetAtomWithIdx(i).HasProp("atom_name")
                            else f"A{i}"
                            for i in ring_idxs
                        ]
                        rings.append(
                            {
                                "chain": ch,
                                "auth_seq": seq,
                                "icode": ic,
                                "label_seq": ratoms[0]["label_seq"],
                                "resname": rname,
                                "atom_name": "RING:" + ",".join(r_atom_names),
                                "ring_atoms": r_atom_names,
                                "center": center,
                                "normal": vh[-1],
                            }
                        )
    return rings


def _collect_charged_groups(
    atoms: list[dict[str, Any]],
    protonate_his: bool = False,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Group positive/negative charged atoms into per-residue charged group centroids (eliminates 6x Arg-Asp overcounting)."""
    pos_buckets: dict[tuple[str, int, str, str], list[dict[str, Any]]] = {}
    neg_buckets: dict[tuple[str, int, str, str], list[dict[str, Any]]] = {}

    for a in atoms:
        rk = (a["chain"], a["auth_seq"], a["icode"], a["resname"])
        is_pos = bool(a.get("is_positive_center")) or (
            protonate_his and a["resname"] == "HIS" and a["atom_name"] in {"ND1", "NE2"}
        )
        is_neg = bool(a.get("is_negative_center"))
        if is_pos:
            pos_buckets.setdefault(rk, []).append(a)
        if is_neg:
            neg_buckets.setdefault(rk, []).append(a)

    def _to_groups(buckets: dict[tuple[str, int, str, str], list[dict[str, Any]]]) -> list[dict[str, Any]]:
        out: list[dict[str, Any]] = []
        for (ch, seq, ic, rname), alist in buckets.items():
            pts = np.array([x["coord"] for x in alist], dtype=float)
            center = pts.mean(axis=0)
            rep_atom = alist[0]["atom_name"] if len(alist) == 1 else alist[0]["atom_name"]
            out.append(
                {
                    "chain": ch,
                    "auth_seq": seq,
                    "icode": ic,
                    "label_seq": alist[0]["label_seq"],
                    "resname": rname,
                    "atom_name": rep_atom,
                    "atoms": [x["atom_name"] for x in alist],
                    "atom_dicts": alist,
                    "center": center,
                }
            )
        return out

    return _to_groups(pos_buckets), _to_groups(neg_buckets)


def _extract_amide_planes(atoms: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Extract polymer sidechain/backbone amide planes (C-O-N) for Amide-pi stacking detection."""
    by_res: dict[tuple[str, int, str], dict[str, dict[str, Any]]] = {}
    for a in atoms:
        if a["is_polymer"]:
            by_res.setdefault((a["chain"], a["auth_seq"], a["icode"]), {})[a["atom_name"]] = a
    planes: list[dict[str, Any]] = []
    for (ch, seq, ic), amap in by_res.items():
        # Sidechain Asn/Gln amide planes (CG-OD1-ND2 or CD-OE1-NE2)
        for c_nm, o_nm, n_nm in (("CG", "OD1", "ND2"), ("CD", "OE1", "NE2")):
            if c_nm in amap and o_nm in amap and n_nm in amap:
                pts = np.array([amap[c_nm]["coord"], amap[o_nm]["coord"], amap[n_nm]["coord"]], dtype=float)
                center = pts.mean(axis=0)
                normal = np.cross(pts[1] - pts[0], pts[2] - pts[0])
                nn = float(np.linalg.norm(normal))
                if nn > 1e-4:
                    planes.append(
                        {
                            "chain": ch,
                            "auth_seq": seq,
                            "icode": ic,
                            "label_seq": amap[c_nm]["label_seq"],
                            "resname": amap[c_nm]["resname"],
                            "atom_name": c_nm,
                            "center": center,
                            "normal": normal / nn,
                        }
                    )
    return planes


def _build_ligand_2d_layout(
    partner_atoms: list[dict[str, Any]],
    mol: Chem.Mol | None,
    contacts: list[ContactRecord],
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

    res_groups: dict[tuple[str, int, str, str], list[ContactRecord]] = {}
    for c in contacts:
        if c.kind == "IMHB":
            continue
        res_groups.setdefault((c.receptor_chain, c.receptor_auth_seq, c.receptor_icode, c.receptor_resname), []).append(c)

    priority = {
        "CovalentBridge": 0, "SaltBridge": 0, "Metal": 0, "HBond": 1, "PiStacking": 2,
        "CationPi": 2, "Halogen": 2, "WaterBridge": 3, "CHPi": 4, "SPi": 4, "AmidePi": 4, "Hydrophobic": 5,
    }

    def _group_rank(kv: tuple[tuple[str, int, str, str], list[ContactRecord]]) -> tuple[int, float, float]:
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
    contacts: list[ContactRecord],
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


class InteractionEngine:
    """T1 v2 cached interaction engine: CCD chemistry, hybridization lone-pair cones, explicit H, ΔSASA & clashes."""

    def __init__(self) -> None:
        self._cache: OrderedDict[str, InteractionReport] = OrderedDict()
        self._max_cache = 24

    def _cache_put(self, cache_key: str, report: InteractionReport) -> InteractionReport:
        """Insert into the LRU cache, evicting oldest entries so empty reports can never grow it unbounded."""
        self._cache[cache_key] = report
        self._cache.move_to_end(cache_key)
        while len(self._cache) > self._max_cache:
            self._cache.popitem(last=False)
        return report

    def analyze(
        self,
        cpx: CanonicalComplex,
        rules: InteractionRuleSpec,
        receptor_chain: str | None = None,
        partner_chain: str | None = None,
        partner_resname: str | None = None,
        numbering: str = "auth",
        receptor_chains: list[str] | None = None,
        partner_chains: list[str] | None = None,
        partner_auth_seq: int | None = None,
        partner_icode: str = "",
    ) -> InteractionReport:
        # Resolve multi-chain receptor/partner groups (supports Fab H+L vs Antigen, PROTAC E3+Target, dsDNA!)
        if receptor_chains:
            rec_chs = list(dict.fromkeys(receptor_chains))
        elif receptor_chain:
            if (
                receptor_chain == cpx.default_receptor_chain
                and cpx.default_receptor_chains
                and len(cpx.default_receptor_chains) > 1
            ):
                rec_chs = list(cpx.default_receptor_chains)
            else:
                rec_chs = [receptor_chain]
        else:
            rec_chs = list(cpx.default_receptor_chains) if cpx.default_receptor_chains else (
                [cpx.default_receptor_chain] if cpx.default_receptor_chain else []
            )

        if partner_chains:
            par_chs = list(dict.fromkeys(partner_chains))
        elif partner_chain:
            if (
                partner_chain == cpx.default_partner_chain
                and partner_resname == cpx.default_partner_resname
                and cpx.default_partner_chains
                and len(cpx.default_partner_chains) > 1
            ):
                par_chs = list(cpx.default_partner_chains)
            else:
                par_chs = [partner_chain]
        else:
            par_chs = list(cpx.default_partner_chains) if cpx.default_partner_chains else (
                [cpx.default_partner_chain] if cpx.default_partner_chain else []
            )

        rec_ch = rec_chs[0] if rec_chs else None
        par_ch = par_chs[0] if par_chs else None
        par_res = partner_resname if partner_resname is not None else cpx.default_partner_resname
        if partner_auth_seq is None and par_res is not None and par_res == cpx.default_partner_resname and par_ch == cpx.default_partner_chain:
            partner_auth_seq = cpx.default_partner_auth_seq
            partner_icode = cpx.default_partner_icode

        cache_key = (
            f"v3:{cpx.sha256}:{','.join(rec_chs)}:{','.join(par_chs)}:{par_res}:{partner_auth_seq}{partner_icode}:{numbering}:"
            f"{rules.hbond_cutoff}:{rules.salt_bridge_cutoff}:{rules.pi_stacking_cutoff}:"
            f"{rules.hydrophobic_cutoff}:{rules.show_imhb}:{rules.protonate_his}:{rules.include_weak_pi}"
        )
        if cache_key in self._cache:
            self._cache.move_to_end(cache_key)
            return self._cache[cache_key]

        st = cpx._gemmi_structure
        assert st is not None
        model = st[0]
        model_chain_names = {c.name for c in model}
        rec_chs = [c for c in rec_chs if c in model_chain_names]
        par_chs = [c for c in par_chs if c in model_chain_names]
        contacts: list[ContactRecord] = []

        if not rec_chs or not par_chs:
            empty = InteractionReport(
                partner_chain=par_ch,
                partner_resname=par_res,
                receptor_chain=rec_ch,
                partner_kind=cpx.partner_kind,
                contacts=[],
                interface_receptor_residues=[],
                interface_partner_residues=[],
                summary_counts={},
                layout_2d={"mode": "ppi_ribbon_2d", "left_nodes": [], "right_nodes": [], "edges": [], "imhb_arcs": [], "covalent_bridges": []},
                engine_meta={"engine": "FigMOL v3 CCD & Hybridization-Cone Interaction Engine"},
            )
            return self._cache_put(cache_key, empty)

        is_ligand_mode = par_res is not None
        target_lig_seq = (int(partner_auth_seq), partner_icode.strip()) if (is_ligand_mode and partner_auth_seq is not None) else None
        partner_atoms: list[dict[str, Any]] = []
        partner_hs: list[np.ndarray] = []
        if is_ligand_mode:
            pa_chunk, ph_chunk = _collect_atoms(
                model, cpx, par_chs[0], resname_filter=par_res, include_polymer_only=False, target_ligand_seq=target_lig_seq
            )
            partner_atoms.extend(pa_chunk)
            partner_hs.extend(ph_chunk)
        else:
            for pch in par_chs:
                pa_chunk, ph_chunk = _collect_atoms(model, cpx, pch, resname_filter=None, include_polymer_only=True)
                partner_atoms.extend(pa_chunk)
                partner_hs.extend(ph_chunk)

        # CRITICAL: Always exclude exact partner residue keys from receptor_atoms (eliminates cofactor self-clashes on GDP/ADP/HEM/BTN!)
        partner_res_keys: set[tuple[str, int, str]] = {
            (a["chain"], int(a["auth_seq"]), str(a["icode"])) for a in partner_atoms
        }
        rec_ch_set = set(rec_chs)
        par_ch_set = set(par_chs)

        receptor_atoms: list[dict[str, Any]] = []
        receptor_hs: list[np.ndarray] = []
        for rch in rec_chs:
            if not is_ligand_mode and rch in par_ch_set:
                continue
            ra_chunk, rh_chunk = _collect_atoms(
                model,
                cpx,
                rch,
                resname_filter=None,
                include_polymer_only=True,
                include_hetero_cofactors=True,
                exclude_res_keys=partner_res_keys,
            )
            receptor_atoms.extend(ra_chunk)
            receptor_hs.extend(rh_chunk)

        # Pull catalytic metals on OTHER chains within 5.0 Å of partner (e.g., Zn/Mg on dedicated mmCIF chain!)
        if partner_atoms:
            p_tmp_tree = cKDTree(np.array([a["coord"] for a in partner_atoms], dtype=float))
            seen_metal_res = {(a["chain"], a["auth_seq"], a["icode"]) for a in receptor_atoms} | partner_res_keys
            for ch in model:
                if ch.name in rec_ch_set:
                    continue
                for r in ch.get_ligands():
                    if r.name not in METALS:
                        continue
                    ic = r.seqid.icode.strip()
                    if (ch.name, int(r.seqid.num), ic) in seen_metal_res:
                        continue
                    for a in select_primary_atoms(r):
                        mc = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
                        if p_tmp_tree.query(mc)[0] <= 5.0:
                            receptor_atoms.append(
                                {
                                    "chain": ch.name,
                                    "resname": r.name,
                                    "auth_seq": int(r.seqid.num),
                                    "icode": ic,
                                    "label_seq": int(r.seqid.num),
                                    "atom_name": a.name,
                                    "element": a.element.name.upper(),
                                    "coord": mc,
                                    "is_polymer": False,
                                    "is_metal": True,
                                    "is_n_terminus": False,
                                }
                            )
                            seen_metal_res.add((ch.name, int(r.seqid.num), ic))

        if not partner_atoms or not receptor_atoms:
            empty = InteractionReport(
                partner_chain=par_ch,
                partner_resname=par_res,
                receptor_chain=rec_ch,
                partner_kind=cpx.partner_kind,
                contacts=[],
                interface_receptor_residues=[],
                interface_partner_residues=[],
                summary_counts={},
                layout_2d={"mode": "ppi_ribbon_2d", "left_nodes": [], "right_nodes": [], "edges": [], "imhb_arcs": [], "covalent_bridges": []},
                engine_meta={"engine": "FigMOL v3 CCD & Hybridization-Cone Interaction Engine"},
            )
            return self._cache_put(cache_key, empty)

        # 8.5 Å KD-Tree pre-cut (on receptor AND on huge protein partners >600 atoms!)
        p_coords = np.array([a["coord"] for a in partner_atoms], dtype=float)
        r_coords = np.array([a["coord"] for a in receptor_atoms], dtype=float)
        r_tree = cKDTree(r_coords)
        near_r_idxs = sorted({idx for sub in r_tree.query_ball_point(p_coords, r=8.5) for idx in sub})
        near_receptor_atoms = [receptor_atoms[i] for i in near_r_idxs]
        near_r_coords = np.array([a["coord"] for a in near_receptor_atoms], dtype=float) if near_receptor_atoms else np.zeros((0, 3))

        # Preserve full partner_atoms for SASA/small-peptides/ligands, but trim huge >800-atom partners for graph/chemistry!
        if not is_ligand_mode and len(partner_atoms) > 800:
            p_tree_full = cKDTree(p_coords)
            near_p_atom_idxs = {idx for sub in p_tree_full.query_ball_point(near_r_coords, r=8.5) for idx in sub} if len(near_r_coords) > 0 else set()
            near_p_res = {(partner_atoms[i]["chain"], partner_atoms[i]["auth_seq"], partner_atoms[i]["icode"]) for i in near_p_atom_idxs}
            active_partner_atoms = [a for a in partner_atoms if (a["chain"], a["auth_seq"], a["icode"]) in near_p_res]
            active_p_coords = np.array([a["coord"] for a in active_partner_atoms], dtype=float) if active_partner_atoms else np.zeros((0, 3))
        else:
            active_partner_atoms = partner_atoms
            active_p_coords = p_coords

        # Attach explicit H if present in structure
        has_explicit_h = _attach_explicit_hydrogens(active_partner_atoms, partner_hs) | _attach_explicit_hydrogens(
            near_receptor_atoms, receptor_hs
        )

        # Collect covalent pairs & bridged atoms (STRICTLY excluding intra-receptor disulfides/glycans in ligand mode!)
        is_cyclic_partner_chain = any(c.auth_asym_id in par_ch_set and c.is_cyclic for c in cpx.chains)
        cov_set: set[tuple[str, int, str, str, int, str]] = set()
        cov_atoms: set[tuple[str, int, str, str]] = set()

        def _min_plddt(ch1: str, seq1: int, ic1: str, ch2: str, seq2: int, ic2: str) -> float | None:
            vals = [v for v in (cpx.residue_plddt(ch1, seq1, ic1), cpx.residue_plddt(ch2, seq2, ic2)) if v is not None]
            return min(vals) if vals else None

        rec_res_keys: set[tuple[str, int, str]] = {(a["chain"], int(a["auth_seq"]), str(a["icode"])) for a in receptor_atoms}
        for b in cpx.covalent_bonds:
            cov_set.add((b.chain1, b.auth_seq1, b.atom1, b.chain2, b.auth_seq2, b.atom2))
            cov_set.add((b.chain2, b.auth_seq2, b.atom2, b.chain1, b.auth_seq1, b.atom1))
            cov_atoms.add((b.chain1, b.auth_seq1, "", b.atom1))
            cov_atoms.add((b.chain2, b.auth_seq2, "", b.atom2))

            side1_is_partner = (b.chain1, b.auth_seq1, "") in partner_res_keys or (is_ligand_mode and b.chain1 == par_ch and b.resname1 == par_res)
            side2_is_partner = (b.chain2, b.auth_seq2, "") in partner_res_keys or (is_ligand_mode and b.chain2 == par_ch and b.resname2 == par_res)
            side1_is_receptor = (b.chain1, b.auth_seq1, "") in rec_res_keys or (not is_ligand_mode and b.chain1 in rec_ch_set)
            side2_is_receptor = (b.chain2, b.auth_seq2, "") in rec_res_keys or (not is_ligand_mode and b.chain2 in rec_ch_set)

            is_inter_entity = (side1_is_partner and side2_is_receptor and not side2_is_partner) or (
                side2_is_partner and side1_is_receptor and not side1_is_partner
            )
            is_partner_cyclic_closure = (
                (not is_ligand_mode)
                and is_cyclic_partner_chain
                and b.chain1 in par_ch_set
                and b.chain2 in par_ch_set
                and b.bond_type in ("CyclicClosure", "Disulf")
            )
            if is_inter_entity or is_partner_cyclic_closure:
                # Always orient partner_* on the partner side and receptor_* on the receptor side!
                flip = is_inter_entity and side2_is_partner and not side1_is_partner
                if flip:
                    pc1, pr1, ps1, pl1, pa1, pco1 = b.chain2, b.resname2, b.auth_seq2, b.label_seq2, b.atom2, b.coord2
                    rc2, rr2, rs2, rl2, ra2, rco2 = b.chain1, b.resname1, b.auth_seq1, b.label_seq1, b.atom1, b.coord1
                else:
                    pc1, pr1, ps1, pl1, pa1, pco1 = b.chain1, b.resname1, b.auth_seq1, b.label_seq1, b.atom1, b.coord1
                    rc2, rr2, rs2, rl2, ra2, rco2 = b.chain2, b.resname2, b.auth_seq2, b.label_seq2, b.atom2, b.coord2
                contacts.append(
                    ContactRecord(
                        id=f"cov_{len(contacts)+1}",
                        kind="CovalentBridge",
                        partner_chain=pc1,
                        partner_resname=pr1,
                        partner_auth_seq=ps1,
                        partner_label_seq=pl1,
                        partner_atom=pa1,
                        partner_coord=pco1,
                        receptor_chain=rc2,
                        receptor_resname=rr2,
                        receptor_auth_seq=rs2,
                        receptor_label_seq=rl2,
                        receptor_atom=ra2,
                        receptor_coord=rco2,
                        distance=b.distance,
                        evidence_level="annotated" if not b.repaired else "heavy_atom",
                        plddt_min=_min_plddt(pc1, ps1, "", rc2, rs2, ""),
                    )
                )

        # Chemistry & topology enrichment (embedded _chem_comp_bond / CCD + RDKit + fixed pharmacophore rules)
        p_adj = _infer_atom_graph(active_partner_atoms)
        r_adj = _infer_atom_graph(near_receptor_atoms)
        p_mols = _assign_chemistry_and_roles(
            active_partner_atoms, p_adj, cov_atoms, allow_ccd_network=False, embedded_ccd=cpx.embedded_ccd_bonds
        )
        r_mols = _assign_chemistry_and_roles(
            near_receptor_atoms, r_adj, cov_atoms, allow_ccd_network=False, embedded_ccd=cpx.embedded_ccd_bonds
        )
        p_rings = _residue_aromatic_rings(active_partner_atoms, p_mols)
        r_rings = _residue_aromatic_rings(near_receptor_atoms, r_mols)

        # Build 1-2 & 1-3 covalent warhead exclusion set so covalent inhibitors NEVER trigger false steric clashes!
        p_key_to_idx = {(a["chain"], a["auth_seq"], a["atom_name"]): i for i, a in enumerate(active_partner_atoms)}
        r_key_to_idx = {(a["chain"], a["auth_seq"], a["atom_name"]): i for i, a in enumerate(near_receptor_atoms)}
        cov_exclude_pairs: set[tuple[int, int]] = set()
        for c in contacts:
            if c.kind != "CovalentBridge":
                continue
            pi = p_key_to_idx.get((c.partner_chain, c.partner_auth_seq, c.partner_atom))
            ri = r_key_to_idx.get((c.receptor_chain, c.receptor_auth_seq, c.receptor_atom))
            if pi is not None and ri is not None:
                p_zone = [pi] + p_adj[pi]
                r_zone = [ri] + r_adj[ri]
                for pz in p_zone:
                    for rz in r_zone:
                        cov_exclude_pairs.add((pz, rz))

        # Compute exact 2-sided Shrake-Rupley ΔSASA (physical buried surface area in Å²!)
        sasa_info = compute_interface_sasa(partner_atoms, receptor_atoms)
        sasa_rec: dict[tuple[str, int, str], dict[str, float]] = sasa_info["receptor_by_res"]
        sasa_par: dict[tuple[str, int, str], dict[str, float]] = sasa_info["partner_by_res"]

        cid_counter = 1
        steric_clashes: list[dict[str, Any]] = []
        seen_salt_res_pairs: set[tuple[str, int, str, str, int, str]] = set()
        salt_charged_atom_pairs: set[tuple[str, int, str, str, str, int, str, str]] = set()
        seen_hbond_pairs: set[tuple[str, int, str, str, str, int, str, str]] = set()
        best_hydrophobic_per_pair: dict[tuple[str, int, str, str, int, str], ContactRecord] = {}

        # 1. Salt Bridges: min heavy-atom pair distance <= salt_bridge_cutoff (4.0 Å), deduplicated per residue pair!
        p_pos, p_neg = _collect_charged_groups(active_partner_atoms, protonate_his=rules.protonate_his)
        r_pos, r_neg = _collect_charged_groups(near_receptor_atoms, protonate_his=rules.protonate_his)
        for pg_list, rg_list in ((p_pos, r_neg), (p_neg, r_pos)):
            for pg in pg_list:
                for rg in rg_list:
                    best_d = 99.0
                    best_pair: tuple[dict[str, Any], dict[str, Any]] | None = None
                    for pa_d in pg["atom_dicts"]:
                        for ra_d in rg["atom_dicts"]:
                            dij = float(np.linalg.norm(pa_d["coord"] - ra_d["coord"]))
                            if dij < best_d:
                                best_d = dij
                                best_pair = (pa_d, ra_d)
                    if best_pair is not None and 1.8 <= best_d <= rules.salt_bridge_cutoff:
                        skey = (pg["chain"], pg["auth_seq"], pg["icode"], rg["chain"], rg["auth_seq"], rg["icode"])
                        if skey in seen_salt_res_pairs:
                            continue
                        seen_salt_res_pairs.add(skey)
                        for pa_d in pg["atom_dicts"]:
                            for ra_d in rg["atom_dicts"]:
                                salt_charged_atom_pairs.add(
                                    (pa_d["chain"], pa_d["auth_seq"], pa_d["icode"], pa_d["atom_name"],
                                     ra_d["chain"], ra_d["auth_seq"], ra_d["icode"], ra_d["atom_name"])
                                )
                        pa_best, ra_best = best_pair
                        contacts.append(
                            ContactRecord(
                                id=f"sb_{cid_counter}",
                                kind="SaltBridge",
                                partner_chain=pg["chain"],
                                partner_resname=pg["resname"],
                                partner_auth_seq=pg["auth_seq"],
                                partner_icode=pg["icode"],
                                partner_label_seq=pg["label_seq"],
                                partner_atom=pa_best["atom_name"],
                                partner_coord=[round(float(x), 3) for x in pa_best["coord"]],
                                receptor_chain=rg["chain"],
                                receptor_resname=rg["resname"],
                                receptor_auth_seq=rg["auth_seq"],
                                receptor_icode=rg["icode"],
                                receptor_label_seq=rg["label_seq"],
                                receptor_atom=ra_best["atom_name"],
                                receptor_coord=[round(float(x), 3) for x in ra_best["coord"]],
                                distance=best_d,
                                evidence_level="heavy_atom",
                                plddt_min=_min_plddt(pg["chain"], pg["auth_seq"], pg["icode"], rg["chain"], rg["auth_seq"], rg["icode"]),
                                buried_sasa_a2=sasa_rec.get((rg["chain"], rg["auth_seq"], rg["icode"]), {}).get("buried_sasa_a2"),
                            )
                        )
                        cid_counter += 1

        # 2. Pairwise Metal Coordination, Single-Structure Clash Gate, H-Bonds, Halogen σ-hole, & Apolar Hydrophobic
        metal_coord_count: dict[tuple[str, int, str, str], int] = {}
        if len(near_r_coords) > 0 and len(active_p_coords) > 0:
            near_tree = cKDTree(near_r_coords)
            max_cut = max(rules.hbond_cutoff, rules.halogen_cutoff, rules.hydrophobic_cutoff, 2.8)
            hits = near_tree.query_ball_point(active_p_coords, r=max_cut)
            for p_i, r_list in enumerate(hits):
                pa = active_partner_atoms[p_i]
                for r_i in r_list:
                    if (p_i, r_i) in cov_exclude_pairs:
                        continue
                    ra = near_receptor_atoms[r_i]
                    d = float(np.linalg.norm(pa["coord"] - ra["coord"]))
                    if (pa["chain"], pa["auth_seq"], pa["atom_name"], ra["chain"], ra["auth_seq"], ra["atom_name"]) in cov_set:
                        continue

                    # 2a. Metal Coordination (Zn/Mg/Ca/Mn/Fe/Cu/Ni/Co <-> N/O/S within 1.75-2.75 Å)
                    if (pa.get("is_metal") and ra["element"] in {"N", "O", "S"}) or (
                        ra.get("is_metal") and pa["element"] in {"N", "O", "S"}
                    ):
                        if 1.70 <= d <= 2.75:
                            m_atom = pa if pa.get("is_metal") else ra
                            mkey = (m_atom["chain"], m_atom["auth_seq"], m_atom["icode"], m_atom["atom_name"])
                            if metal_coord_count.get(mkey, 0) < 6:
                                metal_coord_count[mkey] = metal_coord_count.get(mkey, 0) + 1
                                contacts.append(
                                    ContactRecord(
                                        id=f"met_{cid_counter}",
                                        kind="Metal",
                                        partner_chain=pa["chain"],
                                        partner_resname=pa["resname"],
                                        partner_auth_seq=pa["auth_seq"],
                                        partner_icode=pa["icode"],
                                        partner_label_seq=pa["label_seq"],
                                        partner_atom=pa["atom_name"],
                                        partner_coord=[round(float(x), 3) for x in pa["coord"]],
                                        receptor_chain=ra["chain"],
                                        receptor_resname=ra["resname"],
                                        receptor_auth_seq=ra["auth_seq"],
                                        receptor_icode=ra["icode"],
                                        receptor_label_seq=ra["label_seq"],
                                        receptor_atom=ra["atom_name"],
                                        receptor_coord=[round(float(x), 3) for x in ra["coord"]],
                                        distance=d,
                                        evidence_level="heavy_atom",
                                        plddt_min=_min_plddt(pa["chain"], pa["auth_seq"], pa["icode"], ra["chain"], ra["auth_seq"], ra["icode"]),
                                    )
                                )
                                cid_counter += 1
                        continue

                    # 2b. Single-Structure Steric Clash Gate (Bondi vdW overlap > 0.45 Å for non-H-bond atoms, or d < 2.15 Å)
                    vdw_sum = VDW_RADII.get(pa["element"], 1.70) + VDW_RADII.get(ra["element"], 1.70)
                    is_hb_pair = (pa["is_donor"] and ra["is_acceptor"]) or (ra["is_donor"] and pa["is_acceptor"])
                    overlap = vdw_sum - d
                    clash_thresh = 0.75 if is_hb_pair else 0.45
                    if overlap > clash_thresh and d < (2.25 if is_hb_pair else 2.95):
                        if len(steric_clashes) < 50:
                            steric_clashes.append(
                                {
                                    "partner": f"{format_res_label(pa['resname'], pa['auth_seq'], pa['icode'])}.{pa['atom_name']}",
                                    "receptor": f"{format_res_label(ra['resname'], ra['auth_seq'], ra['icode'])}.{ra['atom_name']}",
                                    "distance_a": round(d, 2),
                                    "overlap_a": round(overlap, 2),
                                }
                            )
                        continue
                    if d < 1.8:
                        continue

                    # 2c. Hydrogen Bond (skip ONLY the charged atom pairs already subsumed by SaltBridge, preserving backbone H-bonds!)
                    charged_pair_key = (
                        pa["chain"], pa["auth_seq"], pa["icode"], pa["atom_name"],
                        ra["chain"], ra["auth_seq"], ra["icode"], ra["atom_name"],
                    )
                    if d <= rules.hbond_cutoff and is_hb_pair and charged_pair_key not in salt_charged_atom_pairs:
                        # Evaluate whichever direction(s) are valid donor->acceptor
                        best_hb: tuple[float | None, float | None, float | None, str] | None = None
                        for d_at, a_at in ((pa, ra), (ra, pa)):
                            if not (d_at["is_donor"] and a_at["is_acceptor"]):
                                continue
                            ok, dang, aang, dha, ev = _evaluate_hbond_geometry(d_at, a_at, rules.hbond_cutoff)
                            if ok:
                                best_hb = (dang, aang, dha, ev)
                                break
                        if best_hb is not None:
                            hkey = (
                                pa["chain"], pa["auth_seq"], pa["icode"], pa["atom_name"],
                                ra["chain"], ra["auth_seq"], ra["icode"], ra["atom_name"],
                            )
                            if hkey not in seen_hbond_pairs:
                                seen_hbond_pairs.add(hkey)
                                dang, aang, dha, ev = best_hb
                                contacts.append(
                                    ContactRecord(
                                        id=f"hb_{cid_counter}",
                                        kind="HBond",
                                        partner_chain=pa["chain"],
                                        partner_resname=pa["resname"],
                                        partner_auth_seq=pa["auth_seq"],
                                        partner_icode=pa["icode"],
                                        partner_label_seq=pa["label_seq"],
                                        partner_atom=pa["atom_name"],
                                        partner_coord=[round(float(x), 3) for x in pa["coord"]],
                                        receptor_chain=ra["chain"],
                                        receptor_resname=ra["resname"],
                                        receptor_auth_seq=ra["auth_seq"],
                                        receptor_icode=ra["icode"],
                                        receptor_label_seq=ra["label_seq"],
                                        receptor_atom=ra["atom_name"],
                                        receptor_coord=[round(float(x), 3) for x in ra["coord"]],
                                        distance=d,
                                        donor_angle_deg=dang,
                                        acceptor_angle_deg=aang,
                                        angle_deg=dha,  # ONLY set if explicit H D-H...A angle!
                                        evidence_level=ev,
                                        plddt_min=_min_plddt(pa["chain"], pa["auth_seq"], pa["icode"], ra["chain"], ra["auth_seq"], ra["icode"]),
                                        buried_sasa_a2=sasa_rec.get((ra["chain"], ra["auth_seq"], ra["icode"]), {}).get("buried_sasa_a2"),
                                    )
                                )
                                cid_counter += 1
                                continue

                    # 2d. Halogen Bond (strict asymmetric σ-hole C-X···A >= 140°)
                    if d <= rules.halogen_cutoff:
                        hal_pair = None
                        if pa["element"] in {"CL", "BR", "I"} and ra["is_acceptor"]:
                            hal_pair = (pa, ra)
                        elif ra["element"] in {"CL", "BR", "I"} and pa["is_acceptor"]:
                            hal_pair = (ra, pa)
                        if hal_pair is not None:
                            ok_xb, cxa = _halogen_sigma_hole_ok(hal_pair[0], hal_pair[1])
                            if ok_xb:
                                contacts.append(
                                    ContactRecord(
                                        id=f"xb_{cid_counter}",
                                        kind="Halogen",
                                        partner_chain=pa["chain"],
                                        partner_resname=pa["resname"],
                                        partner_auth_seq=pa["auth_seq"],
                                        partner_icode=pa["icode"],
                                        partner_label_seq=pa["label_seq"],
                                        partner_atom=pa["atom_name"],
                                        partner_coord=[round(float(x), 3) for x in pa["coord"]],
                                        receptor_chain=ra["chain"],
                                        receptor_resname=ra["resname"],
                                        receptor_auth_seq=ra["auth_seq"],
                                        receptor_icode=ra["icode"],
                                        receptor_label_seq=ra["label_seq"],
                                        receptor_atom=ra["atom_name"],
                                        receptor_coord=[round(float(x), 3) for x in ra["coord"]],
                                        distance=d,
                                        angle_deg=cxa,  # true physical C-X···A σ-hole angle!
                                        evidence_level="heavy_atom",
                                        plddt_min=_min_plddt(pa["chain"], pa["auth_seq"], pa["icode"], ra["chain"], ra["auth_seq"], ra["icode"]),
                                    )
                                )
                                cid_counter += 1
                                continue

                    # 2e. True Apolar Hydrophobic Contact (STRICTLY apolar carbons, NO polar/charged carbonyl/carboxylate C!)
                    if d <= rules.hydrophobic_cutoff and pa["is_apolar_carbon"] and ra["is_apolar_carbon"]:
                        pair_key = (pa["chain"], pa["auth_seq"], pa["icode"], ra["chain"], ra["auth_seq"], ra["icode"])
                        prev = best_hydrophobic_per_pair.get(pair_key)
                        if prev is None or d < prev.distance:
                            r_sasa = sasa_rec.get((ra["chain"], ra["auth_seq"], ra["icode"]), {}).get("apolar_buried_a2", 0.0)
                            best_hydrophobic_per_pair[pair_key] = ContactRecord(
                                id=f"hy_{cid_counter}",
                                kind="Hydrophobic",
                                partner_chain=pa["chain"],
                                partner_resname=pa["resname"],
                                partner_auth_seq=pa["auth_seq"],
                                partner_icode=pa["icode"],
                                partner_label_seq=pa["label_seq"],
                                partner_atom=pa["atom_name"],
                                partner_coord=[round(float(x), 3) for x in pa["coord"]],
                                receptor_chain=ra["chain"],
                                receptor_resname=ra["resname"],
                                receptor_auth_seq=ra["auth_seq"],
                                receptor_icode=ra["icode"],
                                receptor_label_seq=ra["label_seq"],
                                receptor_atom=ra["atom_name"],
                                receptor_coord=[round(float(x), 3) for x in ra["coord"]],
                                distance=d,
                                evidence_level="heavy_atom",
                                plddt_min=_min_plddt(pa["chain"], pa["auth_seq"], pa["icode"], ra["chain"], ra["auth_seq"], ra["icode"]),
                                buried_sasa_a2=r_sasa,
                            )
                            cid_counter += 1

        # 3. Pi-Pi Stacking (parallel offset <= 2.2 Å, T-shaped <= 2.5 Å)
        for pr in p_rings:
            for rr in r_rings:
                vec = rr["center"] - pr["center"]
                d = float(np.linalg.norm(vec))
                if 1e-4 < d <= rules.pi_stacking_cutoff:
                    cos_ang = abs(float(np.dot(pr["normal"], rr["normal"])))
                    ang = math.degrees(math.acos(min(1.0, max(0.0, cos_ang))))
                    proj_p = abs(float(np.dot(vec, pr["normal"])))
                    offset_p = math.sqrt(max(0.0, d * d - proj_p * proj_p))
                    proj_r = abs(float(np.dot(vec, rr["normal"])))
                    offset_r = math.sqrt(max(0.0, d * d - proj_r * proj_r))
                    min_offset = min(offset_p, offset_r)
                    if (ang <= 30.0 and min_offset <= 2.2) or (60.0 <= ang <= 90.0 and min_offset <= 2.5):
                        contacts.append(
                            ContactRecord(
                                id=f"pi_{cid_counter}",
                                kind="PiStacking",
                                partner_chain=pr["chain"],
                                partner_resname=pr["resname"],
                                partner_auth_seq=pr["auth_seq"],
                                partner_icode=pr["icode"],
                                partner_label_seq=pr["label_seq"],
                                partner_atom=pr["atom_name"],
                                partner_coord=[round(float(x), 3) for x in pr["center"]],
                                receptor_chain=rr["chain"],
                                receptor_resname=rr["resname"],
                                receptor_auth_seq=rr["auth_seq"],
                                receptor_icode=rr["icode"],
                                receptor_label_seq=rr["label_seq"],
                                receptor_atom=rr["atom_name"],
                                receptor_coord=[round(float(x), 3) for x in rr["center"]],
                                distance=d,
                                angle_deg=ang,  # true ring-plane dihedral angle!
                                evidence_level="heavy_atom",
                                plddt_min=_min_plddt(pr["chain"], pr["auth_seq"], pr["icode"], rr["chain"], rr["auth_seq"], rr["icode"]),
                            )
                        )
                        cid_counter += 1

        # 4. Cation-Pi (using charged group centroids -> works for BOTH protein AND ligand/ncAA cations!)
        def _above_ring(pt: np.ndarray, ring: dict[str, Any], max_d: float, max_lat: float, min_elev: float) -> tuple[bool, float]:
            vec = pt - ring["center"]
            d = float(np.linalg.norm(vec))
            if d > max_d or d < 1e-4:
                return False, d
            h = abs(float(np.dot(vec, ring["normal"])))
            lateral = math.sqrt(max(0.0, d * d - h * h))
            elev_deg = math.degrees(math.asin(min(1.0, h / d)))
            return (lateral <= max_lat and elev_deg >= min_elev), d

        for pg in p_pos:
            for rr in r_rings:
                ok_cp, d = _above_ring(pg["center"], rr, rules.cation_pi_cutoff, 2.2, 45.0)
                if ok_cp:
                    contacts.append(
                        ContactRecord(
                            id=f"cpi_{cid_counter}",
                            kind="CationPi",
                            partner_chain=pg["chain"],
                            partner_resname=pg["resname"],
                            partner_auth_seq=pg["auth_seq"],
                            partner_icode=pg["icode"],
                            partner_label_seq=pg["label_seq"],
                            partner_atom=pg["atom_name"],
                            partner_coord=[round(float(x), 3) for x in pg["center"]],
                            receptor_chain=rr["chain"],
                            receptor_resname=rr["resname"],
                            receptor_auth_seq=rr["auth_seq"],
                            receptor_icode=rr["icode"],
                            receptor_label_seq=rr["label_seq"],
                            receptor_atom=rr["atom_name"],
                            receptor_coord=[round(float(x), 3) for x in rr["center"]],
                            distance=d,
                            evidence_level="heavy_atom",
                            plddt_min=_min_plddt(pg["chain"], pg["auth_seq"], pg["icode"], rr["chain"], rr["auth_seq"], rr["icode"]),
                        )
                    )
                    cid_counter += 1
        for rg in r_pos:
            for pr in p_rings:
                ok_cp, d = _above_ring(rg["center"], pr, rules.cation_pi_cutoff, 2.2, 45.0)
                if ok_cp:
                    contacts.append(
                        ContactRecord(
                            id=f"cpi_{cid_counter}",
                            kind="CationPi",
                            partner_chain=pr["chain"],
                            partner_resname=pr["resname"],
                            partner_auth_seq=pr["auth_seq"],
                            partner_icode=pr["icode"],
                            partner_label_seq=pr["label_seq"],
                            partner_atom=pr["atom_name"],
                            partner_coord=[round(float(x), 3) for x in pr["center"]],
                            receptor_chain=rg["chain"],
                            receptor_resname=rg["resname"],
                            receptor_auth_seq=rg["auth_seq"],
                            receptor_icode=rg["icode"],
                            receptor_label_seq=rg["label_seq"],
                            receptor_atom=rg["atom_name"],
                            receptor_coord=[round(float(x), 3) for x in rg["center"]],
                            distance=d,
                            evidence_level="heavy_atom",
                            plddt_min=_min_plddt(pr["chain"], pr["auth_seq"], pr["icode"], rg["chain"], rg["auth_seq"], rg["icode"]),
                        )
                    )
                    cid_counter += 1

        # 5. Extended Weak Aromatic Interactions (CH-pi, S-pi, Amide-pi) when enabled
        if rules.include_weak_pi:
            seen_weak_pi: set[tuple[str, int, str, str, int, str, str]] = set()
            for a_list, rings_other, p_is_atom in ((active_partner_atoms, r_rings, True), (near_receptor_atoms, p_rings, False)):
                for a in a_list:
                    if a["element"] == "S" and a["resname"] in {"MET", "CYS"}:
                        for ring in rings_other:
                            ok_sp, d = _above_ring(a["coord"], ring, 5.2, 2.2, 45.0)
                            if ok_sp:
                                pa_d, ra_d = (a, ring) if p_is_atom else (ring, a)
                                wkey = (pa_d["chain"], pa_d["auth_seq"], pa_d["icode"], ra_d["chain"], ra_d["auth_seq"], ra_d["icode"], "SPi")
                                if wkey not in seen_weak_pi:
                                    seen_weak_pi.add(wkey)
                                    contacts.append(
                                        ContactRecord(
                                            id=f"spi_{cid_counter}",
                                            kind="SPi",
                                            partner_chain=pa_d["chain"],
                                            partner_resname=pa_d["resname"],
                                            partner_auth_seq=pa_d["auth_seq"],
                                            partner_icode=pa_d["icode"],
                                            partner_label_seq=pa_d["label_seq"],
                                            partner_atom=pa_d["atom_name"],
                                            partner_coord=[round(float(x), 3) for x in (pa_d["coord"] if "coord" in pa_d else pa_d["center"])],
                                            receptor_chain=ra_d["chain"],
                                            receptor_resname=ra_d["resname"],
                                            receptor_auth_seq=ra_d["auth_seq"],
                                            receptor_icode=ra_d["icode"],
                                            receptor_label_seq=ra_d["label_seq"],
                                            receptor_atom=ra_d["atom_name"],
                                            receptor_coord=[round(float(x), 3) for x in (ra_d["coord"] if "coord" in ra_d else ra_d["center"])],
                                            distance=d,
                                            evidence_level="heavy_atom",
                                        )
                                    )
                                    cid_counter += 1
                    elif a["is_apolar_carbon"] and not a.get("in_aromatic_ring"):
                        for ring in rings_other:
                            ok_chp, d = _above_ring(a["coord"], ring, 4.2, 1.9, 55.0)
                            if ok_chp:
                                pa_d, ra_d = (a, ring) if p_is_atom else (ring, a)
                                wkey = (pa_d["chain"], pa_d["auth_seq"], pa_d["icode"], ra_d["chain"], ra_d["auth_seq"], ra_d["icode"], "CHPi")
                                if wkey not in seen_weak_pi:
                                    seen_weak_pi.add(wkey)
                                    contacts.append(
                                        ContactRecord(
                                            id=f"chpi_{cid_counter}",
                                            kind="CHPi",
                                            partner_chain=pa_d["chain"],
                                            partner_resname=pa_d["resname"],
                                            partner_auth_seq=pa_d["auth_seq"],
                                            partner_icode=pa_d["icode"],
                                            partner_label_seq=pa_d["label_seq"],
                                            partner_atom=pa_d["atom_name"],
                                            partner_coord=[round(float(x), 3) for x in (pa_d["coord"] if "coord" in pa_d else pa_d["center"])],
                                            receptor_chain=ra_d["chain"],
                                            receptor_resname=ra_d["resname"],
                                            receptor_auth_seq=ra_d["auth_seq"],
                                            receptor_icode=ra_d["icode"],
                                            receptor_label_seq=ra_d["label_seq"],
                                            receptor_atom=ra_d["atom_name"],
                                            receptor_coord=[round(float(x), 3) for x in (ra_d["coord"] if "coord" in ra_d else ra_d["center"])],
                                            distance=d,
                                            evidence_level="heavy_atom",
                                        )
                                    )
                                    cid_counter += 1

            # Amide-pi stacking
            p_amides = _extract_amide_planes(active_partner_atoms)
            r_amides = _extract_amide_planes(near_receptor_atoms)
            for am_list, r_list_pi, p_is_am in ((p_amides, r_rings, True), (r_amides, p_rings, False)):
                for am in am_list:
                    for ring in r_list_pi:
                        vec = ring["center"] - am["center"]
                        d = float(np.linalg.norm(vec))
                        if 1e-4 < d <= 4.4:
                            cos_ang = abs(float(np.dot(am["normal"], ring["normal"])))
                            ang = math.degrees(math.acos(min(1.0, max(0.0, cos_ang))))
                            proj = abs(float(np.dot(vec, ring["normal"])))
                            offset = math.sqrt(max(0.0, d * d - proj * proj))
                            if ang <= 30.0 and offset <= 2.0:
                                pa_d, ra_d = (am, ring) if p_is_am else (ring, am)
                                wkey = (pa_d["chain"], pa_d["auth_seq"], pa_d["icode"], ra_d["chain"], ra_d["auth_seq"], ra_d["icode"], "AmidePi")
                                if wkey not in seen_weak_pi:
                                    seen_weak_pi.add(wkey)
                                    contacts.append(
                                        ContactRecord(
                                            id=f"ampi_{cid_counter}",
                                            kind="AmidePi",
                                            partner_chain=pa_d["chain"],
                                            partner_resname=pa_d["resname"],
                                            partner_auth_seq=pa_d["auth_seq"],
                                            partner_icode=pa_d["icode"],
                                            partner_label_seq=pa_d["label_seq"],
                                            partner_atom=pa_d["atom_name"],
                                            partner_coord=[round(float(x), 3) for x in pa_d["center"]],
                                            receptor_chain=ra_d["chain"],
                                            receptor_resname=ra_d["resname"],
                                            receptor_auth_seq=ra_d["auth_seq"],
                                            receptor_icode=ra_d["icode"],
                                            receptor_label_seq=ra_d["label_seq"],
                                            receptor_atom=ra_d["atom_name"],
                                            receptor_coord=[round(float(x), 3) for x in ra_d["center"]],
                                            distance=d,
                                            angle_deg=ang,
                                            evidence_level="heavy_atom",
                                        )
                                    )
                                    cid_counter += 1

        # 6. Water Bridges (query_ball_point catches bifurcated water bridges + tetrahedral angle gate 72°-155°!)
        p_hb_capable = [a for a in active_partner_atoms if a["is_donor"] or a["is_acceptor"]]
        r_hb_capable = [a for a in near_receptor_atoms if a["is_donor"] or a["is_acceptor"]]
        if p_hb_capable and r_hb_capable:
            p_pol_tree = cKDTree(np.array([a["coord"] for a in p_hb_capable]))
            r_pol_tree = cKDTree(np.array([a["coord"] for a in r_hb_capable]))
            wb_seen: set[tuple[str, int, str, str, int, str]] = set()
            for ch in model:
                for w in ch.get_waters():
                    prim_w = select_primary_atoms(w)
                    ow = next((a for a in prim_w if a.element.name.upper() == "O"), None)
                    if ow is None:
                        continue
                    wc = np.array([ow.pos.x, ow.pos.y, ow.pos.z], dtype=float)
                    p_hits = p_pol_tree.query_ball_point(wc, r=3.5)
                    if not p_hits:
                        continue
                    r_hits = r_pol_tree.query_ball_point(wc, r=3.5)
                    if not r_hits:
                        continue
                    # Cap bifurcated pairs per water molecule at 3 closest geometrically valid bridges
                    wb_cands: list[tuple[float, dict[str, Any], dict[str, Any], float, float, float]] = []
                    for ip in p_hits:
                        pa = p_hb_capable[int(ip)]
                        vp = pa["coord"] - wc
                        dp = float(np.linalg.norm(vp))
                        if dp < 2.2:
                            continue
                        for ir in r_hits:
                            ra = r_hb_capable[int(ir)]
                            vr = ra["coord"] - wc
                            dr = float(np.linalg.norm(vr))
                            if dr < 2.2:
                                continue
                            w_ang = math.degrees(math.acos(float(np.clip(np.dot(vp / dp, vr / dr), -1.0, 1.0))))
                            if 72.0 <= w_ang <= 155.0:
                                wb_cands.append((max(dp, dr), pa, ra, dp, dr, w_ang))
                    wb_cands.sort(key=lambda x: x[0])
                    for _, pa, ra, dp, dr, w_ang in wb_cands[:3]:
                        wb_key = (pa["chain"], pa["auth_seq"], pa["icode"], ra["chain"], ra["auth_seq"], ra["icode"])
                        if wb_key in wb_seen:
                            continue
                        wb_seen.add(wb_key)
                        contacts.append(
                            ContactRecord(
                                id=f"wb_{cid_counter}",
                                kind="WaterBridge",
                                partner_chain=pa["chain"],
                                partner_resname=pa["resname"],
                                partner_auth_seq=pa["auth_seq"],
                                partner_icode=pa["icode"],
                                partner_label_seq=pa["label_seq"],
                                partner_atom=pa["atom_name"],
                                partner_coord=[round(float(x), 3) for x in pa["coord"]],
                                receptor_chain=ra["chain"],
                                receptor_resname=ra["resname"],
                                receptor_auth_seq=ra["auth_seq"],
                                receptor_icode=ra["icode"],
                                receptor_label_seq=ra["label_seq"],
                                receptor_atom=ra["atom_name"],
                                receptor_coord=[round(float(x), 3) for x in ra["coord"]],
                                distance=float(max(dp, dr)),
                                angle_deg=w_ang,
                                evidence_level="heavy_atom",
                                via_water={
                                    "chain": ch.name,
                                    "seq": int(w.seqid.num),
                                    "coord": [round(float(x), 3) for x in wc],
                                    "d1": round(float(dp), 2),
                                    "d2": round(float(dr), 2),
                                    "angle_deg": round(float(w_ang), 1),
                                },
                                plddt_min=_min_plddt(pa["chain"], pa["auth_seq"], pa["icode"], ra["chain"], ra["auth_seq"], ra["icode"]),
                            )
                        )
                        cid_counter += 1

        # 7. Smart Intramolecular H-Bonds (IMHB) on peptides/cyclic peptides (preserves beta-hairpin dual H-bonds!)
        partner_poly_len = next((c.polymer_length for c in cpx.chains if c.auth_asym_id == par_ch), 0)
        if rules.show_imhb and not is_ligand_mode and cpx.partner_kind in ("cyclic_peptide", "peptide") and 4 <= partner_poly_len <= 40:
            p_hb_atoms = [a for a in active_partner_atoms if a.get("is_donor") or a.get("is_acceptor")]
            seen_imhb_atoms: set[tuple[int, str, int, str]] = set()
            for i in range(len(p_hb_atoms)):
                a1 = p_hb_atoms[i]
                for j in range(i + 1, len(p_hb_atoms)):
                    a2 = p_hb_atoms[j]
                    if abs(a1["auth_seq"] - a2["auth_seq"]) < 3:
                        continue
                    if not ((a1["is_donor"] and a2["is_acceptor"]) or (a2["is_donor"] and a1["is_acceptor"])):
                        continue
                    d = float(np.linalg.norm(a1["coord"] - a2["coord"]))
                    if not (2.2 <= d <= 3.45):
                        continue
                    best_im: tuple[float | None, float | None, float | None, str] | None = None
                    for d_at, a_at in ((a1, a2), (a2, a1)):
                        if d_at["is_donor"] and a_at["is_acceptor"]:
                            ok, dang, aang, dha, ev = _evaluate_hbond_geometry(d_at, a_at, 3.45)
                            if ok:
                                best_im = (dang, aang, dha, ev)
                                break
                    if best_im is None:
                        continue
                    k_im = (
                        min(a1["auth_seq"], a2["auth_seq"]),
                        a1["atom_name"] if a1["auth_seq"] <= a2["auth_seq"] else a2["atom_name"],
                        max(a1["auth_seq"], a2["auth_seq"]),
                        a2["atom_name"] if a1["auth_seq"] <= a2["auth_seq"] else a1["atom_name"],
                    )
                    if k_im in seen_imhb_atoms:
                        continue
                    seen_imhb_atoms.add(k_im)
                    dang, aang, dha, ev = best_im
                    contacts.append(
                        ContactRecord(
                            id=f"imhb_{cid_counter}",
                            kind="IMHB",
                            partner_chain=a1["chain"],
                            partner_resname=a1["resname"],
                            partner_auth_seq=a1["auth_seq"],
                            partner_icode=a1["icode"],
                            partner_label_seq=a1["label_seq"],
                            partner_atom=a1["atom_name"],
                            partner_coord=[round(float(x), 3) for x in a1["coord"]],
                            receptor_chain=a2["chain"],
                            receptor_resname=a2["resname"],
                            receptor_auth_seq=a2["auth_seq"],
                            receptor_icode=a2["icode"],
                            receptor_label_seq=a2["label_seq"],
                            receptor_atom=a2["atom_name"],
                            receptor_coord=[round(float(x), 3) for x in a2["coord"]],
                            distance=d,
                            donor_angle_deg=dang,
                            acceptor_angle_deg=aang,
                            angle_deg=dha,
                            evidence_level=ev,
                            plddt_min=_min_plddt(a1["chain"], a1["auth_seq"], a1["icode"], a2["chain"], a2["auth_seq"], a2["icode"]),
                        )
                    )
                    cid_counter += 1

        # Rank apolar hydrophobic contacts by physical ΔSASA burial (highest burial first, distance tiebreaker!)
        hydro_sorted = sorted(
            best_hydrophobic_per_pair.values(),
            key=lambda c: (-(c.buried_sasa_a2 or 0.0), c.distance),
        )[:16]
        contacts.extend(hydro_sorted)

        priority = {
            "CovalentBridge": 0, "SaltBridge": 1, "Metal": 1, "HBond": 2,
            "PiStacking": 3, "CationPi": 3, "Halogen": 3, "WaterBridge": 4,
            "CHPi": 4, "SPi": 4, "AmidePi": 4, "IMHB": 4, "Hydrophobic": 5,
        }
        contacts.sort(key=lambda c: (priority.get(c.kind, 9), c.distance))

        # Interface residue tables enriched with exact Shrake-Rupley ΔSASA!
        rec_iface: dict[tuple[str, int, str], dict[str, Any]] = {}
        par_iface: dict[tuple[str, int, str], dict[str, Any]] = {}
        if len(near_r_coords) > 0:
            near_tree = cKDTree(near_r_coords)
            for p_i, r_list in enumerate(near_tree.query_ball_point(p_coords, r=4.5)):
                if not r_list:
                    continue
                pa = partner_atoms[p_i]
                pk = (pa["chain"], pa["auth_seq"], pa["icode"])
                if pk not in par_iface:
                    ps = sasa_par.get(pk, {})
                    par_iface[pk] = {
                        "chain": pa["chain"],
                        "resname": pa["resname"],
                        "auth_seq_id": pa["auth_seq"],
                        "icode": pa["icode"],
                        "label_seq_id": pa["label_seq"],
                        "heavy_contacts": 0,
                        "min_distance": 9.9,
                        "buried_sasa_a2": ps.get("buried_sasa_a2", 0.0),
                        "apolar_buried_a2": ps.get("apolar_buried_a2", 0.0),
                        "coord": [round(float(x), 3) for x in pa["coord"]],
                    }
                for r_i in r_list:
                    ra = near_receptor_atoms[r_i]
                    d = float(np.linalg.norm(pa["coord"] - ra["coord"]))
                    par_iface[pk]["heavy_contacts"] += 1
                    par_iface[pk]["min_distance"] = min(par_iface[pk]["min_distance"], round(d, 2))
                    rk = (ra["chain"], ra["auth_seq"], ra["icode"])
                    if rk not in rec_iface:
                        rs = sasa_rec.get(rk, {})
                        rec_iface[rk] = {
                            "chain": ra["chain"],
                            "resname": ra["resname"],
                            "auth_seq_id": ra["auth_seq"],
                            "icode": ra["icode"],
                            "label_seq_id": ra["label_seq"],
                            "heavy_contacts": 0,
                            "min_distance": 9.9,
                            "buried_sasa_a2": rs.get("buried_sasa_a2", 0.0),
                            "apolar_buried_a2": rs.get("apolar_buried_a2", 0.0),
                            "coord": [round(float(x), 3) for x in ra["coord"]],
                        }
                    rec_iface[rk]["heavy_contacts"] += 1
                    rec_iface[rk]["min_distance"] = min(rec_iface[rk]["min_distance"], round(d, 2))

        counts: dict[str, int] = {}
        for c in contacts:
            counts[c.kind] = counts.get(c.kind, 0) + 1

        if is_ligand_mode:
            lig_key = (partner_atoms[0]["chain"], partner_atoms[0]["auth_seq"], partner_atoms[0]["icode"])
            layout_2d = _build_ligand_2d_layout(partner_atoms, p_mols.get(lig_key), contacts, sasa_rec, numbering)
        else:
            layout_2d = _build_ppi_ribbon_2d_layout(contacts, sasa_rec, numbering, is_cyclic=is_cyclic_partner_chain)

        perm_radar = (
            compute_cyclic_permeability_radar(partner_atoms, contacts, sasa_info)
            if not is_ligand_mode
            else {"applicable": False}
        )

        report = InteractionReport(
            partner_chain=par_ch,
            partner_resname=par_res,
            receptor_chain=rec_ch,
            partner_kind=cpx.partner_kind,
            contacts=contacts,
            interface_receptor_residues=sorted(rec_iface.values(), key=lambda x: (-x["buried_sasa_a2"], -x["heavy_contacts"])),
            interface_partner_residues=sorted(par_iface.values(), key=lambda x: (-x["buried_sasa_a2"], -x["heavy_contacts"])),
            summary_counts=counts,
            layout_2d=layout_2d,
            buried_area_a2=sasa_info["buried_area_a2"],
            apolar_buried_area_a2=sasa_info["apolar_buried_area_a2"],
            polar_buried_area_a2=sasa_info["polar_buried_area_a2"],
            steric_clashes=steric_clashes,
            permeability_radar=perm_radar,
            engine_meta={
                "engine": "FigMOL v2 CCD + Hybridization-Cone + Shrake-Rupley ΔSASA Engine",
                "explicit_hydrogens_used": has_explicit_h,
                "altloc_filtered": True,
                "hbond_cutoff_A": rules.hbond_cutoff,
                "salt_bridge_mode": "minimum charged heavy-atom pair distance per residue pair (backbone H-bonds preserved)",
                "his_protonation": "protonated" if rules.protonate_his else "neutral (pH 7.4 default)",
                "halogen_sigma_hole_min_deg": 140.0,
                "water_bridge_angle_window_deg": [72.0, 155.0],
                "pi_stacking_cutoff_A": rules.pi_stacking_cutoff,
                "sasa_probe_radius_A": 1.4,
            },
        )
        return self._cache_put(cache_key, report)
