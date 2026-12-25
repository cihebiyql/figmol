"""Static canonical DNA/RNA interaction chemistry tables & residue physicochemical classes (zero RDKit overhead)."""

from __future__ import annotations

from figmol.science.structure import STANDARD_AA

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

# Static canonical DNA/RNA H-bond roles, negative phosphates, and nucleobase aromatic rings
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
