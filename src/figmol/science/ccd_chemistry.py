"""Chemical topology, CCD bond-order lookup, pharmacophore typing, and 2D formula labels (MIT/BSD-3 clean)."""

from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path
from typing import Any

import gemmi
import httpx
import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

# Compact built-in topology for high-frequency drug/cofactor/ncAA residues (works 100% offline!)
# Bond tuples: (atom1, atom2, order) where order in {1, 2, 3, 1.5}
BUILTIN_CCD_BONDS: dict[str, tuple[list[tuple[str, str, float]], dict[str, int]]] = {
    # Erlotinib (AQ4): quinazoline bicyclic aromatic + aniline + ethynyl + 2x methoxyethoxy
    "AQ4": (
        [
            ("C1", "C2", 3.0), ("C2", "C3", 1.0), ("C3", "C4", 1.5), ("C4", "C5", 1.5),
            ("C5", "C6", 1.5), ("C6", "C7", 1.5), ("C7", "C8", 1.5), ("C8", "C3", 1.5),
            ("C6", "N1", 1.0), ("N1", "C9", 1.0), ("C9", "N2", 1.5), ("N2", "C10", 1.5),
            ("C10", "N3", 1.5), ("N3", "C11", 1.5), ("C11", "C12", 1.5), ("C12", "C9", 1.5),
            ("C11", "C16", 1.5), ("C16", "C15", 1.5), ("C15", "C14", 1.5), ("C14", "C13", 1.5),
            ("C13", "C12", 1.5), ("C15", "O1", 1.0), ("O1", "C17", 1.0), ("C17", "C18", 1.0),
            ("C18", "O2", 1.0), ("O2", "C19", 1.0), ("C14", "O3", 1.0), ("O3", "C20", 1.0),
            ("C20", "C21", 1.0), ("C21", "O4", 1.0), ("O4", "C22", 1.0),
        ],
        {},
    ),
}

# Five-membered heteroaromatic ring patterns where a degree-2 ring N carries an N-H donor!
_FIVE_RING_NH_SMARTS = [
    Chem.MolFromSmarts("[nH]"),
    Chem.MolFromSmarts("[#7;r5;X2;H1]"),
]
_SULFONYL_O_SMARTS = Chem.MolFromSmarts("[O;X1]=[S,P]")
_CYANO_N_SMARTS = Chem.MolFromSmarts("[N;X1]#[C]")
_AMIDE_N_SMARTS = Chem.MolFromSmarts("[N;X3][C,S,P]=O")
_CARBOXYLATE_O_SMARTS = Chem.MolFromSmarts("[O;X1][C](=[O;X1])")
_PHOSPHATE_O_SMARTS = Chem.MolFromSmarts("[O;X1][P](=O)")
_ALIPHATIC_AMINE_N_SMARTS = Chem.MolFromSmarts("[N;X1,X2,X3;!$(NC=O);!$(NS=O);!$(Nc);!$(N#C);!$(N=C)]")
_GUANIDINE_AMIDINE_N_SMARTS = Chem.MolFromSmarts("[N;X1,X2][C](=[N])")


def _ccd_cache_dir() -> Path:
    d = Path(os.environ.get("FIGMOL_CCD_DIR") or (Path.home() / ".figmol" / "ccd"))
    d.mkdir(parents=True, exist_ok=True)
    return d


def extract_embedded_chem_comp_bonds(
    cif_path: Path | str | None,
) -> dict[str, tuple[list[tuple[str, str, float]], dict[str, int]]]:
    """Read embedded _chem_comp_bond and _chem_comp_atom formal charges directly from an mmCIF file if present."""
    result: dict[str, tuple[list[tuple[str, str, float]], dict[str, int]]] = {}
    if not cif_path:
        return result
    p = Path(cif_path)
    if not p.exists() or p.suffix.lower() not in {".cif", ".mmcif"}:
        return result
    try:
        doc = gemmi.cif.read_file(str(p))
        blk = doc.sole_block()
        charges_by_comp: dict[str, dict[str, int]] = {}
        a_comp = blk.find_loop("_chem_comp_atom.comp_id")
        a_id = blk.find_loop("_chem_comp_atom.atom_id")
        a_chg = blk.find_loop("_chem_comp_atom.charge")
        if len(a_comp) > 0 and len(a_id) == len(a_comp) and len(a_chg) == len(a_comp):
            for idx in range(len(a_comp)):
                comp = gemmi.cif.as_string(a_comp[idx]).strip().upper()
                aid = gemmi.cif.as_string(a_id[idx]).strip()
                try:
                    cval = int(round(float(gemmi.cif.as_string(a_chg[idx]))))
                except Exception:
                    cval = 0
                if cval != 0:
                    charges_by_comp.setdefault(comp, {})[aid] = cval

        b_comp = blk.find_loop("_chem_comp_bond.comp_id")
        b_a1 = blk.find_loop("_chem_comp_bond.atom_id_1")
        b_a2 = blk.find_loop("_chem_comp_bond.atom_id_2")
        b_ord = blk.find_loop("_chem_comp_bond.value_order")
        b_arom = blk.find_loop("_chem_comp_bond.pdbx_aromatic_flag")
        bonds_by_comp: dict[str, list[tuple[str, str, float]]] = {}
        if len(b_comp) > 0 and len(b_a1) == len(b_comp) and len(b_a2) == len(b_comp):
            for idx in range(len(b_comp)):
                comp = gemmi.cif.as_string(b_comp[idx]).strip().upper()
                u = gemmi.cif.as_string(b_a1[idx]).strip()
                v = gemmi.cif.as_string(b_a2[idx]).strip()
                arom = len(b_arom) == len(b_comp) and gemmi.cif.as_string(b_arom[idx]).strip().upper() == "Y"
                ord_str = gemmi.cif.as_string(b_ord[idx]).strip().upper() if len(b_ord) == len(b_comp) else "SING"
                if arom or ord_str.startswith("AROM"):
                    order = 1.5
                elif ord_str.startswith("TRIP"):
                    order = 3.0
                elif ord_str.startswith("DOUB"):
                    order = 2.0
                else:
                    order = 1.0
                bonds_by_comp.setdefault(comp, []).append((u, v, order))
        for comp, blist in bonds_by_comp.items():
            result[comp] = (blist, charges_by_comp.get(comp, {}))
    except Exception:
        return {}
    return result


@lru_cache(maxsize=256)
def load_ccd_topology(
    resname: str, allow_network: bool = False
) -> tuple[list[tuple[str, str, float]], dict[str, int]] | None:
    """Resolve exact bond orders and formal charges for a PDB CCD code via local cache, built-in table, or RCSB CCD."""
    code = resname.strip().upper()
    if not code:
        return None
    cache_file = _ccd_cache_dir() / f"{code}.cif"
    if not cache_file.exists() and allow_network and os.environ.get("FIGMOL_OFFLINE", "0") != "1":
        try:
            resp = httpx.get(f"https://files.rcsb.org/ligands/download/{code}.cif", timeout=6.0, follow_redirects=True)
            if resp.status_code == 200 and "_chem_comp_bond" in resp.text:
                cache_file.write_bytes(resp.content)
        except Exception:
            pass
    if cache_file.exists():
        try:
            doc = gemmi.cif.read_file(str(cache_file))
            blk = doc.sole_block()
            bonds: list[tuple[str, str, float]] = []
            charges: dict[str, int] = {}
            a_ids = blk.find_loop("_chem_comp_atom.atom_id")
            a_chg = blk.find_loop("_chem_comp_atom.charge")
            if len(a_ids) > 0 and len(a_chg) == len(a_ids):
                for aid, chg in zip(a_ids, a_chg, strict=True):
                    try:
                        cval = int(round(float(gemmi.cif.as_string(chg))))
                        if cval != 0:
                            charges[gemmi.cif.as_string(aid).strip()] = cval
                    except Exception:
                        continue
            b_a1 = blk.find_loop("_chem_comp_bond.atom_id_1")
            b_a2 = blk.find_loop("_chem_comp_bond.atom_id_2")
            b_ord = blk.find_loop("_chem_comp_bond.value_order")
            b_arom = blk.find_loop("_chem_comp_bond.pdbx_aromatic_flag")
            if len(b_a1) > 0 and len(b_a2) == len(b_a1):
                for idx in range(len(b_a1)):
                    u = gemmi.cif.as_string(b_a1[idx]).strip()
                    v = gemmi.cif.as_string(b_a2[idx]).strip()
                    arom = len(b_arom) == len(b_a1) and gemmi.cif.as_string(b_arom[idx]).strip().upper() == "Y"
                    ord_str = gemmi.cif.as_string(b_ord[idx]).strip().upper() if len(b_ord) == len(b_a1) else "SING"
                    if arom or ord_str.startswith("AROM"):
                        order = 1.5
                    elif ord_str.startswith("TRIP"):
                        order = 3.0
                    elif ord_str.startswith("DOUB"):
                        order = 2.0
                    else:
                        order = 1.0
                    bonds.append((u, v, order))
            if bonds:
                return bonds, charges
        except Exception:
            pass
    if code in BUILTIN_CCD_BONDS:
        return BUILTIN_CCD_BONDS[code]
    return None


def _bond_order_to_rdkit(order: float) -> Chem.BondType:
    if abs(order - 1.5) < 0.1:
        return Chem.BondType.AROMATIC
    if order >= 2.5:
        return Chem.BondType.TRIPLE
    if order >= 1.75:
        return Chem.BondType.DOUBLE
    return Chem.BondType.SINGLE


def build_rdkit_mol_with_ccd(
    ratoms: list[dict[str, Any]],
    resname: str | None = None,
    allow_ccd_network: bool = False,
    embedded_ccd: dict[str, tuple[list[tuple[str, str, float]], dict[str, int]]] | None = None,
) -> Chem.Mol | None:
    """Construct an RDKit molecule with embedded mmCIF _chem_comp_bond / CCD topology or rdDetermineBonds perception.

    Eliminates naive heavy-atom bond-guessing bugs on 5-membered heteroaromatics, sulfonyls (S=O),
    phosphoryls (P=O), cyano groups (-C#N), and conjugated amides.
    """
    if not ratoms or len(ratoms) > 260:
        return None
    n = len(ratoms)
    coords = np.array([a["coord"] for a in ratoms], dtype=float)
    name_to_idx = {a["atom_name"]: i for i, a in enumerate(ratoms)}

    try:
        rw = Chem.RWMol()
        for a in ratoms:
            raw_el = a["element"].strip().upper()
            if raw_el == "D":
                raw_el = "H"
            el = raw_el.capitalize()
            try:
                atom = Chem.Atom(el)
            except Exception:
                atom = Chem.Atom("C")
            atom.SetProp("atom_name", a["atom_name"])
            rw.AddAtom(atom)
        conf = Chem.Conformer(n)
        for i, c in enumerate(coords):
            conf.SetAtomPosition(i, (float(c[0]), float(c[1]), float(c[2])))
        mol = rw.GetMol()
        mol.AddConformer(conf, assignId=True)

        code_key = (resname or ratoms[0]["resname"]).strip().upper()
        ccd_topo = (embedded_ccd or {}).get(code_key) or load_ccd_topology(code_key, allow_network=allow_ccd_network)
        matched_ccd_bonds = 0
        rw2 = Chem.RWMol(mol)
        if ccd_topo is not None:
            ccd_bonds, ccd_charges = ccd_topo
            for aname, chg in ccd_charges.items():
                if aname in name_to_idx:
                    rw2.GetAtomWithIdx(name_to_idx[aname]).SetFormalCharge(chg)
            seen_edges: set[tuple[int, int]] = set()
            for a1, a2, order in ccd_bonds:
                if a1 in name_to_idx and a2 in name_to_idx:
                    u, v = name_to_idx[a1], name_to_idx[a2]
                    if u == v or (min(u, v), max(u, v)) in seen_edges:
                        continue
                    seen_edges.add((min(u, v), max(u, v)))
                    btype = _bond_order_to_rdkit(order)
                    rw2.AddBond(u, v, btype)
                    if btype == Chem.BondType.AROMATIC:
                        rw2.GetBondBetweenAtoms(u, v).SetIsAromatic(True)
                        rw2.GetAtomWithIdx(u).SetIsAromatic(True)
                        rw2.GetAtomWithIdx(v).SetIsAromatic(True)
                    matched_ccd_bonds += 1

        # Fallback if CCD missing or did not match atom names cleanly (e.g., Boltz/AF3 renamed ligand atoms)
        if matched_ccd_bonds < max(1, int(n * 0.55)):
            rw2 = Chem.RWMol(mol)
            pt = Chem.GetPeriodicTable()
            adj: list[list[int]] = [[] for _ in range(n)]
            for i in range(n):
                r_i = pt.GetRcovalent(rw2.GetAtomWithIdx(i).GetAtomicNum())
                for j in range(i + 1, n):
                    r_j = pt.GetRcovalent(rw2.GetAtomWithIdx(j).GetAtomicNum())
                    d = float(np.linalg.norm(coords[i] - coords[j]))
                    if 0.6 < d <= (r_i + r_j) * 1.24:
                        adj[i].append(j)
                        adj[j].append(i)
                        rw2.AddBond(i, j, Chem.BondType.SINGLE)
            m_conn = rw2.GetMol()
            # Never invoke rdDetermineBonds.DetermineBondOrders on heavy-atom-only coordinates:
            # RDKit xyz2mol requires explicit hydrogens and otherwise hallucinates cyclotriynes (c1c#cc#cc#1).
            # Use our deterministic geometric bond-order perception (planar 5/6 aromatic rings + C=O/S=O/P=O/C#N/C=N).
            sssr = [list(r) for r in Chem.GetSymmSSSR(m_conn)]
            rw2 = Chem.RWMol(m_conn)
            planar_ring_bonds: set[tuple[int, int]] = set()
            aromatic_atoms: set[int] = set()
            for ring in sssr:
                if len(ring) in (5, 6):
                    pts = coords[ring]
                    _, s, _ = np.linalg.svd(pts - pts.mean(axis=0))
                    if s[-1] < 0.14:
                        aromatic_atoms.update(ring)
                        for k in range(len(ring)):
                            u, v = ring[k], ring[(k + 1) % len(ring)]
                            planar_ring_bonds.add((min(u, v), max(u, v)))
            for idx in aromatic_atoms:
                rw2.GetAtomWithIdx(idx).SetIsAromatic(True)
            for b in list(rw2.GetBonds()):
                u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                e1, e2 = ratoms[u]["element"], ratoms[v]["element"]
                d = float(np.linalg.norm(coords[u] - coords[v]))
                if (min(u, v), max(u, v)) in planar_ring_bonds:
                    b.SetBondType(Chem.BondType.AROMATIC)
                    b.SetIsAromatic(True)
                elif (e1 == "C" and e2 == "C" and d < 1.24) or (
                    {e1, e2} == {"C", "N"} and d < 1.19 and (len(adj[u]) == 1 or len(adj[v]) == 1)
                ):
                    b.SetBondType(Chem.BondType.TRIPLE)
                elif (
                    ({e1, e2} == {"C", "O"} and d < 1.27 and (len(adj[u]) == 1 or len(adj[v]) == 1))
                    or ({e1, e2} == {"S", "O"} and d < 1.52 and (len(adj[u]) == 1 or len(adj[v]) == 1))
                    or ({e1, e2} == {"P", "O"} and d < 1.56 and (len(adj[u]) == 1 or len(adj[v]) == 1))
                    or ({e1, e2} == {"C", "N"} and d < 1.32 and (len(adj[u]) <= 2 and len(adj[v]) <= 2))
                ):
                    b.SetBondType(Chem.BondType.DOUBLE)

        m_out = rw2.GetMol()
        try:
            Chem.SanitizeMol(
                m_out,
                sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL
                ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
                ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
            )
        except Exception:
            pass
        # Always initialize RingInfo & update implicit valence safely
        try:
            Chem.GetSymmSSSR(m_out)
        except Exception:
            pass
        for idx in range(n):
            at = m_out.GetAtomWithIdx(idx)
            ratoms[idx]["in_aromatic_ring"] = bool(at.GetIsAromatic())
            ratoms[idx]["rdkit_formal_charge"] = int(at.GetFormalCharge())
            ratoms[idx]["rdkit_atom"] = at
        return m_out
    except Exception:
        return None


def classify_ligand_atom_chemistry(
    ratoms: list[dict[str, Any]],
    mol: Chem.Mol | None,
) -> None:
    """Enrich ligand/ncAA atom dicts with chemically accurate donor/acceptor, charge, hybridization, and apolar-C flags."""
    if not ratoms:
        return
    sssr = [list(r) for r in Chem.GetSymmSSSR(mol)] if mol is not None else []
    five_ring_atoms: set[int] = set()
    six_ring_atoms: set[int] = set()
    for ring in sssr:
        if len(ring) == 5:
            five_ring_atoms.update(ring)
        elif len(ring) == 6:
            six_ring_atoms.update(ring)

    for idx, a in enumerate(ratoms):
        el = a["element"]
        at = mol.GetAtomWithIdx(idx) if (mol is not None and idx < mol.GetNumAtoms()) else None
        bonds = list(at.GetBonds()) if at is not None else []
        deg = len(bonds) if at is not None else len(a.get("nbr_coords", []))
        bond_order_sum = sum(
            1.5 if (b.GetIsAromatic() or b.GetBondType() == Chem.BondType.AROMATIC) else float(b.GetBondTypeAsDouble())
            for b in bonds
        )
        nbr_atoms = [b.GetOtherAtom(at) for b in bonds] if at is not None else []
        nbr_els = [na.GetSymbol().upper() for na in nbr_atoms]
        formal_chg = int(at.GetFormalCharge()) if at is not None else 0

        a["is_positive_center"] = formal_chg > 0
        a["is_negative_center"] = formal_chg < 0
        a["hybridization"] = "sp3"
        a["implicit_h"] = 0

        if el == "C":
            # True apolar carbon: NEVER carbonyl C=O, carboxylate, guanidinium, cyano, or C bonded to >=2 heteroatoms!
            has_double_hetero = any(
                (b.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE))
                and b.GetOtherAtom(at).GetSymbol().upper() in {"N", "O", "S"}
                for b in bonds
            )
            hetero_nbrs = sum(1 for e in nbr_els if e in {"N", "O", "S", "P"})
            is_arom_c = bool(at.GetIsAromatic()) if at is not None else False
            if has_double_hetero or hetero_nbrs >= 2:
                a["is_apolar_carbon"] = False
            elif hetero_nbrs == 1 and not is_arom_c:
                # Single C-O ether/hydroxyl or C-N amine carbon is polar-adjacent unless methyl/methylene?
                # Strict PLIP/ProLIF rule: aliphatic C bonded to O/N is polar; only C bonded solely to C/H/S/halogens is apolar!
                a["is_apolar_carbon"] = False
            else:
                a["is_apolar_carbon"] = True
            a["hybridization"] = "sp2" if (is_arom_c or any(b.GetBondType() == Chem.BondType.DOUBLE for b in bonds)) else "sp3"
            continue

        a["is_apolar_carbon"] = False
        if el == "O":
            is_double_bonded = any(b.GetBondType() == Chem.BondType.DOUBLE for b in bonds)
            bonded_to_s_or_p = any(e in {"S", "P"} for e in nbr_els)
            # Check carboxylate/phosphate resonance (C bonded to two terminal O's)
            is_carboxylate_or_phos = False
            if deg == 1 and nbr_atoms:
                parent = nbr_atoms[0]
                if parent.GetSymbol().upper() in {"C", "P", "S"}:
                    term_os = [
                        nb for nb in parent.GetNeighbors()
                        if nb.GetSymbol().upper() == "O" and nb.GetDegree() == 1
                    ]
                    if len(term_os) >= 2:
                        is_carboxylate_or_phos = True
            if deg >= 2:
                # Ether / ester / furan / oxazole oxygen: strictly acceptor-only!
                a["is_donor"] = False
                a["is_acceptor"] = True
                a["hybridization"] = "sp2" if (at is not None and at.GetIsAromatic()) else "sp3"
                a["implicit_h"] = 0
            elif deg == 1:
                d_bond = float(np.linalg.norm(a["coord"] - a["nbr_coords"][0])) if a.get("nbr_coords") else 1.4
                is_n_oxide = deg == 1 and nbr_atoms and nbr_atoms[0].GetSymbol().upper() == "N"
                if is_double_bonded or bonded_to_s_or_p or is_carboxylate_or_phos or is_n_oxide or formal_chg < 0 or d_bond <= 1.28:
                    # Carbonyl C=O, sulfonyl S=O, phosphoryl P=O, carboxylate O-, nitro/N-oxide: ACCEPTOR ONLY!
                    a["is_donor"] = False
                    a["is_acceptor"] = True
                    a["hybridization"] = "sp2"
                    a["implicit_h"] = 0
                    if is_carboxylate_or_phos or formal_chg < 0:
                        a["is_negative_center"] = True
                else:
                    # Hydroxyl -OH
                    a["is_donor"] = True
                    a["is_acceptor"] = True
                    a["hybridization"] = "sp3"
                    a["implicit_h"] = 1
            else:
                a["is_donor"] = True
                a["is_acceptor"] = True
                a["implicit_h"] = 2

        elif el == "N":
            has_triple = any(b.GetBondType() == Chem.BondType.TRIPLE for b in bonds)
            has_double = any(b.GetBondType() == Chem.BondType.DOUBLE for b in bonds)
            is_arom = bool(at.GetIsAromatic()) if at is not None else a.get("in_aromatic_ring", False)
            is_amide_or_sulfon = any(
                na.GetSymbol().upper() in {"C", "S", "P"}
                and any(
                    nb.GetSymbol().upper() == "O" and nb.GetDegree() == 1
                    for nb in na.GetNeighbors()
                )
                for na in nbr_atoms
            )
            if has_triple or (deg == 1 and a.get("nbr_coords") and float(np.linalg.norm(a["coord"] - a["nbr_coords"][0])) < 1.19):
                # Cyano -C#N: strictly acceptor-only, zero hydrogens!
                a["is_donor"] = False
                a["is_acceptor"] = True
                a["hybridization"] = "sp"
                a["implicit_h"] = 0
            elif deg >= 4 or formal_chg > 0:
                a["is_donor"] = deg < 4
                a["is_acceptor"] = False
                a["is_positive_center"] = True
                a["hybridization"] = "sp3"
                a["implicit_h"] = max(0, 4 - deg)
            elif deg == 3:
                term_o_nbrs = sum(1 for na in nbr_atoms if na.GetSymbol().upper() == "O" and na.GetDegree() == 1)
                if term_o_nbrs >= 2 or is_arom or is_amide_or_sulfon:
                    # Nitro -NO2, bridgehead aromatic N, or tertiary amide/sulfonamide: neither donor nor acceptor!
                    a["is_donor"] = False
                    a["is_acceptor"] = False
                    a["hybridization"] = "sp2"
                    a["implicit_h"] = 0
                else:
                    # Aliphatic tertiary amine (pH 7.4 protonated -NH+(R)2, e.g. piperazine/morpholine)
                    a["is_donor"] = True
                    a["is_acceptor"] = True
                    a["is_positive_center"] = True
                    a["hybridization"] = "sp3"
                    a["implicit_h"] = 1
            elif deg == 2:
                if is_arom:
                    if idx in five_ring_atoms and idx not in six_ring_atoms:
                        # 5-membered heteroaromatic (pyrrole/indole/pyrazole/imidazole/triazole/tetrazole):
                        # Distinguish pyrrole-like -NH- (sum of integer orders == 2, or C-N-C / N-N-C in 5-ring)
                        # vs pyridine-like =N- (bond order >= 3 or already double bonded in Kekule form).
                        explicit_double = any(b.GetBondType() == Chem.BondType.DOUBLE for b in bonds)
                        # In 5-ring with 1 N (pyrrole/indole), N is ALWAYS -NH- donor!
                        # In 5-ring with >=2 N (imidazole/pyrazole/triazole), tautomeric: can act as donor AND acceptor!
                        ring_n_count = 0
                        for ring in sssr:
                            if len(ring) == 5 and idx in ring:
                                ring_n_count = sum(1 for ri in ring if ratoms[ri]["element"] == "N")
                                break
                        if explicit_double and ring_n_count >= 2:
                            a["is_donor"] = False
                            a["is_acceptor"] = True
                            a["implicit_h"] = 0
                        elif ring_n_count == 1:
                            # Pyrrole / indole -NH-: pure donor!
                            a["is_donor"] = True
                            a["is_acceptor"] = False
                            a["implicit_h"] = 1
                        else:
                            # Tautomeric diazole/triazole/tetrazole ring N: donor + acceptor unless fixed by CCD
                            a["is_donor"] = True
                            a["is_acceptor"] = True
                            a["implicit_h"] = 1
                        a["hybridization"] = "sp2_arom"
                    else:
                        # 6-membered heteroaromatic N: distinguish lactam/pyridone/guanine/thymine -NH-
                        # (adjacent to an exocyclic C=O) from pyridine/pyrimidine/quinazoline =N- acceptor!
                        has_adjacent_carbonyl = any(
                            na.GetSymbol().upper() == "C"
                            and any(
                                nb.GetSymbol().upper() == "O"
                                and nb.GetDegree() == 1
                                for nb in na.GetNeighbors()
                            )
                            for na in nbr_atoms
                        )
                        if has_adjacent_carbonyl:
                            a["is_donor"] = True
                            a["is_acceptor"] = False
                            a["hybridization"] = "sp2_arom"
                            a["implicit_h"] = 1
                        else:
                            a["is_donor"] = False
                            a["is_acceptor"] = True
                            a["hybridization"] = "sp2_arom"
                            a["implicit_h"] = 0
                elif has_double:
                    # Imine =N-R: acceptor only
                    a["is_donor"] = False
                    a["is_acceptor"] = True
                    a["hybridization"] = "sp2"
                    a["implicit_h"] = 0
                else:
                    # Secondary amine / aniline / amide -NH-
                    a["is_donor"] = True
                    a["is_acceptor"] = not is_amide_or_sulfon
                    a["hybridization"] = "sp2" if is_amide_or_sulfon else "sp3"
                    a["implicit_h"] = 1
                    if not is_amide_or_sulfon and not any(na.GetIsAromatic() for na in nbr_atoms):
                        a["is_positive_center"] = True
            else:
                # Primary amine -NH2 / amidine / guanidine
                a["is_donor"] = True
                a["is_acceptor"] = not is_amide_or_sulfon
                a["hybridization"] = "sp2" if (is_amide_or_sulfon or has_double) else "sp3"
                a["implicit_h"] = 1 if has_double else 2
                if not is_amide_or_sulfon and not any(na.GetIsAromatic() for na in nbr_atoms):
                    a["is_positive_center"] = True
                    a["implicit_h"] = 3 if not has_double else 2

        elif el == "S":
            if deg == 1 and not any(b.GetBondType() == Chem.BondType.DOUBLE for b in bonds):
                a["is_donor"] = True
                a["is_acceptor"] = True
                a["implicit_h"] = 1
            else:
                a["is_donor"] = False
                a["is_acceptor"] = False
                a["implicit_h"] = 0

        # Ensure bond_order_sum stays referenced cleanly
        _ = bond_order_sum


def format_2d_atom_label(atom_dict: dict[str, Any]) -> str:
    """Render IUPAC/ACS-style heteroatom label with implicit H and formal charge (e.g. OH, NH2, O-, NH3+)."""
    el = atom_dict["element"].capitalize()
    if el == "C":
        return ""
    h = int(atom_dict.get("implicit_h", 0))
    chg = int(atom_dict.get("rdkit_formal_charge", 0))
    if chg == 0:
        if atom_dict.get("is_negative_center") and el == "O" and h == 0:
            return "O⁻"
        if atom_dict.get("is_positive_center") and el == "N" and h >= 2:
            return f"NH{'₂' if h == 2 else '₃'}⁺"
    sub = {0: "", 1: "H", 2: "H₂", 3: "H₃"}.get(h, f"H{h}")
    chg_s = "⁺" if chg > 0 else ("⁻" if chg < 0 else "")
    return f"{el}{sub}{chg_s}"
