"""Peptide-to-CoFold Compiler & 3D Chirality / Ring-Closure Auditor.

Compiles linear, N-methylated, D-amino-acid, non-canonical, and cyclic/stapled peptide designs into:
  - Boltz-2 YAML (MIT)
  - Protenix-v1 JSON (Apache-2.0 open weights ONLY)
  - AlphaFold 3 JSON (`dialect: alphafold3`, `version: 1`)
  - HELM / BILN notation + CRO SPPS synthesis table CSV
  - Optional RDKit-generated `userCCD` mmCIF for custom SMILES monomers (e.g. from clean catalog or Apache-2.0 Ketcher)
"""

from __future__ import annotations

import csv
import io
import json
from typing import Any, Literal

import yaml
from pydantic import BaseModel, Field
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

from figmol.science.structure import AA_3_TO_1, STANDARD_AA, CanonicalComplex

AA_1_TO_3: dict[str, str] = {v: k for k, v in AA_3_TO_1.items() if k in STANDARD_AA}

# Known D-amino-acid CCD codes so 3D chirality audit verifies intended D-chirality as PASS (not false positive!)
D_AA_CCD_CODES = {
    "DAL", "DAR", "DAS", "DCY", "DGL", "DGN", "DHI", "DIL", "DLE", "DLY",
    "MED", "DPN", "DPR", "DSN", "DTH", "DTR", "DTY", "DVA",
}

BRIDGE_IDEAL_BOUNDS: dict[str, tuple[float, float, str, str]] = {
    # bridge_type: (min_dist_A, max_dist_A, default_atom1, default_atom2)
    "disulfide": (1.80, 2.30, "SG", "SG"),
    "thioether": (1.60, 2.10, "C", "SG"),
    "head_to_tail": (1.18, 1.58, "N", "C"),
    "lactam": (1.18, 1.58, "NZ", "CD"),
    "staple": (1.25, 1.75, "CB", "CB"),
}


class PeptideModificationSpec(BaseModel):
    position: int = Field(ge=1, description="1-indexed residue position on the peptide chain")
    ccd_code: str | None = Field(default=None, description="wwPDB CCD 3-letter code (e.g. AIB, MLE, DAL, DPR)")
    custom_smiles: str | None = Field(default=None, description="Optional custom monomer SMILES (e.g. from Ketcher or PubChem)")
    custom_name: str = Field(default="", description="Short label for custom monomer")
    expected_chirality: Literal["L", "D", "achiral", "auto"] = "auto"


class CyclizationBridgeSpec(BaseModel):
    bridge_type: Literal["head_to_tail", "disulfide", "thioether", "lactam", "staple"] = "head_to_tail"
    pos1: int = Field(ge=1)
    pos2: int = Field(ge=1)
    atom1: str | None = None
    atom2: str | None = None


class ReceptorChainSpec(BaseModel):
    id: str = "A"
    sequence: str = Field(min_length=1)


class PeptideDesignSpec(BaseModel):
    name: str = "cyclic_peptide_design"
    peptide_chain_id: str = "B"
    sequence: str = Field(min_length=3, description="Canonical 1-letter scaffold sequence")
    n_term_cap: Literal["none", "ACE", "ClAc"] = "none"
    c_term_cap: Literal["none", "NH2"] = "none"
    modifications: list[PeptideModificationSpec] = Field(default_factory=list)
    bridges: list[CyclizationBridgeSpec] = Field(default_factory=list)
    receptors: list[ReceptorChainSpec] = Field(default_factory=list)


def generate_user_ccd_mmcif(ccd_id: str, smiles: str, name: str = "") -> str:
    """Build a valid minimal wwPDB-style `userCCD` mmCIF block from SMILES via RDKit (BSD-3)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid custom monomer SMILES: {smiles}")
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    if AllChem.EmbedMolecule(mol_h, params) != 0:
        AllChem.Compute2DCoords(mol_h)
    else:
        try:
            AllChem.MMFFOptimizeMolecule(mol_h)
        except Exception:
            pass
    mol_heavy = Chem.RemoveHs(mol_h)
    conf = mol_heavy.GetConformer()
    code = "".join(c for c in ccd_id.upper() if c.isalnum())[:5] or "USR"
    formula = Chem.rdMolDescriptors.CalcMolFormula(mol_heavy)
    mw = Descriptors.MolWt(mol_heavy)

    lines = [
        f"data_{code}",
        f"_chem_comp.id {code}",
        f"_chem_comp.name '{(name or code).replace(chr(39), '')}'",
        "_chem_comp.type 'L-peptide linking'",
        f"_chem_comp.formula '{formula}'",
        f"_chem_comp.formula_weight {mw:.3f}",
        "#",
        "loop_",
        "_chem_comp_atom.comp_id",
        "_chem_comp_atom.atom_id",
        "_chem_comp_atom.type_symbol",
        "_chem_comp_atom.charge",
        "_chem_comp_atom.pdbx_model_Cartn_x_ideal",
        "_chem_comp_atom.pdbx_model_Cartn_y_ideal",
        "_chem_comp_atom.pdbx_model_Cartn_z_ideal",
    ]
    elem_counts: dict[str, int] = {}
    atom_ids: list[str] = []
    for atom in mol_heavy.GetAtoms():
        sym = atom.GetSymbol().upper()
        elem_counts[sym] = elem_counts.get(sym, 0) + 1
        aid = f"{sym}{elem_counts[sym]}"
        atom_ids.append(aid)
        pos = conf.GetAtomPosition(atom.GetIdx())
        lines.append(
            f"{code} {aid} {sym} {atom.GetFormalCharge()} {pos.x:.3f} {pos.y:.3f} {pos.z:.3f}"
        )

    lines.extend(
        [
            "#",
            "loop_",
            "_chem_comp_bond.comp_id",
            "_chem_comp_bond.atom_id_1",
            "_chem_comp_bond.atom_id_2",
            "_chem_comp_bond.value_order",
        ]
    )
    order_map = {1.0: "SING", 1.5: "AROM", 2.0: "DOUB", 3.0: "TRIP"}
    for b in mol_heavy.GetBonds():
        a1 = atom_ids[b.GetBeginAtomIdx()]
        a2 = atom_ids[b.GetEndAtomIdx()]
        bo = order_map.get(b.GetBondTypeAsDouble(), "SING")
        lines.append(f"{code} {a1} {a2} {bo}")
    lines.append("#")
    return "\n".join(lines) + "\n"


def compile_peptide_cofold(spec: PeptideDesignSpec) -> dict[str, Any]:
    """Compile PeptideDesignSpec into Boltz-2 YAML, Protenix-v1 JSON, AF3 JSON, HELM, BILN & CRO synthesis CSV."""
    seq = "".join(c for c in spec.sequence.upper() if c.isalpha())
    n_len = len(seq)
    if n_len < 3:
        raise ValueError("Peptide sequence must contain at least 3 amino acids.")

    # Validate modification positions & generate userCCD blocks for any custom SMILES monomers
    resolved_mods: list[dict[str, Any]] = []
    user_ccds: dict[str, str] = {}
    custom_idx = 0
    for m in sorted(spec.modifications, key=lambda x: x.position):
        if m.position > n_len:
            raise ValueError(f"Modification position {m.position} exceeds peptide length {n_len}.")
        if m.ccd_code:
            code = m.ccd_code.strip().upper()
            resolved_mods.append({"position": m.position, "ccd": code, "custom": False})
        elif m.custom_smiles:
            custom_idx += 1
            code = f"U{custom_idx:02d}"
            user_ccds[code] = generate_user_ccd_mmcif(code, m.custom_smiles, name=m.custom_name or f"Custom_{code}")
            resolved_mods.append({"position": m.position, "ccd": code, "custom": True, "smiles": m.custom_smiles})
        else:
            raise ValueError(f"Modification at position {m.position} must specify either ccd_code or custom_smiles.")

    # Validate cyclization bridges & resolve canonical atom pairs
    is_head_to_tail = False
    bond_constraints: list[dict[str, Any]] = []
    for br in spec.bridges:
        if br.pos1 > n_len or br.pos2 > n_len:
            raise ValueError(f"Bridge ({br.pos1}, {br.pos2}) exceeds peptide length {n_len}.")
        _, _, def_a1, def_a2 = BRIDGE_IDEAL_BOUNDS[br.bridge_type]
        a1 = (br.atom1 or def_a1).upper()
        a2 = (br.atom2 or def_a2).upper()
        if br.bridge_type == "head_to_tail":
            is_head_to_tail = True
        else:
            bond_constraints.append(
                {
                    "bridge_type": br.bridge_type,
                    "chain": spec.peptide_chain_id,
                    "pos1": br.pos1,
                    "atom1": a1,
                    "pos2": br.pos2,
                    "atom2": a2,
                }
            )

    # 1. Boltz-2 YAML (MIT)
    boltz_seqs: list[dict[str, Any]] = []
    for rec in spec.receptors:
        boltz_seqs.append({"protein": {"id": rec.id, "sequence": rec.sequence.strip().upper()}})
    pep_boltz: dict[str, Any] = {"id": spec.peptide_chain_id, "sequence": seq}
    if resolved_mods:
        pep_boltz["modifications"] = [{"position": m["position"], "ccd": m["ccd"]} for m in resolved_mods]
    if is_head_to_tail:
        pep_boltz["cyclic"] = True
    boltz_seqs.append({"protein": pep_boltz})
    boltz_doc: dict[str, Any] = {"version": 1, "sequences": boltz_seqs}
    if bond_constraints:
        boltz_doc["constraints"] = [
            {
                "bond": {
                    "atom1": [bc["chain"], bc["pos1"], bc["atom1"]],
                    "atom2": [bc["chain"], bc["pos2"], bc["atom2"]],
                }
            }
            for bc in bond_constraints
        ]
    boltz2_yaml = yaml.safe_dump(boltz_doc, sort_keys=False, allow_unicode=True)

    # 2. Protenix-v1 JSON (Apache-2.0 compliant v1 schema)
    protenix_entities: list[dict[str, Any]] = []
    for rec in spec.receptors:
        protenix_entities.append({"proteinChain": {"sequence": rec.sequence.strip().upper(), "count": 1}})
    pep_ptx: dict[str, Any] = {"sequence": seq, "count": 1}
    if resolved_mods:
        pep_ptx["modifications"] = [
            {"ptmPosition": m["position"], "ptmType": f"CCD_{m['ccd']}"} for m in resolved_mods
        ]
    protenix_entities.append({"proteinChain": pep_ptx})
    protenix_job: dict[str, Any] = {
        "name": spec.name,
        "schema_target": "protenix_v1_apache2",
        "sequences": protenix_entities,
    }
    if bond_constraints or is_head_to_tail:
        covalent_bonds = [
            {
                "entity1": len(protenix_entities),
                "copy1": 1,
                "position1": bc["pos1"],
                "atom1": bc["atom1"],
                "entity2": len(protenix_entities),
                "copy2": 1,
                "position2": bc["pos2"],
                "atom2": bc["atom2"],
            }
            for bc in bond_constraints
        ]
        if is_head_to_tail:
            covalent_bonds.append(
                {
                    "entity1": len(protenix_entities),
                    "copy1": 1,
                    "position1": 1,
                    "atom1": "N",
                    "entity2": len(protenix_entities),
                    "copy2": 1,
                    "position2": n_len,
                    "atom2": "C",
                }
            )
        protenix_job["covalent_bonds"] = covalent_bonds
    protenix_v1_json = json.dumps([protenix_job], indent=2, ensure_ascii=False)

    # 3. AlphaFold 3 JSON (`dialect: alphafold3`, `version: 1`)
    af3_seqs: list[dict[str, Any]] = []
    for rec in spec.receptors:
        af3_seqs.append({"protein": {"id": rec.id, "sequence": rec.sequence.strip().upper()}})
    pep_af3: dict[str, Any] = {"id": spec.peptide_chain_id, "sequence": seq}
    if resolved_mods:
        pep_af3["modifications"] = [
            {"ptmType": m["ccd"], "ptmPosition": m["position"]} for m in resolved_mods
        ]
    af3_seqs.append({"protein": pep_af3})
    af3_doc: dict[str, Any] = {
        "name": spec.name,
        "dialect": "alphafold3",
        "version": 1,
        "modelSeeds": [1],
        "sequences": af3_seqs,
    }
    bonded_pairs = [
        [[bc["chain"], bc["pos1"], bc["atom1"]], [bc["chain"], bc["pos2"], bc["atom2"]]]
        for bc in bond_constraints
    ]
    if is_head_to_tail:
        bonded_pairs.append([[spec.peptide_chain_id, 1, "N"], [spec.peptide_chain_id, n_len, "C"]])
    if bonded_pairs:
        af3_doc["bondedAtomPairs"] = bonded_pairs
    if user_ccds:
        af3_doc["userCCD"] = "\n".join(user_ccds.values())
    af3_json = json.dumps(af3_doc, indent=2, ensure_ascii=False)

    # 4. HELM & BILN notation + CRO SPPS Synthesis CSV
    mod_by_pos = {m["position"]: m["ccd"] for m in resolved_mods}
    helm_tokens: list[str] = []
    biln_tokens: list[str] = []
    if spec.n_term_cap != "none":
        helm_tokens.append(f"[{spec.n_term_cap}]")
        biln_tokens.append(str(spec.n_term_cap))
    for pos, aa in enumerate(seq, start=1):
        if pos in mod_by_pos:
            tok = f"[{mod_by_pos[pos]}]"
            helm_tokens.append(tok)
            biln_tokens.append(str(mod_by_pos[pos]))
        else:
            helm_tokens.append(aa)
            biln_tokens.append(aa)
    if spec.c_term_cap != "none":
        helm_tokens.append(f"[{spec.c_term_cap}]")
        biln_tokens.append(str(spec.c_term_cap))

    helm_conns: list[str] = []
    if is_head_to_tail:
        helm_conns.append(f"PEPTIDE1,PEPTIDE1,1:R1-{n_len}:R2")
    for br in spec.bridges:
        if br.bridge_type != "head_to_tail":
            helm_conns.append(f"PEPTIDE1,PEPTIDE1,{br.pos1}:R3-{br.pos2}:R3")
    helm = f"PEPTIDE1{{{'.'.join(helm_tokens)}}}${'|'.join(helm_conns)}$$$V2.0"
    biln = "-".join(biln_tokens)

    # Approximate molecular weight (subtracting H2O for head-to-tail/lactam or 2H for disulfide)
    from figmol.science.developability import AA_MASS_DA

    mw_est = sum(AA_MASS_DA.get(aa, 113.0) for aa in seq) + 18.015
    if spec.n_term_cap == "ACE":
        mw_est += 42.037
    elif spec.n_term_cap == "ClAc":
        mw_est += 76.48
    if spec.c_term_cap == "NH2":
        mw_est -= 0.984
    if is_head_to_tail:
        mw_est -= 18.015
    for br in spec.bridges:
        if br.bridge_type == "disulfide":
            mw_est -= 2.016
        elif br.bridge_type == "lactam":
            mw_est -= 18.015

    cro_buf = io.StringIO()
    cw = csv.writer(cro_buf, lineterminator="\n")
    cw.writerow(["Name", "Length", "N_Term", "C_Term", "BILN", "HELM", "Cyclization", "Est_MW_Da", "Target_Purity"])
    cyc_desc = "; ".join(f"{b.bridge_type}({b.pos1}-{b.pos2})" for b in spec.bridges) or "Linear"
    cw.writerow([spec.name, n_len, spec.n_term_cap, spec.c_term_cap, biln, helm, cyc_desc, f"{mw_est:.1f}", ">=95% HPLC"])

    return {
        "name": spec.name,
        "length": n_len,
        "estimated_mw_da": round(mw_est, 1),
        "helm": helm,
        "biln": biln,
        "boltz2_yaml": boltz2_yaml,
        "protenix_v1_json": protenix_v1_json,
        "af3_json": af3_json,
        "user_ccds": user_ccds,
        "cro_synthesis_csv": cro_buf.getvalue(),
        "modifications_resolved": resolved_mods,
        "bridges_resolved": [b.model_dump() for b in spec.bridges],
    }


def audit_folded_peptide(
    cpx: CanonicalComplex,
    peptide_chain: str | None = None,
    expected_spec: PeptideDesignSpec | None = None,
) -> dict[str, Any]:
    """Audit a folded 3D peptide structure for L/D stereocenter inversions and cyclic ring-closure bond strain."""
    st = cpx._gemmi_structure
    if st is None or len(st) == 0:
        raise ValueError("Missing loaded Gemmi structure.")

    ch_id = peptide_chain or cpx.default_partner_chain
    if not ch_id:
        raise ValueError("Could not determine peptide chain to audit.")

    ch_residues = [r for r in cpx.residues if r.chain_auth == ch_id and r.is_polymer]
    if not ch_residues:
        raise ValueError(f"Chain '{ch_id}' has no polymer residues in {cpx.source_path.name}.")

    expected_d_positions: set[int] = set()
    if expected_spec:
        for m in expected_spec.modifications:
            if m.expected_chirality == "D" or (m.ccd_code and m.ccd_code.upper() in D_AA_CCD_CODES):
                expected_d_positions.add(m.position)

    chirality_issues: list[dict[str, Any]] = []
    for r in ch_residues:
        intended_d = (r.resname.upper() in D_AA_CCD_CODES) or (r.label_seq_id in expected_d_positions)
        if r.resname == "GLY" or r.chirality == "achiral":
            continue
        if intended_d and r.chirality == "L":
            chirality_issues.append(
                {
                    "chain": ch_id,
                    "auth_seq_id": r.auth_seq_id,
                    "label_seq_id": r.label_seq_id,
                    "resname": r.resname,
                    "expected": "D",
                    "observed": "L",
                    "severity": "error",
                    "message": f"Intended D-residue {r.resname}{r.auth_seq_id} inverted to L-chirality during folding.",
                }
            )
        elif (not intended_d) and r.resname in STANDARD_AA and r.chirality == "D":
            chirality_issues.append(
                {
                    "chain": ch_id,
                    "auth_seq_id": r.auth_seq_id,
                    "label_seq_id": r.label_seq_id,
                    "resname": r.resname,
                    "expected": "L",
                    "observed": "D",
                    "severity": "error",
                    "message": f"Canonical L-residue {r.resname}{r.auth_seq_id} inverted to D-chirality during folding.",
                }
            )

    # Ring-closure distance verification
    model = st[0]
    gemmi_ch = next((c for c in model if c.name == ch_id), None)
    poly = list(gemmi_ch.get_polymer()) if gemmi_ch else []
    ring_checks: list[dict[str, Any]] = []

    if expected_spec and expected_spec.bridges:
        for br in expected_spec.bridges:
            lo_d, hi_d, def_a1, def_a2 = BRIDGE_IDEAL_BOUNDS[br.bridge_type]
            a1_name = (br.atom1 or def_a1).upper()
            a2_name = (br.atom2 or def_a2).upper()
            if br.pos1 <= len(poly) and br.pos2 <= len(poly):
                r1 = poly[br.pos1 - 1]
                r2 = poly[br.pos2 - 1]
                a1 = next((a for a in r1 if a.name == a1_name), None)
                a2 = next((a for a in r2 if a.name == a2_name), None)
                if a1 and a2:
                    dist = round(float(a1.pos.dist(a2.pos)), 2)
                    ok = lo_d <= dist <= hi_d
                    ring_checks.append(
                        {
                            "bridge_type": br.bridge_type,
                            "site1": f"{r1.name}{r1.seqid.num}.{a1_name}",
                            "site2": f"{r2.name}{r2.seqid.num}.{a2_name}",
                            "distance_a": dist,
                            "expected_range_a": [lo_d, hi_d],
                            "passed": ok,
                            "status": "closed_ok" if ok else ("broken_open" if dist > hi_d else "over_compressed"),
                        }
                    )
                else:
                    ring_checks.append(
                        {
                            "bridge_type": br.bridge_type,
                            "site1": f"pos{br.pos1}.{a1_name}",
                            "site2": f"pos{br.pos2}.{a2_name}",
                            "distance_a": None,
                            "expected_range_a": [lo_d, hi_d],
                            "passed": False,
                            "status": "missing_atom",
                        }
                    )
    else:
        # Auto-inspect detected covalent/repaired cyclic bridges on this chain
        for cb in cpx.covalent_bonds + cpx.repaired_cyclic_bonds:
            if cb.chain1 == ch_id and cb.chain2 == ch_id and abs(cb.auth_seq1 - cb.auth_seq2) >= 2:
                ok = 1.15 <= cb.distance <= 2.35
                ring_checks.append(
                    {
                        "bridge_type": cb.bond_type,
                        "site1": f"{cb.resname1}{cb.auth_seq1}.{cb.atom1}",
                        "site2": f"{cb.resname2}{cb.auth_seq2}.{cb.atom2}",
                        "distance_a": round(cb.distance, 2),
                        "expected_range_a": [1.15, 2.35],
                        "passed": ok,
                        "status": "closed_ok" if ok else "strained",
                    }
                )

    passed = len(chirality_issues) == 0 and all(rc["passed"] for rc in ring_checks)
    return {
        "chain": ch_id,
        "residue_count": len(ch_residues),
        "passed": passed,
        "chirality_issue_count": len(chirality_issues),
        "chirality_issues": chirality_issues,
        "ring_closure_checks": ring_checks,
    }
