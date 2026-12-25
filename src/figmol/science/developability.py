"""Green-light Protein & Peptide Developability Engine (zero GPL, zero non-commercial, SAP patent US9922164B2 avoided).

Computes:
  - Sequence physicochemical descriptors (MW, pI, net charge at pH 5.5/7.4, ε280, GRAVY, aromaticity)
  - Chemical liability / PTM hotspots (deamidation, isomerization, oxidation, N-glycosylation, free Cys, proteolysis)
    cross-referenced with 3D Shrake-Rupley SASA and binding interface membership (for interface-safe mutagenesis!)
  - TAP-inspired static surface patch metrics (PSH, PPC, PNC, SFvCSP via Shrake-Rupley / optional FreeSASA MIT)
    — explicitly avoids MIT/Novartis dynamic SAP mutation patent US9922164B2 (active until 2029-06-19)
  - 3D per-residue surface risk heatmap coordinates/colors for Mol* projection
  - RDKit ligand/peptide bRo5 ADMET descriptors + optional green-light plugin detection (Biopython, FreeSASA, BioPhi, MHCflurry, ADMET-AI)
"""

from __future__ import annotations

import importlib.util
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from scipy.spatial import cKDTree

from figmol.science.ccd_chemistry import build_rdkit_mol_with_ccd
from figmol.science.interactions import InteractionReport
from figmol.science.metrics import _atom_sasa_subset
from figmol.science.structure import (
    AA_3_TO_1,
    HYDROPHOBICITY_KD,
    RESIDUE_CHARGE,
    VDW_RADII,
    CanonicalComplex,
    select_primary_atoms,
)

# Average isotopic residue masses (Da, in-chain = free AA - H2O)
AA_MASS_DA: dict[str, float] = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "Q": 128.1307, "E": 129.1155, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
}

# Standard pKa values (EMBOSS/Bjellqvist-compatible textbook consensus)
PKA_POS = {"N_term": 8.0, "K": 10.5, "R": 12.5, "H": 6.0}
PKA_NEG = {"C_term": 3.1, "D": 3.9, "E": 4.1, "C": 8.3, "Y": 10.1}

# Kyte-Doolittle 1-letter scale
KD_1: dict[str, float] = {AA_3_TO_1[k]: v for k, v in HYDROPHOBICITY_KD.items() if k in AA_3_TO_1}

# Interface-safe conservative substitution hints for chemical liability mitigation
LIABILITY_SUBSTITUTIONS: dict[str, str] = {
    "deamidation_NG": "Replace Asn→Gln/Ser or Gly→Ala/Ser if outside binding interface",
    "deamidation_NS_NT": "Replace Asn→Gln/Asp or Ser/Thr→Ala if solvent-exposed and non-interface",
    "isomerization_DG_DS": "Replace Asp→Glu or Gly/Ser→Ala if outside binding interface",
    "oxidation_M": "Replace Met→Leu/Norleucine (Nle) to eliminate sulfoxide formation",
    "oxidation_W": "Replace exposed non-interface Trp→Phe/Tyr if not driving π-stacking",
    "n_glycosylation": "Disrupt N-X-S/T sequon via Asn→Gln or Ser/Thr→Ala",
    "unpaired_cys": "Replace unpaired Cys→Ser/Ala to prevent disulfide scrambling & covalent aggregation",
    "proteolysis_dibasic": "Replace one basic residue (Lys/Arg→Gln/Ala) or introduce N-Me/D-AA in peptides",
    "integrin_motif": "Disrupt RGD/NGR motif via conservative Asp→Glu or Arg→Lys outside active site",
}


def detect_optional_developability_plugins() -> dict[str, dict[str, Any]]:
    """Probe optional green-light developability libraries (detection-only in current release; built-in engine is active)."""
    specs = {
        "biopython": ("Bio", "LicenseRef-Biopython-License-Agreement", "Sequence physicochemical stats"),
        "freesasa": ("freesasa", "MIT", "C-accelerated SASA engine"),
        "biophi": ("biophi", "MIT", "Antibody OASis humanness & Sapiens humanization"),
        "mhcflurry": ("mhcflurry", "Apache-2.0", "MHC-I peptide presentation / immunogenicity"),
        "admet_ai": ("admet_ai", "MIT", "Small-molecule / peptide ADMET neural predictors"),
    }
    out: dict[str, dict[str, Any]] = {}
    for key, (mod_name, lic, role) in specs.items():
        installed = importlib.util.find_spec(mod_name) is not None
        out[key] = {
            "installed": installed,
            "invoked": False,
            "active_engine": "builtin_cleanroom_developability",
            "license": lic,
            "role": role,
        }
    return out


def compute_net_charge(sequence: str, ph: float = 7.4, disulfide_cys_count: int = 0, is_cyclic: bool = False) -> float:
    """Henderson-Hasselbalch net formal charge at specified pH (omits N/C termini for head-to-tail macrocycles)."""
    seq = sequence.upper().strip()
    if not seq:
        return 0.0
    pos = 0.0 if is_cyclic else (1.0 / (1.0 + 10.0 ** (ph - PKA_POS["N_term"])))
    for aa in ("K", "R", "H"):
        cnt = seq.count(aa)
        if cnt:
            pos += cnt / (1.0 + 10.0 ** (ph - PKA_POS[aa]))
    neg = 0.0 if is_cyclic else (1.0 / (1.0 + 10.0 ** (PKA_NEG["C_term"] - ph)))
    for aa in ("D", "E", "Y"):
        cnt = seq.count(aa)
        if cnt:
            neg += cnt / (1.0 + 10.0 ** (PKA_NEG[aa] - ph))
    free_cys = max(0, seq.count("C") - disulfide_cys_count)
    if free_cys:
        neg += free_cys / (1.0 + 10.0 ** (PKA_NEG["C"] - ph))
    return round(pos - neg, 2)


def compute_isoelectric_point(sequence: str, disulfide_cys_count: int = 0, is_cyclic: bool = False) -> float:
    """Bisection solver for theoretical pI."""
    if not sequence.strip():
        return 7.0
    lo, hi = 1.0, 14.0
    for _ in range(36):
        mid = 0.5 * (lo + hi)
        if compute_net_charge(sequence, ph=mid, disulfide_cys_count=disulfide_cys_count, is_cyclic=is_cyclic) > 0:
            lo = mid
        else:
            hi = mid
    return round(0.5 * (lo + hi), 2)


def compute_sequence_physicochem(sequence: str, disulfide_cys_count: int = 0, is_cyclic: bool = False) -> dict[str, Any]:
    """Compute core green-light sequence physicochemical properties."""
    seq = "".join(ch for ch in sequence.upper() if ch in AA_MASS_DA)
    if not seq:
        return {
            "length": 0,
            "mw_da": 0.0,
            "pi": 7.0,
            "charge_ph74": 0.0,
            "charge_ph55": 0.0,
            "gravy": 0.0,
            "aromaticity_pct": 0.0,
            "extinction_coeff_reduced": 0,
            "extinction_coeff_oxidized": 0,
        }
    mw = sum(AA_MASS_DA[aa] for aa in seq) + (0.0 if is_cyclic else 18.01528)
    gravy = sum(KD_1.get(aa, 0.0) for aa in seq) / len(seq)
    arom = 100.0 * sum(1 for aa in seq if aa in ("F", "W", "Y")) / len(seq)
    n_w = seq.count("W")
    n_y = seq.count("Y")
    ext_red = n_w * 5500 + n_y * 1490
    ext_ox = ext_red + (disulfide_cys_count // 2) * 125
    return {
        "length": len(seq),
        "mw_da": round(mw, 1),
        "pi": compute_isoelectric_point(seq, disulfide_cys_count=disulfide_cys_count, is_cyclic=is_cyclic),
        "charge_ph74": compute_net_charge(seq, ph=7.4, disulfide_cys_count=disulfide_cys_count, is_cyclic=is_cyclic),
        "charge_ph55": compute_net_charge(seq, ph=5.5, disulfide_cys_count=disulfide_cys_count, is_cyclic=is_cyclic),
        "gravy": round(gravy, 3),
        "aromaticity_pct": round(arom, 1),
        "extinction_coeff_reduced": ext_red,
        "extinction_coeff_oxidized": ext_ox,
    }


def _risk_color_hex(score: float) -> str:
    """Map normalized 0..1 developability risk score to clean publication 3D surface tint."""
    if score >= 0.75:
        return "#DC2626"  # High risk red
    if score >= 0.45:
        return "#F59E0B"  # Moderate amber
    if score >= 0.20:
        return "#38BDF8"  # Mild sky
    return "#E2E8F0"      # Clean slate


def assess_developability(
    cpx: CanonicalComplex,
    report: InteractionReport | None = None,
    target_chain: str | None = None,
) -> dict[str, Any]:
    """Run full green-light developability assessment on a chain (defaults to partner/designed binder, else receptor).

    COMPLIANCE NOTICE:
      - Explicitly avoids MIT/Novartis dynamic SAP patent US9922164B2 (active until 2029-06-19).
      - Uses static Shrake-Rupley SASA + TAP-inspired PSH/PPC/PNC/SFvCSP patch descriptors (BSD-3/MIT clean-room).
    """
    st = cpx._gemmi_structure
    if st is None or len(st) == 0:
        raise ValueError("CanonicalComplex has no loaded Gemmi structure.")

    # Choose chain to evaluate: explicit target_chain -> designed partner polymer -> receptor polymer
    chosen_ch_summary = None
    if target_chain:
        chosen_ch_summary = next((c for c in cpx.chains if c.auth_asym_id == target_chain and c.polymer_length > 0), None)
    if chosen_ch_summary is None and cpx.default_partner_chain:
        chosen_ch_summary = next(
            (c for c in cpx.chains if c.auth_asym_id == cpx.default_partner_chain and c.polymer_length > 0), None
        )
    if chosen_ch_summary is None and cpx.default_receptor_chain:
        chosen_ch_summary = next(
            (c for c in cpx.chains if c.auth_asym_id == cpx.default_receptor_chain and c.polymer_length > 0), None
        )
    if chosen_ch_summary is None:
        chosen_ch_summary = next((c for c in cpx.chains if c.polymer_length > 0), None)

    chain_id = chosen_ch_summary.auth_asym_id if chosen_ch_summary else ""
    model = st[0]
    gemmi_ch = next((ch for ch in model if ch.name == chain_id), None)

    # Identify covalently bridged Cys vs true Disulf Cys (preserving Kabat insertion codes!)
    bonded_cys_seqs: set[tuple[int, str]] = set()
    disulf_cys_seqs: set[tuple[int, str]] = set()
    for cb in cpx.covalent_bonds + cpx.repaired_cyclic_bonds:
        if cb.chain1 == chain_id and cb.resname1 == "CYS":
            k1 = (cb.auth_seq1, cb.icode1.strip())
            bonded_cys_seqs.add(k1)
            if cb.bond_type == "Disulf":
                disulf_cys_seqs.add(k1)
        if cb.chain2 == chain_id and cb.resname2 == "CYS":
            k2 = (cb.auth_seq2, cb.icode2.strip())
            bonded_cys_seqs.add(k2)
            if cb.bond_type == "Disulf":
                disulf_cys_seqs.add(k2)

    # Interface residue set with insertion code awareness
    interface_seqs: set[tuple[int, str]] = set()
    if report is not None:
        for r in report.interface_partner_residues + report.interface_receptor_residues:
            if r["chain"] == chain_id:
                interface_seqs.add((int(r["auth_seq_id"]), str(r.get("icode") or "").strip()))

    # Compute per-residue SASA strictly in THERAPEUTIC ENTITY context (target chain + ONLY its closest physically
    # paired Fab VH/VL mate within 8 Å, EXCLUDING antigen and unrelated Fab copies in multi-Fab assemblies!)
    entity_chain_ids: set[str] = {chain_id}
    if chosen_ch_summary is not None and chosen_ch_summary.role in ("antibody_vh", "antibody_vl") and gemmi_ch is not None:
        mate_role = "antibody_vl" if chosen_ch_summary.role == "antibody_vh" else "antibody_vh"
        cand_mates = [ch_s.auth_asym_id for ch_s in cpx.chains if ch_s.role == mate_role and ch_s.auth_asym_id != chain_id]
        if len(cand_mates) == 1:
            entity_chain_ids.add(cand_mates[0])
        elif len(cand_mates) > 1:
            src_pts = np.array(
                [[a.pos.x, a.pos.y, a.pos.z] for r in gemmi_ch.get_polymer() for a in select_primary_atoms(r)],
                dtype=float,
            )
            if len(src_pts) > 0:
                src_tree = cKDTree(src_pts)
                best_mate: tuple[float, str] | None = None
                for m_cid in cand_mates:
                    m_ch = next((ch for ch in model if ch.name == m_cid), None)
                    if m_ch is None:
                        continue
                    m_pts = np.array(
                        [[a.pos.x, a.pos.y, a.pos.z] for r in m_ch.get_polymer() for a in select_primary_atoms(r)],
                        dtype=float,
                    )
                    if len(m_pts) == 0:
                        continue
                    dists, _ = src_tree.query(m_pts, k=1)
                    d_min = float(np.min(dists))
                    if d_min <= 8.0 and (best_mate is None or d_min < best_mate[0]):
                        best_mate = (d_min, m_cid)
                if best_mate is not None:
                    entity_chain_ids.add(best_mate[1])
    entity_coords_list: list[list[float]] = []
    entity_radii_list: list[float] = []
    complex_coords_list: list[list[float]] = []
    complex_radii_list: list[float] = []
    for ch_all in model:
        for r_all in ch_all:
            if r_all.is_water():
                continue
            for a_all in select_primary_atoms(r_all):
                pt = [a_all.pos.x, a_all.pos.y, a_all.pos.z]
                rad = VDW_RADII.get(a_all.element.name.upper(), 1.70)
                complex_coords_list.append(pt)
                complex_radii_list.append(rad)
                if ch_all.name in entity_chain_ids:
                    entity_coords_list.append(pt)
                    entity_radii_list.append(rad)

    res_entries: list[dict[str, Any]] = []
    if gemmi_ch is not None:
        poly = list(gemmi_ch.get_polymer())
        all_coords: list[list[float]] = []
        all_radii: list[float] = []
        atom_res_idx: list[int] = []
        for idx, r in enumerate(poly):
            prim = select_primary_atoms(r)
            for a in prim:
                all_coords.append([a.pos.x, a.pos.y, a.pos.z])
                all_radii.append(VDW_RADII.get(a.element.name.upper(), 1.70))
                atom_res_idx.append(idx)

        res_sasa = np.zeros(len(poly), dtype=float)
        res_cpx_sasa = np.zeros(len(poly), dtype=float)
        if all_coords:
            c_arr = np.array(all_coords, dtype=float)
            r_arr = np.array(all_radii, dtype=float)
            ent_arr = np.array(entity_coords_list, dtype=float) if entity_coords_list else c_arr
            ent_r_arr = np.array(entity_radii_list, dtype=float) if entity_radii_list else r_arr
            a_sasa = _atom_sasa_subset(c_arr, r_arr, ent_arr, ent_r_arr, probe_radius=1.4)
            cpx_arr = np.array(complex_coords_list, dtype=float) if complex_coords_list else ent_arr
            cpx_r_arr = np.array(complex_radii_list, dtype=float) if complex_radii_list else ent_r_arr
            a_cpx_sasa = _atom_sasa_subset(c_arr, r_arr, cpx_arr, cpx_r_arr, probe_radius=1.4)
            for ai, ridx in enumerate(atom_res_idx):
                res_sasa[ridx] += float(a_sasa[ai])
                res_cpx_sasa[ridx] += float(a_cpx_sasa[ai])

        for idx, r in enumerate(poly):
            prim = select_primary_atoms(r)
            if not prim:
                continue
            ca = next((a for a in prim if a.name == "CA"), prim[0])
            aa1 = AA_3_TO_1.get(r.name, "X")
            ic = r.seqid.icode.strip()
            res_entries.append(
                {
                    "index": idx,
                    "chain": chain_id,
                    "auth_seq_id": int(r.seqid.num),
                    "icode": ic,
                    "resname": r.name,
                    "aa1": aa1,
                    "sasa_a2": round(float(res_sasa[idx]), 1),
                    "complex_sasa_a2": round(float(res_cpx_sasa[idx]), 1),
                    "coord": [round(ca.pos.x, 3), round(ca.pos.y, 3), round(ca.pos.z, 3)],
                    "in_interface": (int(r.seqid.num), ic) in interface_seqs,
                    "hydrophobicity": HYDROPHOBICITY_KD.get(r.name, 0.0),
                    "charge": RESIDUE_CHARGE.get(r.name, 0.0),
                }
            )

    seq_str = "".join(e["aa1"] for e in res_entries)
    is_cyc_chain = bool(chosen_ch_summary and chosen_ch_summary.is_cyclic)
    phys = compute_sequence_physicochem(seq_str, disulfide_cys_count=len(disulf_cys_seqs), is_cyclic=is_cyc_chain)

    # 1. Chemical Liability / PTM Hotspot Scan cross-referenced with 3D SASA & Interface status (icode-safe!)
    liabilities: list[dict[str, Any]] = []
    res_liability_sev: dict[tuple[int, str], float] = {}

    def _add_liab(idx: int, kind: str, motif: str, base_sev: str, note: str, key_sub: str) -> None:
        e = res_entries[idx]
        exposed = e["sasa_a2"] >= 20.0
        # Buried chemical liabilities are downgraded to low risk; exposed ones stay high/medium
        sev = base_sev if exposed else "low"
        sev_num = {"high": 0.9, "medium": 0.55, "low": 0.25}[sev]
        rk_l = (int(e["auth_seq_id"]), str(e.get("icode") or "").strip())
        res_liability_sev[rk_l] = max(res_liability_sev.get(rk_l, 0.0), sev_num)
        liabilities.append(
            {
                "kind": kind,
                "motif": motif,
                "severity": sev,
                "chain": e["chain"],
                "auth_seq_id": e["auth_seq_id"],
                "resname": e["resname"],
                "sasa_a2": e["sasa_a2"],
                "solvent_exposed": exposed,
                "in_interface": e["in_interface"],
                "coord": e["coord"],
                "note": note,
                "mitigation": (
                    "Interface residue — do not mutate aggressively; verify binding impact first."
                    if e["in_interface"]
                    else LIABILITY_SUBSTITUTIONS.get(key_sub, "Consider conservative surface substitution.")
                ),
            }
        )

    def _are_contiguous(a_ent: dict[str, Any], b_ent: dict[str, Any]) -> bool:
        """Verify consecutive residues aren't separated by a missing loop / chain break."""
        d_seq = b_ent["auth_seq_id"] - a_ent["auth_seq_id"]
        if d_seq in (0, 1):
            return True
        # Also allow physical CA-CA continuity <= 4.3 Å for non-standard numbering jumps
        return float(np.linalg.norm(np.array(a_ent["coord"]) - np.array(b_ent["coord"]))) <= 4.3

    n_res = len(res_entries)
    for i, e in enumerate(res_entries):
        aa = e["aa1"]
        has_n1 = i + 1 < n_res and _are_contiguous(e, res_entries[i + 1])
        has_n2 = has_n1 and i + 2 < n_res and _are_contiguous(res_entries[i + 1], res_entries[i + 2])
        nxt = res_entries[i + 1]["aa1"] if has_n1 else ""
        nxt2 = res_entries[i + 2]["aa1"] if has_n2 else ""
        if aa == "N" and nxt == "G":
            _add_liab(i, "deamidation", "NG", "high", "Canonical rapid Asn-Gly deamidation site.", "deamidation_NG")
        elif aa == "N" and nxt in ("S", "T", "H"):
            _add_liab(i, "deamidation", f"N{nxt}", "medium", f"Moderate Asn-{nxt} deamidation risk.", "deamidation_NS_NT")
        if aa == "D" and nxt in ("G", "S", "T", "D"):
            _add_liab(
                i,
                "isomerization",
                f"D{nxt}",
                "high" if nxt in ("G", "S") else "medium",
                f"Asp-{nxt} isoAsp isomerization hotspot.",
                "isomerization_DG_DS",
            )
        if aa == "M" and e["sasa_a2"] >= 25.0:
            _add_liab(i, "oxidation", "M", "medium", "Solvent-exposed Met susceptible to oxidation.", "oxidation_M")
        if aa == "W" and e["sasa_a2"] >= 45.0:
            _add_liab(i, "oxidation", "W", "medium", "Highly exposed Trp susceptible to photo-oxidation.", "oxidation_W")
        if aa == "N" and nxt != "P" and nxt2 in ("S", "T") and nxt:
            _add_liab(i, "n_glycosylation", f"N{nxt}{nxt2}", "high", "Canonical N-linked glycosylation sequon.", "n_glycosylation")
        if aa == "C" and (e["auth_seq_id"], e["icode"]) not in bonded_cys_seqs:
            _add_liab(i, "unpaired_cys", "C", "high", "Unpaired free Cysteine thiol (aggregation/scrambling risk).", "unpaired_cys")
        if aa in ("K", "R") and nxt in ("K", "R"):
            _add_liab(i, "proteolysis", f"{aa}{nxt}", "low", "Dibasic proteolytic cleavage motif.", "proteolysis_dibasic")
        if (aa == "R" and nxt == "G" and nxt2 == "D") or (aa == "N" and nxt == "G" and nxt2 == "R"):
            _add_liab(i, "integrin_motif", f"{aa}{nxt}{nxt2}", "medium", "Cell-adhesion / integrin-binding tripeptide motif.", "integrin_motif")

    # 2. TAP-inspired Static 3D Surface Patch Descriptors (PSH / PPC / PNC / SFvCSP — NOT MIT dynamic SAP!)
    # Uses static exposed-surface pairwise neighborhood sums within 7.5 Å (Raybould et al. TAP-style static descriptors)
    exposed_entries = [e for e in res_entries if e["sasa_a2"] >= 15.0]
    psh_total = 0.0
    ppc_total = 0.0
    pnc_total = 0.0
    per_res_patch: dict[tuple[int, str], tuple[float, float]] = {}

    if len(exposed_entries) >= 2:
        pts = np.array([e["coord"] for e in exposed_entries], dtype=float)
        tree = cKDTree(pts)
        nbrs_list = tree.query_ball_point(pts, r=7.5)
        for i, ei in enumerate(exposed_entries):
            hi = max(0.0, ei["hydrophobicity"])
            qi = ei["charge"]
            local_h = 0.0
            local_q = 0.0
            for j in nbrs_list[i]:
                if i == j:
                    continue
                ej = exposed_entries[j]
                d = max(3.5, float(np.linalg.norm(pts[i] - pts[j])))
                hj = max(0.0, ej["hydrophobicity"])
                qj = ej["charge"]
                if hi > 0.5 and hj > 0.5:
                    contrib = (hi * hj) / d
                    local_h += contrib
                    psh_total += 0.5 * contrib
                if qi > 0 and qj > 0:
                    cpos = (qi * qj) / d
                    local_q += cpos
                    ppc_total += 0.5 * cpos
                elif qi < 0 and qj < 0:
                    cneg = (abs(qi) * abs(qj)) / d
                    local_q -= cneg
                    pnc_total += 0.5 * cneg
            per_res_patch[(int(ei["auth_seq_id"]), str(ei.get("icode") or "").strip())] = (round(local_h, 2), round(local_q, 2))

    # Charge symmetry product proxy
    net_pos = sum(1 for e in exposed_entries if e["charge"] > 0)
    net_neg = sum(1 for e in exposed_entries if e["charge"] < 0)
    sfvcsp_proxy = round(float((net_pos - net_neg) * (net_pos + net_neg)) / max(1, len(exposed_entries)), 2)

    # 3. 3D Surface Risk Heatmap payload (for Mol* color projection, Kabat icode-safe!)
    heatmap_residues: list[dict[str, Any]] = []
    for e in res_entries:
        rk_e = (int(e["auth_seq_id"]), str(e.get("icode") or "").strip())
        lh, lq = per_res_patch.get(rk_e, (0.0, 0.0))
        lsev = res_liability_sev.get(rk_e, 0.0)
        h_norm = min(1.0, lh / 8.0)
        q_norm = min(1.0, abs(lq) / 2.0)
        risk = round(max(lsev, 0.7 * h_norm + 0.3 * q_norm), 2)
        heatmap_residues.append(
            {
                "chain": e["chain"],
                "auth_seq_id": e["auth_seq_id"],
                "icode": rk_e[1],
                "resname": e["resname"],
                "sasa_a2": e["sasa_a2"],
                "in_interface": e["in_interface"],
                "hydrophobic_patch_local": lh,
                "charge_patch_local": lq,
                "liability_risk": round(lsev, 2),
                "risk_score": risk,
                "color_hex": _risk_color_hex(risk),
            }
        )

    high_risk_residues = [
        f"{r['chain']}:{r['auth_seq_id']}{r['icode']}" for r in heatmap_residues if r["risk_score"] >= 0.55
    ][:30]

    # 4. Small-molecule / ligand ADMET descriptors via RDKit if partner is a ligand
    ligand_admet: dict[str, Any] | None = None
    if cpx.partner_kind == "ligand" and cpx.default_partner_chain and cpx.default_partner_resname:
        for ch in model:
            if ch.name != cpx.default_partner_chain:
                continue
            for r in ch:
                if r.name == cpx.default_partner_resname:
                    prim_lig = select_primary_atoms(r)
                    ratoms = [
                        {
                            "atom_name": a.name,
                            "element": a.element.name.upper(),
                            "coord": [a.pos.x, a.pos.y, a.pos.z],
                            "resname": r.name,
                        }
                        for a in prim_lig
                    ]
                    mol = build_rdkit_mol_with_ccd(ratoms, resname=r.name, embedded_ccd=cpx.embedded_ccd_bonds)
                    if mol is not None:
                        mw = float(Descriptors.MolWt(mol))
                        logp = float(Descriptors.MolLogP(mol))
                        tpsa = float(rdMolDescriptors.CalcTPSA(mol))
                        hbd = int(rdMolDescriptors.CalcNumHBD(mol))
                        hba = int(rdMolDescriptors.CalcNumHBA(mol))
                        rot = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
                        ro5_violations = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
                        bro5_ok = mw <= 1000 and -2 <= logp <= 7.5 and tpsa <= 250 and hbd <= 6 and rot <= 20
                        ligand_admet = {
                            "resname": r.name,
                            "smiles": Chem.MolToSmiles(mol),
                            "mw_da": round(mw, 2),
                            "clogp": round(logp, 2),
                            "tpsa_a2": round(tpsa, 1),
                            "hbd": hbd,
                            "hba": hba,
                            "rotatable_bonds": rot,
                            "lipinski_ro5_violations": ro5_violations,
                            "bro5_compliant": bro5_ok,
                        }
                    break

    # Normalize patch scores per exposed residue so 10-aa peptides and 500-aa receptors remain directly comparable!
    n_exp = max(1, len(exposed_entries))
    psh_per_res = round(psh_total / n_exp, 3)
    ppc_per_res = round(ppc_total / n_exp, 3)
    pnc_per_res = round(pnc_total / n_exp, 3)

    # Overall traffic-light developability verdict using length-normalized thresholds
    high_liabs = sum(1 for x in liabilities if x["severity"] == "high")
    med_liabs = sum(1 for x in liabilities if x["severity"] == "medium")
    flags: list[str] = []
    if high_liabs > 0:
        flags.append(f"{high_liabs} high-severity solvent-exposed PTM/Cys liability hotspot(s)")
    if psh_per_res > 0.75:
        flags.append(f"Elevated normalized surface hydrophobic patch density (PSH/res={psh_per_res:.2f}, total={psh_total:.1f})")
    if ppc_per_res > 0.05:
        flags.append(f"Elevated positive surface charge patch density (PPC/res={ppc_per_res:.3f})")
    if phys["length"] > 0 and (phys["pi"] >= 9.5 or phys["pi"] <= 4.5):
        flags.append(f"Extreme theoretical pI ({phys['pi']:.2f}) may affect formulation solubility")

    overall = "GREEN" if (high_liabs == 0 and len(flags) == 0) else ("AMBER" if high_liabs <= 2 else "RED")

    return {
        "chain": chain_id,
        "role": chosen_ch_summary.role if chosen_ch_summary else "unknown",
        "overall_status": overall,
        "flags": flags,
        "compliance_guard": {
            "sap_patent_avoided": "PATENT-SAP-US9922164B2 (MIT/Novartis SAP mutation formula NOT implemented before 2029-06-19)",
            "sasa_context": "therapeutic_entity_only (partner excluded so paratope PTM hotspots remain visible; complex_sasa_a2 also computed)",
            "surface_patch_method": "Static therapeutic-entity Shrake-Rupley SASA + length-normalized TAP-inspired PSH/PPC/PNC/SFvCSP proxy (MIT/BSD clean-room)",
            "gpl_or_noncommercial_used": False,
        },
        "physicochem": phys,
        "tap_surface_patches": {
            "exposed_residue_count": len(exposed_entries),
            "psh_proxy": round(psh_total, 2),
            "psh_per_exposed_res": psh_per_res,
            "ppc_proxy": round(ppc_total, 2),
            "ppc_per_exposed_res": ppc_per_res,
            "pnc_proxy": round(pnc_total, 2),
            "pnc_per_exposed_res": pnc_per_res,
            "sfvcsp_proxy": sfvcsp_proxy,
        },
        "liabilities": liabilities,
        "liability_summary": {
            "high": high_liabs,
            "medium": med_liabs,
            "low": sum(1 for x in liabilities if x["severity"] == "low"),
            "total": len(liabilities),
        },
        "ligand_admet": ligand_admet,
        "permeability_radar": report.permeability_radar if report else {},
        "surface_heatmap": {
            "high_risk_residues": high_risk_residues,
            "residues": heatmap_residues,
        },
        "optional_plugins": detect_optional_developability_plugins(),
    }
