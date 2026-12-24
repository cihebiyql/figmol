"""Read-only adapter for local verified peptide chemical modification SQLite databases (strictly mode=ro)."""

from __future__ import annotations

import os
import sqlite3
from pathlib import Path
from typing import Any

import yaml

from figmol.science.interactions import InteractionReport
from figmol.science.structure import CanonicalComplex

VALIDATION_ORDER = {
    "Approved Drug": 1,
    "已上市药物验证": 1,
    "Clinical": 2,
    "临床阶段验证": 2,
    "In Vivo": 3,
    "动物体内验证": 3,
    "In Cellulo": 4,
    "细胞功能或透膜验证": 4,
    "In Vitro": 5,
    "体外合成与活性/稳定性验证": 5,
}

RESIDUE_SITE_KEYWORDS = {
    "LYS": ["Lys", "ε-NH2", "侧链胺", "脂化", "酰化", "K", "内酰胺"],
    "CYS": ["Cys", "硫醇", "二硫", "硫醚", "双环", "TBMB", "CLIPS", "C"],
    "ASP": ["Asp", "羧基", "内酰胺", "D"],
    "GLU": ["Glu", "羧基", "内酰胺", "E"],
    "TYR": ["Tyr", "酚羟基", "Y"],
    "TRP": ["Trp", "吲哚", "W"],
    "SER": ["Ser", "羟基", "糖基化", "S"],
    "THR": ["Thr", "羟基", "糖基化", "T"],
    "ALA": ["订书", "stapling", "Aib", "N-甲基化", "D-氨基酸", "骨架"],
    "PHE": ["卤代", "Nal", "Bip", "芳环", "N-甲基化", "骨架"],
    "LEU": ["N-甲基化", "D-氨基酸", "骨架"],
    "VAL": ["N-甲基化", "D-氨基酸", "骨架"],
    "PRO": ["Pro", "Hyp", "Pip", "构象"],
}


class ModificationCatalogAdapter:
    """Strictly read-only SQLite adapter (file:...?mode=ro) for local peptide modification DBs."""

    def __init__(self, db_dir: Path | None = None) -> None:
        env_dir = os.environ.get("FIGMOL_MOD_DB_DIR")
        self.db_dir: Path | None = db_dir or (Path(env_dir).expanduser() if env_dir else None)
        self.merged_db: Path | None = (self.db_dir / "peptide_chem_mod_db.sqlite") if self.db_dir else None
        self.scout_db: Path | None = (self.db_dir / "peptide_modifications.sqlite") if self.db_dir else None

    @property
    def available(self) -> bool:
        return bool((self.merged_db and self.merged_db.exists()) or (self.scout_db and self.scout_db.exists()))

    def _connect_ro(self, path: Path) -> sqlite3.Connection:
        # Strict OS-level read-only URI connection — impossible to mutate original DB
        uri = f"file:{path.as_posix()}?mode=ro"
        con = sqlite3.connect(uri, uri=True)
        con.row_factory = sqlite3.Row
        return con

    def stats(self) -> dict[str, Any]:
        # Never expose local filesystem db_dir paths in UI/API payloads
        info: dict[str, Any] = {"available": self.available}
        if self.merged_db and self.merged_db.exists():
            with self._connect_ro(self.merged_db) as con:
                info["merged_modifications"] = con.execute("SELECT COUNT(*) FROM modifications").fetchone()[0]
                info["source_distillations"] = con.execute("SELECT COUNT(*) FROM source_distillations").fetchone()[0]
        if self.scout_db and self.scout_db.exists():
            with self._connect_ro(self.scout_db) as con:
                info["scout_methods"] = con.execute("SELECT COUNT(*) FROM modification_methods").fetchone()[0]
                info["verified_structures"] = con.execute("SELECT COUNT(*) FROM verified_structures").fetchone()[0]
                info["unimod_crossref"] = con.execute("SELECT COUNT(*) FROM unimod_crossref").fetchone()[0]
        return info

    def suggest_for_residue(
        self,
        cpx: CanonicalComplex,
        report: InteractionReport,
        chain: str,
        auth_seq_id: int,
        goal: str = "",
        limit: int = 8,
    ) -> dict[str, Any]:
        """Recommend experimentally validated modifications + 3D interface clash/salt-bridge warning."""
        res = cpx.lookup_residue(chain, auth_seq_id)
        if res is None:
            raise KeyError(f"Residue {chain}:{auth_seq_id} not found in {cpx.source_path.name}")

        # 3D Interface Checkup ("人话体检卡")
        involved_contacts = [
            c for c in report.contacts
            if (c.partner_chain == chain and c.partner_auth_seq == auth_seq_id)
            or (c.receptor_chain == chain and c.receptor_auth_seq == auth_seq_id)
        ]
        strong_polar = [c for c in involved_contacts if c.kind in ("HBond", "SaltBridge", "PiStacking", "CovalentBridge")]
        risk_level = "HIGH" if strong_polar else ("MEDIUM" if involved_contacts else "LOW")
        if strong_polar:
            summary_c = ", ".join(
                f"{c.kind}({c.receptor_resname}{c.receptor_auth_seq}, {c.distance:.1f} Å)"
                for c in strong_polar[:3]
            )
            warning = (
                f"高风险结合关键位点：{res.resname}{auth_seq_id} 参与 {len(strong_polar)} 条核心界面互作（{summary_c}）。"
                f"直接引入大体积脂链/PEG 极可能破坏结合亲和力，建议仅做保守微调或改选溶剂暴露的非界面位点。"
            )
        elif involved_contacts:
            warning = f"中风险界面边缘位点：{res.resname}{auth_seq_id} 存在疏水接触，适合保守非天然氨基酸替换或构象锁定，慎加长链。"
        else:
            warning = f"低风险溶剂暴露位点：{res.resname}{auth_seq_id} 未直接参与受体核心互作，适合作为长效脂化/PEG/偶联手柄挂载点。"

        if not self.available:
            return {
                "residue": {"chain": chain, "resname": res.resname, "auth_seq_id": auth_seq_id, "label_seq_id": res.label_seq_id},
                "risk_level": risk_level,
                "interface_warning": warning,
                "involved_contacts": [c.to_dict() for c in involved_contacts],
                "recommendations": [],
                "db_available": False,
            }

        site_terms = RESIDUE_SITE_KEYWORDS.get(res.resname, ["骨架", "N-甲基化", "环化", "D-氨基酸"])
        goal_tokens = [t.strip() for t in goal.replace("，", " ").replace(",", " ").split() if t.strip()]

        recs: list[dict[str, Any]] = []
        if self.merged_db and self.merged_db.exists():
            with self._connect_ro(self.merged_db) as con:
                rows = con.execute(
                    "SELECT mod_id, category, subcategory, method_name_zh, method_name_en, chemical_mechanism, "
                    "structural_change_or_smiles, primary_goal, validation_level, quantitative_evidence, "
                    "tradeoffs_and_pitfalls, representative_molecules, citation_or_patent_no, year "
                    "FROM modifications"
                ).fetchall()
                scored: list[tuple[float, dict[str, Any]]] = []
                for row in rows:
                    blob = " ".join(str(row[k] or "") for k in row.keys()).lower()  # noqa: SIM118
                    score = 0.0
                    for st in site_terms:
                        if st.lower() in blob:
                            score += 3.0
                    for gt in goal_tokens:
                        if gt.lower() in blob:
                            score += 5.0
                    vrank = VALIDATION_ORDER.get(str(row["validation_level"] or ""), 5)
                    score += (6 - vrank) * 1.2
                    if score > 3.5:
                        scored.append((score, dict(row)))
                scored.sort(key=lambda x: -x[0])
                recs = [item for _, item in scored[:limit]]

        # Enrich with CCD / SMILES lookup from scout_db if available
        ccd_matches: list[dict[str, Any]] = []
        if self.scout_db and self.scout_db.exists():
            with self._connect_ro(self.scout_db) as con:
                for row in con.execute(
                    "SELECT struct_key, source, code_or_cid, name, smiles FROM verified_structures WHERE source='RCSB_PDB_ChemComp' LIMIT 12"
                ).fetchall():
                    ccd_matches.append(dict(row))

        return {
            "residue": {
                "chain": chain,
                "resname": res.resname,
                "auth_seq_id": auth_seq_id,
                "label_seq_id": res.label_seq_id,
                "chirality": res.chirality,
            },
            "risk_level": risk_level,
            "interface_warning": warning,
            "involved_contacts": [c.to_dict() for c in involved_contacts[:8]],
            "recommendations": recs,
            "verified_ccd_samples": ccd_matches[:6],
            "db_available": True,
        }

    def export_boltz2_yaml(
        self,
        cpx: CanonicalComplex,
        chain: str,
        auth_seq_id: int,
        ccd_code: str = "AIB",
        ligand_smiles: str | None = None,
        covalent_atom: str = "NZ",
    ) -> str:
        """Generate a clean, zero-typo Boltz-2 YAML input for a modified peptide + receptor co-folding job."""
        res = cpx.lookup_residue(chain, auth_seq_id)
        if res is None:
            raise KeyError(f"Residue {chain}:{auth_seq_id} not found.")
        sequences: list[dict[str, Any]] = []
        for ch in cpx.chains:
            if ch.polymer_length <= 0:
                continue
            entry: dict[str, Any] = {"id": ch.auth_asym_id, "sequence": ch.sequence}
            if ch.auth_asym_id == chain:
                if not ligand_smiles:
                    entry["modifications"] = [{"position": res.label_seq_id, "ccd": ccd_code.upper()}]
                if ch.is_cyclic:
                    entry["cyclic"] = True
            sequences.append({"protein": entry})

        doc: dict[str, Any] = {"version": 1, "sequences": sequences}
        if ligand_smiles:
            sequences.append({"ligand": {"id": "M", "smiles": ligand_smiles}})
            doc["constraints"] = [
                {
                    "bond": {
                        "atom1": [chain, res.label_seq_id, covalent_atom],
                        "atom2": ["M", 1, "C1"],
                    }
                }
            ]
        return yaml.safe_dump(doc, sort_keys=False, allow_unicode=True)
