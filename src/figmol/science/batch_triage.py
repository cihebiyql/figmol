"""Heterogeneous Multi-Model Batch Pose Triage, Lightroom Clustering/Pareto/Veto Ledger & IFP Heatmap generator.

Supports zero-config directory ingestion across Boltz-2, BoltzGen, Foundry (RFD3), BindCraft, Chai-1, Protenix-v1
(Apache-2.0 only), AlphaFold 3, and experimental PDB/mmCIF complexes.
"""

from __future__ import annotations

import csv
import io
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any
from xml.sax.saxutils import escape

import numpy as np

from figmol.science.clustering import (
    cluster_epitopes_by_ifp,
    cluster_sequences,
    compute_pareto_frontier,
)
from figmol.science.interactions import InteractionEngine, format_res_label
from figmol.science.structure import CanonicalComplex, StructureStore
from figmol.spec.models import InteractionRuleSpec

IFP_COLORS = {
    "SaltBridge": "#D97706",
    "Metal": "#6366F1",
    "HBond": "#0284C7",
    "PiStacking": "#7C3AED",
    "CationPi": "#9333EA",
    "Halogen": "#059669",
    "WaterBridge": "#38BDF8",
    "CHPi": "#0D9488",
    "SPi": "#CA8A04",
    "AmidePi": "#8B5CF6",
    "Hydrophobic": "#94A3B8",
}

IFP_PRIORITY = [
    "SaltBridge", "Metal", "HBond", "PiStacking", "CationPi",
    "Halogen", "WaterBridge", "CHPi", "SPi", "AmidePi", "Hydrophobic",
]

VETO_REASON_PRESETS = [
    "steric_clash",
    "wrong_epitope",
    "poor_packing",
    "low_plddt",
    "exposed_nh",
    "developability_risk",
    "chirality_or_ring_error",
    "other",
]


def _safe_float(val: Any) -> float | None:
    if val is None or val == "":
        return None
    try:
        f = float(val)
        return None if (np.isnan(f) or np.isinf(f)) else f
    except Exception:
        return None


def _pick_first_float(*vals: Any) -> float | None:
    """Return the first non-None valid float without swallowing legitimate 0.0 values."""
    for v in vals:
        f = _safe_float(v)
        if f is not None:
            return f
    return None


def _load_bindcraft_tables(base: Path) -> dict[str, dict[str, Any]]:
    """Index BindCraft CSV design stats (`final_design_stats.csv` / `mpnn_design_stats.csv`) by design stem."""
    out: dict[str, dict[str, Any]] = {}
    for csv_name in ("final_design_stats.csv", "mpnn_design_stats.csv", "trajectory_stats.csv"):
        for csv_path in base.rglob(csv_name):
            try:
                with csv_path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
                    reader = csv.DictReader(fh)
                    for row in reader:
                        design_key = (row.get("Design") or row.get("design_name") or row.get("name") or "").strip()
                        if not design_key:
                            continue
                        stem = Path(design_key).stem
                        out[stem] = {
                            "model_family": "bindcraft",
                            "iptm": _safe_float(row.get("Average_i_pTM") or row.get("i_pTM") or row.get("iptm")),
                            "ptm": _safe_float(row.get("Average_pTM") or row.get("pTM") or row.get("ptm")),
                            "plddt": _safe_float(row.get("Average_pLDDT") or row.get("pLDDT") or row.get("plddt")),
                            "ipae": _safe_float(row.get("Average_i_pAE") or row.get("i_pAE")),
                            "dg": _safe_float(row.get("Average_dG") or row.get("dG")),
                            "shape_complementarity": _safe_float(
                                row.get("Average_ShapeComplementarity") or row.get("ShapeComplementarity")
                            ),
                            "sequence": (row.get("Sequence") or row.get("sequence") or "").strip() or None,
                        }
            except Exception:
                continue
    return out


def detect_model_provenance_and_metrics(
    fpath: Path,
    cpx: CanonicalComplex,
    bindcraft_index: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Identify upstream generative model (Boltz-2 / BoltzGen / Foundry RFD3 / BindCraft / Chai-1 / Protenix-v1 / AF3) & sidecar scores."""
    stem = fpath.stem
    parent = fpath.parent
    low_path = str(fpath).lower()
    meta: dict[str, Any] = {
        "model_family": "experimental" if cpx.source_kind == "experimental" else "ai_generic",
        "iptm": cpx.confidence_metrics.get("iptm"),
        "ptm": cpx.confidence_metrics.get("ptm"),
        "confidence_score": cpx.confidence_metrics.get("ranking_score") or cpx.confidence_metrics.get("confidence_score"),
        "affinity_pred_value": None,
        "affinity_probability_binary": None,
        "sc_rmsd": None,
        "shape_complementarity": None,
        "compliance_warning": None,
        "vina_kcal_mol": None,
        "vinardo_kcal_mol": None,
        "pb_valid": None,
        "pb_status": None,
        "pb_pass_ratio": None,
        "pb_failed_checks": [],
        "figdock_consensus_rank_score": None,
        "dual_paradigm_consensus": False,
    }

    # 1. BindCraft CSV table match
    if bindcraft_index and stem in bindcraft_index:
        bc = bindcraft_index[stem]
        meta["model_family"] = "bindcraft"
        if bc.get("iptm") is not None:
            meta["iptm"] = bc["iptm"]
        if bc.get("ptm") is not None:
            meta["ptm"] = bc["ptm"]
        if bc.get("shape_complementarity") is not None:
            meta["shape_complementarity"] = bc["shape_complementarity"]
        return meta

    # 2. Boltz-2 / BoltzGen sidecar JSONs (`confidence_<stem>.json`, `affinity_<stem>.json`, `<stem>_metrics.json`)
    boltz_candidates = [
        parent / f"confidence_{stem}.json",
        parent / f"{stem}_confidence.json",
        parent / f"{stem}_metrics.json",
    ]
    for cand in boltz_candidates:
        if cand.exists():
            try:
                data = json.loads(cand.read_text(encoding="utf-8"))
                if str(data.get("generator") or "").lower().startswith("figdock:") or data.get("schema") == "figdock.triage_sidecar.v1":
                    meta["model_family"] = "figdock"
                    meta["vina_kcal_mol"] = _pick_first_float(data.get("vina_kcal_mol"), meta["vina_kcal_mol"])
                    meta["vinardo_kcal_mol"] = _pick_first_float(data.get("vinardo_kcal_mol"), meta["vinardo_kcal_mol"])
                    meta["affinity_pred_value"] = _pick_first_float(data.get("affinity_pred_value"), meta["affinity_pred_value"])
                    meta["affinity_probability_binary"] = _pick_first_float(data.get("affinity_probability_binary"), meta["affinity_probability_binary"])
                    meta["pb_valid"] = data.get("pb_valid")
                    meta["pb_status"] = data.get("pb_status")
                    meta["pb_pass_ratio"] = _pick_first_float(data.get("pb_pass_ratio"), meta["pb_pass_ratio"])
                    meta["pb_failed_checks"] = list(data.get("pb_failed_checks") or [])
                    meta["figdock_consensus_rank_score"] = _pick_first_float(
                        data.get("figdock_consensus_rank_score"), meta["figdock_consensus_rank_score"]
                    )
                    meta["dual_paradigm_consensus"] = bool(data.get("dual_paradigm_consensus", False))
                elif "complex_plddt" in data or "pair_chains_iptm" in data or "boltz" in low_path:
                    meta["model_family"] = "boltzgen" if ("boltzgen" in low_path or "design_score" in data) else "boltz2"
                elif "design_score" in data or "boltzgen" in str(data.get("model", "")).lower():
                    meta["model_family"] = "boltzgen"
                elif "sc_rmsd" in data or "rfd3" in low_path or "foundry" in low_path:
                    meta["model_family"] = "foundry_rfd3"
                meta["iptm"] = _pick_first_float(data.get("iptm"), meta["iptm"])
                meta["ptm"] = _pick_first_float(data.get("ptm"), meta["ptm"])
                meta["confidence_score"] = _pick_first_float(
                    data.get("confidence_score"), data.get("design_score"), data.get("ranking_score"), meta["confidence_score"]
                )
                meta["sc_rmsd"] = _pick_first_float(data.get("sc_rmsd"), data.get("rmsd"), meta["sc_rmsd"])
            except Exception:
                pass

    # Boltz-2 affinity sidecar (`affinity_<stem>.json` or `affinity_<base>.json`)
    aff_candidates = [parent / f"affinity_{stem}.json"]
    if "_model_" in stem:
        aff_candidates.append(parent / f"affinity_{stem.split('_model_')[0]}.json")
    for aff in aff_candidates:
        if aff.exists():
            try:
                adata = json.loads(aff.read_text(encoding="utf-8"))
                if meta["model_family"] != "figdock":
                    meta["model_family"] = "boltz2"
                meta["affinity_pred_value"] = _safe_float(adata.get("affinity_pred_value"))
                meta["affinity_probability_binary"] = _safe_float(adata.get("affinity_probability_binary"))
            except Exception:
                pass

    # 3. Chai-1 scores (`scores.model_idx_X.npz` / `scores.model_idx_X.json`)
    chai_stem = stem.replace("pred.", "scores.")
    for chai_cand in (parent / f"{chai_stem}.json", parent / f"{chai_stem}.npz"):
        if chai_cand.exists():
            meta["model_family"] = "chai1"
            try:
                if chai_cand.suffix == ".json":
                    cdata = json.loads(chai_cand.read_text(encoding="utf-8"))
                    meta["iptm"] = _pick_first_float(cdata.get("iptm"), meta["iptm"])
                    meta["ptm"] = _pick_first_float(cdata.get("ptm"), meta["ptm"])
                    meta["confidence_score"] = _pick_first_float(cdata.get("aggregate_score"), meta["confidence_score"])
                else:
                    with np.load(chai_cand) as npz:
                        if "iptm" in npz:
                            meta["iptm"] = _safe_float(float(np.asarray(npz["iptm"]).flat[0]))
                        if "ptm" in npz:
                            meta["ptm"] = _safe_float(float(np.asarray(npz["ptm"]).flat[0]))
                        if "aggregate_score" in npz:
                            meta["confidence_score"] = _safe_float(float(np.asarray(npz["aggregate_score"]).flat[0]))
            except Exception:
                pass

    # 4. Protenix-v1 summary confidence JSON (open weights only; reject closed v2 weights)
    for p_cand in (
        parent / f"{stem}_summary_confidence.json",
        parent / f"{stem.replace('_sample_', '_summary_confidence_sample_')}.json",
    ):
        if p_cand.exists():
            try:
                pdata = json.loads(p_cand.read_text(encoding="utf-8"))
                model_ver = str(pdata.get("model_version") or pdata.get("version") or "").lower()
                if "v2" in model_ver or "protenix_v2" in low_path:  # compliance-allow: WEIGHTS-PROTENIX-V2
                    meta["model_family"] = "protenix_blocked_v2"
                    meta["compliance_warning"] = (
                        "WEIGHTS-PROTENIX-V2 guard: proprietary closed weights detected; use Apache-2.0 Protenix-v1 or MIT Boltz-2."  # compliance-allow: WEIGHTS-PROTENIX-V2
                    )
                else:
                    meta["model_family"] = "protenix_v1"
                meta["iptm"] = _pick_first_float(pdata.get("iptm"), meta["iptm"])
                meta["ptm"] = _pick_first_float(pdata.get("ptm"), meta["ptm"])
                meta["confidence_score"] = _pick_first_float(pdata.get("ranking_score"), meta["confidence_score"])
            except Exception:
                pass

    # 5. Foundry / RFD3 summary JSON fallback
    for rfd_cand in (parent / f"{stem}_summary.json", parent / "metrics.json"):
        if rfd_cand.exists() and meta["model_family"] == "ai_generic":
            try:
                rdata = json.loads(rfd_cand.read_text(encoding="utf-8"))
                if isinstance(rdata, dict) and ("rfd3" in low_path or "foundry" in low_path or "sc_rmsd" in rdata or "rfd" in str(rdata.get("generator", "")).lower()):
                    meta["model_family"] = "foundry_rfd3"
                    meta["iptm"] = _pick_first_float(rdata.get("iptm"), meta["iptm"])
                    meta["ptm"] = _pick_first_float(rdata.get("ptm"), meta["ptm"])
                    meta["sc_rmsd"] = _pick_first_float(rdata.get("sc_rmsd"), meta["sc_rmsd"])
            except Exception:
                pass

    # Path-name heuristics if still generic predicted
    if meta["model_family"] == "ai_generic":
        if "boltzgen" in low_path:
            meta["model_family"] = "boltzgen"
        elif "boltz" in low_path:
            meta["model_family"] = "boltz2"
        elif "rfd3" in low_path or "foundry" in low_path or "rfdiffusion" in low_path:
            meta["model_family"] = "foundry_rfd3"
        elif "bindcraft" in low_path:
            meta["model_family"] = "bindcraft"
        elif "chai" in low_path:
            meta["model_family"] = "chai1"
        elif "protenix" in low_path:
            meta["model_family"] = "protenix_v1"
        elif "af3" in low_path or "alphafold" in low_path:
            meta["model_family"] = "alphafold3"

    return meta


def _composite_triage_score(row: dict[str, Any], anchor_total: int = 0) -> float:
    """Compute a transparent, deterministic multi-factor triage score.

    Prefers stricter `ipsae` over `iptm` when both exist (never `max(ipsae, iptm)` which defeats ipSAE).
    """
    ipsae_val = row.get("ipsae")
    iptm_val = row.get("iptm")
    conf_primary = float(ipsae_val) if ipsae_val is not None else (float(iptm_val) if iptm_val is not None else None)
    plddt = float(row.get("mean_plddt") or 0.0) / 100.0
    buried = min(float(row.get("buried_area_a2") or 0.0), 1200.0) / 1200.0
    polar = min(int(row.get("hbonds", 0)) + 2 * int(row.get("salt_bridges", 0)) + int(row.get("pi_stacking", 0)), 14) / 14.0
    clash_pen = min(int(row.get("steric_clashes", 0)), 10) * 0.08
    anchor_frac = (int(row.get("anchor_hits", 0)) / float(anchor_total)) if anchor_total > 0 else 0.0
    if conf_primary is not None:
        base = 0.35 * conf_primary + 0.20 * plddt + 0.25 * buried + 0.20 * polar
    else:
        base = 0.50 * buried + 0.50 * polar
    score = (0.75 * base + 0.25 * anchor_frac) if anchor_total > 0 else base
    return round(max(0.0, score - clash_pen), 3)


def _extract_partner_sequence(cpx: CanonicalComplex, partner_chain: str | None) -> str:
    if not partner_chain:
        return ""
    for ch in cpx.chains:
        if ch.auth_asym_id == partner_chain and ch.polymer_length > 0:
            return ch.sequence
    return ""


class TriageLedger:
    """Persistent JSON decision & veto ledger for Lightroom candidate selection."""

    def __init__(self, ledger_path: Path) -> None:
        self.path = ledger_path

    def load(self) -> dict[str, dict[str, Any]]:
        if not self.path.exists():
            return {}
        try:
            data = json.loads(self.path.read_text(encoding="utf-8"))
            entries = data.get("entries", data) if isinstance(data, dict) else {}
            return entries if isinstance(entries, dict) else {}
        except Exception:
            return {}

    def save(self, entries: dict[str, dict[str, Any]]) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "schema_version": "1.0",
            "updated_at": datetime.now(UTC).isoformat(timespec="seconds"),
            "entries": entries,
        }
        self.path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    def update(
        self,
        candidate_key: str,
        decision: str,
        reasons: list[str] | None = None,
        note: str = "",
        starred: bool | None = None,
    ) -> dict[str, Any]:
        if decision not in ("accept", "hold", "veto", "unreviewed"):
            raise ValueError(f"Invalid triage decision '{decision}'. Use accept | hold | veto | unreviewed.")
        entries = self.load()
        prev = entries.get(candidate_key, {})
        rec = {
            "decision": decision,
            "starred": bool(starred) if starred is not None else (decision == "accept" or bool(prev.get("starred", False))),
            "reasons": [r.strip() for r in (reasons or []) if r.strip()],
            "note": note.strip(),
            "updated_at": datetime.now(UTC).isoformat(timespec="seconds"),
        }
        entries[candidate_key] = rec
        self.save(entries)
        return rec


def triage_folder(
    folder: str | Path,
    store: StructureStore | None = None,
    interaction_engine: InteractionEngine | None = None,
    anchor_residues: list[str] | None = None,
    max_files: int = 200,
    recursive: bool = True,
    seq_cluster_identity: float = 0.70,
    epitope_jaccard_threshold: float = 0.45,
    ledger_path: Path | None = None,
) -> dict[str, Any]:
    """Scan a heterogeneous folder of Boltz-2/BoltzGen/RFD3/BindCraft/Chai-1/Protenix-v1/AF3/PDB complexes."""
    base = Path(folder).expanduser().resolve()
    if not base.exists() or not base.is_dir():
        raise FileNotFoundError(f"Triage folder does not exist: {base}")

    s_store = store or StructureStore()
    ix_eng = interaction_engine or InteractionEngine()
    rules = InteractionRuleSpec(show_imhb=True)
    bindcraft_index = _load_bindcraft_tables(base)

    patterns = ("*.cif", "*.mmcif", "*.pdb")
    found: list[Path] = []
    for pat in patterns:
        it = base.rglob(pat) if recursive else base.glob(pat)
        found.extend(sorted(it))
    unique_files = list(dict.fromkeys(found))[: max(1, min(max_files, 500))]

    anchor_norm = {a.strip().upper() for a in (anchor_residues or []) if a.strip()}
    rows: list[dict[str, Any]] = []
    hotspot_freq: dict[str, int] = {}
    model_family_counts: dict[str, int] = {}
    errors: list[dict[str, str]] = []

    active_ledger_path = ledger_path or (base / ".figmol_triage_ledger.json")
    ledger_entries = TriageLedger(active_ledger_path).load()

    for fpath in unique_files:
        try:
            cpx = s_store.load(str(fpath))
            rep = ix_eng.analyze(cpx, rules)
        except Exception as exc:
            errors.append({"file": fpath.name, "error": str(exc)})
            continue

        prov = detect_model_provenance_and_metrics(fpath, cpx, bindcraft_index=bindcraft_index)
        mfam = prov["model_family"]
        model_family_counts[mfam] = model_family_counts.get(mfam, 0) + 1

        ifp: dict[str, list[str]] = {}
        for c in rep.contacts:
            if c.kind in ("IMHB", "CovalentBridge"):
                continue
            r_lbl = format_res_label(c.receptor_resname, c.receptor_auth_seq, c.receptor_icode)
            kinds = ifp.setdefault(r_lbl, [])
            if c.kind not in kinds:
                kinds.append(c.kind)
        for r_lbl in ifp:
            hotspot_freq[r_lbl] = hotspot_freq.get(r_lbl, 0) + 1

        # Match anchor hotspots flexibly: 'Met769', 'MET769', 'A:769', or bare '769'
        if anchor_norm:
            hit_keys: set[str] = set()
            for c in rep.contacts:
                if c.kind in ("IMHB", "CovalentBridge"):
                    continue
                r_lbl = format_res_label(c.receptor_resname, c.receptor_auth_seq, c.receptor_icode).upper()
                seq_s = f"{c.receptor_auth_seq}{c.receptor_icode.strip()}".upper()
                ch_seq = f"{c.receptor_chain}:{seq_s}".upper()
                if r_lbl in anchor_norm or seq_s in anchor_norm or ch_seq in anchor_norm:
                    hit_keys.add(r_lbl)
            anchor_hits = len(hit_keys)
        else:
            anchor_hits = 0

        conf = cpx.confidence_metrics or {}
        poly_chains = [c for c in cpx.chains if c.polymer_length > 0]
        mean_plddt = None
        if cpx.plddt_detected and poly_chains:
            scale = 1.0 if cpx.plddt_scale_100 else 100.0
            tot_len = sum(c.polymer_length for c in poly_chains)
            weighted_bf = sum(c.mean_bfactor * c.polymer_length for c in poly_chains) / max(1, tot_len)
            mean_plddt = round(float(weighted_bf) * scale, 1)

        partner_seq = _extract_partner_sequence(cpx, rep.partner_chain)
        ledger_rec = ledger_entries.get(str(fpath)) or ledger_entries.get(fpath.name) or {}

        row: dict[str, Any] = {
            "name": fpath.stem,
            "filename": fpath.name,
            "path": str(fpath),
            "source_kind": cpx.source_kind,
            "model_family": mfam,
            "compliance_warning": prov.get("compliance_warning"),
            "partner_kind": cpx.partner_kind,
            "receptor_chain": rep.receptor_chain,
            "partner": rep.partner_resname or rep.partner_chain or "-",
            "partner_sequence": partner_seq,
            "iptm": prov.get("iptm") if prov.get("iptm") is not None else conf.get("iptm"),
            "ptm": prov.get("ptm") if prov.get("ptm") is not None else conf.get("ptm"),
            "confidence_score": prov.get("confidence_score"),
            "affinity_pred_value": prov.get("affinity_pred_value"),
            "affinity_probability_binary": prov.get("affinity_probability_binary"),
            "sc_rmsd": prov.get("sc_rmsd"),
            "shape_complementarity": prov.get("shape_complementarity"),
            "vina_kcal_mol": prov.get("vina_kcal_mol"),
            "vinardo_kcal_mol": prov.get("vinardo_kcal_mol"),
            "pb_valid": prov.get("pb_valid"),
            "pb_status": prov.get("pb_status"),
            "pb_pass_ratio": prov.get("pb_pass_ratio"),
            "pb_failed_checks": prov.get("pb_failed_checks", []),
            "figdock_consensus_rank_score": prov.get("figdock_consensus_rank_score"),
            "dual_paradigm_consensus": prov.get("dual_paradigm_consensus", False),
            "ipsae": conf.get("ipsae_computed") if conf.get("ipsae_computed") is not None else conf.get("ipsae"),
            "pdockq2": conf.get("pdockq2"),
            "lis": conf.get("lis"),
            "mean_plddt": mean_plddt,
            "buried_area_a2": rep.buried_area_a2,
            "apolar_buried_a2": rep.apolar_buried_area_a2,
            "hbonds": rep.summary_counts.get("HBond", 0),
            "salt_bridges": rep.summary_counts.get("SaltBridge", 0),
            "pi_stacking": rep.summary_counts.get("PiStacking", 0) + rep.summary_counts.get("CationPi", 0),
            "water_bridges": rep.summary_counts.get("WaterBridge", 0),
            "hydrophobic": rep.summary_counts.get("Hydrophobic", 0),
            "steric_clashes": len(rep.steric_clashes),
            "exposed_nh": rep.permeability_radar.get("exposed_nh_count") if rep.permeability_radar.get("applicable") else None,
            "anchor_hits": anchor_hits,
            "ifp": ifp,
            "decision": ledger_rec.get("decision", "unreviewed"),
            "starred": bool(ledger_rec.get("starred", False)),
            "veto_reasons": list(ledger_rec.get("reasons", [])),
            "note": str(ledger_rec.get("note", "")),
        }
        row["composite_score"] = _composite_triage_score(row, anchor_total=len(anchor_norm))
        row["scoring_scale"] = (
            "ai_confidence_plus_interface"
            if (row["ipsae"] is not None or row["iptm"] is not None)
            else "interface_geometry"
        )
        rows.append(row)

    # Sort AI-scored designs separately ahead of experimental-only geometry-scored entries so scales never crush each other
    rows.sort(
        key=lambda r: (
            0 if r["scoring_scale"] == "ai_confidence_plus_interface" else 1,
            -r["composite_score"],
            -r["buried_area_a2"],
            r["steric_clashes"],
        )
    )
    scale_counters: dict[str, int] = {}
    for rank_i, r in enumerate(rows, start=1):
        r["rank"] = rank_i
        sc = r["scoring_scale"]
        scale_counters[sc] = scale_counters.get(sc, 0) + 1
        r["scale_rank"] = scale_counters[sc]

    # Sequence clustering (MMseqs2 MIT if present, else deterministic k-mer identity)
    seq_clusters = cluster_sequences(
        [(r["path"], r["partner_sequence"]) for r in rows if r["partner_sequence"]],
        min_seq_id=seq_cluster_identity,
    )
    # Epitope IFP clustering
    epi_clusters = cluster_epitopes_by_ifp(rows, jaccard_threshold=epitope_jaccard_threshold)
    # Pareto frontier
    pareto_paths = set(compute_pareto_frontier(rows))

    for r in rows:
        r["seq_cluster_id"] = seq_clusters["assignments"].get(r["path"], "S0")
        r["epitope_cluster_id"] = epi_clusters["assignments"].get(r["path"], "E0")
        r["is_pareto_optimal"] = r["path"] in pareto_paths

    hotspots = [k for k, _ in sorted(hotspot_freq.items(), key=lambda kv: (-kv[1], kv[0]))[:18]]
    heatmap_svg = render_ifp_heatmap_svg(rows[:20], hotspots)

    return {
        "folder": str(base),
        "scanned_count": len(unique_files),
        "succeeded_count": len(rows),
        "error_count": len(errors),
        "errors": errors[:10],
        "model_families": model_family_counts,
        "sequence_clustering": {
            "method": seq_clusters["method"],
            "min_seq_id": seq_clusters["min_seq_id"],
            "cluster_count": seq_clusters["cluster_count"],
            "clusters": seq_clusters["clusters"][:30],
        },
        "epitope_clustering": {
            "method": epi_clusters["method"],
            "threshold": epi_clusters["threshold"],
            "cluster_count": epi_clusters["cluster_count"],
            "clusters": epi_clusters["clusters"][:30],
        },
        "pareto_frontier_paths": list(pareto_paths),
        "veto_reason_presets": VETO_REASON_PRESETS,
        "hotspots": hotspots,
        "candidates": rows,
        "ifp_heatmap_svg": heatmap_svg,
    }


def export_shortlist_fasta_with_report(
    triage_result: dict[str, Any],
    only_accepted_or_starred: bool = False,
    top_n: int = 96,
    canonical_only: bool = True,
) -> tuple[str, list[dict[str, str]]]:
    """Export top or shortlisted binder sequences as FASTA and explicitly report any excluded non-canonical entries.

    When `canonical_only=True`, entries containing non-canonical monomers (`X`, e.g. MSE or AIB/MLE modified peptides)
    are excluded from ribosomal cloning FASTA AND returned in `excluded` (never silently dropped!).
    """
    canonical_aa = set("ACDEFGHIKLMNPQRSTVWY")
    cands = triage_result.get("candidates", [])
    if only_accepted_or_starred:
        picked = [c for c in cands if c.get("decision") == "accept" or c.get("starred")]
    else:
        picked = [c for c in cands if c.get("decision") != "veto"]
    lines: list[str] = []
    excluded: list[dict[str, str]] = []
    for c in picked[:top_n]:
        seq = (c.get("partner_sequence") or "").strip().upper()
        if not seq:
            excluded.append({"name": str(c["name"]), "reason": "no_polymer_partner_sequence"})
            continue
        if canonical_only and any(ch not in canonical_aa for ch in seq):
            bad_chars = sorted({ch for ch in seq if ch not in canonical_aa})
            excluded.append({"name": str(c["name"]), "reason": f"non_canonical_residues:{''.join(bad_chars)}"})
            continue
        clean_name = "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in str(c["name"]))
        iptm = c.get("iptm")
        iptm_s = f"|iptm={iptm:.2f}" if iptm is not None else ""
        header = (
            f">{clean_name}|rank={c['rank']}|model={c.get('model_family', 'unknown')}"
            f"|score={c['composite_score']:.3f}{iptm_s}|sasa={c['buried_area_a2']:.0f}"
            f"|seq_clu={c.get('seq_cluster_id', 'S0')}|epi_clu={c.get('epitope_cluster_id', 'E0')}"
        )
        lines.append(header)
        for i in range(0, len(seq), 80):
            lines.append(seq[i : i + 80])
    header_comment = (
        f"; excluded_noncanonical={len(excluded)} ({', '.join(e['name'] for e in excluded[:10])})\n"
        if excluded
        else ""
    )
    fasta_text = header_comment + ("\n".join(lines) + "\n" if lines else "")
    return fasta_text, excluded


def export_shortlist_fasta(
    triage_result: dict[str, Any],
    only_accepted_or_starred: bool = False,
    top_n: int = 96,
    canonical_only: bool = True,
) -> str:
    """Backward-compatible wrapper returning FASTA string (with explicit `; excluded_noncanonical=N` disclosure header if any skipped)."""
    fasta_text, _ = export_shortlist_fasta_with_report(
        triage_result,
        only_accepted_or_starred=only_accepted_or_starred,
        top_n=top_n,
        canonical_only=canonical_only,
    )
    return fasta_text


def render_ifp_heatmap_svg(rows: list[dict[str, Any]], hotspots: list[str]) -> str:
    """Render a crisp publication-grade pure vector 2D Interaction Fingerprint (IFP) Heatmap SVG."""
    if not rows or not hotspots:
        return (
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 600 120">'
            '<rect width="600" height="120" fill="#FFFFFF"/>'
            '<text x="300" y="64" text-anchor="middle" font-family="Arial, sans-serif" font-size="12" fill="#64748B">'
            "No interface interactions detected across candidates.</text></svg>"
        )

    left_pad = 156
    top_pad = 72
    cell_w = 30
    cell_h = 24
    right_metrics_w = 178
    bottom_pad = 44

    w = left_pad + len(hotspots) * cell_w + right_metrics_w + 18
    h = top_pad + len(rows) * cell_h + bottom_pad

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#FFFFFF"/>',
        '<text x="16" y="24" font-family="Arial, Helvetica, sans-serif" font-size="13" font-weight="700" fill="#0F172A">'
        "Interaction Fingerprint (IFP) Matrix &amp; Interface Triage</text>",
    ]

    for ci, hs in enumerate(hotspots):
        cx = left_pad + ci * cell_w + cell_w * 0.5
        cy = top_pad - 8
        parts.append(
            f'<text x="{cx:.1f}" y="{cy:.1f}" transform="rotate(-42 {cx:.1f} {cy:.1f})" '
            f'font-family="Arial, Helvetica, sans-serif" font-size="9.5" font-weight="600" fill="#334155">{escape(hs)}</text>'
        )

    mx0 = left_pad + len(hotspots) * cell_w + 14
    parts.append(
        f'<text x="{mx0}" y="{top_pad - 10}" font-family="Arial, Helvetica, sans-serif" font-size="9.5" font-weight="700" fill="#475569">ΔSASA (Å²)</text>'
    )
    parts.append(
        f'<text x="{mx0 + 78}" y="{top_pad - 10}" font-family="Arial, Helvetica, sans-serif" font-size="9.5" font-weight="700" fill="#475569">Score / Clashes</text>'
    )

    max_sasa = max([float(r.get("buried_area_a2") or 1.0) for r in rows] + [400.0])

    for ri, row in enumerate(rows):
        ry = top_pad + ri * cell_h
        if ri % 2 == 1:
            parts.append(f'<rect x="8" y="{ry}" width="{w - 16}" height="{cell_h}" fill="#F8FAFC"/>')
        name_lbl = f"#{row['rank']} {row['name'][:17]}"
        parts.append(
            f'<text x="{left_pad - 10}" y="{ry + 15.5:.1f}" text-anchor="end" '
            f'font-family="Arial, Helvetica, sans-serif" font-size="10" font-weight="600" fill="#0F172A">{escape(name_lbl)}</text>'
        )

        ifp = row.get("ifp") or {}
        for ci, hs in enumerate(hotspots):
            cx = left_pad + ci * cell_w
            kinds = ifp.get(hs) or []
            parts.append(
                f'<rect x="{cx + 2}" y="{ry + 2}" width="{cell_w - 4}" height="{cell_h - 4}" rx="4" '
                f'fill="{"#F1F5F9" if not kinds else "#FFFFFF"}" stroke="#E2E8F0" stroke-width="0.8"/>'
            )
            if kinds:
                ordered = sorted(kinds, key=lambda k: IFP_PRIORITY.index(k) if k in IFP_PRIORITY else 99)
                primary_col = IFP_COLORS.get(ordered[0], "#64748B")
                parts.append(
                    f'<rect x="{cx + 3}" y="{ry + 3}" width="{cell_w - 6}" height="{cell_h - 6}" rx="3.5" '
                    f'fill="{primary_col}" fill-opacity="0.88"/>'
                )
                if len(ordered) >= 2:
                    sec_col = IFP_COLORS.get(ordered[1], "#0F172A")
                    parts.append(
                        f'<circle cx="{cx + cell_w - 7.5:.1f}" cy="{ry + 7.5:.1f}" r="3.2" fill="{sec_col}" stroke="#FFFFFF" stroke-width="1"/>'
                    )

        sasa_v = float(row.get("buried_area_a2") or 0.0)
        bar_w = max(2.0, min(62.0, (sasa_v / max_sasa) * 62.0))
        parts.append(f'<rect x="{mx0}" y="{ry + 6}" width="62" height="12" rx="3" fill="#E2E8F0"/>')
        parts.append(f'<rect x="{mx0}" y="{ry + 6}" width="{bar_w:.1f}" height="12" rx="3" fill="#0EA5E9"/>')
        parts.append(
            f'<text x="{mx0 + 31}" y="{ry + 15:.1f}" text-anchor="middle" font-family="Arial, sans-serif" '
            f'font-size="8.5" font-weight="700" fill="#0F172A">{int(round(sasa_v))}</text>'
        )

        ipsae = row.get("ipsae")
        sc_txt = f"ipSAE {ipsae:.2f}" if ipsae is not None else f"S {row['composite_score']:.2f}"
        clash_n = int(row.get("steric_clashes") or 0)
        clash_col = "#DC2626" if clash_n > 0 else "#059669"
        parts.append(
            f'<text x="{mx0 + 78}" y="{ry + 15:.1f}" font-family="Arial, sans-serif" font-size="9.5" font-weight="600" fill="#334155">{escape(sc_txt)}</text>'
        )
        parts.append(
            f'<text x="{mx0 + 148}" y="{ry + 15:.1f}" font-family="Arial, sans-serif" font-size="9" font-weight="700" fill="{clash_col}">{"⚠" + str(clash_n) if clash_n > 0 else "✓0"}</text>'
        )

    ly = h - 18
    lx = 16
    for kind, lbl in (
        ("SaltBridge", "Salt bridge"),
        ("HBond", "H-bond"),
        ("PiStacking", "π-stacking"),
        ("WaterBridge", "Water bridge"),
        ("CHPi", "CH–π"),
        ("Hydrophobic", "Hydrophobic"),
    ):
        col = IFP_COLORS[kind]
        parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="10" rx="2" fill="{col}"/>')
        parts.append(
            f'<text x="{lx + 14}" y="{ly}" font-family="Arial, sans-serif" font-size="9.5" fill="#475569">{lbl}</text>'
        )
        lx += 88

    parts.append("</svg>")
    return "\n".join(parts)


def export_triage_csv(triage_result: dict[str, Any]) -> str:
    """Serialize triage leaderboard cleanly to RFC 4180 CSV."""
    buf = io.StringIO()
    cols = [
        "rank", "name", "filename", "source_kind", "model_family", "partner_kind", "receptor_chain", "partner",
        "composite_score", "is_pareto_optimal", "seq_cluster_id", "epitope_cluster_id", "decision", "starred",
        "ipsae", "pdockq2", "lis", "iptm", "ptm", "confidence_score", "vina_kcal_mol", "vinardo_kcal_mol",
        "pb_status", "pb_pass_ratio", "figdock_consensus_rank_score", "dual_paradigm_consensus",
        "affinity_pred_value", "mean_plddt",
        "buried_area_a2", "apolar_buried_a2", "hbonds", "salt_bridges", "pi_stacking",
        "water_bridges", "hydrophobic", "steric_clashes", "exposed_nh", "anchor_hits", "partner_sequence",
    ]
    writer = csv.DictWriter(buf, fieldnames=cols, extrasaction="ignore")
    writer.writeheader()
    for row in triage_result.get("candidates", []):
        writer.writerow(row)
    return buf.getvalue()
