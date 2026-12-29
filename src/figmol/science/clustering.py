"""MIT-compliant sequence clustering (MMseqs2 MIT adapter + deterministic k-mer fallback), IFP epitope clustering & Pareto frontier."""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any


def _kmer_set(seq: str, k: int = 3) -> set[str]:
    s = seq.upper().strip()
    if len(s) < k:
        return {s} if s else set()
    return {s[i : i + k] for i in range(len(s) - k + 1)}


def _seq_similarity(seq_a: str, seq_b: str) -> float:
    """Fast length-normalized positional/k-mer sequence similarity in [0, 1]."""
    a = seq_a.upper().strip()
    b = seq_b.upper().strip()
    if not a or not b:
        return 0.0
    if a == b:
        return 1.0
    la, lb = len(a), len(b)
    if min(la, lb) / max(la, lb) < 0.5:
        return 0.0
    # Calibrated identity estimate: exact positional identity for equal/near-equal lengths, else banded DP identity
    if abs(la - lb) <= 2:
        n = min(la, lb)
        return sum(1 for i in range(n) if a[i] == b[i]) / max(la, lb)
    # Lightweight global alignment identity via Levenshtein edit distance (exact sequence identity scale [0, 1])
    if la > lb:
        a, b = b, a
        la, lb = lb, la
    prev = list(range(la + 1))
    for j in range(1, lb + 1):
        cur = [j] + [0] * la
        bj = b[j - 1]
        for i in range(1, la + 1):
            cost = 0 if a[i - 1] == bj else 1
            cur[i] = min(prev[i] + 1, cur[i - 1] + 1, prev[i - 1] + cost)
        prev = cur
    return max(0.0, 1.0 - prev[la] / float(lb))


def cluster_sequences(
    items: list[tuple[str, str]],
    min_seq_id: float = 0.70,
    prefer_mmseqs: bool = True,
) -> dict[str, Any]:
    """Cluster (candidate_id, sequence) pairs using MMseqs2 (MIT) when installed, else deterministic greedy k-mer clustering.

    Never invokes GPL-3.0 Foldseek.
    """
    valid = [(cid, (seq or "").strip().upper()) for cid, seq in items if (seq or "").strip()]
    if not valid:
        return {"method": "none", "min_seq_id": min_seq_id, "cluster_count": 0, "assignments": {}, "clusters": []}

    mmseqs_bin = shutil.which("mmseqs") if prefer_mmseqs else None
    if mmseqs_bin and len(valid) >= 2:
        try:
            return _cluster_with_mmseqs2(mmseqs_bin, valid, min_seq_id=min_seq_id)
        except Exception:
            pass  # Graceful deterministic fallback if local mmseqs binary fails on Windows paths

    # Deterministic greedy representative clustering (sorted longest-first, tie-break by id)
    ordered = sorted(valid, key=lambda kv: (-len(kv[1]), kv[0]))
    reps: list[tuple[str, str, list[str]]] = []  # (cluster_id, rep_seq, member_ids)
    assignments: dict[str, str] = {}

    for cid, seq in ordered:
        placed = False
        for cl_id, rep_seq, members in reps:
            if _seq_similarity(seq, rep_seq) >= min_seq_id:
                members.append(cid)
                assignments[cid] = cl_id
                placed = True
                break
        if not placed:
            cl_id = f"S{len(reps) + 1}"
            reps.append((cl_id, seq, [cid]))
            assignments[cid] = cl_id

    clusters = [
        {"cluster_id": cl_id, "representative": members[0], "size": len(members), "members": members}
        for cl_id, _, members in reps
    ]
    return {
        "method": "builtin_kmer_identity",
        "min_seq_id": min_seq_id,
        "cluster_count": len(clusters),
        "assignments": assignments,
        "clusters": clusters,
    }


def _cluster_with_mmseqs2(mmseqs_bin: str, items: list[tuple[str, str]], min_seq_id: float) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="figmol_mmseqs_") as td:
        tdir = Path(td)
        fasta = tdir / "in.fasta"
        out_prefix = tdir / "clu"
        tmp_dir = tdir / "tmp"
        tmp_dir.mkdir(exist_ok=True)
        # Sanitize IDs to safe indices so whitespace/special characters in filenames never break TSV parsing
        idx_to_id = {f"seq_{i}": cid for i, (cid, _) in enumerate(items)}
        lines = []
        for i, (_, seq) in enumerate(items):
            lines.append(f">seq_{i}\n{seq}")
        fasta.write_text("\n".join(lines) + "\n", encoding="utf-8")
        subprocess.run(
            [
                mmseqs_bin,
                "easy-cluster",
                str(fasta),
                str(out_prefix),
                str(tmp_dir),
                "--min-seq-id",
                f"{min_seq_id:.2f}",
                "-c",
                "0.7",
                "--threads",
                "1",
                "-v",
                "0",
            ],
            check=True,
            capture_output=True,
            timeout=60,
        )
        tsv = Path(f"{out_prefix}_cluster.tsv")
        rep_groups: dict[str, list[str]] = {}
        for line in tsv.read_text(encoding="utf-8").splitlines():
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                rep = idx_to_id.get(parts[0], parts[0])
                mem = idx_to_id.get(parts[1], parts[1])
                rep_groups.setdefault(rep, []).append(mem)

        clusters = []
        assignments: dict[str, str] = {}
        for ci, (rep, raw_members) in enumerate(
            sorted(rep_groups.items(), key=lambda kv: (-len(kv[1]), kv[0])), start=1
        ):
            members = sorted(dict.fromkeys(raw_members))
            cl_id = f"S{ci}"
            for m in members:
                assignments[m] = cl_id
            clusters.append({"cluster_id": cl_id, "representative": rep, "size": len(members), "members": members})
        return {
            "method": "mmseqs2",
            "min_seq_id": min_seq_id,
            "cluster_count": len(clusters),
            "assignments": assignments,
            "clusters": clusters,
        }


def cluster_epitopes_by_ifp(
    candidates: list[dict[str, Any]],
    jaccard_threshold: float = 0.45,
) -> dict[str, Any]:
    """Cluster candidates by receptor-residue Interaction Fingerprint (IFP) Jaccard similarity."""
    if not candidates:
        return {"method": "ifp_jaccard", "threshold": jaccard_threshold, "cluster_count": 0, "assignments": {}, "clusters": []}

    # Build weighted receptor-hotspot sets per candidate
    sets: list[tuple[str, set[str]]] = []
    for c in candidates:
        cid = str(c.get("path") or c.get("name"))
        ifp = c.get("ifp") or {}
        sets.append((cid, set(ifp.keys())))

    # Greedy centroid clustering ordered by candidate rank (already sorted best-first)
    groups: list[tuple[str, set[str], list[str]]] = []  # (cluster_id, anchor_set, members)
    assignments: dict[str, str] = {}
    for cid, rset in sets:
        if not rset:
            assignments[cid] = "E0"
            continue
        best_idx = -1
        best_sim = -1.0
        for gi, (_, aset, _) in enumerate(groups):
            union = len(rset | aset)
            sim = (len(rset & aset) / union) if union > 0 else 0.0
            if sim >= jaccard_threshold and sim > best_sim:
                best_sim = sim
                best_idx = gi
        if best_idx >= 0:
            cl_id, _, members = groups[best_idx]
            members.append(cid)
            assignments[cid] = cl_id
        else:
            cl_id = f"E{len(groups) + 1}"
            groups.append((cl_id, set(rset), [cid]))
            assignments[cid] = cl_id

    clusters = [
        {
            "cluster_id": cl_id,
            "size": len(members),
            "signature_residues": sorted(aset)[:8],
            "members": members,
        }
        for cl_id, aset, members in groups
    ]
    return {
        "method": "ifp_jaccard",
        "threshold": jaccard_threshold,
        "cluster_count": len(clusters),
        "assignments": assignments,
        "clusters": clusters,
    }


def compute_pareto_frontier(candidates: list[dict[str, Any]]) -> list[str]:
    """Return candidate paths on the 3-objective Pareto frontier (computed separately per scoring_scale to avoid scale mixing).

    Sorted best-first (highest composite_score, then highest ΔSASA).
    """
    by_scale: dict[str, list[dict[str, Any]]] = {}
    for c in candidates:
        scale = str(c.get("scoring_scale") or "default")
        by_scale.setdefault(scale, []).append(c)

    frontier: list[tuple[str, float, float]] = []
    for scale in sorted(by_scale.keys()):
        group = by_scale[scale]
        pts: list[tuple[str, float, float, float]] = []
        for c in group:
            cid = str(c.get("path") or c.get("name"))
            y_score = float(c.get("composite_score") or 0.0)
            x_sasa = float(c.get("buried_area_a2") or 0.0)
            z_clean = -float(c.get("steric_clashes") or 0.0)
            pts.append((cid, x_sasa, y_score, z_clean))
        for i, (cid_i, xi, yi, zi) in enumerate(pts):
            dominated = False
            for j, (_, xj, yj, zj) in enumerate(pts):
                if i == j:
                    continue
                if xj >= xi and yj >= yi and zj >= zi and (xj > xi or yj > yi or zj > zi):
                    dominated = True
                    break
            if not dominated:
                frontier.append((cid_i, xi, yi))

    # Best-first deterministic ordering: highest composite score, largest buried interface area, then path tie-breaker
    frontier.sort(key=lambda t: (-t[2], -t[1], t[0]))
    return [cid for cid, _, _ in frontier]
