"""Single-file self-contained offline interactive HTML exporter (zero CDN, zero Python needed for recipients)."""

from __future__ import annotations

import json
from html import escape
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from figmol._version import __version__
from figmol.compiler.mvs_compiler import generate_methods_snippet
from figmol.compiler.svg_composer import (
    render_2d_interaction_svg_group,
    render_pae_heatmap_svg_group,
)
from figmol.engine import StudioEngine
from figmol.science.interactions import InteractionReport
from figmol.science.structure import CanonicalComplex, select_primary_atoms


def _extract_lightweight_3d_scene(cpx: CanonicalComplex, report: InteractionReport) -> dict[str, Any]:
    """Extract compact 3D backbone C-alpha trace + partner sticks + colored contact segments for instant zero-CDN WebGL/Canvas3D."""
    st = cpx._gemmi_structure
    assert st is not None
    model = st[0]
    chains_trace: list[dict[str, Any]] = []
    partner_atoms_3d: list[dict[str, Any]] = []
    partner_bonds_3d: list[list[int]] = []

    rec_ch = report.receptor_chain or cpx.default_receptor_chain
    par_ch = report.partner_chain or cpx.default_partner_chain
    par_res = report.partner_resname

    all_pts: list[list[float]] = []
    par_chs_set = set(cpx.default_partner_chains) if (par_ch == cpx.default_partner_chain and cpx.default_partner_chains) else ({par_ch} if par_ch else set())
    for ch in model:
        pts: list[list[float]] = []
        for r in ch.get_polymer():
            pa = select_primary_atoms(r)
            ca = next((a for a in pa if a.name == "CA"), None) or next((a for a in pa if a.name in ("P", "C4'")), None)
            if ca:
                pt = [round(ca.pos.x, 2), round(ca.pos.y, 2), round(ca.pos.z, 2)]
                pts.append(pt)
                all_pts.append(pt)
        if pts:
            is_par = (ch.name in par_chs_set and par_res is None)
            chains_trace.append({"chain": ch.name, "role": "partner" if is_par else "receptor", "ca": pts})

    # Partner heavy atoms (for sticks; O(N) polymer check + altloc-safe + Deuterium-safe)
    if par_ch and par_ch in [c.name for c in model]:
        ch = model[par_ch]
        poly_keys = {(r.seqid.num, r.seqid.icode.strip(), r.name) for r in ch.get_polymer()}
        for r in ch:
            if r.is_water():
                continue
            ic = r.seqid.icode.strip()
            if par_res is not None and r.name != par_res:
                continue
            if par_res is None and (r.seqid.num, ic, r.name) not in poly_keys:
                continue
            for a in select_primary_atoms(r):
                pt = [round(a.pos.x, 2), round(a.pos.y, 2), round(a.pos.z, 2)]
                partner_atoms_3d.append({"el": a.element.name.upper(), "name": f"{r.name}{r.seqid.num}{ic}.{a.name}", "p": pt})
                all_pts.append(pt)
                if len(partner_atoms_3d) >= 450:
                    break
            if len(partner_atoms_3d) >= 450:
                break

    # Fast cKDTree covalent bonds for partner sticks (r=2.18 catches S-S, C-I & macrocycle closures!)
    if len(partner_atoms_3d) >= 2:
        p_arr = np.array([a["p"] for a in partner_atoms_3d], dtype=float)
        p_tree = cKDTree(p_arr)
        for i, j in sorted(p_tree.query_pairs(r=2.18)):
            if float(np.linalg.norm(p_arr[i] - p_arr[j])) > 0.65:
                partner_bonds_3d.append([int(i), int(j)])

    # Contacting receptor pocket sidechain atoms + sticks + bridged waters (~3 KB so contact lines land on real atoms!)
    pocket_keys = {(c.receptor_chain, int(c.receptor_auth_seq), c.receptor_icode.strip()) for c in report.contacts[:24] if c.kind != "IMHB"}
    for r_if in report.interface_receptor_residues[:8]:
        pocket_keys.add((r_if["chain"], int(r_if["auth_seq_id"]), str(r_if.get("icode", "")).strip()))
    pocket_atoms_3d: list[dict[str, Any]] = []
    pocket_bonds_3d: list[list[int]] = []
    for ch in model:
        for r in ch.get_polymer():
            if (ch.name, int(r.seqid.num), r.seqid.icode.strip()) not in pocket_keys:
                continue
            start_idx = len(pocket_atoms_3d)
            for a in select_primary_atoms(r):
                pt = [round(a.pos.x, 2), round(a.pos.y, 2), round(a.pos.z, 2)]
                pocket_atoms_3d.append({"el": a.element.name.upper(), "p": pt})
            end_idx = len(pocket_atoms_3d)
            for i in range(start_idx, end_idx):
                pi = pocket_atoms_3d[i]["p"]
                for j in range(i + 1, end_idx):
                    pj = pocket_atoms_3d[j]["p"]
                    d2 = (pi[0] - pj[0]) ** 2 + (pi[1] - pj[1]) ** 2 + (pi[2] - pj[2]) ** 2
                    if 0.4 < d2 <= 3.35:
                        pocket_bonds_3d.append([i, j])
            if len(pocket_atoms_3d) >= 180:
                break

    waters_3d = [c.via_water["coord"] for c in report.contacts if c.kind == "WaterBridge" and c.via_water]

    # Contact segments
    contacts_3d = [
        {
            "kind": c.kind,
            "p1": c.partner_coord,
            "p2": c.receptor_coord,
            "w": c.via_water["coord"] if (c.kind == "WaterBridge" and c.via_water) else None,
            "label": f"{c.partner_resname}{c.partner_auth_seq} ↔ {c.receptor_resname}{c.receptor_auth_seq} ({c.distance:.2f} Å)",
        }
        for c in report.contacts[:36]
    ]

    # Focus center (partner centroid or global centroid)
    if partner_atoms_3d:
        cx = sum(a["p"][0] for a in partner_atoms_3d) / len(partner_atoms_3d)
        cy = sum(a["p"][1] for a in partner_atoms_3d) / len(partner_atoms_3d)
        cz = sum(a["p"][2] for a in partner_atoms_3d) / len(partner_atoms_3d)
    elif all_pts:
        cx = sum(p[0] for p in all_pts) / len(all_pts)
        cy = sum(p[1] for p in all_pts) / len(all_pts)
        cz = sum(p[2] for p in all_pts) / len(all_pts)
    else:
        cx = cy = cz = 0.0

    return {
        "center": [round(cx, 2), round(cy, 2), round(cz, 2)],
        "chains": chains_trace,
        "partner_atoms": partner_atoms_3d,
        "partner_bonds": partner_bonds_3d,
        "pocket_atoms": pocket_atoms_3d,
        "pocket_bonds": pocket_bonds_3d,
        "waters": waters_3d,
        "contacts": contacts_3d,
        "receptor_chain": rec_ch,
        "partner_label": par_res or par_ch or "",
    }


def export_standalone_interactive_html(
    engine: StudioEngine,
    out_path: str | Path,
) -> Path:
    """Export a 100% offline, zero-CDN, single-file interactive HTML share package (3D rotatable + 2D vector SVG + audit cards)."""
    cpx = engine.active_complex
    if cpx is None:
        raise RuntimeError("No structure loaded to export.")
    spec = engine.spec
    report = engine._compute_interactions(spec, cpx)
    methods = generate_methods_snippet(spec, cpx, report, superposition_info=engine._active_superposition)
    scene_3d = _extract_lightweight_3d_scene(cpx, report)

    # Render crisp full-bleed standalone 2D vector diagram (or PAE matrix) filling the 2D tab cleanly
    if spec.layout.mode == "split_3d_pae" and cpx.pae_matrix is not None:
        inner_svg = render_pae_heatmap_svg_group(spec, cpx, 8, 8, 624, 524, scale_factor=1.0)
    else:
        inner_svg = render_2d_interaction_svg_group(spec, cpx, report, 8, 8, 624, 524, scale_factor=1.0)
    svg_2d = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 640 540" width="640" height="540">{inner_svg}</svg>'

    contacts_rows = [c.to_dict(spec.numbering) for c in report.contacts[:40]]
    conf = cpx.confidence_metrics or {}
    summary_payload = {
        "title": cpx.title,
        "source_name": cpx.source_path.name,
        "source_kind": cpx.source_kind,
        "buried_area_a2": report.buried_area_a2,
        "apolar_buried_area_a2": report.apolar_buried_area_a2,
        "steric_clashes": len(report.steric_clashes),
        "ipsae": conf.get("ipsae_computed") if conf.get("ipsae_computed") is not None else conf.get("ipsae"),
        "pdockq2": conf.get("pdockq2"),
        "iptm": conf.get("iptm"),
        "counts": report.summary_counts,
        "permeability": report.permeability_radar,
        "methods": methods,
    }

    safe_scene_json = json.dumps(scene_3d, ensure_ascii=False).replace("</", "<\\/")
    safe_contacts_json = json.dumps(contacts_rows, ensure_ascii=False).replace("</", "<\\/")
    safe_summary_json = json.dumps(summary_payload, ensure_ascii=False).replace("</", "<\\/")

    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width,initial-scale=1"/>
<title>FigMOL Interactive Share — {escape(cpx.source_path.name)}</title>
<style>
  :root {{ --bg:#f8fafc; --card:#ffffff; --ink:#0f172a; --muted:#475569; --border:#e2e8f0; --accent:#0284c7; }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Arial,sans-serif; background:var(--bg); color:var(--ink); }}
  header {{ display:flex; align-items:center; justify-content:space-between; padding:12px 20px; background:#fff; border-bottom:1px solid var(--border); gap:12px; flex-wrap:wrap; }}
  .brand {{ display:flex; align-items:center; gap:10px; font-weight:700; font-size:15px; }}
  .badge {{ font-size:11px; padding:3px 9px; border-radius:999px; background:#e0f2fe; color:#0369a1; font-weight:600; }}
  .metrics {{ display:flex; gap:8px; flex-wrap:wrap; }}
  .chip {{ font-size:12px; padding:4px 10px; border-radius:8px; background:#f1f5f9; border:1px solid var(--border); font-weight:600; }}
  main {{ display:grid; grid-template-columns:1.15fr 1fr; gap:14px; padding:14px 20px; min-height:calc(100vh - 64px); }}
  @media (max-width: 980px) {{ main {{ grid-template-columns:1fr; }} }}
  .panel {{ background:var(--card); border:1px solid var(--border); border-radius:14px; overflow:hidden; display:flex; flex-direction:column; box-shadow:0 1px 3px rgba(15,23,42,.04); }}
  .panel-hdr {{ display:flex; align-items:center; justify-content:space-between; padding:10px 14px; border-bottom:1px solid var(--border); font-size:12px; font-weight:700; color:var(--muted); }}
  .canvas-wrap {{ position:relative; flex:1; min-height:460px; background:radial-gradient(circle at 35% 30%, #ffffff, #f1f5f9); cursor:grab; }}
  .canvas-wrap:active {{ cursor:grabbing; }}
  canvas {{ width:100%; height:100%; display:block; }}
  .hint {{ position:absolute; bottom:10px; left:12px; font-size:11px; color:#64748b; background:rgba(255,255,255,.88); padding:4px 10px; border-radius:999px; border:1px solid var(--border); }}
  .controls {{ display:flex; gap:6px; }}
  button {{ border:1px solid var(--border); background:#fff; color:var(--ink); border-radius:8px; padding:4px 10px; font-size:11px; font-weight:600; cursor:pointer; }}
  button:hover {{ background:#f1f5f9; }}
  .tabs {{ display:flex; gap:4px; }}
  .tab.active {{ background:#0f172a; color:#fff; border-color:#0f172a; }}
  .pane-body {{ flex:1; overflow:auto; padding:12px; }}
  .svg-host svg {{ width:100%; height:auto; display:block; }}
  table {{ width:100%; border-collapse:collapse; font-size:12px; }}
  th, td {{ text-align:left; padding:6px 8px; border-bottom:1px solid #f1f5f9; }}
  th {{ color:var(--muted); font-size:11px; text-transform:uppercase; }}
  pre {{ white-space:pre-wrap; font-size:12px; line-height:1.55; background:#f8fafc; padding:12px; border-radius:10px; border:1px solid var(--border); }}
</style>
</head>
<body>
<header>
  <div class="brand">
    <span>FigMOL v{escape(__version__)}</span>
    <span class="badge">{escape(cpx.source_path.name)}</span>
    <span class="badge" style="background:#ecfdf5;color:#047857;">100% Offline Standalone HTML</span>
  </div>
  <div class="metrics" id="metric-chips"></div>
</header>
<main>
  <section class="panel">
    <div class="panel-hdr">
      <span>Lightweight Offline 3D Pocket &amp; Contact View (Zero-CDN)</span>
      <div class="controls">
        <button id="btn-reset">Reset View</button>
        <button id="btn-spin">Toggle Spin</button>
        <button id="btn-pocket">Focus Pocket</button>
      </div>
    </div>
    <div class="canvas-wrap" id="stage">
      <canvas id="c3d"></canvas>
      <div class="hint">Drag to rotate · Scroll to zoom · Zero cloud upload</div>
    </div>
  </section>
  <section class="panel">
    <div class="panel-hdr">
      <span>Synchronized 2D Vector Diagram &amp; Evidence</span>
      <div class="tabs">
        <button class="tab active" data-tab="svg">2D Vector Map</button>
        <button class="tab" data-tab="table">Contacts</button>
        <button class="tab" data-tab="methods">Methods</button>
      </div>
    </div>
    <div class="pane-body" id="tab-svg"><div class="svg-host">{svg_2d}</div></div>
    <div class="pane-body" id="tab-table" style="display:none;"><table id="contacts-tbl"></table></div>
    <div class="pane-body" id="tab-methods" style="display:none;"><pre id="methods-box"></pre></div>
  </section>
</main>
<script>
const SCENE = {safe_scene_json};
const CONTACTS = {safe_contacts_json};
const SUMMARY = {safe_summary_json};

// Populate header metrics
const chips = document.getElementById("metric-chips");
const addChip = (t) => {{ const s = document.createElement("span"); s.className = "chip"; s.textContent = t; chips.appendChild(s); }};
addChip("ΔSASA: " + SUMMARY.buried_area_a2 + " Å²");
if (SUMMARY.ipsae !== null && SUMMARY.ipsae !== undefined) addChip("ipSAE: " + SUMMARY.ipsae);
if (SUMMARY.pdockq2 !== null && SUMMARY.pdockq2 !== undefined) addChip("pDockQ2: " + SUMMARY.pdockq2);
addChip("H-bonds: " + (SUMMARY.counts.HBond || 0));
if (SUMMARY.counts.SaltBridge) addChip("Salt: " + SUMMARY.counts.SaltBridge);
addChip("Clashes: " + SUMMARY.steric_clashes);

// Populate contacts table & methods
// Build the contacts table with safe DOM helpers (textContent only - never innerHTML interpolation).
const tbl = document.getElementById("contacts-tbl");
const cell = (tag, text, bold) => {{
  const el = document.createElement(tag);
  if (bold) {{ const b = document.createElement("b"); b.textContent = text; el.appendChild(b); }}
  else {{ el.textContent = text; }}
  return el;
}};
const thead = document.createElement("thead");
const hrow = document.createElement("tr");
["Type", "Partner", "Receptor", "Dist (Å)", "Evidence"].forEach(h => hrow.appendChild(cell("th", h, false)));
thead.appendChild(hrow);
const tbody = document.createElement("tbody");
for (const c of CONTACTS) {{
  const tr = document.createElement("tr");
  tr.appendChild(cell("td", String(c.kind ?? ""), true));
  tr.appendChild(cell("td", String(c.partner_label ?? "") + "." + String(c.partner_atom ?? ""), false));
  tr.appendChild(cell("td", String(c.receptor_label ?? "") + "." + String(c.receptor_atom ?? ""), false));
  tr.appendChild(cell("td", String(c.distance ?? ""), false));
  tr.appendChild(cell("td", String(c.evidence_level || "heavy_atom"), false));
  tbody.appendChild(tr);
}}
tbl.replaceChildren(thead, tbody);
document.getElementById("methods-box").textContent = SUMMARY.methods;

// Tab switch
document.querySelectorAll(".tab").forEach(btn => {{
  btn.addEventListener("click", () => {{
    document.querySelectorAll(".tab").forEach(b => b.classList.remove("active"));
    btn.classList.add("active");
    ["svg","table","methods"].forEach(id => {{
      document.getElementById("tab-" + id).style.display = (btn.dataset.tab === id) ? "block" : "none";
    }});
  }});
}});

// Lightweight zero-dependency interactive 3D depth-sorted canvas renderer (guaranteed file:// offline!)
const canvas = document.getElementById("c3d");
const ctx = canvas.getContext("2d");
const stage = document.getElementById("stage");
let rx = 0.35, ry = -0.55, spinning = false, dragging = false, lx = 0, ly = 0;
const _allPts = [
  ...SCENE.chains.flatMap(c => c.ca),
  ...(SCENE.partner_atoms || []).map(a => a.p),
];
const _maxR = Math.max(12.0, ..._allPts.map(p => Math.hypot(p[0]-SCENE.center[0], p[1]-SCENE.center[1], p[2]-SCENE.center[2])));
const _camDist = Math.max(160.0, _maxR * 3.4);
let zoom = Math.max(3.5, Math.min(20.0, 210.0 / _maxR));

const EL_COLOR = {{ C:"#D97706", N:"#2563EB", O:"#DC2626", S:"#CA8A04", F:"#059669", CL:"#16A34A", BR:"#9A3412", P:"#EA580C" }};
const IX_COLOR = {{ HBond:"#0284C7", SaltBridge:"#D97706", PiStacking:"#7C3AED", CationPi:"#9333EA", WaterBridge:"#0EA5E9", CovalentBridge:"#DC2626", IMHB:"#EC4899", Metal:"#6366F1", Halogen:"#059669", Hydrophobic:"#10B981" }};

function resize() {{
  const dpr = window.devicePixelRatio || 1;
  canvas.width = Math.max(300, stage.clientWidth * dpr);
  canvas.height = Math.max(300, stage.clientHeight * dpr);
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  draw();
}}
function proj(p) {{
  const cx = SCENE.center[0], cy = SCENE.center[1], cz = SCENE.center[2];
  let x = p[0] - cx, y = p[1] - cy, z = p[2] - cz;
  const cy1 = Math.cos(ry), sy1 = Math.sin(ry);
  let x1 = x * cy1 + z * sy1, z1 = -x * sy1 + z * cy1;
  const cx1 = Math.cos(rx), sx1 = Math.sin(rx);
  let y2 = y * cx1 - z1 * sx1, z2 = y * sx1 + z1 * cx1;
  const persp = _camDist / Math.max(35, _camDist - z2);
  const w = stage.clientWidth, h = stage.clientHeight;
  return [w * 0.5 + x1 * zoom * persp, h * 0.5 - y2 * zoom * persp, z2, persp];
}}
function draw() {{
  const w = stage.clientWidth, h = stage.clientHeight;
  ctx.clearRect(0, 0, w, h);
  // 1. Receptor & partner backbone ribbons
  for (const ch of SCENE.chains) {{
    ctx.beginPath();
    ctx.lineWidth = ch.role === "partner" ? 4.2 : 2.6;
    ctx.strokeStyle = ch.role === "partner" ? "rgba(225,29,72,0.72)" : "rgba(148,163,184,0.58)";
    ctx.lineJoin = "round"; ctx.lineCap = "round";
    ch.ca.forEach((pt, i) => {{
      const [sx, sy] = proj(pt);
      if (i === 0) ctx.moveTo(sx, sy); else ctx.lineTo(sx, sy);
    }});
    ctx.stroke();
  }}
  // 1b. Contacting receptor pocket sidechain sticks
  const pkt = (SCENE.pocket_atoms || []).map(a => ({{ ...a, pr: proj(a.p) }}));
  ctx.lineWidth = 1.9; ctx.strokeStyle = "rgba(71,85,105,0.72)";
  for (const [i, j] of (SCENE.pocket_bonds || [])) {{
    if (!pkt[i] || !pkt[j]) continue;
    ctx.beginPath(); ctx.moveTo(pkt[i].pr[0], pkt[i].pr[1]); ctx.lineTo(pkt[j].pr[0], pkt[j].pr[1]); ctx.stroke();
  }}
  for (const a of pkt) {{
    if (a.el === "C") continue;
    const r = Math.max(2.0, Math.min(5.0, 0.24 * zoom * a.pr[3]));
    ctx.beginPath(); ctx.arc(a.pr[0], a.pr[1], r, 0, Math.PI * 2);
    ctx.fillStyle = EL_COLOR[a.el] || "#64748B"; ctx.fill();
  }}
  // 2. Partner sticks
  const pat = SCENE.partner_atoms.map(a => ({{ ...a, pr: proj(a.p) }}));
  ctx.lineWidth = 2.4; ctx.strokeStyle = "#475569";
  for (const [i, j] of SCENE.partner_bonds) {{
    if (!pat[i] || !pat[j]) continue;
    ctx.beginPath(); ctx.moveTo(pat[i].pr[0], pat[i].pr[1]); ctx.lineTo(pat[j].pr[0], pat[j].pr[1]); ctx.stroke();
  }}
  // 3. Depth-sorted partner atoms + bridged waters
  pat.sort((a, b) => a.pr[2] - b.pr[2]);
  for (const a of pat) {{
    const r = Math.max(2.6, Math.min(7.5, 0.34 * zoom * a.pr[3]));
    ctx.beginPath(); ctx.arc(a.pr[0], a.pr[1], r, 0, Math.PI * 2);
    ctx.fillStyle = EL_COLOR[a.el] || "#64748B"; ctx.fill();
    ctx.lineWidth = 0.8; ctx.strokeStyle = "#FFFFFF"; ctx.stroke();
  }}
  for (const wc of (SCENE.waters || [])) {{
    const wp = proj(wc);
    ctx.beginPath(); ctx.arc(wp[0], wp[1], Math.max(3.5, Math.min(6.5, 0.28 * zoom * wp[3])), 0, Math.PI * 2);
    ctx.fillStyle = "#38BDF8"; ctx.fill(); ctx.lineWidth = 1; ctx.strokeStyle = "#FFFFFF"; ctx.stroke();
  }}
  // 4. Interaction dashed lines (routed via water when WaterBridge!)
  ctx.save();
  ctx.setLineDash([5, 4]);
  for (const c of SCENE.contacts) {{
    if (c.kind === "Hydrophobic") continue;
    const a = proj(c.p1), b = proj(c.p2);
    ctx.lineWidth = 2.1; ctx.strokeStyle = IX_COLOR[c.kind] || "#0284C7";
    ctx.beginPath();
    if (c.w) {{
      const wp = proj(c.w);
      ctx.moveTo(a[0], a[1]); ctx.lineTo(wp[0], wp[1]); ctx.lineTo(b[0], b[1]);
    }} else {{
      ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]);
    }}
    ctx.stroke();
  }}
  ctx.restore();
}}
stage.addEventListener("pointerdown", e => {{ dragging = true; lx = e.clientX; ly = e.clientY; }});
window.addEventListener("pointerup", () => dragging = false);
window.addEventListener("pointermove", e => {{
  if (!dragging) return;
  ry += (e.clientX - lx) * 0.01; rx += (e.clientY - ly) * 0.01;
  lx = e.clientX; ly = e.clientY; draw();
}});
stage.addEventListener("wheel", e => {{ e.preventDefault(); zoom = Math.max(4, Math.min(48, zoom * (e.deltaY > 0 ? 0.92 : 1.09))); draw(); }}, {{ passive:false }});
document.getElementById("btn-reset").onclick = () => {{ rx = 0.35; ry = -0.55; zoom = 14.0; draw(); }};
document.getElementById("btn-pocket").onclick = () => {{ zoom = 24.0; draw(); }};
document.getElementById("btn-spin").onclick = () => {{ spinning = !spinning; if (spinning) tick(); }};
function tick() {{ if (!spinning) return; ry += 0.012; draw(); requestAnimationFrame(tick); }}
window.addEventListener("resize", resize);
resize();
</script>
</body>
</html>
"""
    out = Path(out_path).expanduser().resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8", newline="\n")
    return out
