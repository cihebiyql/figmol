import React, { useMemo, useState } from 'react';
import { StudioStatePayload } from '../types/studio';

interface Props {
  state: StudioStatePayload;
  lang?: 'zh' | 'en';
  onFocusResidue: (chain: string, authSeq: number, coord?: [number, number, number]) => void;
}

const RES_CLASS_STYLE: Record<string, { fill: string; stroke: string }> = {
  acidic: { fill: '#FEF2F2', stroke: '#DC2626' },
  basic: { fill: '#EFF6FF', stroke: '#2563EB' },
  polar: { fill: '#F0FDFA', stroke: '#0D9488' },
  aromatic: { fill: '#FAF5FF', stroke: '#7C3AED' },
  hydrophobic: { fill: '#F8FAFC', stroke: '#64748B' },
  other: { fill: '#FFFFFF', stroke: '#475569' },
};

/**
 * Publication-grade Interactive 2D Vector SVG Interaction Map (or block-averaged PAE Heatmap with colorbar in T5).
 * Features: strict isotropic ACS hexagons, 2-layer zero-line-piercing badges, hydrophobic spoked arcs, clickable legend filters.
 */
export function Interactive2DPanel({ state, lang = 'zh', onFocusResidue }: Props) {
  const pal = state.palette_colors ?? {};
  const mode = state.spec.layout.mode;
  const [hiddenKinds, setHiddenKinds] = useState<Set<string>>(new Set());

  const toggleKind = (kind: string) => {
    setHiddenKinds((prev) => {
      const next = new Set(prev);
      if (next.has(kind)) next.delete(kind);
      else next.add(kind);
      return next;
    });
  };

  const typeColor: Record<string, string> = {
    HBond: pal.hbond ?? '#0284C7',
    SaltBridge: pal.salt_bridge ?? '#D97706',
    PiStacking: pal.pi_stacking ?? '#7C3AED',
    CationPi: pal.cation_pi ?? '#9333EA',
    Halogen: pal.halogen ?? '#059669',
    Hydrophobic: pal.hydrophobic ?? '#94A3B8',
    CovalentBridge: pal.covalent_bridge ?? '#DC2626',
    IMHB: pal.imhb ?? '#EC4899',
    WaterBridge: pal.water_bridge ?? '#38BDF8',
    Metal: pal.metal ?? '#6366F1',
    CHPi: pal.ch_pi ?? '#0D9488',
    SPi: pal.s_pi ?? '#CA8A04',
    AmidePi: pal.amide_pi ?? '#8B5CF6',
  };

  const coordLookup = useMemo(() => {
    const map = new Map<string, [number, number, number]>();
    for (const r of state.interactions?.interface_receptor_residues ?? []) {
      map.set(`${r.chain}:${r.auth_seq_id}`, r.coord);
    }
    for (const r of state.interactions?.interface_partner_residues ?? []) {
      map.set(`${r.chain}:${r.auth_seq_id}`, r.coord);
    }
    return map;
  }, [state.interactions]);

  // Publication-grade PAE Heatmap (block-averaged downsampling + continuous colorbar + chain dividers + ipSAE/pDockQ2!)
  if (mode === 'split_3d_pae' && state.pae_matrix) {
    const mat = state.pae_matrix;
    const n = mat.length;
    const grid = Math.min(n, 42);
    const cell = 286 / grid;
    const metrics = state.inspect?.confidence_metrics ?? {};

    // True block-average downsampling
    const blocks: number[][] = [];
    for (let ri = 0; ri < grid; ri++) {
      const r0 = Math.floor((ri * n) / grid);
      const r1 = Math.max(r0 + 1, Math.floor(((ri + 1) * n) / grid));
      const row: number[] = [];
      for (let ci = 0; ci < grid; ci++) {
        const c0 = Math.floor((ci * n) / grid);
        const c1 = Math.max(c0 + 1, Math.floor(((ci + 1) * n) / grid));
        let sum = 0;
        let cnt = 0;
        for (let r = r0; r < r1; r++) {
          for (let c = c0; c < c1; c++) {
            sum += mat[r][c];
            cnt++;
          }
        }
        row.push(cnt > 0 ? sum / cnt : 0);
      }
      blocks.push(row);
    }

    const paeCol = (v: number) => {
      const t = Math.max(0, Math.min(1, v / 30));
      if (t < 0.35) {
        const u = t / 0.35;
        return `rgb(${Math.round(6 + 46 * u)},${Math.round(95 + 80 * u)},${Math.round(70 + 46 * u)})`;
      }
      if (t < 0.72) {
        const u = (t - 0.35) / 0.37;
        return `rgb(${Math.round(52 + 134 * u)},${Math.round(175 + 60 * u)},${Math.round(116 + 80 * u)})`;
      }
      const u = (t - 0.72) / 0.28;
      return `rgb(${Math.round(186 + 68 * u)},${Math.round(235 + 19 * u)},${Math.round(196 + 58 * u)})`;
    };

    const polyChains = (state.inspect?.chains ?? []).filter((c) => c.polymer_length > 0);
    const totalPoly = polyChains.reduce((s, c) => s + c.polymer_length, 0) || n;
    const dividers: number[] = [];
    let cum = 0;
    for (let i = 0; i < polyChains.length - 1; i++) {
      cum += polyChains[i].polymer_length;
      const frac = cum / totalPoly;
      if (frac > 0.02 && frac < 0.98) dividers.push(frac);
    }

    return (
      <div className="h-full w-full flex flex-col items-center justify-center bg-[#FAFBFD] border-l border-slate-200/80 p-4">
        <div className="flex flex-wrap items-center justify-center gap-1.5 mb-3 text-xs font-semibold text-slate-700">
          <span>{lang === 'zh' ? 'PAE 误差矩阵' : 'PAE Matrix'}</span>
          {typeof metrics.iptm === 'number' && (
            <span className="px-2 py-0.5 rounded-full bg-emerald-50 text-emerald-700 border border-emerald-200">
              ipTM {metrics.iptm.toFixed(2)}
            </span>
          )}
          {typeof metrics.ipsae === 'number' && (
            <span className="px-2 py-0.5 rounded-full bg-violet-50 text-violet-700 border border-violet-200">
              ipSAE {metrics.ipsae.toFixed(2)}
            </span>
          )}
          {typeof metrics.pdockq2 === 'number' && (
            <span className="px-2 py-0.5 rounded-full bg-sky-50 text-sky-700 border border-sky-200">
              pDockQ2 {metrics.pdockq2.toFixed(2)}
            </span>
          )}
        </div>
        <svg viewBox="0 0 385 335" className="w-full max-w-[385px] h-auto">
          {blocks.map((row, ri) =>
            row.map((v, ci) => (
              <rect
                key={`${ri}-${ci}`}
                x={28 + ci * cell}
                y={10 + ri * cell}
                width={cell + 0.4}
                height={cell + 0.4}
                fill={paeCol(v)}
              />
            )),
          )}
          {dividers.map((f, idx) => (
            <g key={idx}>
              <line x1={28 + f * 286} y1={10} x2={28 + f * 286} y2={296} stroke="#0F172A" strokeWidth={1.1} strokeDasharray="3,2" />
              <line x1={28} y1={10 + f * 286} x2={314} y2={10 + f * 286} stroke="#0F172A" strokeWidth={1.1} strokeDasharray="3,2" />
            </g>
          ))}
          <rect x={28} y={10} width={286} height={286} fill="none" stroke="#334155" strokeWidth={1.2} />
          {/* Continuous Colorbar (0 to 30 Å) */}
          {Array.from({ length: 24 }).map((_, i) => {
            const t = i / 23;
            const y = 10 + (1 - t) * (286 - 286 / 24);
            return <rect key={i} x={326} y={y} width={12} height={286 / 24 + 0.8} fill={paeCol(t * 30)} />;
          })}
          <rect x={326} y={10} width={12} height={286} fill="none" stroke="#64748B" strokeWidth={0.8} />
          <text x={343} y={18} fontSize={9.5} fill="#334155">30 Å</text>
          <text x={343} y={156} fontSize={9.5} fill="#334155">15</text>
          <text x={343} y={296} fontSize={9.5} fill="#334155">0 Å</text>
          <text x={171} y={316} textAnchor="middle" fontSize={10.5} fill="#64748B">
            Scored Residue (1 – {n})
          </text>
          <text x={12} y={153} textAnchor="middle" transform="rotate(-90 12 153)" fontSize={10.5} fill="#64748B">
            Aligned Residue
          </text>
        </svg>
      </div>
    );
  }

  const layout = state.interactions?.layout_2d;
  if (!layout) return null;

  const elColors: Record<string, string> = {
    N: '#2563EB',
    O: '#DC2626',
    S: '#CA8A04',
    P: '#EA580C',
    F: '#16A34A',
    CL: '#16A34A',
    BR: '#991B1B',
  };

  // Strict isotropic square coordinate space inside 420x370 viewBox (ACS regular hexagons, well-proportioned fill!)
  const ISO = 348;
  const OX = 36;
  const OY = 12;

  const kindLabel: Record<string, string> = {
    HBond: 'H-bond',
    SaltBridge: 'Salt',
    PiStacking: 'π–π',
    CationPi: 'Cation–π',
    Halogen: 'Halogen',
    Hydrophobic: 'Hydrophob.',
    CovalentBridge: 'Bridge',
    IMHB: 'IMHB',
    WaterBridge: 'H₂O',
    Metal: 'Metal',
    CHPi: 'CH–π',
    SPi: 'S–π',
    AmidePi: 'Amide–π',
  };

  const visibleEdges = (layout.edges ?? []).filter((e: any) => !hiddenKinds.has(e.kind));
  const drawnCounts: Record<string, number> = {};
  for (const e of layout.edges ?? []) {
    if (layout.mode === 'ligand_2d' && e.kind === 'Hydrophobic') continue;
    drawnCounts[e.kind] = (drawnCounts[e.kind] ?? 0) + 1;
  }
  if (layout.mode === 'ligand_2d') {
    const spoked = (layout.residue_pills ?? []).filter((p: any) => p.hydrophobic_only).length;
    if (spoked > 0) drawnCounts.Hydrophobic = spoked;
  }
  if (layout.is_cyclic) drawnCounts.CovalentBridge = Math.max(1, (layout.covalent_bridges ?? []).length);
  if ((layout.imhb_arcs ?? []).length > 0) drawnCounts.IMHB = (layout.imhb_arcs ?? []).length;
  const legendEntries = Object.entries(drawnCounts).filter(([, v]) => v > 0);

  return (
    <div className="h-full w-full flex flex-col bg-[#FAFBFD] px-3.5 py-2.5 select-none overflow-hidden">
      <div className="flex items-center justify-between mb-1 px-0.5 gap-2 shrink-0">
        <div className="flex items-center gap-2 min-w-0">
          <span className="text-xs font-semibold text-slate-800 truncate">
            {lang === 'zh' ? '2D 矢量互作图' : '2D Vector Interaction Map'}
          </span>
          <span className="text-[11px] text-slate-400 truncate hidden md:inline">
            {lang === 'zh' ? '点击残基聚焦 3D' : 'Click residue to focus 3D'}
          </span>
        </div>
        <span className="text-[10.5px] font-medium px-1.5 py-0.5 rounded bg-slate-100 text-slate-500 shrink-0">
          SVG
        </span>
      </div>

      <div className="flex-1 min-h-0 flex items-center justify-center overflow-hidden">
        <svg viewBox="0 0 420 370" className="w-full h-full max-w-[540px] max-h-full">
          {layout.mode === 'ligand_2d' && layout.atoms?.length > 0 ? (
            <>
              {/* Layer 1: Polar/aromatic/water dashed lines ONLY */}
              {visibleEdges
                .filter((e: any) => e.kind !== 'Hydrophobic')
                .map((e: any, idx: number) => {
                  const x1 = OX + e.x1 * ISO;
                  const y1 = OY + e.y1 * ISO;
                  const x2 = OX + e.x2 * ISO;
                  const y2 = OY + e.y2 * ISO;
                  const col = typeColor[e.kind] ?? '#0284C7';
                  return (
                    <line
                      key={`el-${idx}`}
                      x1={x1}
                      y1={y1}
                      x2={x2}
                      y2={y2}
                      stroke={col}
                      strokeWidth={['HBond', 'SaltBridge', 'Metal', 'PiStacking', 'CationPi'].includes(e.kind) ? 1.8 : 1.3}
                      strokeDasharray={e.kind === 'CovalentBridge' ? undefined : '4,3'}
                      opacity={0.9}
                    />
                  );
                })}

              {/* Layer 1b: Medicinal-chemistry spoked arcs (eyelashes) for hydrophobic burial */}
              {!hiddenKinds.has('Hydrophobic') &&
                (layout.residue_pills ?? [])
                  .filter((p: any) => p.hydrophobic_only)
                  .map((p: any) => {
                    const px = OX + p.x * ISO;
                    const py = OY + p.y * ISO;
                    const ax = OX + (p.anchor_x ?? 0.5) * ISO;
                    const ay = OY + (p.anchor_y ?? 0.5) * ISO;
                    const vx = ax - px;
                    const vy = ay - py;
                    const d = Math.hypot(vx, vy) + 1e-6;
                    const ux = vx / d;
                    const uy = vy / d;
                    const base = Math.atan2(uy, ux);
                    const r = 22;
                    const cx = px + ux * 12;
                    const cy = py + uy * 12;
                    const a0 = base - 0.65;
                    const a1 = base + 0.65;
                    const xs = cx + r * Math.cos(a0);
                    const ys = cy + r * Math.sin(a0);
                    const xe = cx + r * Math.cos(a1);
                    const ye = cy + r * Math.sin(a1);
                    return (
                      <g key={`sp-${p.id}`}>
                        <path d={`M ${xs},${ys} A ${r},${r} 0 0 1 ${xe},${ye}`} fill="none" stroke="#94A3B8" strokeWidth={1.3} />
                        {[0, 1, 2, 3, 4, 5].map((k) => {
                          const ak = a0 + ((a1 - a0) * k) / 5;
                          return (
                            <line
                              key={k}
                              x1={cx + r * Math.cos(ak)}
                              y1={cy + r * Math.sin(ak)}
                              x2={cx + (r + 5) * Math.cos(ak)}
                              y2={cy + (r + 5) * Math.sin(ak)}
                              stroke="#94A3B8"
                              strokeWidth={1.0}
                              strokeLinecap="round"
                            />
                          );
                        })}
                      </g>
                    );
                  })}

              {/* Layer 2: Ligand chemical bonds (isotropic!) */}
              {(layout.bonds ?? []).map((b: any, idx: number) => {
                const a1 = layout.atoms[b.a1];
                const a2 = layout.atoms[b.a2];
                const x1 = OX + a1.x * ISO;
                const y1 = OY + a1.y * ISO;
                const x2 = OX + a2.x * ISO;
                const y2 = OY + a2.y * ISO;
                const dx = x2 - x1;
                const dy = y2 - y1;
                const len = Math.hypot(dx, dy) + 1e-6;
                const nx = -dy / len;
                const ny = dx / len;
                if (b.order >= 2.5) {
                  return (
                    <g key={`b-${idx}`}>
                      <line x1={x1} y1={y1} x2={x2} y2={y2} stroke="#1E293B" strokeWidth={1.6} strokeLinecap="round" />
                      <line x1={x1 + nx * 2.5} y1={y1 + ny * 2.5} x2={x2 + nx * 2.5} y2={y2 + ny * 2.5} stroke="#1E293B" strokeWidth={1.3} strokeLinecap="round" />
                      <line x1={x1 - nx * 2.5} y1={y1 - ny * 2.5} x2={x2 - nx * 2.5} y2={y2 - ny * 2.5} stroke="#1E293B" strokeWidth={1.3} strokeLinecap="round" />
                    </g>
                  );
                }
                if (b.order >= 1.8) {
                  return (
                    <g key={`b-${idx}`}>
                      <line x1={x1 + nx * 2.0} y1={y1 + ny * 2.0} x2={x2 + nx * 2.0} y2={y2 + ny * 2.0} stroke="#1E293B" strokeWidth={1.6} strokeLinecap="round" />
                      <line x1={x1 - nx * 2.0} y1={y1 - ny * 2.0} x2={x2 - nx * 2.0} y2={y2 - ny * 2.0} stroke="#1E293B" strokeWidth={1.6} strokeLinecap="round" />
                    </g>
                  );
                }
                return <line key={`b-${idx}`} x1={x1} y1={y1} x2={x2} y2={y2} stroke="#1E293B" strokeWidth={1.8} strokeLinecap="round" />;
              })}

              {/* Layer 2b: True circular aromatic rings */}
              {(layout.aromatic_rings ?? []).map((ring: any, idx: number) => (
                <circle
                  key={`ar-${idx}`}
                  cx={OX + ring[0][0] * ISO}
                  cy={OY + ring[0][1] * ISO}
                  r={ring[1][0] * ISO}
                  fill="none"
                  stroke="#334155"
                  strokeWidth={1.25}
                  strokeDasharray="3,2"
                />
              ))}

              {/* Layer 3: IUPAC heteroatom labels (OH, NH, NH2, O-) */}
              {(layout.atoms ?? []).map((a: any) =>
                a.element === 'C' ? null : (
                  <g key={`a-${a.index}`}>
                    <circle cx={OX + a.x * ISO} cy={OY + a.y * ISO} r={Math.max(6.5, ((a.formula_label || a.element).length * 3.4) + 2)} fill="#FAFBFD" />
                    <text
                      x={OX + a.x * ISO}
                      y={OY + a.y * ISO + 3.4}
                      textAnchor="middle"
                      fontSize={9.2}
                      fontWeight={700}
                      fill={elColors[a.element] ?? '#0F172A'}
                    >
                      {a.formula_label || a.element}
                    </text>
                  </g>
                ),
              )}

              {/* Layer 4 (TOP): WaterBridge H2O (d1/d2) & Distance white-halo badges (NEVER pierced by lines!) */}
              {visibleEdges.map((e: any, idx: number) => {
                const x1 = OX + e.x1 * ISO;
                const y1 = OY + e.y1 * ISO;
                const x2 = OX + e.x2 * ISO;
                const y2 = OY + e.y2 * ISO;
                const col = typeColor[e.kind] ?? '#0284C7';
                const mx = 0.47 * x1 + 0.53 * x2;
                const my = 0.47 * y1 + 0.53 * y2;
                if (e.kind === 'WaterBridge') {
                  const wx = 0.46 * x1 + 0.54 * x2;
                  const wy = 0.46 * y1 + 0.54 * y2;
                  // Place d1/d2 label on the side AWAY from the residue pill so it is NEVER clipped by the pill!
                  const labelAbove = y2 >= y1;
                  const rectY = labelAbove ? wy - 25 : wy + 12.5;
                  const textY = labelAbove ? wy - 16 : wy + 21.5;
                  return (
                    <g key={`wb-${idx}`}>
                      <circle cx={wx} cy={wy} r={11} fill="#E0F2FE" stroke={col} strokeWidth={1.15} />
                      <text x={wx} y={wy + 2.8} textAnchor="middle" fontSize={7.8} fontWeight={700} fill="#0369A1">
                        H₂O
                      </text>
                      {e.d1 && e.d2 && (
                        <>
                          <rect x={wx - 22} y={rectY} width={44} height={12.5} rx={3} fill="#FAFBFD" fillOpacity={0.96} />
                          <text x={wx} y={textY} textAnchor="middle" fontSize={7.6} fontWeight={700} fill="#0369A1">
                            {Number(e.d1).toFixed(1)}/{Number(e.d2).toFixed(1)} Å
                          </text>
                        </>
                      )}
                    </g>
                  );
                }
                if (['HBond', 'SaltBridge', 'PiStacking', 'CationPi', 'Metal', 'Halogen'].includes(e.kind)) {
                  return (
                    <g key={`db-${idx}`}>
                      <rect x={mx - 17} y={my - 7.5} width={34} height={15} rx={3} fill="#FFFFFF" stroke={col} strokeWidth={0.85} />
                      <text x={mx} y={my + 3.2} textAnchor="middle" fontSize={8.5} fontWeight={700} fill={col}>
                        {Number(e.distance).toFixed(1)} Å
                      </text>
                    </g>
                  );
                }
                return null;
              })}

              {/* Layer 5: Residue pills styled by physicochemical class */}
              {(layout.residue_pills ?? []).map((p: any) => {
                if (p.hydrophobic_only && hiddenKinds.has('Hydrophobic')) return null;
                const px = OX + p.x * ISO;
                const py = OY + p.y * ISO;
                const st = RES_CLASS_STYLE[p.res_class ?? 'other'] ?? RES_CLASS_STYLE.other;
                return (
                  <g
                    key={p.id}
                    className="cursor-pointer hover:opacity-80 transition-opacity"
                    onClick={() => onFocusResidue(p.chain, p.auth_seq, coordLookup.get(`${p.chain}:${p.auth_seq}`))}
                  >
                    <title>{`${p.label} · ΔSASA ${p.buried_sasa_a2 ?? 0} Å²`}</title>
                    <rect x={px - 33} y={py - 11} width={66} height={22} rx={11} fill={st.fill} stroke={st.stroke} strokeWidth={1.5} />
                    <text x={px} y={py + 4} textAnchor="middle" fontSize={10.2} fontWeight={700} fill="#0F172A">
                      {p.label}
                    </text>
                  </g>
                );
              })}
            </>
          ) : (
            <>
              <text x={96} y={20} textAnchor="middle" fontSize={11} fontWeight={700} fill={pal.peptide_carbon ?? '#E11D48'}>
                {layout.is_cyclic ? 'Cyclic Peptide' : 'Partner'} ({state.interactions?.partner_chain})
              </text>
              <text x={324} y={20} textAnchor="middle" fontSize={11} fontWeight={700} fill="#0F172A">
                Receptor ({state.interactions?.receptor_chain})
              </text>
              {/* Pass 1: All Bézier curves */}
              {visibleEdges.map((e: any, idx: number) => {
                const x1 = 20 + e.x1 * 380 + 38;
                const y1 = 26 + e.y1 * 330;
                const x2 = 20 + e.x2 * 380 - 38;
                const y2 = 26 + e.y2 * 330;
                const mx = (x1 + x2) / 2;
                const col = typeColor[e.kind] ?? '#0284C7';
                return (
                  <path
                    key={`pe-${idx}`}
                    d={`M ${x1},${y1} C ${mx},${y1} ${mx},${y2} ${x2},${y2}`}
                    fill="none"
                    stroke={col}
                    strokeWidth={e.kind === 'Hydrophobic' ? 1.0 : 1.9}
                    strokeDasharray={e.kind === 'CovalentBridge' ? undefined : '4,3'}
                    opacity={e.kind === 'Hydrophobic' ? 0.5 : 0.9}
                  />
                );
              })}
              {/* Pass 2: Distance & H2O badges ON TOP of every curve */}
              {visibleEdges.map((e: any, idx: number) => {
                const x1 = 20 + e.x1 * 380 + 38;
                const y1 = 26 + e.y1 * 330;
                const x2 = 20 + e.x2 * 380 - 38;
                const y2 = 26 + e.y2 * 330;
                const mx = (x1 + x2) / 2;
                const my = (y1 + y2) / 2;
                const col = typeColor[e.kind] ?? '#0284C7';
                if (e.kind === 'WaterBridge') {
                  return (
                    <g key={`pwb-${idx}`}>
                      <circle cx={mx} cy={my} r={9} fill="#E0F2FE" stroke={col} strokeWidth={1.0} />
                      <text x={mx} y={my + 2.8} textAnchor="middle" fontSize={7.2} fontWeight={700} fill="#0369A1">
                        H₂O
                      </text>
                    </g>
                  );
                }
                if (['HBond', 'SaltBridge', 'PiStacking', 'CationPi', 'Metal'].includes(e.kind)) {
                  return (
                    <g key={`pdb-${idx}`}>
                      <rect x={mx - 16} y={my - 7} width={32} height={14} rx={3} fill="#FFFFFF" stroke={col} strokeWidth={0.8} />
                      <text x={mx} y={my + 3} textAnchor="middle" fontSize={8.2} fontWeight={700} fill={col}>
                        {Number(e.distance).toFixed(1)} Å
                      </text>
                    </g>
                  );
                }
                return null;
              })}
              {(layout.left_nodes ?? []).map((n: any) => {
                const nx = 20 + n.x * 380;
                const ny = 26 + n.y * 330;
                return (
                  <g
                    key={n.id}
                    className="cursor-pointer hover:opacity-80"
                    onClick={() => onFocusResidue(n.chain, n.auth_seq, coordLookup.get(`${n.chain}:${n.auth_seq}`))}
                  >
                    <rect x={nx - 38} y={ny - 11} width={76} height={22} rx={5} fill="#FFF1F2" stroke={pal.peptide_carbon ?? '#E11D48'} strokeWidth={1.4} />
                    <text x={nx} y={ny + 4} textAnchor="middle" fontSize={10.5} fontWeight={700} fill="#0F172A">
                      {n.label}
                    </text>
                  </g>
                );
              })}
              {(layout.right_nodes ?? []).map((n: any) => {
                const nx = 20 + n.x * 380;
                const ny = 26 + n.y * 330;
                const st = RES_CLASS_STYLE[n.res_class ?? 'other'] ?? RES_CLASS_STYLE.other;
                return (
                  <g
                    key={n.id}
                    className="cursor-pointer hover:opacity-80"
                    onClick={() => onFocusResidue(n.chain, n.auth_seq, coordLookup.get(`${n.chain}:${n.auth_seq}`))}
                  >
                    <title>{`${n.label} · ΔSASA ${n.buried_sasa_a2 ?? 0} Å²`}</title>
                    <rect x={nx - 38} y={ny - 11} width={76} height={22} rx={5} fill={st.fill} stroke={st.stroke} strokeWidth={1.4} />
                    <text x={nx} y={ny + 4} textAnchor="middle" fontSize={10.5} fontWeight={700} fill="#0F172A">
                      {n.label}
                    </text>
                  </g>
                );
              })}
            </>
          )}
        </svg>
      </div>

      {/* Clickable Interactive Legend Filter Bar */}
      {legendEntries.length > 0 && (
        <div className="flex flex-wrap items-center gap-1.5 pt-2 border-t border-slate-200/70">
          {legendEntries.map(([kind, count]) => {
            const off = hiddenKinds.has(kind);
            const col = typeColor[kind] ?? '#64748B';
            return (
              <button
                key={kind}
                onClick={() => toggleKind(kind)}
                className={`inline-flex items-center gap-1 px-2 py-0.5 rounded-full text-[10.5px] font-semibold border transition ${
                  off
                    ? 'bg-slate-100 text-slate-400 border-slate-200 line-through'
                    : 'bg-white text-slate-700 border-slate-200 hover:border-slate-400'
                }`}
                title={lang === 'zh' ? '点击显示/隐藏该类互作' : 'Click to toggle interaction layer'}
              >
                <span className="w-2 h-2 rounded-full" style={{ backgroundColor: off ? '#CBD5E1' : col }} />
                {kindLabel[kind] ?? kind} ({count})
              </button>
            );
          })}
        </div>
      )}
    </div>
  );
}
