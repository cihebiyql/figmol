import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { StudioStatePayload } from '../types/studio';

interface Props {
  state: StudioStatePayload;
  lang?: 'zh' | 'en';
  hoveredResidue?: { chain: string; authSeq: number; icode?: string } | null;
  onHoverResidue?: (res: { chain: string; authSeq: number; icode?: string } | null) => void;
  onFocusResidue: (chain: string, authSeq: number, coord?: [number, number, number], icode?: string) => void;
  onSync3dTypes?: (nextVisibleTypes: string[]) => void;
  onSaveLayout2D?: (nodeId: string, x: number, y: number) => void;
  onResetLayout2D?: () => void;
  /** Dark 3D canvas (#0F172A): switch the 2D map to the cohesive dark-slate publication palette. */
  dark?: boolean;
}

const RES_CLASS_STYLE: Record<string, { fill: string; stroke: string }> = {
  acidic: { fill: '#FEF2F2', stroke: '#DC2626' },
  basic: { fill: '#EFF6FF', stroke: '#2563EB' },
  polar: { fill: '#F0FDFA', stroke: '#0D9488' },
  aromatic: { fill: '#FAF5FF', stroke: '#7C3AED' },
  hydrophobic: { fill: '#F8FAFC', stroke: '#64748B' },
  other: { fill: '#FFFFFF', stroke: '#475569' },
};

/** Dark-glass residue pills: luminous strokes on #0B1220 so the split 3D+2D figure reads as ONE scene. */
const RES_CLASS_STYLE_DARK: Record<string, { fill: string; stroke: string }> = {
  acidic: { fill: '#2A1418', stroke: '#F87171' },
  basic: { fill: '#121E36', stroke: '#60A5FA' },
  polar: { fill: '#0B2522', stroke: '#2DD4BF' },
  aromatic: { fill: '#1F1535', stroke: '#A78BFA' },
  hydrophobic: { fill: '#151C2B', stroke: '#94A3B8' },
  other: { fill: '#111A2C', stroke: '#CBD5E1' },
};

/** Luminous dark variants of the interaction-type hues (keeps WCAG-level contrast on #0B1220). */
const DARK_TYPE_COLOR: Record<string, string> = {
  HBond: '#38BDF8',
  SaltBridge: '#FBBF24',
  PiStacking: '#A78BFA',
  CationPi: '#C084FC',
  Halogen: '#34D399',
  Hydrophobic: '#94A3B8',
  CovalentBridge: '#FB7185',
  IMHB: '#F472B6',
  WaterBridge: '#7DD3FC',
  Metal: '#818CF8',
  CHPi: '#2DD4BF',
  SPi: '#FACC15',
  AmidePi: '#C4B5FD',
};

interface BadgeBox {
  x: number;
  y: number;
  w: number;
  h: number;
}

/** Place a 2D badge without colliding against residue pills or already-placed badges! */
function placeNonOverlappingBadge(
  cx: number,
  cy: number,
  w: number,
  h: number,
  ux: number,
  uy: number,
  occupied: BadgeBox[],
  bounds: { x0: number; y0: number; x1: number; y1: number },
): [number, number] | null {
  const nx = -uy;
  const ny = ux;
  const candidates: Array<[number, number]> = [
    [cx, cy],
    [cx + nx * 13, cy + ny * 13],
    [cx - nx * 13, cy - ny * 13],
    [cx + ux * 16, cy + uy * 16],
    [cx - ux * 16, cy - uy * 16],
    [cx + nx * 24, cy + ny * 24],
    [cx - nx * 24, cy - ny * 24],
    [cx + ux * 14 + nx * 16, cy + uy * 14 + ny * 16],
    [cx - ux * 14 - nx * 16, cy - uy * 14 - ny * 16],
  ];
  const overlaps = (x: number, y: number) => {
    if (x - w / 2 < bounds.x0 || x + w / 2 > bounds.x1 || y - h / 2 < bounds.y0 || y + h / 2 > bounds.y1) {
      return true;
    }
    for (const o of occupied) {
      if (Math.abs(x - o.x) < (w + o.w) * 0.5 + 2.5 && Math.abs(y - o.y) < (h + o.h) * 0.5 + 2.0) {
        return true;
      }
    }
    return false;
  };
  for (const [tx, ty] of candidates) {
    if (!overlaps(tx, ty)) {
      occupied.push({ x: tx, y: ty, w, h });
      return [tx, ty];
    }
  }
  return null; // Drop redundant overlapping badge cleanly rather than creating an illegible pile!
}

function panelColors(dark: boolean) {
  // Cohesive dark-canvas tokens (mirrors the #0F172A 3D canvas without turning muddy)
  return dark
    ? {
        panel: '#0B1220',
        panelClass: 'bg-[#0B1220]',
        ink: '#E2E8F0',
        inkSoft: '#94A3B8',
        bond: '#E2E8F0',
        ring: '#94A3B8',
        badgeFill: '#101B30',
        waterFill: '#0C2A40',
        waterInk: '#7DD3FC',
        hoverFill: '#3A2A08',
        hoverStroke: '#FBBF24',
        spoke: '#64748B',
        divider: 'border-slate-700/60',
      }
    : {
        panel: '#FAFBFD',
        panelClass: 'bg-[#FAFBFD]',
        ink: '#0F172A',
        inkSoft: '#64748B',
        bond: '#1E293B',
        ring: '#334155',
        badgeFill: '#FFFFFF',
        waterFill: '#E0F2FE',
        waterInk: '#0369A1',
        hoverFill: '#FEF3C7',
        hoverStroke: '#D97706',
        spoke: '#94A3B8',
        divider: 'border-slate-200/70',
      };
}

/**
 * Publication-grade Interactive 2D Vector SVG Interaction Map (or block-averaged PAE Heatmap in T5).
 * Features: strict isotropic ACS hexagons, AABB collision-free distance/water badges, cyclic peptide arcs,
 * 2D zoom/pan, clickable 3D-synced legend filters, and bidirectional 3D hover highlighting.
 */
export const Interactive2DPanel = React.memo(function Interactive2DPanel(props: Props) {
  const { state, lang = 'zh', dark = false } = props;
  // Publication-grade PAE Heatmap (block-averaged downsampling + continuous colorbar + chain dividers + ipSAE/pDockQ2!)
  if (state.spec.layout.mode === 'split_3d_pae' && state.pae_matrix) {
    const C = panelColors(dark);
    const mat = state.pae_matrix;
    const n = mat.length;
    const grid = Math.min(n, 42);
    const cell = 286 / grid;
    const metrics = state.inspect?.confidence_metrics ?? {};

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
      <div className={`h-full w-full flex flex-col items-center justify-center ${C.panelClass} border-l ${C.divider} p-4`}>
        <div className={`flex flex-wrap items-center justify-center gap-1.5 mb-3 text-xs font-semibold ${dark ? 'text-slate-200' : 'text-slate-700'}`}>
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
              <rect key={`${ri}-${ci}`} x={28 + ci * cell} y={10 + ri * cell} width={cell + 0.4} height={cell + 0.4} fill={paeCol(v)} />
            )),
          )}
          {dividers.map((f, idx) => (
            <g key={idx}>
              <line x1={28 + f * 286} y1={10} x2={28 + f * 286} y2={296} stroke={C.ink} strokeWidth={1.1} strokeDasharray="3,2" />
              <line x1={28} y1={10 + f * 286} x2={314} y2={10 + f * 286} stroke={C.ink} strokeWidth={1.1} strokeDasharray="3,2" />
            </g>
          ))}
          <rect x={28} y={10} width={286} height={286} fill="none" stroke={C.ring} strokeWidth={1.2} />
          {Array.from({ length: 24 }).map((_, i) => {
            const t = i / 23;
            const y = 10 + (1 - t) * (286 - 286 / 24);
            return <rect key={i} x={326} y={y} width={12} height={286 / 24 + 0.8} fill={paeCol(t * 30)} />;
          })}
          <rect x={326} y={10} width={12} height={286} fill="none" stroke={C.inkSoft} strokeWidth={0.8} />
          <text x={343} y={18} fontSize={9.5} fill={C.ink}>30 Å</text>
          <text x={343} y={156} fontSize={9.5} fill={C.ink}>15</text>
          <text x={343} y={296} fontSize={9.5} fill={C.ink}>0 Å</text>
          <text x={171} y={316} textAnchor="middle" fontSize={10.5} fill={C.inkSoft}>
            Scored Residue (1 – {n})
          </text>
          <text x={12} y={153} textAnchor="middle" transform="rotate(-90 12 153)" fontSize={10.5} fill={C.inkSoft}>
            Aligned Residue
          </text>
        </svg>
      </div>
    );
  }

  const rawLayout = state.interactions?.layout_2d;
  if (!rawLayout) return null;

  return <ContactMap {...props} rawLayout={rawLayout} />;
});

function ContactMap({
  rawLayout,
  state,
  lang = 'zh',
  hoveredResidue,
  onHoverResidue,
  onFocusResidue,
  onSync3dTypes,
  onSaveLayout2D,
  onResetLayout2D,
  dark = false,
}: Props & { rawLayout: NonNullable<StudioStatePayload['interactions']>['layout_2d'] }) {
  const C = panelColors(dark);
  const pal = state.palette_colors ?? {};
  const resStyles = dark ? RES_CLASS_STYLE_DARK : RES_CLASS_STYLE;
  const scrollHostRef = useRef<HTMLDivElement | null>(null);
  const svgRef = useRef<SVGSVGElement | null>(null);
  const mode = state.spec.layout.mode;
  const [hiddenKinds, setHiddenKinds] = useState<Set<string>>(new Set());
  const [zoom, setZoom] = useState<number>(1);
  const [pan, setPan] = useState<{ x: number; y: number }>({ x: 0, y: 0 });
  const [dragPan, setDragPan] = useState<{ x: number; y: number; px: number; py: number } | null>(null);
  const [dragNode, setDragNode] = useState<{
    id: string;
    startClientX: number;
    startClientY: number;
    origX: number;
    origY: number;
    curX: number;
    curY: number;
    moved: boolean;
    mode: 'ligand' | 'ppi';
  } | null>(null);

  // Reset local filter & zoom state whenever a new structure is opened!
  useEffect(() => {
    setHiddenKinds(new Set());
    setZoom(1);
    setPan({ x: 0, y: 0 });
  }, [state.inspect?.sha256]);

  // Non-passive wheel listener: React attaches `onWheel` passively at the root, where preventDefault()
  // is ignored and Chrome logs an "Unable to preventDefault inside passive event listener" warning.
  const handleWheel = useCallback((e: WheelEvent) => {
    e.preventDefault();
    const factor = e.deltaY < 0 ? 1.14 : 0.88;
    setZoom((z) => Math.max(0.8, Math.min(3.0, Math.round(z * factor * 100) / 100)));
  }, []);

  useEffect(() => {
    const host = scrollHostRef.current;
    if (!host) return;
    host.addEventListener('wheel', handleWheel, { passive: false });
    return () => host.removeEventListener('wheel', handleWheel);
  });

  const toggleKind = (kind: string) => {
    setHiddenKinds((prev) => {
      const next = new Set(prev);
      if (next.has(kind)) next.delete(kind);
      else next.add(kind);
      if (onSync3dTypes) {
        const all3d = ['HBond', 'SaltBridge', 'PiStacking', 'CationPi', 'Halogen', 'CovalentBridge', 'WaterBridge', 'Metal', 'IMHB', 'CHPi', 'SPi', 'AmidePi'];
        onSync3dTypes(all3d.filter((k) => !next.has(k)));
      }
      return next;
    });
  };

  const typeColor: Record<string, string> = dark
    ? { ...DARK_TYPE_COLOR }
    : {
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
      const ic = ((r as any).icode ?? '').trim();
      map.set(`${r.chain}:${r.auth_seq_id}:${ic}`, r.coord);
      if (!ic) map.set(`${r.chain}:${r.auth_seq_id}`, r.coord);
    }
    for (const r of state.interactions?.interface_partner_residues ?? []) {
      const ic = ((r as any).icode ?? '').trim();
      map.set(`${r.chain}:${r.auth_seq_id}:${ic}`, r.coord);
      if (!ic) map.set(`${r.chain}:${r.auth_seq_id}`, r.coord);
    }
    return map;
  }, [state.interactions]);

  const savedOverrides = state.spec.annotations.layout_2d_overrides ?? {};
  const hasLayoutOverrides = Object.keys(savedOverrides).length > 0;

  // Apply persisted + live-dragged 2D layout overrides cleanly to pills/nodes AND re-attach connected edges!
  const layout = useMemo(() => {
    const ovMap: Record<string, { x: number; y: number }> = { ...savedOverrides };
    if (dragNode) {
      ovMap[dragNode.id] = { x: dragNode.curX, y: dragNode.curY };
    }
    if (Object.keys(ovMap).length === 0) return rawLayout;

    if (rawLayout.mode === 'ligand_2d') {
      const oldToNew = new Map<string, { x: number; y: number }>();
      const nextPills = (rawLayout.residue_pills ?? []).map((p: any) => {
        const ov = ovMap[p.id];
        if (!ov) return p;
        oldToNew.set(`${Number(p.x).toFixed(3)},${Number(p.y).toFixed(3)}`, ov);
        return { ...p, x: ov.x, y: ov.y };
      });
      const nextEdges = (rawLayout.edges ?? []).map((e: any) => {
        const hit = oldToNew.get(`${Number(e.x2).toFixed(3)},${Number(e.y2).toFixed(3)}`);
        return hit ? { ...e, x2: hit.x, y2: hit.y } : e;
      });
      return { ...rawLayout, residue_pills: nextPills, edges: nextEdges };
    }

    const leftMap = new Map<string, { x: number; y: number }>();
    const rightMap = new Map<string, { x: number; y: number }>();
    const nextLeft = (rawLayout.left_nodes ?? []).map((n: any) => {
      const ov = ovMap[n.id];
      if (!ov) return n;
      leftMap.set(`${Number(n.x).toFixed(3)},${Number(n.y).toFixed(3)}`, ov);
      return { ...n, x: ov.x, y: ov.y };
    });
    const nextRight = (rawLayout.right_nodes ?? []).map((n: any) => {
      const ov = ovMap[n.id];
      if (!ov) return n;
      rightMap.set(`${Number(n.x).toFixed(3)},${Number(n.y).toFixed(3)}`, ov);
      return { ...n, x: ov.x, y: ov.y };
    });
    const nextEdges = (rawLayout.edges ?? []).map((e: any) => {
      const h1 = leftMap.get(`${Number(e.x1).toFixed(3)},${Number(e.y1).toFixed(3)}`);
      const h2 = rightMap.get(`${Number(e.x2).toFixed(3)},${Number(e.y2).toFixed(3)}`);
      return {
        ...e,
        x1: h1 ? h1.x : e.x1,
        y1: h1 ? h1.y : e.y1,
        x2: h2 ? h2.x : e.x2,
        y2: h2 ? h2.y : e.y2,
      };
    });
    return { ...rawLayout, left_nodes: nextLeft, right_nodes: nextRight, edges: nextEdges };
  }, [rawLayout, savedOverrides, dragNode]);

  const isEmptyComplex =
    (layout.mode === 'ligand_2d' && !(layout.atoms?.length > 0)) ||
    (layout.mode !== 'ligand_2d' && !(layout.left_nodes?.length > 0) && !(layout.right_nodes?.length > 0));

  const elColors: Record<string, string> = {
    N: '#2563EB',
    O: '#DC2626',
    S: '#CA8A04',
    P: '#EA580C',
    F: '#16A34A',
    CL: '#16A34A',
    BR: '#991B1B',
    I: '#7E22CE',
    FE: '#B45309',
    ZN: '#6366F1',
    MG: '#0D9488',
  };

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
  if (layout.is_cyclic && (layout.covalent_bridges ?? []).length > 0) {
    drawnCounts.CovalentBridge = (layout.covalent_bridges ?? []).length;
  }
  if ((layout.imhb_arcs ?? []).length > 0) drawnCounts.IMHB = (layout.imhb_arcs ?? []).length;
  const legendEntries = Object.entries(drawnCounts).filter(([, v]) => v > 0);

  // Pre-compute collision-free badge positions for Layer 4 (ligand_2d) & Pass 2 (ppi_ribbon_2d)
  const placedLigandBadges = useMemo(() => {
    if (layout.mode !== 'ligand_2d') return [];
    const occupied: BadgeBox[] = [];
    // Seed occupied boxes with ALL visible residue pills so badges NEVER overlap a residue pill!
    for (const p of layout.residue_pills ?? []) {
      if (p.hydrophobic_only && hiddenKinds.has('Hydrophobic')) continue;
      occupied.push({ x: OX + p.x * ISO, y: OY + p.y * ISO, w: 68, h: 24 });
    }
    const bounds = { x0: 12, y0: 10, x1: 408, y1: 360 };
    const out: Array<{ key: string; kind: string; x: number; y: number; col: string; edge: any; labelAbove?: boolean }> = [];
    for (let idx = 0; idx < visibleEdges.length; idx++) {
      const e = visibleEdges[idx];
      if (!['WaterBridge', 'HBond', 'SaltBridge', 'PiStacking', 'CationPi', 'Metal', 'Halogen', 'CovalentBridge'].includes(e.kind)) {
        continue;
      }
      const x1 = OX + e.x1 * ISO;
      const y1 = OY + e.y1 * ISO;
      const x2 = OX + e.x2 * ISO;
      const y2 = OY + e.y2 * ISO;
      const dx = x2 - x1;
      const dy = y2 - y1;
      const len = Math.hypot(dx, dy) + 1e-6;
      const ux = dx / len;
      const uy = dy / len;
      const col = typeColor[e.kind] ?? '#0284C7';
      if (e.kind === 'WaterBridge') {
        const pos = placeNonOverlappingBadge(0.46 * x1 + 0.54 * x2, 0.46 * y1 + 0.54 * y2, 44, 34, ux, uy, occupied, bounds);
        if (pos) out.push({ key: `wb-${idx}`, kind: 'WaterBridge', x: pos[0], y: pos[1], col, edge: e, labelAbove: y2 >= y1 });
      } else {
        const pos = placeNonOverlappingBadge(0.48 * x1 + 0.52 * x2, 0.48 * y1 + 0.52 * y2, 35, 16, ux, uy, occupied, bounds);
        if (pos) out.push({ key: `db-${idx}`, kind: e.kind, x: pos[0], y: pos[1], col, edge: e });
      }
    }
    return out;
  }, [layout, visibleEdges, hiddenKinds]);

  const placedPpiBadges = useMemo(() => {
    if (layout.mode === 'ligand_2d') return [];
    const occupied: BadgeBox[] = [];
    for (const n of layout.left_nodes ?? []) occupied.push({ x: 20 + n.x * 380, y: 26 + n.y * 330, w: 80, h: 24 });
    for (const n of layout.right_nodes ?? []) occupied.push({ x: 20 + n.x * 380, y: 26 + n.y * 330, w: 80, h: 24 });
    const bounds = { x0: 95, y0: 24, x1: 325, y1: 360 };
    const out: Array<{ key: string; kind: string; x: number; y: number; col: string; edge: any }> = [];
    for (let idx = 0; idx < visibleEdges.length; idx++) {
      const e = visibleEdges[idx];
      if (!['WaterBridge', 'HBond', 'SaltBridge', 'PiStacking', 'CationPi', 'Metal', 'Halogen'].includes(e.kind)) continue;
      const x1 = 20 + e.x1 * 380 + 38;
      const y1 = 26 + e.y1 * 330;
      const x2 = 20 + e.x2 * 380 - 38;
      const y2 = 26 + e.y2 * 330;
      const dx = x2 - x1;
      const dy = y2 - y1;
      const len = Math.hypot(dx, dy) + 1e-6;
      const col = typeColor[e.kind] ?? '#0284C7';
      const w = e.kind === 'WaterBridge' ? 22 : 34;
      const h = e.kind === 'WaterBridge' ? 20 : 15;
      const pos = placeNonOverlappingBadge((x1 + x2) / 2, (y1 + y2) / 2, w, h, dx / len, dy / len, occupied, bounds);
      if (pos) out.push({ key: `pb-${idx}`, kind: e.kind, x: pos[0], y: pos[1], col, edge: e });
    }
    return out;
  }, [layout, visibleEdges]);

  const vbW = 420 / zoom;
  const vbH = 370 / zoom;
  const vbX = (420 - vbW) / 2 - pan.x;
  const vbY = (370 - vbH) / 2 - pan.y;

  const isNodeHovered = (chain: string, authSeq: number, icode = '') =>
    Boolean(
      hoveredResidue &&
        hoveredResidue.chain === chain &&
        hoveredResidue.authSeq === authSeq &&
        (!hoveredResidue.icode || hoveredResidue.icode === icode),
    );

  return (
    <div className={`h-full w-full flex flex-col ${C.panelClass} border-l ${C.divider} px-3.5 py-2.5 select-none overflow-hidden transition-colors duration-200`}>
      <div className="flex items-center justify-between mb-1 px-0.5 gap-2 shrink-0">
        <div className="flex items-center gap-2 min-w-0">
          <span className={`text-xs font-semibold truncate ${dark ? 'text-slate-100' : 'text-slate-800'}`}>
            {lang === 'zh' ? '2D 矢量互作图' : '2D Vector Interaction Map'}
          </span>
          <span className={`text-[11px] truncate hidden md:inline ${dark ? 'text-slate-500' : 'text-slate-400'}`}>
            {lang === 'zh' ? '滚轮缩放 · 点击聚焦 3D' : 'Scroll to zoom · Click to focus 3D'}
          </span>
        </div>
        <div className="flex items-center gap-1 shrink-0">
          {hasLayoutOverrides && onResetLayout2D && (
            <button
              onClick={onResetLayout2D}
              title={lang === 'zh' ? '重置拖拽后的 2D 节点坐标' : 'Reset dragged 2D node layout'}
              className={`text-[10px] font-semibold px-1.5 py-0.5 rounded border cursor-pointer ${
                dark ? 'bg-amber-500/15 text-amber-300 border-amber-400/30' : 'bg-amber-50 text-amber-700 border-amber-200'
              }`}
            >
              {lang === 'zh' ? '重置布局' : 'Reset'}
            </button>
          )}
          <button
            onClick={() => {
              const payload = JSON.stringify(
                {
                  schema: 'figmol_layout_2d_v1',
                  structure: state.inspect?.source_path?.split(/[\\/]/).pop() ?? 'complex',
                  mode: layout.mode,
                  layout_2d_overrides: savedOverrides,
                },
                null,
                2,
              );
              const blob = new Blob([payload], { type: 'application/json' });
              const a = document.createElement('a');
              a.href = URL.createObjectURL(blob);
              a.download = 'layout_2d.json';
              a.click();
              URL.revokeObjectURL(a.href);
            }}
            title={lang === 'zh' ? '导出可复现 2D 拖拽坐标 JSON' : 'Export reproducible 2D layout JSON'}
            className={`text-[10px] font-semibold px-1.5 py-0.5 rounded border cursor-pointer ${
              dark ? 'bg-white/8 text-slate-300 border-white/15' : 'bg-white text-slate-600 border-slate-200 hover:bg-slate-50'
            }`}
          >
            JSON
          </button>
          {zoom !== 1 && (
            <button
              onClick={() => {
                setZoom(1);
                setPan({ x: 0, y: 0 });
              }}
              className={`text-[10px] font-semibold px-1.5 py-0.5 rounded border cursor-pointer ${
                dark ? 'bg-sky-500/15 text-sky-300 border-sky-400/30' : 'bg-sky-50 text-sky-700 border-sky-200'
              }`}
            >
              {Math.round(zoom * 100)}% ↺
            </button>
          )}
          <span className={`text-[10.5px] font-medium px-1.5 py-0.5 rounded ${dark ? 'bg-white/8 text-slate-400' : 'bg-slate-100 text-slate-500'}`}>SVG</span>
        </div>
      </div>

      {isEmptyComplex ? (
        <div className={`flex-1 flex flex-col items-center justify-center text-center px-6 gap-2 ${dark ? 'text-slate-400' : 'text-slate-500'}`}>
          <div className={`text-xs font-semibold ${dark ? 'text-slate-200' : 'text-slate-700'}`}>
            {mode === 'split_3d_pae'
              ? lang === 'zh'
                ? '当前为实验结构，未附带 AI PAE 矩阵'
                : 'Experimental structure — no AI PAE matrix available'
              : lang === 'zh'
                ? '当前链对未检出界面非共价互作'
                : 'No interface contacts detected for active chain pair'}
          </div>
          <p className="text-[11px] leading-relaxed max-w-xs">
            {lang === 'zh'
              ? '若为单体蛋白或特殊多链复合物，可在「互作与修饰」抽屉自由切换受体与伙伴链/配体。'
              : 'For monomers or multi-chain complexes, switch the receptor/partner pair in the Inspect drawer.'}
          </p>
        </div>
      ) : (
        <div
          ref={scrollHostRef}
          className="flex-1 min-h-0 flex items-center justify-center overflow-hidden cursor-grab active:cursor-grabbing touch-none"
          onPointerDown={(e) => {
            if ((e.target as HTMLElement).closest('g.cursor-pointer')) return;
            // Capture the pointer so a pan that ends outside the panel can never leave the map stuck in drag.
            (e.currentTarget as Element).setPointerCapture?.(e.pointerId);
            setDragPan({ x: e.clientX, y: e.clientY, px: pan.x, py: pan.y });
          }}
          onPointerMove={(e) => {
            if (dragNode && svgRef.current) {
              const rect = svgRef.current.getBoundingClientRect();
              const dxSvg = ((e.clientX - dragNode.startClientX) / Math.max(1, rect.width)) * vbW;
              const dySvg = ((e.clientY - dragNode.startClientY) / Math.max(1, rect.height)) * vbH;
              const moved = dragNode.moved || Math.hypot(e.clientX - dragNode.startClientX, e.clientY - dragNode.startClientY) > 4;
              const scaleX = dragNode.mode === 'ligand' ? ISO : 380;
              const scaleY = dragNode.mode === 'ligand' ? ISO : 330;
              setDragNode({
                ...dragNode,
                curX: Math.max(-0.15, Math.min(1.15, dragNode.origX + dxSvg / scaleX)),
                curY: Math.max(-0.1, Math.min(1.1, dragNode.origY + dySvg / scaleY)),
                moved,
              });
              return;
            }
            if (!dragPan) return;
            setPan({
              x: dragPan.px + (e.clientX - dragPan.x) / zoom,
              y: dragPan.py + (e.clientY - dragPan.y) / zoom,
            });
          }}
          onPointerUp={(e) => {
            (e.currentTarget as Element).releasePointerCapture?.(e.pointerId);
            if (dragNode) {
              if (dragNode.moved && onSaveLayout2D) {
                onSaveLayout2D(dragNode.id, dragNode.curX, dragNode.curY);
              }
              setDragNode(null);
            }
            setDragPan(null);
          }}
          onPointerCancel={() => {
            setDragNode(null);
            setDragPan(null);
          }}
          onLostPointerCapture={() => {
            setDragNode(null);
            setDragPan(null);
          }}
        >
          <svg ref={svgRef} viewBox={`${vbX} ${vbY} ${vbW} ${vbH}`} className="w-full h-full max-w-[560px] max-h-full">
            {layout.mode === 'ligand_2d' && layout.atoms?.length > 0 ? (
              <>
                {/* Layer 1: Polar/aromatic/water/covalent lines */}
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
                        strokeWidth={e.kind === 'CovalentBridge' ? 2.4 : ['HBond', 'SaltBridge', 'Metal', 'PiStacking', 'CationPi'].includes(e.kind) ? 1.8 : 1.3}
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
                          <path d={`M ${xs},${ys} A ${r},${r} 0 0 1 ${xe},${ye}`} fill="none" stroke={C.spoke} strokeWidth={1.3} />
                          {[0, 1, 2, 3, 4, 5].map((k) => {
                            const ak = a0 + ((a1 - a0) * k) / 5;
                            return (
                              <line
                                key={k}
                                x1={cx + r * Math.cos(ak)}
                                y1={cy + r * Math.sin(ak)}
                                x2={cx + (r + 5) * Math.cos(ak)}
                                y2={cy + (r + 5) * Math.sin(ak)}
                                stroke={C.spoke}
                                strokeWidth={1.0}
                                strokeLinecap="round"
                              />
                            );
                          })}
                        </g>
                      );
                    })}

                {/* Layer 2: Ligand chemical bonds */}
                {(layout.bonds ?? []).map((b: any, idx: number) => {
                  const a1 = layout.atoms[b.a1];
                  const a2 = layout.atoms[b.a2];
                  if (!a1 || !a2) return null;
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
                        <line x1={x1} y1={y1} x2={x2} y2={y2} stroke={C.bond} strokeWidth={1.6} strokeLinecap="round" />
                        <line x1={x1 + nx * 2.5} y1={y1 + ny * 2.5} x2={x2 + nx * 2.5} y2={y2 + ny * 2.5} stroke={C.bond} strokeWidth={1.3} strokeLinecap="round" />
                        <line x1={x1 - nx * 2.5} y1={y1 - ny * 2.5} x2={x2 - nx * 2.5} y2={y2 - ny * 2.5} stroke={C.bond} strokeWidth={1.3} strokeLinecap="round" />
                      </g>
                    );
                  }
                  if (b.order >= 1.8) {
                    return (
                      <g key={`b-${idx}`}>
                        <line x1={x1 + nx * 2.0} y1={y1 + ny * 2.0} x2={x2 + nx * 2.0} y2={y2 + ny * 2.0} stroke={C.bond} strokeWidth={1.6} strokeLinecap="round" />
                        <line x1={x1 - nx * 2.0} y1={y1 - ny * 2.0} x2={x2 - nx * 2.0} y2={y2 - ny * 2.0} stroke={C.bond} strokeWidth={1.6} strokeLinecap="round" />
                      </g>
                    );
                  }
                  return <line key={`b-${idx}`} x1={x1} y1={y1} x2={x2} y2={y2} stroke={C.bond} strokeWidth={1.8} strokeLinecap="round" />;
                })}

                {/* Layer 2b: True circular aromatic rings */}
                {(layout.aromatic_rings ?? []).map((ring: any, idx: number) => (
                  <circle
                    key={`ar-${idx}`}
                    cx={OX + ring[0][0] * ISO}
                    cy={OY + ring[0][1] * ISO}
                    r={ring[1][0] * ISO}
                    fill="none"
                    stroke={C.ring}
                    strokeWidth={1.25}
                    strokeDasharray="3,2"
                  />
                ))}

                {/* Layer 3: IUPAC heteroatom labels */}
                {(layout.atoms ?? []).map((a: any) =>
                  a.element === 'C' ? null : (
                    <g key={`a-${a.index}`}>
                      <circle cx={OX + a.x * ISO} cy={OY + a.y * ISO} r={Math.max(6.5, (a.formula_label || a.element).length * 3.4 + 2)} fill={C.panel} />
                      <text
                        x={OX + a.x * ISO}
                        y={OY + a.y * ISO + 3.4}
                        textAnchor="middle"
                        fontSize={9.2}
                        fontWeight={700}
                        fill={dark ? (elColors[a.element] ? elColors[a.element] : '#E2E8F0') : (elColors[a.element] ?? '#0F172A')}
                      >
                        {a.formula_label || a.element}
                      </text>
                    </g>
                  ),
                )}

                {/* Layer 4 (COLLISION-FREE!): WaterBridge & Distance badges */}
                {placedLigandBadges.map((b) =>
                  b.kind === 'WaterBridge' ? (
                    <g key={b.key}>
                      <circle cx={b.x} cy={b.y} r={10.5} fill={C.waterFill} stroke={b.col} strokeWidth={1.15} />
                      <text x={b.x} y={b.y + 2.8} textAnchor="middle" fontSize={7.6} fontWeight={700} fill={C.waterInk}>
                        H₂O
                      </text>
                      {b.edge.d1 && b.edge.d2 && (
                        <>
                          <rect x={b.x - 21} y={b.labelAbove ? b.y - 23 : b.y + 11.5} width={42} height={11.5} rx={3} fill={C.panel} fillOpacity={0.96} />
                          <text x={b.x} y={b.labelAbove ? b.y - 14.8 : b.y + 19.8} textAnchor="middle" fontSize={7.3} fontWeight={700} fill={C.waterInk}>
                            {Number(b.edge.d1).toFixed(1)}/{Number(b.edge.d2).toFixed(1)} Å
                          </text>
                        </>
                      )}
                    </g>
                  ) : (
                    <g key={b.key}>
                      <rect x={b.x - 16.5} y={b.y - 7} width={33} height={14} rx={3} fill={C.badgeFill} stroke={b.col} strokeWidth={0.85} />
                      <text x={b.x} y={b.y + 3} textAnchor="middle" fontSize={8.2} fontWeight={700} fill={b.col}>
                        {b.kind === 'CovalentBridge' ? `Cov ${Number(b.edge.distance).toFixed(1)}` : `${Number(b.edge.distance).toFixed(1)} Å`}
                      </text>
                    </g>
                  ),
                )}

                {/* Layer 5: Residue pills styled by physicochemical class */}
                {(layout.residue_pills ?? []).map((p: any) => {
                  if (p.hydrophobic_only && hiddenKinds.has('Hydrophobic')) return null;
                  const px = OX + p.x * ISO;
                  const py = OY + p.y * ISO;
                  const st = resStyles[p.res_class ?? 'other'] ?? resStyles.other;
                  const ic = (p.icode ?? '').trim();
                  const hov = isNodeHovered(p.chain, p.auth_seq, ic);
                  return (
                    <g
                      key={p.id}
                      className="cursor-pointer transition-opacity"
                      onPointerDown={(e) => {
                        e.stopPropagation();
                        setDragNode({
                          id: p.id,
                          startClientX: e.clientX,
                          startClientY: e.clientY,
                          origX: p.x,
                          origY: p.y,
                          curX: p.x,
                          curY: p.y,
                          moved: false,
                          mode: 'ligand',
                        });
                      }}
                      onMouseEnter={() => onHoverResidue?.({ chain: p.chain, authSeq: p.auth_seq, icode: ic })}
                      onMouseLeave={() => onHoverResidue?.(null)}
                      onClick={() => {
                        if (dragNode?.moved) return;
                        onFocusResidue(p.chain, p.auth_seq, coordLookup.get(`${p.chain}:${p.auth_seq}:${ic}`) ?? coordLookup.get(`${p.chain}:${p.auth_seq}`), ic);
                      }}
                    >
                      <title>{`${p.label} · ΔSASA ${p.buried_sasa_a2 ?? 0} Å²`}</title>
                      <rect
                        x={px - 33}
                        y={py - 11}
                        width={66}
                        height={22}
                        rx={11}
                        fill={hov ? C.hoverFill : st.fill}
                        stroke={hov ? C.hoverStroke : st.stroke}
                        strokeWidth={hov ? 2.2 : 1.5}
                      />
                      <text x={px} y={py + 4} textAnchor="middle" fontSize={10.2} fontWeight={700} fill={C.ink}>
                        {p.label}
                      </text>
                    </g>
                  );
                })}
              </>
            ) : (
              <>
                <text x={106} y={20} textAnchor="middle" fontSize={11} fontWeight={700} fill={dark ? '#FB7185' : (pal.peptide_carbon ?? '#E11D48')}>
                  {layout.is_cyclic ? 'Cyclic Peptide' : 'Partner'} ({state.interactions?.partner_chain})
                </text>
                <text x={324} y={20} textAnchor="middle" fontSize={11} fontWeight={700} fill={C.ink}>
                  Receptor ({state.interactions?.receptor_chain})
                </text>

                {/* Cyclic Peptide Intramolecular H-bond (IMHB) arcs on the left of Partner column */}
                {!hiddenKinds.has('IMHB') &&
                  (layout.imhb_arcs ?? []).map((arc: any, idx: number) => {
                    const ay1 = 26 + arc.y1 * 330;
                    const ay2 = 26 + arc.y2 * 330;
                    const lx = 20 + 0.22 * 380 - 38;
                    const bend = Math.max(18, Math.min(46, Math.abs(ay2 - ay1) * 0.35 + 14));
                    return (
                      <path
                        key={`imhb-${idx}`}
                        d={`M ${lx},${ay1} C ${lx - bend},${ay1} ${lx - bend},${ay2} ${lx},${ay2}`}
                        fill="none"
                        stroke={typeColor.IMHB}
                        strokeWidth={1.6}
                        strokeDasharray="3,2"
                      />
                    );
                  })}

                {/* Cyclic Peptide Covalent Ring Closure bridge arc on the far left */}
                {!hiddenKinds.has('CovalentBridge') &&
                  layout.is_cyclic &&
                  (layout.left_nodes?.length ?? 0) >= 2 && (
                    <path
                      d={`M ${20 + 0.22 * 380 - 38},${26 + layout.left_nodes[0].y * 330} C 10,${26 + layout.left_nodes[0].y * 330} 10,${26 + layout.left_nodes[layout.left_nodes.length - 1].y * 330} ${20 + 0.22 * 380 - 38},${26 + layout.left_nodes[layout.left_nodes.length - 1].y * 330}`}
                      fill="none"
                      stroke={typeColor.CovalentBridge}
                      strokeWidth={2.0}
                    />
                  )}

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

                {/* Pass 2 (COLLISION-FREE!): Distance & H2O badges ON TOP of every curve */}
                {placedPpiBadges.map((b) =>
                  b.kind === 'WaterBridge' ? (
                    <g key={b.key}>
                      <circle cx={b.x} cy={b.y} r={9} fill={C.waterFill} stroke={b.col} strokeWidth={1.0} />
                      <text x={b.x} y={b.y + 2.8} textAnchor="middle" fontSize={7.2} fontWeight={700} fill={C.waterInk}>
                        H₂O
                      </text>
                    </g>
                  ) : (
                    <g key={b.key}>
                      <rect x={b.x - 16} y={b.y - 7} width={32} height={14} rx={3} fill={C.badgeFill} stroke={b.col} strokeWidth={0.8} />
                      <text x={b.x} y={b.y + 3} textAnchor="middle" fontSize={8.2} fontWeight={700} fill={b.col}>
                        {Number(b.edge.distance).toFixed(1)} Å
                      </text>
                    </g>
                  ),
                )}

                {(layout.left_nodes ?? []).map((n: any) => {
                  const nx = 20 + n.x * 380;
                  const ny = 26 + n.y * 330;
                  const ic = (n.icode ?? '').trim();
                  const hov = isNodeHovered(n.chain, n.auth_seq, ic);
                  return (
                    <g
                      key={n.id}
                      className="cursor-pointer"
                      onPointerDown={(e) => {
                        e.stopPropagation();
                        setDragNode({
                          id: n.id,
                          startClientX: e.clientX,
                          startClientY: e.clientY,
                          origX: n.x,
                          origY: n.y,
                          curX: n.x,
                          curY: n.y,
                          moved: false,
                          mode: 'ppi',
                        });
                      }}
                      onMouseEnter={() => onHoverResidue?.({ chain: n.chain, authSeq: n.auth_seq, icode: ic })}
                      onMouseLeave={() => onHoverResidue?.(null)}
                      onClick={() => {
                        if (dragNode?.moved) return;
                        onFocusResidue(n.chain, n.auth_seq, coordLookup.get(`${n.chain}:${n.auth_seq}:${ic}`) ?? coordLookup.get(`${n.chain}:${n.auth_seq}`), ic);
                      }}
                    >
                      <rect
                        x={nx - 38}
                        y={ny - 11}
                        width={76}
                        height={22}
                        rx={5}
                        fill={hov ? C.hoverFill : dark ? '#2A1420' : '#FFF1F2'}
                        stroke={hov ? C.hoverStroke : dark ? '#FB7185' : (pal.peptide_carbon ?? '#E11D48')}
                        strokeWidth={hov ? 2.1 : 1.4}
                      />
                      <text x={nx} y={ny + 4} textAnchor="middle" fontSize={10.5} fontWeight={700} fill={C.ink}>
                        {n.label}
                      </text>
                    </g>
                  );
                })}
                {(layout.right_nodes ?? []).map((n: any) => {
                  const nx = 20 + n.x * 380;
                  const ny = 26 + n.y * 330;
                  const st = resStyles[n.res_class ?? 'other'] ?? resStyles.other;
                  const ic = (n.icode ?? '').trim();
                  const hov = isNodeHovered(n.chain, n.auth_seq, ic);
                  return (
                    <g
                      key={n.id}
                      className="cursor-pointer"
                      onPointerDown={(e) => {
                        e.stopPropagation();
                        setDragNode({
                          id: n.id,
                          startClientX: e.clientX,
                          startClientY: e.clientY,
                          origX: n.x,
                          origY: n.y,
                          curX: n.x,
                          curY: n.y,
                          moved: false,
                          mode: 'ppi',
                        });
                      }}
                      onMouseEnter={() => onHoverResidue?.({ chain: n.chain, authSeq: n.auth_seq, icode: ic })}
                      onMouseLeave={() => onHoverResidue?.(null)}
                      onClick={() => {
                        if (dragNode?.moved) return;
                        onFocusResidue(n.chain, n.auth_seq, coordLookup.get(`${n.chain}:${n.auth_seq}:${ic}`) ?? coordLookup.get(`${n.chain}:${n.auth_seq}`), ic);
                      }}
                    >
                      <title>{`${n.label} · ΔSASA ${n.buried_sasa_a2 ?? 0} Å²`}</title>
                      <rect
                        x={nx - 38}
                        y={ny - 11}
                        width={76}
                        height={22}
                        rx={5}
                        fill={hov ? C.hoverFill : st.fill}
                        stroke={hov ? C.hoverStroke : st.stroke}
                        strokeWidth={hov ? 2.1 : 1.4}
                      />
                      <text x={nx} y={ny + 4} textAnchor="middle" fontSize={10.5} fontWeight={700} fill={C.ink}>
                        {n.label}
                      </text>
                    </g>
                  );
                })}
              </>
            )}
          </svg>
        </div>
      )}

      {/* Clickable Interactive Legend Filter Bar (synced with 3D when onSync3dTypes provided!) */}
      {legendEntries.length > 0 && (
        <div data-testid="legend-2d-bar" className={`flex flex-wrap items-center gap-1.5 pt-2 border-t ${C.divider}`}>
          {legendEntries.map(([kind, count]) => {
            const off = hiddenKinds.has(kind);
            const col = typeColor[kind] ?? '#64748B';
            return (
              <button
                key={kind}
                onClick={() => toggleKind(kind)}
                className={`inline-flex items-center gap-1 px-2 py-0.5 rounded-full text-[10.5px] font-semibold border transition cursor-pointer ${
                  off
                    ? dark
                      ? 'bg-white/5 text-slate-500 border-white/10 line-through'
                      : 'bg-slate-100 text-slate-400 border-slate-200 line-through'
                    : dark
                      ? 'bg-white/8 text-slate-200 border-white/12 hover:border-slate-400/60'
                      : 'bg-white text-slate-700 border-slate-200 hover:border-slate-400'
                }`}
                title={lang === 'zh' ? '点击同步显示/隐藏 2D & 3D 该类互作' : 'Click to toggle interaction layer in 2D & 3D'}
              >
                <span className="w-2 h-2 rounded-full" style={{ backgroundColor: off ? (dark ? '#475569' : '#CBD5E1') : col }} />
                {kindLabel[kind] ?? kind} ({count})
              </button>
            );
          })}
        </div>
      )}
    </div>
  );
}
