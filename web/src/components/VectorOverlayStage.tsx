import React, { useMemo, useRef, useState } from 'react';
import { StudioStatePayload } from '../types/studio';

interface Props {
  state: StudioStatePayload;
  projectedPrimary: Record<string, number[]>;
  canvasWidth: number;
  canvasHeight: number;
  onLabelDragEnd: (labelId: string, dxNorm: number, dyNorm: number) => void;
  onSelectResidue: (chain: string, authSeq: number, coord?: [number, number, number]) => void;
}

interface PlacedPill {
  id: string;
  chain: string;
  authSeq: number;
  text: string;
  ax: number;
  ay: number;
  lx: number;
  ly: number;
  bw: number;
  bh: number;
  accent: string;
  coord?: [number, number, number];
}

/**
 * Interactive co-registered 2D SVG label overlay above the live Mol* 3D canvas.
 * Uses full 2D (X + Y) collision relaxation + partner-centroid avoidance to match exported publication layouts.
 */
export function InteractiveLabelOverlay({
  state,
  projectedPrimary,
  canvasWidth,
  canvasHeight,
  onLabelDragEnd,
  onSelectResidue,
}: Props) {
  const [dragging, setDragging] = useState<{ id: string; startX: number; startY: number; dx: number; dy: number } | null>(null);
  const svgRef = useRef<SVGSVGElement | null>(null);

  const pills = useMemo<PlacedPill[]>(() => {
    if (!state.loaded || !state.interactions || !state.spec.annotations.show_residue_labels) return [];
    if (canvasWidth < 50 || canvasHeight < 50) return [];
    const pal = state.palette_colors ?? {};
    const typeCol: Record<string, string> = {
      HBond: pal.hbond ?? '#0284C7',
      SaltBridge: pal.salt_bridge ?? '#D97706',
      PiStacking: pal.pi_stacking ?? '#7C3AED',
      CationPi: pal.cation_pi ?? '#9333EA',
      CovalentBridge: pal.covalent_bridge ?? '#DC2626',
      IMHB: pal.imhb ?? '#EC4899',
      WaterBridge: pal.water_bridge ?? '#38BDF8',
      Metal: pal.metal ?? '#6366F1',
      Halogen: pal.halogen ?? '#059669',
    };
    const visible = new Set<string>(
      state.spec.interactions.show_types_3d ?? ['HBond', 'SaltBridge', 'PiStacking', 'CovalentBridge', 'WaterBridge', 'Metal'],
    );
    const overrides = state.spec.annotations.label_overrides ?? {};
    const seen = new Set<string>();
    const raw: PlacedPill[] = [];

    for (const c of state.interactions.contacts) {
      if (!visible.has(c.kind) || c.kind === 'Hydrophobic' || c.kind === 'IMHB') continue;
      const key = `res:${c.receptor_chain}:${c.receptor_auth_seq}`;
      if (seen.has(key)) continue;
      const ov = overrides[key];
      if (ov?.hidden) continue;
      const pt = projectedPrimary[key];
      if (!pt) continue;
      const [ax, ay] = pt;
      if (ax < 16 || ax > canvasWidth - 16 || ay < 16 || ay > canvasHeight - 16) continue;
      seen.add(key);
      const text = c.receptor_label;
      const bw = Math.max(56, text.length * 7.8 + 16);
      const bh = 22;
      raw.push({
        id: key,
        chain: c.receptor_chain,
        authSeq: c.receptor_auth_seq,
        text,
        ax,
        ay,
        lx: ax,
        ly: ay,
        bw,
        bh,
        accent: typeCol[c.kind] ?? '#0284C7',
        coord: c.receptor_coord,
      });
      if (raw.length >= 10) break;
    }

    if (raw.length === 0) return [];
    const ligPt = projectedPrimary.partner_centroid;
    const cx = ligPt ? ligPt[0] : raw.reduce((s, r) => s + r.ax, 0) / raw.length;
    const cy = ligPt ? ligPt[1] : raw.reduce((s, r) => s + r.ay, 0) / raw.length;

    const avoidPts: Array<[number, number]> = raw.map((r) => [r.ax, r.ay]);
    if (ligPt) avoidPts.push([ligPt[0], ligPt[1]]);

    // Radial placement outward from ligand/partner centroid (never covering core pharmacophore!)
    for (let i = 0; i < raw.length; i++) {
      const r = raw[i];
      const ov = overrides[r.id];
      const vx = r.ax - cx;
      const vy = r.ay - cy;
      const ang = Math.hypot(vx, vy) > 6 ? Math.atan2(vy, vx) : (i * 2 * Math.PI) / raw.length - Math.PI * 0.4;
      const radiusX = 96;
      const radiusY = 82;
      r.lx = Math.min(canvasWidth - r.bw / 2 - 14, Math.max(r.bw / 2 + 14, r.ax + Math.cos(ang) * radiusX + (ov?.dx ?? 0) * canvasWidth));
      r.ly = Math.min(canvasHeight - 28, Math.max(24, r.ay + Math.sin(ang) * radiusY + (ov?.dy ?? 0) * canvasHeight));
    }

    // Full 2D (X + Y) repulsion between labels AND repulsion away from ligand/anchor points
    for (let iter = 0; iter < 48; iter++) {
      for (let i = 0; i < raw.length; i++) {
        const a = raw[i];
        // Push label away from ligand centroid & anchor atoms
        for (const [px, py] of avoidPts) {
          const dx = a.lx - px;
          const dy = a.ly - py;
          const reqX = a.bw * 0.5 + 34;
          const reqY = a.bh * 0.5 + 28;
          if (Math.abs(dx) < reqX && Math.abs(dy) < reqY) {
            const dist = Math.hypot(dx, dy) + 1e-4;
            const ux = dist > 1 ? dx / dist : 0.7;
            const uy = dist > 1 ? dy / dist : -0.7;
            a.lx = Math.min(canvasWidth - a.bw / 2 - 14, Math.max(a.bw / 2 + 14, a.lx + ux * 6.5));
            a.ly = Math.min(canvasHeight - 28, Math.max(24, a.ly + uy * 6.5));
          }
        }
        // Push overlapping labels apart in BOTH X and Y
        for (let j = i + 1; j < raw.length; j++) {
          const b = raw[j];
          const reqX = (a.bw + b.bw) * 0.5 + 10;
          const reqY = (a.bh + b.bh) * 0.5 + 8;
          const dx = b.lx - a.lx;
          const dy = b.ly - a.ly;
          if (Math.abs(dx) < reqX && Math.abs(dy) < reqY) {
            const ox = reqX - Math.abs(dx);
            const oy = reqY - Math.abs(dy);
            if (oy <= ox) {
              const sy = dy >= 0 ? 1 : -1;
              a.ly = Math.max(24, a.ly - sy * oy * 0.52);
              b.ly = Math.min(canvasHeight - 28, b.ly + sy * oy * 0.52);
            } else {
              const sx = dx >= 0 ? 1 : -1;
              a.lx = Math.max(a.bw / 2 + 14, a.lx - sx * ox * 0.52);
              b.lx = Math.min(canvasWidth - b.bw / 2 - 14, b.lx + sx * ox * 0.52);
            }
          }
        }
      }
    }
    return raw;
  }, [state, projectedPrimary, canvasWidth, canvasHeight]);

  const customMeasurements: Array<{ id: string; distance: number; color: string }> =
    (state.spec.layers?.custom_measurements ?? []) as any;

  if (!pills.length && !customMeasurements.length) return null;

  const handlePointerMove = (e: React.PointerEvent) => {
    if (!dragging) return;
    setDragging({
      ...dragging,
      dx: e.clientX - dragging.startX,
      dy: e.clientY - dragging.startY,
    });
  };

  const handlePointerUp = () => {
    if (!dragging) return;
    const prev = state.spec.annotations.label_overrides[dragging.id];
    const nextDx = (prev?.dx ?? 0) + dragging.dx / Math.max(1, canvasWidth);
    const nextDy = (prev?.dy ?? 0) + dragging.dy / Math.max(1, canvasHeight);
    if (Math.hypot(dragging.dx, dragging.dy) > 3) {
      onLabelDragEnd(dragging.id, nextDx, nextDy);
    }
    setDragging(null);
  };

  return (
    <svg
      ref={svgRef}
      width={canvasWidth}
      height={canvasHeight}
      className="absolute inset-0 pointer-events-none select-none z-10"
      onPointerMove={handlePointerMove}
      onPointerUp={handlePointerUp}
    >
      {pills.map((p) => {
        const isDrag = dragging?.id === p.id;
        const lx = p.lx + (isDrag ? dragging.dx : 0);
        const ly = p.ly + (isDrag ? dragging.dy : 0);
        return (
          <g key={p.id}>
            <line
              x1={lx}
              y1={ly}
              x2={p.ax}
              y2={p.ay}
              stroke="#64748B"
              strokeWidth={1.15}
              strokeLinecap="round"
              opacity={0.78}
            />
            <circle cx={p.ax} cy={p.ay} r={2.8} fill={p.accent} stroke="#FFFFFF" strokeWidth={1.2} />
            <g
              className="pointer-events-auto cursor-grab active:cursor-grabbing"
              onPointerDown={(e) => {
                e.stopPropagation();
                (e.currentTarget as Element).setPointerCapture(e.pointerId);
                setDragging({ id: p.id, startX: e.clientX, startY: e.clientY, dx: 0, dy: 0 });
              }}
              onDoubleClick={(e) => {
                e.stopPropagation();
                onSelectResidue(p.chain, p.authSeq, p.coord);
              }}
            >
              <rect
                x={lx - p.bw / 2}
                y={ly - p.bh / 2}
                width={p.bw}
                height={p.bh}
                rx={5}
                fill="rgba(255,255,255,0.94)"
                stroke={p.accent}
                strokeWidth={1.25}
              />
              <text
                x={lx}
                y={ly + 4}
                textAnchor="middle"
                fontFamily="Arial, Helvetica, sans-serif"
                fontSize={11.5}
                fontWeight={700}
                fill="#0F172A"
              >
                {p.text}
              </text>
            </g>
          </g>
        );
      })}
      {customMeasurements.map((m) => {
        const pt = projectedPrimary[`meas:${m.id}`];
        if (!pt) return null;
        const [mx, my] = pt;
        if (mx < 8 || mx > canvasWidth - 8 || my < 8 || my > canvasHeight - 8) return null;
        const txt = `${m.distance.toFixed(2)} Å`;
        const bw = txt.length * 7.2 + 12;
        return (
          <g key={`meas-${m.id}`}>
            <rect x={mx - bw / 2} y={my - 10} width={bw} height={20} rx={4} fill="#FFF1F2" stroke={m.color || '#E11D48'} strokeWidth={1.3} />
            <text x={mx} y={my + 3.5} textAnchor="middle" fontFamily="Arial, Helvetica, sans-serif" fontSize={11} fontWeight={700} fill={m.color || '#E11D48'}>
              {txt}
            </text>
          </g>
        );
      })}
    </svg>
  );
}
