import React, { useMemo, useRef, useState } from 'react';
import { StudioStatePayload } from '../types/studio';

interface Props {
  state: StudioStatePayload;
  projectedPrimary: Record<string, number[]>;
  canvasWidth: number;
  canvasHeight: number;
  onLabelDragEnd: (labelId: string, dxNorm: number, dyNorm: number) => void;
  onHideLabel?: (labelId: string) => void;
  onSelectResidue: (chain: string, authSeq: number, coord?: [number, number, number]) => void;
  /** Dark 3D canvas (#0F172A): flip pill fill / ink so labels stay crisp and harmonious. */
  darkCanvas?: boolean;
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
  userMoved: boolean;
  coord?: [number, number, number];
}

const clamp = (v: number, lo: number, hi: number) => Math.min(hi, Math.max(lo, v));

/**
 * Interactive co-registered 2D SVG label & live scale-bar overlay above the live Mol* 3D canvas.
 * Full bi-directional clamped 2D relaxation + leader-edge clipping + hover hide + camera-exact scale bar.
 */
export const InteractiveLabelOverlay = React.memo(function InteractiveLabelOverlay({
  state,
  projectedPrimary,
  canvasWidth,
  canvasHeight,
  onLabelDragEnd,
  onHideLabel,
  onSelectResidue,
  darkCanvas = false,
}: Props) {
  const [dragging, setDragging] = useState<{ id: string; startX: number; startY: number; dx: number; dy: number } | null>(null);
  const [hoveredId, setHoveredId] = useState<string | null>(null);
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
    const maxLabels = Math.min(18, Math.max(0, state.spec.annotations.max_labels ?? 10));
    const seen = new Set<string>();
    const raw: PlacedPill[] = [];

    for (const c of state.interactions.contacts) {
      if (!visible.has(c.kind) || c.kind === 'Hydrophobic' || c.kind === 'IMHB') continue;
      const ic = (c.receptor_icode ?? '').trim();
      const key = `res:${c.receptor_chain}:${c.receptor_auth_seq}${ic}`;
      if (seen.has(key)) continue;
      const ov = overrides[key] ?? overrides[`res:${c.receptor_chain}:${c.receptor_auth_seq}`];
      if (ov?.hidden) continue;
      const pt = projectedPrimary[key] ?? projectedPrimary[`res:${c.receptor_chain}:${c.receptor_auth_seq}`];
      if (!pt) continue;
      const [ax, ay] = pt;
      if (ax < 14 || ax > canvasWidth - 14 || ay < 14 || ay > canvasHeight - 14) continue;
      seen.add(key);
      const text = ov?.custom_text || c.receptor_label;
      const bw = Math.max(56, text.length * 7.6 + 16);
      const bh = 22;
      const userMoved = Boolean(ov && Math.hypot(ov.dx ?? 0, ov.dy ?? 0) > 1e-4);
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
        userMoved,
        coord: c.receptor_coord,
      });
      if (raw.length >= maxLabels) break;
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
      const radiusX = Math.min(96, canvasWidth * 0.16);
      const radiusY = Math.min(82, canvasHeight * 0.16);
      r.lx = clamp(r.ax + Math.cos(ang) * radiusX + (ov?.dx ?? 0) * canvasWidth, r.bw / 2 + 12, canvasWidth - r.bw / 2 - 12);
      r.ly = clamp(r.ay + Math.sin(ang) * radiusY + (ov?.dy ?? 0) * canvasHeight, 24, canvasHeight - 46);
    }

    // Full 2D (X + Y) bi-directionally clamped collision relaxation (respects user-dragged positions!)
    for (let iter = 0; iter < 52; iter++) {
      for (let i = 0; i < raw.length; i++) {
        const a = raw[i];
        if (!a.userMoved) {
          for (const [px, py] of avoidPts) {
            const dx = a.lx - px;
            const dy = a.ly - py;
            const reqX = a.bw * 0.5 + 30;
            const reqY = a.bh * 0.5 + 24;
            if (Math.abs(dx) < reqX && Math.abs(dy) < reqY) {
              const dist = Math.hypot(dx, dy) + 1e-4;
              const ux = dist > 1 ? dx / dist : 0.7;
              const uy = dist > 1 ? dy / dist : -0.7;
              a.lx = clamp(a.lx + ux * 6.0, a.bw / 2 + 12, canvasWidth - a.bw / 2 - 12);
              a.ly = clamp(a.ly + uy * 6.0, 24, canvasHeight - 46);
            }
          }
        }
        for (let j = i + 1; j < raw.length; j++) {
          const b = raw[j];
          const reqX = (a.bw + b.bw) * 0.5 + 8;
          const reqY = (a.bh + b.bh) * 0.5 + 7;
          const dx = b.lx - a.lx;
          const dy = b.ly - a.ly;
          if (Math.abs(dx) < reqX && Math.abs(dy) < reqY) {
            const ox = reqX - Math.abs(dx);
            const oy = reqY - Math.abs(dy);
            const wa = a.userMoved ? 0.15 : 0.52;
            const wb = b.userMoved ? 0.15 : 0.52;
            if (oy <= ox) {
              const sy = dy >= 0 ? 1 : -1;
              a.ly = clamp(a.ly - sy * oy * wa, 24, canvasHeight - 46);
              b.ly = clamp(b.ly + sy * oy * wb, 24, canvasHeight - 46);
            } else {
              const sx = dx >= 0 ? 1 : -1;
              a.lx = clamp(a.lx - sx * ox * wa, a.bw / 2 + 12, canvasWidth - a.bw / 2 - 12);
              b.lx = clamp(b.lx + sx * ox * wb, b.bw / 2 + 12, canvasWidth - b.bw / 2 - 12);
            }
          }
        }
      }
    }
    return raw;
  }, [state, projectedPrimary, canvasWidth, canvasHeight]);

  const customMeasurements: Array<{ id: string; distance: number; color: string }> =
    (state.spec.layers?.custom_measurements ?? []) as any;

  // Live camera-exact scale bar (computed via Mol* camera.getPixelSize, zero foreshortening!)
  const scalePxPerA = projectedPrimary.scale_px_per_A?.[0] ?? 0;
  const showScale = Boolean(state.loaded && state.spec.annotations.show_scale_bar && scalePxPerA > 1.5 && canvasWidth > 260);
  const scaleAng = scalePxPerA * 5 >= 38 ? 5 : scalePxPerA * 10 >= 38 ? 10 : 20;
  const scaleLenPx = clamp(scalePxPerA * scaleAng, 34, 115);

  if (!pills.length && !customMeasurements.length && !showScale) return null;

  const handlePointerMove = (e: React.PointerEvent) => {
    if (!dragging) return;
    setDragging({
      ...dragging,
      dx: e.clientX - dragging.startX,
      dy: e.clientY - dragging.startY,
    });
  };

  const commitDrag = () => {
    if (!dragging) return;
    const prev = state.spec.annotations.label_overrides[dragging.id];
    const nextDx = (prev?.dx ?? 0) + dragging.dx / Math.max(1, canvasWidth);
    const nextDy = (prev?.dy ?? 0) + dragging.dy / Math.max(1, canvasHeight);
    if (Math.hypot(dragging.dx, dragging.dy) > 3) {
      onLabelDragEnd(dragging.id, nextDx, nextDy);
    }
    setDragging(null);
  };

  const cancelDrag = () => {
    if (dragging) setDragging(null);
  };

  return (
    <svg
      ref={svgRef}
      width={canvasWidth}
      height={canvasHeight}
      className="absolute inset-0 pointer-events-none select-none z-10"
      onPointerMove={handlePointerMove}
      onPointerUp={commitDrag}
      onPointerCancel={cancelDrag}
      onLostPointerCapture={cancelDrag}
    >
      {pills.map((p) => {
        const isDrag = dragging?.id === p.id;
        const lx = p.lx + (isDrag ? dragging.dx : 0);
        const ly = p.ly + (isDrag ? dragging.dy : 0);
        // Clip leader line start to pill edge so translucent pill never reveals line behind text!
        const dx = p.ax - lx;
        const dy = p.ay - ly;
        const dist = Math.hypot(dx, dy) + 1e-6;
        const sx = lx + (dx / dist) * Math.min(p.bw * 0.46, dist * 0.42);
        const sy = ly + (dy / dist) * Math.min(p.bh * 0.46, dist * 0.42);
        const isHov = hoveredId === p.id;

        return (
          <g key={p.id}>
            <line
              x1={sx}
              y1={sy}
              x2={p.ax}
              y2={p.ay}
              stroke={darkCanvas ? '#94A3B8' : '#64748B'}
              strokeWidth={1.15}
              strokeLinecap="round"
              opacity={0.78}
            />
            <circle cx={p.ax} cy={p.ay} r={2.8} fill={p.accent} stroke={darkCanvas ? '#0F172A' : '#FFFFFF'} strokeWidth={1.2} />
            <g
              className="pointer-events-auto cursor-grab active:cursor-grabbing"
              onMouseEnter={() => setHoveredId(p.id)}
              onMouseLeave={() => setHoveredId((cur) => (cur === p.id ? null : cur))}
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
                rx={6}
                fill={darkCanvas ? 'rgba(13,20,34,0.92)' : 'rgba(255,255,255,0.95)'}
                stroke={p.accent}
                strokeWidth={1.15}
              />
              <text
                x={lx}
                y={ly + 4}
                textAnchor="middle"
                fontFamily="Inter, -apple-system, BlinkMacSystemFont, 'SF Pro Text', sans-serif"
                fontSize={11.5}
                fontWeight={700}
                fill={darkCanvas ? '#EDF2F9' : '#141518'}
              >
                {p.text}
              </text>
              {isHov && onHideLabel && (
                <g
                  className="cursor-pointer"
                  onPointerDown={(e) => e.stopPropagation()}
                  onClick={(e) => {
                    e.stopPropagation();
                    onHideLabel(p.id);
                  }}
                >
                  <circle cx={lx + p.bw / 2} cy={ly - p.bh / 2} r={7} fill="#141518" stroke="#FFFFFF" strokeWidth={1} />
                  <text x={lx + p.bw / 2} y={ly - p.bh / 2 + 3.2} textAnchor="middle" fontSize={9.5} fontWeight={700} fill="#FFFFFF">
                    ×
                  </text>
                </g>
              )}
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
            <rect
              x={mx - bw / 2}
              y={my - 10}
              width={bw}
              height={20}
              rx={5}
              fill={darkCanvas ? 'rgba(13,20,34,0.92)' : '#FFF1F4'}
              stroke={m.color || '#C21E43'}
              strokeWidth={1.2}
            />
            <text
              x={mx}
              y={my + 3.5}
              textAnchor="middle"
              fontFamily="Inter, -apple-system, BlinkMacSystemFont, 'SF Pro Text', sans-serif"
              style={{ fontVariantNumeric: 'tabular-nums' }}
              fontSize={11}
              fontWeight={700}
              fill={darkCanvas ? '#FB7185' : m.color || '#C21E43'}
            >
              {txt}
            </text>
          </g>
        );
      })}
      {showScale && (
        <g>
          <line
            x1={canvasWidth - 16 - scaleLenPx}
            y1={canvasHeight - 16}
            x2={canvasWidth - 16}
            y2={canvasHeight - 16}
            stroke={darkCanvas ? '#EDF2F9' : '#141518'}
            strokeWidth={2}
            strokeLinecap="round"
          />
          <text
            x={canvasWidth - 16 - scaleLenPx / 2}
            y={canvasHeight - 22}
            textAnchor="middle"
            fontFamily="Inter, -apple-system, BlinkMacSystemFont, 'SF Pro Text', sans-serif"
            style={{ fontVariantNumeric: 'tabular-nums' }}
            fontSize={10.5}
            fontWeight={700}
            fill={darkCanvas ? '#EDF2F9' : '#141518'}
          >
            {scaleAng} Å
          </text>
        </g>
      )}
    </svg>
  );
});
