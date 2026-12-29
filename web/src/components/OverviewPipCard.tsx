import React, { useEffect, useRef, useState } from 'react';
import { ChevronDown, ChevronUp, Maximize2 } from 'lucide-react';
import { MolstarCore } from '../viewport/MolstarCore';
import { StudioStatePayload } from '../types/studio';
import { Lang } from './i18n';

interface Props {
  state: StudioStatePayload;
  lang: Lang;
  darkCanvas: boolean;
  onFocusPocket: () => void;
}

const PIP_W = 224;
const PIP_H = 148;

/**
 * Live collapsible T1 Overview (a) Picture-in-Picture preview card with frosted glass frame
 * and crisp haloed Zoom (b) callout backdrop.
 */
export function OverviewPipCard({ state, lang, darkCanvas, onFocusPocket }: Props) {
  const [collapsed, setCollapsed] = useState(false);
  const [insetBox, setInsetBox] = useState<[number, number, number, number] | null>(null);
  const hostRef = useRef<HTMLDivElement | null>(null);
  const coreRef = useRef<MolstarCore | null>(null);
  const loadedKeyRef = useRef<string>('');

  const mvsOverview = state.mvs_overview;
  const post = state.spec.postprocessing;
  const overviewKey = mvsOverview
    ? JSON.stringify((mvsOverview.root?.children ?? []).filter((c: any) => c.kind !== 'canvas'))
    : '';

  useEffect(() => {
    if (collapsed) {
      if (coreRef.current) {
        coreRef.current.dispose();
        coreRef.current = null;
        loadedKeyRef.current = '';
      }
      return;
    }
    let cancelled = false;
    const host = hostRef.current;
    if (!host || !mvsOverview) return;

    const run = async () => {
      if (!coreRef.current) {
        const core = new MolstarCore();
        await core.mount(host);
        if (cancelled) {
          core.dispose();
          return;
        }
        coreRef.current = core;
      }
      const core = coreRef.current;
      if (!core || cancelled) return;
      if (loadedKeyRef.current !== overviewKey) {
        loadedKeyRef.current = overviewKey;
        await core.loadMVS(
          mvsOverview,
          { ...post, ssao_enabled: false, shadow_enabled: false },
          false,
          null,
        );
      } else {
        core.applyVisualStyle({ ...post, ssao_enabled: false, shadow_enabled: false }, false);
      }
      if (cancelled) return;
      const proj = core.projectAnchors(state.anchors_3d ?? {}, PIP_W, PIP_H);
      const corners = Object.entries(proj)
        .filter(([k]) => k.startsWith('pocket_corner_'))
        .map(([, v]) => v);
      if (corners.length >= 2) {
        const xs = corners.map((c) => c[0]);
        const ys = corners.map((c) => c[1]);
        const x0 = Math.max(6, Math.min(...xs) - 8);
        const y0 = Math.max(6, Math.min(...ys) - 8);
        const x1 = Math.min(PIP_W - 6, Math.max(...xs) + 8);
        const y1 = Math.min(PIP_H - 6, Math.max(...ys) + 8);
        setInsetBox([x0, y0, Math.max(20, x1 - x0), Math.max(20, y1 - y0)]);
      } else {
        setInsetBox(null);
      }
    };

    void run().catch(() => {});
    return () => {
      cancelled = true;
    };
  }, [collapsed, overviewKey, mvsOverview, post, state.anchors_3d]);

  useEffect(() => {
    return () => {
      coreRef.current?.dispose();
      coreRef.current = null;
      loadedKeyRef.current = '';
    };
  }, []);

  if (!mvsOverview) return null;

  if (collapsed) {
    return (
      <button
        data-testid="overview-pip-collapsed"
        onClick={() => setCollapsed(false)}
        className="fm-glass absolute top-3 right-3 z-20 inline-flex items-center gap-1.5 px-2.5 py-1 rounded-full text-[11px] font-semibold text-[var(--fm-ink-primary)] hover:border-[var(--fm-accent)] cursor-pointer transition figmol-fade-in"
      >
        <Maximize2 className="w-3 h-3 text-[var(--fm-accent-ink)]" />
        {lang === 'zh' ? '全景 (a) 预览' : 'Overview (a)'}
        <ChevronDown className="w-3 h-3 opacity-70" />
      </button>
    );
  }

  return (
    <div
      data-testid="overview-pip-card"
      className="fm-glass absolute top-3 right-3 z-20 rounded-xl overflow-hidden figmol-fade-in group"
      style={{ width: PIP_W + 2 }}
    >
      <div className="flex items-center justify-between px-2.5 py-1.5 border-b border-[var(--fm-border-hairline)] text-[10.5px] font-semibold text-[var(--fm-ink-secondary)]">
        <span className="flex items-center gap-1.5">
          <span className="inline-flex items-center justify-center w-4 h-4 rounded-md bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] border border-[var(--fm-accent)]/25 text-[9.5px] font-bold">
            a
          </span>
          {lang === 'zh' ? '全景总览 · 虚线=图 (b)' : 'Overview · Dashed = (b)'}
        </span>
        <button
          data-testid="btn-collapse-pip"
          onClick={() => setCollapsed(true)}
          title={lang === 'zh' ? '折叠全景画中画' : 'Collapse Overview PiP'}
          className="p-0.5 rounded text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)] cursor-pointer transition"
        >
          <ChevronUp className="w-3.5 h-3.5" />
        </button>
      </div>
      <div
        onClick={onFocusPocket}
        title={lang === 'zh' ? '点击聚焦图 (b) 口袋区域' : 'Click to focus Panel (b) pocket'}
        className="relative cursor-pointer"
        style={{ width: PIP_W, height: PIP_H, backgroundColor: post.background || '#FFFFFF' }}
      >
        <div ref={hostRef} className="molstar-host absolute inset-0 w-full h-full pointer-events-none" />
        {insetBox && (
          <svg
            width={PIP_W}
            height={PIP_H}
            viewBox={`0 0 ${PIP_W} ${PIP_H}`}
            className="absolute inset-0 pointer-events-none"
          >
            <rect
              x={insetBox[0]}
              y={insetBox[1]}
              width={insetBox[2]}
              height={insetBox[3]}
              rx={3}
              fill={darkCanvas ? 'rgba(125,211,252,0.12)' : 'rgba(11,107,203,0.08)'}
              stroke={darkCanvas ? '#7DD3FC' : '#0B6BCB'}
              strokeWidth={1.6}
              strokeDasharray="4,3"
            />
            <rect
              x={Math.min(PIP_W - 48, Math.max(4, insetBox[0]))}
              y={Math.max(2, insetBox[1] - 14)}
              width={44}
              height={12}
              rx={3}
              fill={darkCanvas ? 'rgba(13,20,34,0.88)' : 'rgba(255,255,255,0.92)'}
              stroke={darkCanvas ? 'rgba(125,211,252,0.4)' : 'rgba(11,107,203,0.35)'}
              strokeWidth={0.8}
            />
            <text
              x={Math.min(PIP_W - 26, Math.max(26, insetBox[0] + 22))}
              y={Math.max(10.5, insetBox[1] - 5.5)}
              textAnchor="middle"
              fontFamily="Inter, -apple-system, sans-serif"
              fontSize={8.2}
              fontWeight={700}
              fill={darkCanvas ? '#7DD3FC' : '#084E96'}
            >
              Zoom (b)
            </text>
          </svg>
        )}
        <div className="absolute bottom-1.5 right-1.5 px-1.5 py-0.5 rounded-md bg-[var(--fm-bg-glass)] border border-[var(--fm-border-hairline)] text-[9.5px] font-semibold text-[var(--fm-ink-secondary)] opacity-0 group-hover:opacity-100 transition pointer-events-none">
          {lang === 'zh' ? '点击聚焦 (b)' : 'Focus (b)'}
        </div>
      </div>
    </div>
  );
}
