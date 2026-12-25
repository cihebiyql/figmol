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
 * Live collapsible T1 Overview (a) Picture-in-Picture preview card.
 * Renders `state.mvs_overview` in a lightweight secondary MolstarCore with an exact
 * projected dashed Zoom (b) rectangle so researchers see Panel (a) live before exporting!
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
        className={`absolute top-3 right-3 z-20 inline-flex items-center gap-1.5 px-2.5 py-1 rounded-full border text-[11px] font-semibold shadow-sm backdrop-blur-md cursor-pointer transition figmol-fade-in ${
          darkCanvas
            ? 'bg-slate-900/80 border-white/15 text-slate-100 hover:border-sky-400'
            : 'bg-white/92 border-slate-200 text-slate-700 hover:border-sky-400'
        }`}
      >
        <Maximize2 className="w-3 h-3 text-sky-600" />
        {lang === 'zh' ? '全景 (a) 预览' : 'Overview (a)'}
        <ChevronDown className="w-3 h-3 opacity-70" />
      </button>
    );
  }

  return (
    <div
      data-testid="overview-pip-card"
      className={`absolute top-3 right-3 z-20 rounded-xl border shadow-lg overflow-hidden backdrop-blur-md figmol-fade-in ${
        darkCanvas ? 'bg-slate-900/90 border-white/15' : 'bg-white/95 border-slate-200'
      }`}
      style={{ width: PIP_W + 2 }}
    >
      <div
        className={`flex items-center justify-between px-2.5 py-1 border-b text-[10.5px] font-semibold ${
          darkCanvas ? 'border-white/10 text-slate-200' : 'border-slate-100 text-slate-700'
        }`}
      >
        <span className="flex items-center gap-1.5">
          <span className="inline-flex items-center justify-center w-4 h-4 rounded bg-sky-600 text-white text-[9.5px] font-black">
            a
          </span>
          {lang === 'zh' ? '全景总览 · 虚线=图 (b)' : 'Overview · Dashed = (b)'}
        </span>
        <button
          data-testid="btn-collapse-pip"
          onClick={() => setCollapsed(true)}
          title={lang === 'zh' ? '折叠全景画中画' : 'Collapse Overview PiP'}
          className={`p-0.5 rounded cursor-pointer ${
            darkCanvas ? 'text-slate-400 hover:text-white' : 'text-slate-400 hover:text-slate-800'
          }`}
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
              fill="rgba(2,132,199,0.08)"
              stroke="#0284C7"
              strokeWidth={1.6}
              strokeDasharray="4,3"
            />
            <text
              x={insetBox[0] + 4}
              y={Math.max(11, insetBox[1] - 3)}
              fontFamily="Arial, sans-serif"
              fontSize={9}
              fontWeight={700}
              fill="#0369A1"
            >
              Zoom (b)
            </text>
          </svg>
        )}
      </div>
    </div>
  );
}
