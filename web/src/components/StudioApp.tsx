import React, { useCallback, useEffect, useRef, useState } from 'react';
import {
  Sparkles,
  Upload,
  LayoutGrid,
  FlaskConical,
  Download,
  Undo2,
  Redo2,
  RotateCcw,
  Check,
  Copy,
  X,
  BookmarkPlus,
  Terminal,
  AlertTriangle,
  ShieldCheck,
  FolderSearch,
  Globe,
  FileCode2,
  Loader2,
  SlidersHorizontal,
  GitCompareArrows,
} from 'lucide-react';
import { studioApi } from '../api/client';
import { MolstarCore } from '../viewport/MolstarCore';
import { PickedAtomInfo, StudioStatePayload, TriageCandidate, TriageResponse } from '../types/studio';
import { InteractiveLabelOverlay } from './VectorOverlayStage';
import { Interactive2DPanel } from './Interactive2DPanel';
import { SequenceStrip } from './SequenceStrip';
import { BatchTriageDrawer } from './BatchTriageDrawer';
import { AppearanceDrawer } from './AppearanceDrawer';

type ActiveDrawer = null | 'import' | 'style' | 'templates' | 'science' | 'triage' | 'export';

const LAYOUT_MODE_ZH: Record<string, string> = {
  overview_inset: '双联放大',
  split_3d_2d: '3D+2D 双拼',
  single_3d: '单图特写',
  superposition_compare: '表位叠合',
  split_3d_pae: 'pLDDT + PAE',
  cyclic_detail: '环肽特写',
};

const IS_MAC =
  typeof navigator !== 'undefined' &&
  /Mac|iPhone|iPad/i.test((navigator as any).userAgentData?.platform || navigator.userAgent);
const SHORTCUT_KEY = IS_MAC ? '⌘K' : 'Ctrl+K';

export function StudioApp() {
  const [lang, setLang] = useState<'zh' | 'en'>('zh');
  const [state, setState] = useState<StudioStatePayload | null>(null);
  const [benchmarks, setBenchmarks] = useState<Array<{ name: string; path: string }>>([]);
  const [drawer, setDrawer] = useState<ActiveDrawer>(null);
  const [nlText, setNlText] = useState('');
  const [toast, setToast] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);
  const [pdbInput, setPdbInput] = useState('');
  const [saveName, setSaveName] = useState('');
  const [exportDpi, setExportDpi] = useState<number>(300);
  const [copiedKey, setCopiedKey] = useState<string | null>(null);
  const [modResult, setModResult] = useState<any | null>(null);
  const [modGoal, setModGoal] = useState('半衰期延长');
  const [boltzYaml, setBoltzYaml] = useState<string | null>(null);
  const [projectedPrimary, setProjectedPrimary] = useState<Record<string, number[]>>({});
  const [canvasDims, setCanvasDims] = useState<{ w: number; h: number }>({ w: 960, h: 640 });
  const [splitPct, setSplitPct] = useState<number>(56);
  const [triageData, setTriageData] = useState<TriageResponse | null>(null);
  const [activeCandPath, setActiveCandPath] = useState<string | null>(null);
  const [starredPaths, setStarredPaths] = useState<Set<string>>(new Set());
  const [showSeqStrip, setShowSeqStrip] = useState<boolean>(true);
  const [measureMode, setMeasureMode] = useState<boolean>(false);
  const [measureStart, setMeasureStart] = useState<PickedAtomInfo | null>(null);
  const [alignInput, setAlignInput] = useState<string>('');

  const splitStageRef = useRef<HTMLDivElement | null>(null);
  const resizingSplitRef = useRef<boolean>(false);
  const measureModeRef = useRef<boolean>(false);
  const measureStartRef = useRef<PickedAtomInfo | null>(null);
  const latestStateRef = useRef<StudioStatePayload | null>(null);
  const lastPostKeyRef = useRef<string>('');

  useEffect(() => {
    measureModeRef.current = measureMode;
    if (!measureMode) {
      setMeasureStart(null);
      measureStartRef.current = null;
    }
  }, [measureMode]);

  useEffect(() => {
    latestStateRef.current = state;
  }, [state]);

  const primaryHostRef = useRef<HTMLDivElement | null>(null);
  const primaryCoreRef = useRef<MolstarCore | null>(null);
  const latestAnchorsRef = useRef<Record<string, [number, number, number]>>({});
  const canvasDimsRef = useRef<{ w: number; h: number }>({ w: 960, h: 640 });
  const lastMvsKeyRef = useRef<string>('');
  const loadQueueRef = useRef<Promise<void>>(Promise.resolve());

  const flash = useCallback((msg: string) => {
    setToast(msg);
    window.setTimeout(() => setToast((cur) => (cur === msg ? null : cur)), 3800);
  }, []);

  const refreshProjections = useCallback(() => {
    const core = primaryCoreRef.current;
    const anchors = latestAnchorsRef.current;
    const dims = canvasDimsRef.current;
    if (!core || !anchors || !dims.w || !dims.h) return;
    setProjectedPrimary(core.projectAnchors(anchors, dims.w, dims.h));
  }, []);

  // Mount Mol* bare viewport once
  useEffect(() => {
    let alive = true;
    const setup = async () => {
      if (!primaryHostRef.current) return;
      const core = new MolstarCore();
      await core.mount(primaryHostRef.current);
      if (!alive) {
        core.dispose();
        return;
      }
      primaryCoreRef.current = core;
      core.onCameraChanged(() => refreshProjections());
      core.onPickAtom((atom) => {
        if (!measureModeRef.current) {
          flash(`选中原子: ${atom.label}`);
          return;
        }
        const start = measureStartRef.current;
        if (!start) {
          measureStartRef.current = atom;
          setMeasureStart(atom);
          flash(`测距起点: ${atom.label}，请点击第二个原子`);
          return;
        }
        const dist = Math.hypot(
          atom.coord[0] - start.coord[0],
          atom.coord[1] - start.coord[1],
          atom.coord[2] - start.coord[2],
        );
        measureStartRef.current = null;
        setMeasureStart(null);
        const curList = (latestStateRef.current?.spec.layers?.custom_measurements ?? []) as any[];
        const nextList = [
          ...curList,
          {
            id: `m_${Date.now().toString(36)}`,
            label1: start.label,
            coord1: start.coord,
            label2: atom.label,
            coord2: atom.coord,
            distance: Math.round(dist * 100) / 100,
            color: '#E11D48',
          },
        ];
        studioApi
          .applyPatch(`Measure ${start.label}-${atom.label}`, { layers: { custom_measurements: nextList } })
          .then((next) => {
            setState(next);
            flash(`测距: ${start.label} ↔ ${atom.label} = ${dist.toFixed(2)} Å`);
          })
          .catch((e) => flash(`测距失败: ${e.message}`));
      });

      const ro = new ResizeObserver((entries) => {
        for (const e of entries) {
          const w = Math.round(e.contentRect.width);
          const h = Math.round(e.contentRect.height);
          if (w > 40 && h > 40) {
            canvasDimsRef.current = { w, h };
            setCanvasDims({ w, h });
            core.resize();
            refreshProjections();
          }
        }
      });
      ro.observe(primaryHostRef.current);

      const [st, bms] = await Promise.all([studioApi.getState(), studioApi.listBenchmarks()]);
      if (!alive) return;
      setState(st);
      setBenchmarks(bms.benchmarks);

      // Connect WebSocket with local session token for live MCP / CLI sync
      const proto = location.protocol === 'https:' ? 'wss:' : 'ws:';
      const tok = document.querySelector('meta[name="figmol-token"]')?.getAttribute('content') ?? '';
      const ws = new WebSocket(`${proto}//${location.host}/ws?token=${encodeURIComponent(tok)}`);
      ws.onmessage = (ev) => {
        try {
          const msg = JSON.parse(ev.data);
          if (msg.type === 'state' && msg.payload) {
            setState(msg.payload);
          }
        } catch {
          /* ignore */
        }
      };
      return () => {
        ro.disconnect();
        ws.close();
      };
    };
    setup();
    return () => {
      alive = false;
      primaryCoreRef.current?.dispose();
    };
  }, [refreshProjections]);

  // Reload MVS ONLY when mvs_primary changes; apply postprocessing/slab/ortho/fog instantaneously (<5ms, zero flicker!)
  useEffect(() => {
    if (!state?.loaded || !state.mvs_primary || !primaryCoreRef.current) return;
    latestAnchorsRef.current = state.anchors_3d ?? {};
    const mvsKey = JSON.stringify(state.mvs_primary);
    const postKey = JSON.stringify(state.spec.postprocessing);
    if (mvsKey === lastMvsKeyRef.current) {
      if (postKey !== lastPostKeyRef.current) {
        lastPostKeyRef.current = postKey;
        primaryCoreRef.current.applyVisualStyle(state.spec.postprocessing, false);
      }
      refreshProjections();
      return;
    }
    lastMvsKeyRef.current = mvsKey;
    lastPostKeyRef.current = postKey;
    const mvsToLoad = state.mvs_primary;
    const postToLoad = state.spec.postprocessing;
    loadQueueRef.current = loadQueueRef.current.then(async () => {
      try {
        await primaryCoreRef.current?.loadMVS(mvsToLoad, postToLoad, false);
        refreshProjections();
      } catch (err: any) {
        flash(`渲染提示: ${err?.message ?? err}`);
      }
    });
  }, [state?.mvs_primary, state?.spec.postprocessing, state?.anchors_3d, state?.loaded, refreshProjections, flash]);

  // Keyboard shortcuts: Ctrl+Z / Ctrl+Y / Cmd+K / Esc / 1-8 templates / J-K triage flip
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      const inInput = document.activeElement?.tagName === 'INPUT' || document.activeElement?.tagName === 'TEXTAREA';
      if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'z' && !e.shiftKey) {
        if (inInput) return;
        e.preventDefault();
        studioApi.undo().then(setState).catch(() => {});
      } else if ((e.ctrlKey || e.metaKey) && (e.key.toLowerCase() === 'y' || (e.shiftKey && e.key.toLowerCase() === 'z'))) {
        if (inInput) return;
        e.preventDefault();
        studioApi.redo().then(setState).catch(() => {});
      } else if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'k') {
        e.preventDefault();
        document.getElementById('figmol-nl-input')?.focus();
      } else if (e.key === 'Escape') {
        setDrawer(null);
      } else if (!inInput && !e.ctrlKey && !e.metaKey && !e.altKey) {
        if (e.key >= '1' && e.key <= '8' && state?.templates) {
          const idx = Number(e.key) - 1;
          const tpl = state.templates[idx];
          if (tpl && state.loaded) {
            studioApi.applyTemplate(tpl.id).then((s) => {
              setState(s);
              flash(`${tpl.id.split('_')[0]} · ${lang === 'zh' ? tpl.name_zh : tpl.name}`);
            });
          }
        } else if ((e.key.toLowerCase() === 'j' || e.key.toLowerCase() === 'k') && triageData?.candidates.length) {
          const list = triageData.candidates;
          const curIdx = list.findIndex((c) => c.path === activeCandPath);
          const nextIdx =
            e.key.toLowerCase() === 'j'
              ? (curIdx + 1) % list.length
              : (curIdx - 1 + list.length) % list.length;
          const cand = list[nextIdx];
          if (cand) {
            setActiveCandPath(cand.path);
            studioApi
              .openStructure({ path_or_id: cand.path })
              .then((s) => {
                setState(s);
                flash(`#${cand.rank} ${cand.name} · ΔSASA ${cand.buried_area_a2} Å²`);
              })
              .catch(() => {});
          }
        }
      }
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [state?.templates, state?.loaded, triageData, activeCandPath, lang, flash]);

  // Draggable split divider listener
  useEffect(() => {
    const onMove = (e: PointerEvent) => {
      if (!resizingSplitRef.current || !splitStageRef.current) return;
      const rect = splitStageRef.current.getBoundingClientRect();
      const pct = ((e.clientX - rect.left) / Math.max(1, rect.width)) * 100;
      setSplitPct(Math.max(35, Math.min(75, pct)));
    };
    const onUp = () => {
      resizingSplitRef.current = false;
    };
    window.addEventListener('pointermove', onMove);
    window.addEventListener('pointerup', onUp);
    return () => {
      window.removeEventListener('pointermove', onMove);
      window.removeEventListener('pointerup', onUp);
    };
  }, []);

  const handleOpen = async (pathOrId: string, templateId?: string, mobilePath?: string) => {
    setBusy(true);
    try {
      const next = await studioApi.openStructure({
        path_or_id: pathOrId,
        template_id: templateId,
        mobile_path_or_id: mobilePath,
      });
      setState(next);
      setDrawer(null);
      flash(`已载入 ${next.inspect?.source_path.split(/[\\/]/).pop()} · ${next.spec.template_id}`);
    } catch (e: any) {
      flash(`打开失败: ${e.message}`);
    } finally {
      setBusy(false);
    }
  };

  const handleDrop = async (e: React.DragEvent) => {
    e.preventDefault();
    const f = e.dataTransfer.files?.[0];
    if (!f) return;
    setBusy(true);
    try {
      const next = await studioApi.uploadFile(f);
      setState(next);
      flash(`已拖入加载 ${f.name}`);
    } catch (err: any) {
      flash(`导入失败: ${err.message}`);
    } finally {
      setBusy(false);
    }
  };

  const handleNlSubmit = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!nlText.trim()) return;
    setBusy(true);
    try {
      const next = await studioApi.nlCommand(nlText.trim());
      setState(next);
      flash(next.nl_explanation || '已应用口语化指令');
      setNlText('');
    } catch (err: any) {
      flash(`指令执行失败: ${err.message}`);
    } finally {
      setBusy(false);
    }
  };

  const handleFocusResidue = async (chain: string, authSeq: number, coord?: [number, number, number]) => {
    if (coord) {
      primaryCoreRef.current?.focusPoint(coord, 8.5);
    }
    setDrawer('science');
    try {
      const res = await studioApi.queryModifications(chain, authSeq, modGoal);
      setModResult(res);
      setBoltzYaml(null);
    } catch {
      /* ignore */
    }
  };

  const handleSelectTriageCandidate = async (cand: TriageCandidate) => {
    setActiveCandPath(cand.path);
    setBusy(true);
    try {
      const next = await studioApi.openStructure({ path_or_id: cand.path });
      setState(next);
      flash(`#${cand.rank} ${cand.name} · ΔSASA ${cand.buried_area_a2} Å²`);
    } catch (e: any) {
      flash(`打开失败: ${e.message}`);
    } finally {
      setBusy(false);
    }
  };

  const handleDownloadStandaloneHtml = async () => {
    if (!state?.loaded) return;
    setBusy(true);
    try {
      const stem = state.inspect?.sha256.slice(0, 8) ?? 'figmol';
      const html = await studioApi.exportStandaloneHtml(stem);
      const blob = new Blob([html], { type: 'text/html;charset=utf-8' });
      const url = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = `${stem}_interactive_offline.html`;
      a.click();
      URL.revokeObjectURL(url);
      flash(lang === 'zh' ? '已导出单文件离线交互式 HTML（双击浏览器可转 3D + 看 2D）' : 'Exported standalone offline interactive HTML');
    } catch (e: any) {
      flash(`HTML 导出失败: ${e.message}`);
    } finally {
      setBusy(false);
    }
  };

  const handleDownload3DAndSvg = async () => {
    if (!state?.loaded || !primaryCoreRef.current) return;
    setBusy(true);
    try {
      const scale = exportDpi / 300;
      const totalW = Math.round((state.layout_pixels?.width ?? 1400) * scale);
      const totalH = Math.round((state.layout_pixels?.height ?? 800) * scale);
      const pBox = state.layout_pixels?.panels?.primary;
      const pW = pBox ? Math.round(pBox[2] * scale) : totalW;
      const pH = pBox ? Math.round(pBox[3] * scale) : totalH;
      const pX = pBox ? Math.round(pBox[0] * scale) : 0;
      const pY = pBox ? Math.round(pBox[1] * scale) : 0;

      const b64 = await primaryCoreRef.current.capturePNG(pW, pH, true);
      const proj = primaryCoreRef.current.projectAnchors(state.anchors_3d ?? {}, pW, pH);
      const { svg } = await studioApi.computeOverlaySvg({
        projected_primary: proj,
        dpi_override: exportDpi,
      });

      // Composite complete a+b publication PNG right in the browser!
      const off = document.createElement('canvas');
      off.width = totalW;
      off.height = totalH;
      const ctx = off.getContext('2d');
      if (ctx) {
        ctx.fillStyle = state.spec.postprocessing.background || '#FFFFFF';
        ctx.fillRect(0, 0, totalW, totalH);
        const loadImg = (src: string) =>
          new Promise<HTMLImageElement>((resolve, reject) => {
            const img = new Image();
            img.onload = () => resolve(img);
            img.onerror = reject;
            img.src = src;
          });
        const img3d = await loadImg(`data:image/png;base64,${b64}`);
        ctx.drawImage(img3d, pX, pY, pW, pH);
        const svgBlob = new Blob([svg], { type: 'image/svg+xml;charset=utf-8' });
        const svgUrl = URL.createObjectURL(svgBlob);
        try {
          const imgSvg = await loadImg(svgUrl);
          ctx.drawImage(imgSvg, 0, 0, totalW, totalH);
        } finally {
          URL.revokeObjectURL(svgUrl);
        }
        const compA = document.createElement('a');
        compA.href = off.toDataURL('image/png');
        compA.download = `${state.inspect?.sha256.slice(0, 8) ?? 'figmol'}_composite_${exportDpi}dpi.png`;
        compA.click();
      }

      const blob = new Blob([svg], { type: 'image/svg+xml;charset=utf-8' });
      const url = URL.createObjectURL(blob);
      const b = document.createElement('a');
      b.href = url;
      b.download = `${state.inspect?.sha256.slice(0, 8) ?? 'figmol'}_annotations.svg`;
      b.click();
      URL.revokeObjectURL(url);
      flash(
        lang === 'zh'
          ? `已导出完整 a+b 合成论文图 PNG + 同坐标矢量 SVG (${exportDpi} DPI)`
          : `Exported complete a+b composite PNG + editable SVG (${exportDpi} DPI)`,
      );
    } catch (e: any) {
      flash(`导出失败: ${e.message}`);
    } finally {
      setBusy(false);
    }
  };

  const copyText = (key: string, text: string) => {
    navigator.clipboard.writeText(text);
    setCopiedKey(key);
    window.setTimeout(() => setCopiedKey(null), 1800);
  };

  const showSplit2D =
    state?.loaded &&
    ['split_3d_2d', 'split_3d_pae', 'cyclic_detail'].includes(state.spec.layout.mode);

  return (
    <div
      className="h-screen w-screen overflow-hidden bg-[#F8FAFC] flex flex-col"
      onDragOver={(e) => e.preventDefault()}
      onDrop={handleDrop}
    >
      {/* Clean docked Pro-App top bar (zero overlap with 3D/2D canvas, crisp alignment at 1280px–1920px!) */}
      <header className="h-12 shrink-0 bg-white border-b border-slate-200 px-3.5 flex items-center justify-between gap-2 z-30 select-none">
        <div className="flex items-center gap-1.5 min-w-0">
          <div className="flex items-center gap-2 pr-2.5 mr-1 border-r border-slate-200 shrink-0">
            <div className="w-6 h-6 rounded-lg bg-gradient-to-br from-sky-600 to-teal-500 flex items-center justify-center text-white text-xs font-extrabold shadow-xs">
              F
            </div>
            <span className="font-bold text-sm tracking-tight text-slate-900">FigMOL</span>
          </div>

          <button
            data-testid="btn-import"
            onClick={() => setDrawer(drawer === 'import' ? null : 'import')}
            className={`px-2.5 py-1.5 rounded-lg text-xs font-medium flex items-center gap-1.5 transition cursor-pointer shrink-0 ${
              drawer === 'import' ? 'bg-slate-900 text-white' : 'text-slate-700 hover:bg-slate-100'
            }`}
          >
            <Upload className="w-3.5 h-3.5" />
            {lang === 'zh' ? '导入' : 'Open'}
          </button>

          <button
            data-testid="btn-style"
            onClick={() => setDrawer(drawer === 'style' ? null : 'style')}
            className={`px-2.5 py-1.5 rounded-lg text-xs font-medium flex items-center gap-1.5 transition cursor-pointer shrink-0 ${
              drawer === 'style' ? 'bg-slate-900 text-white' : 'text-slate-700 hover:bg-slate-100'
            }`}
          >
            <SlidersHorizontal className="w-3.5 h-3.5" />
            {lang === 'zh' ? '表面与外观' : 'Style'}
          </button>

          <button
            data-testid="btn-templates"
            onClick={() => setDrawer(drawer === 'templates' ? null : 'templates')}
            className={`px-2.5 py-1.5 rounded-lg text-xs font-medium flex items-center gap-1.5 transition cursor-pointer shrink-0 ${
              drawer === 'templates' ? 'bg-slate-900 text-white' : 'text-slate-700 hover:bg-slate-100'
            }`}
          >
            <LayoutGrid className="w-3.5 h-3.5" />
            <span>{lang === 'zh' ? '论文母版' : 'Templates'}</span>
            {state?.loaded && (
              <span
                className={`px-1.5 py-0.5 rounded text-[10px] font-bold ${
                  drawer === 'templates' ? 'bg-white/20 text-white' : 'bg-sky-50 text-sky-700 border border-sky-200/80'
                }`}
              >
                {state.spec.template_id.split('_')[0]}
              </span>
            )}
          </button>

          <button
            data-testid="btn-science"
            onClick={() => setDrawer(drawer === 'science' ? null : 'science')}
            className={`px-2.5 py-1.5 rounded-lg text-xs font-medium flex items-center gap-1.5 transition cursor-pointer shrink-0 ${
              drawer === 'science' ? 'bg-slate-900 text-white' : 'text-slate-700 hover:bg-slate-100'
            }`}
          >
            <FlaskConical className="w-3.5 h-3.5" />
            {lang === 'zh' ? '互作与修饰' : 'Science'}
          </button>

          <button
            data-testid="btn-triage"
            onClick={() => setDrawer(drawer === 'triage' ? null : 'triage')}
            className={`px-2.5 py-1.5 rounded-lg text-xs font-medium flex items-center gap-1.5 transition cursor-pointer shrink-0 ${
              drawer === 'triage' ? 'bg-slate-900 text-white' : 'text-slate-700 hover:bg-slate-100'
            }`}
          >
            <FolderSearch className="w-3.5 h-3.5" />
            {lang === 'zh' ? '批量分诊' : 'Triage'}
          </button>
        </div>

        {/* Right status chips, controls & primary Export CTA */}
        <div className="flex items-center gap-1.5 min-w-0 shrink-0">
          {busy && <Loader2 className="w-3.5 h-3.5 text-sky-600 animate-spin" />}
          {state?.loaded && state.inspect && (
            <div className="hidden lg:flex items-center gap-1.5 pr-2 mr-1 border-r border-slate-200 text-xs">
              <span className="font-semibold text-slate-800 max-w-[140px] truncate">
                {state.inspect.source_path.split(/[\\/]/).pop()}
              </span>
              <span
                className={`px-1.5 py-0.5 rounded-md text-[10px] font-semibold ${
                  state.inspect.source_kind === 'predicted'
                    ? 'bg-amber-50 text-amber-700 border border-amber-200'
                    : 'bg-slate-100 text-slate-600'
                }`}
              >
                {state.inspect.source_kind === 'predicted' ? (lang === 'zh' ? 'AI 预测' : 'AI') : lang === 'zh' ? '实验结构' : 'Exp'}
              </span>
              {typeof state.interactions?.buried_area_a2 === 'number' && state.interactions.buried_area_a2 > 0 && (
                <span className="px-1.5 py-0.5 rounded-md text-[10px] font-semibold bg-sky-50 text-sky-700 border border-sky-200/80">
                  ΔSASA {state.interactions.buried_area_a2.toFixed(0)} Å²
                </span>
              )}
              {(state.interactions?.steric_clashes?.length ?? 0) > 0 && (
                <span className="px-1.5 py-0.5 rounded-md text-[10px] font-semibold bg-rose-50 text-rose-700 border border-rose-200">
                  ⚠ {state.interactions!.steric_clashes!.length}
                </span>
              )}
            </div>
          )}

          <button
            title="Switch Chinese / English UI"
            onClick={() => setLang((l) => (l === 'zh' ? 'en' : 'zh'))}
            className="px-1.5 py-1 rounded-lg text-[11px] font-semibold text-slate-600 hover:bg-slate-100 flex items-center gap-1 cursor-pointer"
          >
            <Globe className="w-3.5 h-3.5" />
            {lang === 'zh' ? 'EN' : '中文'}
          </button>
          <button
            title="撤销 (Ctrl+Z)"
            data-testid="btn-undo"
            disabled={!state?.history.can_undo}
            onClick={() => studioApi.undo().then(setState)}
            className="p-1.5 rounded-lg text-slate-600 hover:bg-slate-100 disabled:opacity-30 cursor-pointer"
          >
            <Undo2 className="w-3.5 h-3.5" />
          </button>
          <button
            title="重做 (Ctrl+Y)"
            data-testid="btn-redo"
            disabled={!state?.history.can_redo}
            onClick={() => studioApi.redo().then(setState)}
            className="p-1.5 rounded-lg text-slate-600 hover:bg-slate-100 disabled:opacity-30 cursor-pointer"
          >
            <Redo2 className="w-3.5 h-3.5" />
          </button>
          <button
            title="重置视角"
            onClick={() => primaryCoreRef.current?.resetView()}
            className="p-1.5 rounded-lg text-slate-600 hover:bg-slate-100 cursor-pointer mr-1"
          >
            <RotateCcw className="w-3.5 h-3.5" />
          </button>

          <button
            data-testid="btn-export"
            onClick={() => setDrawer(drawer === 'export' ? null : 'export')}
            className={`px-3 py-1.5 rounded-lg text-xs font-semibold flex items-center gap-1.5 transition cursor-pointer shadow-2xs ${
              drawer === 'export'
                ? 'bg-sky-700 text-white'
                : 'bg-sky-600 text-white hover:bg-sky-700'
            }`}
          >
            <Download className="w-3.5 h-3.5" />
            {lang === 'zh' ? '导出论文图' : 'Export'}
          </button>
        </div>
      </header>

      {/* Main Docked Stage: [3D | 2D] + Collapsible 1D Sequence Strip + Flush Right Drawer */}
      <main className="flex-1 min-h-0 w-full flex overflow-hidden">
        <div className="flex-1 min-w-0 h-full flex flex-col overflow-hidden">
          <div ref={splitStageRef} className="flex-1 min-h-0 w-full flex overflow-hidden">
            <div
              className="relative h-full min-w-0 bg-white"
              style={{ width: showSplit2D ? `${splitPct}%` : '100%' }}
            >
              <div ref={primaryHostRef} className="molstar-host absolute inset-0 w-full h-full bg-white" />

              {state?.loaded && (
                <InteractiveLabelOverlay
                  state={state}
                  projectedPrimary={projectedPrimary}
                  canvasWidth={canvasDims.w}
                  canvasHeight={canvasDims.h}
                  onLabelDragEnd={(id, dx, dy) => {
                    studioApi.updateLabelOverride(id, dx, dy).then(setState);
                  }}
                  onSelectResidue={handleFocusResidue}
                />
              )}

            {/* Clean Welcome Overlay when no structure loaded yet */}
            {!state?.loaded && (
              <div className="absolute inset-0 z-20 flex flex-col items-center justify-center bg-gradient-to-b from-[#F8FAFC] to-white px-6">
                <div className="max-w-xl w-full text-center space-y-5">
                  <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-sky-50 border border-sky-200/80 text-sky-700 text-xs font-medium">
                    <ShieldCheck className="w-3.5 h-3.5" />
                    坐标与序列纯本地处理 · 绝不上传云端（输入 4 位 PDB ID 时仅请求该公开编号）
                  </div>
                  <h1 className="text-3xl font-semibold tracking-tight text-slate-900">
                    拖入蛋白结构，一句口语直出顶刊配图
                  </h1>
                  <p className="text-sm text-slate-500 leading-relaxed">
                    支持 PDB / mmCIF / Boltz-2 / AlphaFold 3，内置 8 套 Nature · JMC 论文母版、3D+2D 联动矢量互作图、
                    可写 YAML 模板与 WorkBuddy MCP 直连。
                  </p>

                  <div className="flex items-center justify-center gap-2 pt-2">
                    <input
                      value={pdbInput}
                      onChange={(e) => setPdbInput(e.target.value)}
                      placeholder="输入本地 .cif/.pdb 路径，或 4 位公开 PDB ID..."
                      className="w-76 px-3.5 py-2 rounded-xl border border-slate-200 bg-white text-sm focus:outline-none focus:ring-2 focus:ring-sky-500/30"
                      onKeyDown={(e) => e.key === 'Enter' && pdbInput.trim() && handleOpen(pdbInput.trim())}
                    />
                    <button
                      onClick={() => pdbInput.trim() && handleOpen(pdbInput.trim())}
                      className="px-4 py-2 rounded-xl bg-slate-900 text-white text-sm font-medium hover:bg-slate-800 cursor-pointer"
                    >
                      秒开查看
                    </button>
                  </div>

                  {benchmarks.length > 0 && (
                    <div className="pt-3">
                      <div className="text-[11px] font-medium uppercase tracking-wider text-slate-400 mb-2">
                        本地预置金标准算例（纯离线，零联网）
                      </div>
                      <div className="flex flex-wrap justify-center gap-2">
                        {benchmarks.map((b) => (
                          <button
                            key={b.name}
                            onClick={() => handleOpen(b.path)}
                            className="px-3 py-1.5 rounded-xl bg-white border border-slate-200 hover:border-sky-400 hover:text-sky-700 text-xs font-medium text-slate-700 shadow-2xs transition cursor-pointer"
                          >
                            {b.name}
                          </button>
                        ))}
                      </div>
                    </div>
                  )}
                </div>
              </div>
            )}
          </div>

          {/* Crisp Draggable Split Divider + Right Split Interactive 2D Vector Diagram / PAE Matrix */}
          {showSplit2D && state && (
            <>
              <div
                onPointerDown={() => {
                  resizingSplitRef.current = true;
                }}
                title={lang === 'zh' ? '拖拽调节 3D/2D 分屏宽度' : 'Drag to resize 3D/2D split'}
                className="w-[5px] h-full cursor-col-resize bg-slate-200/70 hover:bg-sky-400/70 transition-colors shrink-0 z-20"
              />
              <div className="h-full min-w-0" style={{ width: `${100 - splitPct}%` }}>
                <Interactive2DPanel state={state} lang={lang} onFocusResidue={handleFocusResidue} />
              </div>
            </>
          )}
          </div>

          {/* Synchronized 1D Sequence + ΔSASA + pLDDT + CDR + Cyclic NH Strip (cleanly docked, zero overlap!) */}
          {state?.loaded && showSeqStrip && (
            <SequenceStrip
              state={state}
              lang={lang}
              onFocusResidue={handleFocusResidue}
              onClose={() => setShowSeqStrip(false)}
            />
          )}
        </div>

        {/* Flush-Docked Contextual Side Panel (aligned crisply between header & bottom bar!) */}
        {drawer && (
          <aside className="w-[356px] max-w-[34vw] shrink-0 h-full border-l border-slate-200 bg-white z-20 flex flex-col overflow-hidden">
            <div className="flex-1 min-h-0 flex flex-col overflow-hidden">
          {drawer === 'triage' ? (
            <BatchTriageDrawer
              lang={lang}
              triageData={triageData}
              activeCandidatePath={activeCandPath}
              starredPaths={starredPaths}
              onToggleStar={(path) =>
                setStarredPaths((prev) => {
                  const next = new Set(prev);
                  if (next.has(path)) next.delete(path);
                  else next.add(path);
                  return next;
                })
              }
              onResult={(res) => setTriageData(res)}
              onSelectCandidate={handleSelectTriageCandidate}
              onClose={() => setDrawer(null)}
            />
          ) : drawer === 'style' && state ? (
            <AppearanceDrawer
              state={state}
              lang={lang}
              measureMode={measureMode}
              measureStart={measureStart}
              onToggleMeasureMode={() => setMeasureMode((v) => !v)}
              onStateChange={setState}
              onFlash={flash}
              onClose={() => setDrawer(null)}
            />
          ) : (
            <>
          <div className="flex items-center justify-between px-4 py-3 border-b border-slate-200/80">
            <h2 className="text-sm font-semibold text-slate-900">
              {drawer === 'import' && (lang === 'zh' ? '导入蛋白 / 多肽结构' : 'Open Structure')}
              {drawer === 'templates' && (lang === 'zh' ? '顶刊论文出图母版 (T1–T8)' : 'Publication Templates (T1–T8)')}
              {drawer === 'science' && (lang === 'zh' ? '互作、透膜雷达与修饰顾问' : 'Interactions, Radar & Mod Advisor')}
              {drawer === 'export' && (lang === 'zh' ? '出版级导出 · 离线 HTML · MCP' : 'Export · Offline HTML · MCP')}
            </h2>
            <button onClick={() => setDrawer(null)} className="p-1 rounded-lg hover:bg-slate-100 text-slate-500 cursor-pointer">
              <X className="w-4 h-4" />
            </button>
          </div>

          <div className="flex-1 overflow-y-auto p-4 space-y-4 text-xs">
            {/* IMPORT DRAWER */}
            {drawer === 'import' && (
              <>
                <div className="space-y-2">
                  <label className="font-medium text-slate-700 block">PDB / AlphaFold ID 或本地路径</label>
                  <div className="flex gap-2">
                    <input
                      value={pdbInput}
                      onChange={(e) => setPdbInput(e.target.value)}
                      placeholder="例如 1M17 / 5O45 / D:\...\complex.cif"
                      className="flex-1 px-3 py-2 rounded-xl border border-slate-200 bg-white text-xs"
                    />
                    <button
                      onClick={() => pdbInput.trim() && handleOpen(pdbInput.trim())}
                      className="px-3.5 py-2 rounded-xl bg-slate-900 text-white font-medium cursor-pointer"
                    >
                      打开
                    </button>
                  </div>
                </div>

                <label className="block border-2 border-dashed border-slate-200 hover:border-sky-400 rounded-xl p-4 text-center cursor-pointer transition">
                  <Upload className="w-5 h-5 text-slate-400 mx-auto mb-1" />
                  <span className="text-slate-600 font-medium">点击上传或直接拖拽 .cif / .pdb 到画布</span>
                  <input
                    type="file"
                    accept=".cif,.mmcif,.pdb,.ent"
                    className="hidden"
                    onChange={(e) => {
                      const f = e.target.files?.[0];
                      if (f) studioApi.uploadFile(f).then((s) => { setState(s); setDrawer(null); });
                    }}
                  />
                </label>

                <div className="space-y-2">
                  <div className="font-semibold text-slate-700">内置金标准算例（零等待实测）</div>
                  <div className="grid grid-cols-1 gap-1.5">
                    {benchmarks.map((b) => (
                      <button
                        key={b.name}
                        onClick={() => handleOpen(b.path)}
                        className="text-left px-3 py-2 rounded-xl bg-white border border-slate-200 hover:border-sky-400 hover:bg-sky-50/40 flex items-center justify-between cursor-pointer"
                      >
                        <span className="font-medium text-slate-800">{b.name}</span>
                        <span className="text-[10px] text-slate-400">打开 →</span>
                      </button>
                    ))}
                  </div>
                </div>

                {/* PyMOL `align` Superposition Card */}
                {state?.loaded && (
                  <div className="pt-3 border-t border-slate-200/80 space-y-2">
                    <div className="font-semibold text-slate-800 flex items-center gap-1.5">
                      <GitCompareArrows className="w-3.5 h-3.5 text-sky-600" />
                      {lang === 'zh' ? '双结构叠合比对 (PyMOL align / RMSD)' : 'Align Second Structure (RMSD)'}
                    </div>
                    <div className="flex gap-1.5">
                      <input
                        value={alignInput}
                        onChange={(e) => setAlignInput(e.target.value)}
                        placeholder={lang === 'zh' ? '输入第二结构 PDB ID 或路径（如 6M0J）' : '2nd PDB ID or local path (e.g. 6M0J)'}
                        className="flex-1 px-2.5 py-1.5 rounded-lg border border-slate-200 bg-white text-xs"
                      />
                      <button
                        disabled={busy || !alignInput.trim()}
                        onClick={async () => {
                          setBusy(true);
                          try {
                            const next = await studioApi.superposeStructure(alignInput.trim());
                            setState(next);
                            setDrawer(null);
                            flash(`已叠合对齐 · RMSD ${next.superposition?.ca_rmsd ?? '?'} Å`);
                          } catch (e: any) {
                            flash(`叠合失败: ${e.message}`);
                          } finally {
                            setBusy(false);
                          }
                        }}
                        className="px-3 py-1.5 rounded-lg bg-sky-600 hover:bg-sky-700 text-white font-semibold disabled:opacity-40 cursor-pointer"
                      >
                        {lang === 'zh' ? '叠合' : 'Align'}
                      </button>
                    </div>
                    <label className="block text-center py-1.5 rounded-lg border border-dashed border-slate-300 hover:border-sky-400 text-[11px] text-slate-600 cursor-pointer">
                      {lang === 'zh' ? '或上传第二个 .cif/.pdb 文件叠合到当前受体' : 'Or upload a 2nd .cif/.pdb to superpose'}
                      <input
                        type="file"
                        accept=".cif,.mmcif,.pdb,.ent"
                        className="hidden"
                        onChange={async (e) => {
                          const f = e.target.files?.[0];
                          if (!f) return;
                          setBusy(true);
                          try {
                            const next = await studioApi.superposeUpload(f);
                            setState(next);
                            setDrawer(null);
                            flash(`已叠合 ${f.name} · RMSD ${next.superposition?.ca_rmsd ?? '?'} Å`);
                          } catch (err: any) {
                            flash(`叠合失败: ${err.message}`);
                          } finally {
                            setBusy(false);
                          }
                        }}
                      />
                    </label>
                  </div>
                )}
              </>
            )}

            {/* TEMPLATES DRAWER */}
            {drawer === 'templates' && state && (
              <>
                <div className="grid grid-cols-1 gap-1.5">
                  {state.templates.map((t) => {
                    const active = state.spec.template_id === t.id;
                    return (
                      <button
                        key={t.id}
                        data-testid={`tpl-${t.id}`}
                        onClick={() => studioApi.applyTemplate(t.id).then((s) => { setState(s); flash(`已应用 ${t.name_zh}`); })}
                        className={`text-left px-3 py-2 rounded-xl border transition cursor-pointer ${
                          active
                            ? 'bg-sky-50/80 border-sky-500 ring-1 ring-sky-500/20'
                            : 'bg-white border-slate-200 hover:border-slate-300'
                        }`}
                      >
                        <div className="flex items-center justify-between gap-2">
                          <span className="font-semibold text-slate-900">{t.name_zh}</span>
                          <span className="text-[10px] px-1.5 py-0.5 rounded bg-slate-100 text-slate-600 shrink-0">
                            {LAYOUT_MODE_ZH[t.layout_mode] ?? t.layout_mode}
                          </span>
                        </div>
                        <p className="text-[11px] text-slate-500 mt-0.5 leading-snug line-clamp-2">{t.description}</p>
                      </button>
                    );
                  })}
                </div>

                {/* Journal Palette Picker */}
                <div className="pt-2 border-t border-slate-200/80 space-y-2">
                  <div className="font-semibold text-slate-700">学术配色色板</div>
                  <div className="grid grid-cols-2 gap-1.5">
                    {Object.entries(state.palettes).map(([k, label]) => (
                      <button
                        key={k}
                        onClick={() => studioApi.applyPatch(`Palette ${k}`, { palette: k }).then(setState)}
                        className={`px-2.5 py-1.5 rounded-lg border text-left font-medium cursor-pointer ${
                          state.spec.palette === k ? 'bg-slate-900 text-white border-slate-900' : 'bg-white border-slate-200 text-slate-700'
                        }`}
                      >
                        {label}
                      </button>
                    ))}
                  </div>
                </div>

                {/* Save current style as reusable YAML template */}
                <div className="pt-2 border-t border-slate-200/80 space-y-2">
                  <div className="font-semibold text-slate-700 flex items-center gap-1.5">
                    <BookmarkPlus className="w-3.5 h-3.5 text-sky-600" />
                    把当前画风存为课题组 YAML 模板
                  </div>
                  <div className="flex gap-2">
                    <input
                      value={saveName}
                      onChange={(e) => setSaveName(e.target.value)}
                      placeholder="例如 lab_jmc_cyclic"
                      className="flex-1 px-2.5 py-1.5 rounded-lg border border-slate-200 bg-white"
                    />
                    <button
                      onClick={async () => {
                        if (!saveName.trim()) return;
                        const res = await studioApi.saveTemplate({ recipe_id: saveName.trim(), name: saveName.trim() });
                        flash(`已保存模板至 ${res.saved_path}`);
                        setSaveName('');
                        setState(await studioApi.getState());
                      }}
                      className="px-3 py-1.5 rounded-lg bg-sky-600 text-white font-medium cursor-pointer"
                    >
                      保存
                    </button>
                  </div>
                </div>
              </>
            )}

            {/* SCIENCE & MODIFICATION ADVISOR DRAWER */}
            {drawer === 'science' && state?.loaded && (
              <>
                <div className="flex items-center justify-between bg-slate-50 rounded-xl p-2.5 border border-slate-200/80">
                  <span className="font-medium text-slate-700">残基编号体系</span>
                  <div className="flex rounded-lg overflow-hidden border border-slate-200 bg-white">
                    {(['auth', 'label'] as const).map((m) => (
                      <button
                        key={m}
                        onClick={() => studioApi.applyPatch(`Numbering ${m}`, { numbering: m }).then(setState)}
                        className={`px-2.5 py-1 text-[11px] font-medium cursor-pointer ${
                          state.spec.numbering === m ? 'bg-slate-900 text-white' : 'text-slate-600'
                        }`}
                      >
                        {m === 'auth' ? 'auth (论文)' : 'label (AF3)'}
                      </button>
                    ))}
                  </div>
                </div>

                {/* Contact Summary Pills + ΔSASA */}
                <div className="flex flex-wrap gap-1.5">
                  {typeof state.interactions?.buried_area_a2 === 'number' && state.interactions.buried_area_a2 > 0 && (
                    <span className="px-2 py-1 rounded-lg bg-sky-50 border border-sky-200 font-semibold text-sky-800">
                      ΔSASA: <strong>{state.interactions.buried_area_a2.toFixed(0)} Å²</strong>
                    </span>
                  )}
                  {Object.entries(state.interactions?.summary_counts ?? {}).map(([k, v]) => (
                    <span key={k} className="px-2 py-1 rounded-lg bg-white border border-slate-200 font-medium text-slate-700">
                      {k}: <strong className="text-sky-700">{v}</strong>
                    </span>
                  ))}
                </div>

                {/* Cyclic Peptide Permeability Radar (Exposed Backbone NH Diagnostic!) */}
                {state.interactions?.permeability_radar?.applicable && (
                  <div className="p-2.5 rounded-xl border border-amber-200 bg-amber-50/60 space-y-1.5">
                    <div className="flex items-center justify-between">
                      <span className="font-bold text-amber-900">
                        {lang === 'zh' ? '环肽透膜雷达（裸露主链 NH 诊断）' : 'Cyclic Permeability Radar (Exposed NH)'}
                      </span>
                      <span className="px-1.5 py-0.5 rounded bg-white border border-amber-300 text-[10px] font-bold text-amber-800">
                        {state.interactions.permeability_radar.permeability_risk}
                      </span>
                    </div>
                    <div className="flex flex-wrap gap-1.5 text-[10.5px] text-amber-900/90">
                      <span>Exposed NH: <b>{state.interactions.permeability_radar.exposed_nh_count}</b></span>
                      <span>· IMHB: <b>{state.interactions.permeability_radar.imhb_shielded_count}</b></span>
                      <span>· N-Me/Pro: <b>{state.interactions.permeability_radar.n_methylated_count}</b></span>
                    </div>
                    {(state.interactions.permeability_radar.n_methylation_candidates?.length ?? 0) > 0 && (
                      <div className="flex flex-wrap gap-1 pt-0.5">
                        {state.interactions.permeability_radar.n_methylation_candidates!.slice(0, 5).map((cand) => (
                          <button
                            key={`${cand.chain}:${cand.auth_seq_id}`}
                            onClick={() => handleFocusResidue(cand.chain, cand.auth_seq_id)}
                            className="px-2 py-0.5 rounded-full bg-white border border-amber-300 hover:border-amber-500 text-[10px] font-semibold text-amber-900 cursor-pointer"
                          >
                            N-Me 候选: {cand.resname}{cand.auth_seq_id} ({cand.free_nh_sasa_a2} Å²)
                          </button>
                        ))}
                      </div>
                    )}
                  </div>
                )}

                {/* Key Contacts List (clickable to focus + run Mod checkup) */}
                <div className="space-y-1.5">
                  <div className="font-semibold text-slate-700">关键非共价 / 闭环互作（点击聚焦并做修饰体检）</div>
                  <div className="max-h-44 overflow-y-auto space-y-1 pr-1">
                    {(state.interactions?.contacts ?? []).slice(0, 14).map((c) => (
                      <button
                        key={c.id}
                        onClick={() => handleFocusResidue(c.partner_chain, c.partner_auth_seq, c.partner_coord)}
                        className="w-full text-left px-2.5 py-1.5 rounded-lg bg-white border border-slate-200/80 hover:border-sky-400 flex items-center justify-between cursor-pointer"
                      >
                        <span className="font-medium text-slate-800">
                          {c.partner_label}.{c.partner_atom} ↔ {c.receptor_label}.{c.receptor_atom}
                        </span>
                        <span className="text-[11px] text-slate-500">
                          {c.kind} · {c.distance} Å
                        </span>
                      </button>
                    ))}
                  </div>
                </div>

                {/* Local Verified Modification Advisor Card (read-only SQLite) */}
                <div className="pt-2 border-t border-slate-200/80 space-y-2">
                  <div className="flex items-center justify-between">
                    <span className="font-semibold text-slate-800">本地已验证多肽修饰库顾问</span>
                    <span className="text-[10px] text-emerald-700 bg-emerald-50 px-1.5 py-0.5 rounded">
                      只读 · {state.mod_db.merged_modifications ?? 0} 条
                    </span>
                  </div>
                  <div className="flex gap-1.5">
                    <input
                      value={modGoal}
                      onChange={(e) => setModGoal(e.target.value)}
                      placeholder="优化目标：半衰期 / 口服 / 环化..."
                      className="flex-1 px-2.5 py-1.5 rounded-lg border border-slate-200 bg-white"
                    />
                  </div>
                  {modResult ? (
                    <div className="space-y-2">
                      <div
                        className={`p-2.5 rounded-xl border text-[11px] leading-relaxed ${
                          modResult.risk_level === 'HIGH'
                            ? 'bg-amber-50 border-amber-200 text-amber-900'
                            : 'bg-emerald-50 border-emerald-200 text-emerald-900'
                        }`}
                      >
                        <div className="font-semibold flex items-center gap-1 mb-0.5">
                          <AlertTriangle className="w-3.5 h-3.5" />
                          {modResult.residue.chain}:{modResult.residue.resname}
                          {modResult.residue.auth_seq_id}（风险: {modResult.risk_level}）
                        </div>
                        {modResult.interface_warning}
                      </div>
                      <div className="space-y-1.5 max-h-48 overflow-y-auto">
                        {(modResult.recommendations ?? []).slice(0, 4).map((m: any) => (
                          <div key={m.mod_id} className="p-2.5 rounded-xl bg-white border border-slate-200 space-y-1">
                            <div className="flex items-center justify-between gap-2">
                              <span className="font-semibold text-slate-900">{m.method_name_zh}</span>
                              <span className="text-[10px] px-1.5 py-0.5 rounded bg-sky-50 text-sky-700 shrink-0">
                                {m.validation_level}
                              </span>
                            </div>
                            <p className="text-[11px] text-slate-500 line-clamp-2">{m.quantitative_evidence}</p>
                          </div>
                        ))}
                      </div>
                      <button
                        onClick={async () => {
                          const y = await studioApi.exportBoltz2Yaml(
                            modResult.residue.chain,
                            modResult.residue.auth_seq_id,
                            'AIB',
                          );
                          setBoltzYaml(y);
                        }}
                        className="w-full py-1.5 rounded-lg bg-slate-900 text-white font-medium cursor-pointer"
                      >
                        一键生成 Boltz-2 修饰共折叠 YAML
                      </button>
                      {boltzYaml && (
                        <pre className="p-2.5 rounded-xl bg-slate-900 text-slate-100 text-[10px] overflow-x-auto max-h-36">
                          {boltzYaml}
                        </pre>
                      )}
                    </div>
                  ) : (
                    <p className="text-slate-400">点击上方任意互作残基或双击 3D 标签，即可弹出界面体检与修饰推荐。</p>
                  )}
                </div>
              </>
            )}

            {/* EXPORT & MCP DRAWER */}
            {drawer === 'export' && state && (
              <>
                <div className="space-y-2">
                  <div className="font-semibold text-slate-700">出版级分辨率 (透明 3D PNG + 同坐标 SVG)</div>
                  <div className="flex gap-2">
                    {[300, 600].map((d) => (
                      <button
                        key={d}
                        onClick={() => {
                          setExportDpi(d);
                          if (state.loaded) {
                            studioApi.applyPatch(`DPI ${d}`, { layout: { dpi: d } }).then(setState).catch(() => {});
                          }
                        }}
                        className={`flex-1 py-2 rounded-xl border font-semibold cursor-pointer ${
                          exportDpi === d ? 'bg-slate-900 text-white border-slate-900' : 'bg-white border-slate-200 text-slate-700'
                        }`}
                      >
                        {d} DPI {d === 600 ? '(顶刊印刷)' : '(常用)'}
                      </button>
                    ))}
                  </div>
                  <button
                    disabled={!state.loaded || busy}
                    onClick={handleDownload3DAndSvg}
                    className="w-full py-2.5 rounded-xl bg-sky-600 hover:bg-sky-700 text-white font-semibold disabled:opacity-40 cursor-pointer"
                  >
                    {lang === 'zh' ? '下载完整 a+b 合成论文图 PNG + 可编辑 SVG' : 'Download Composite a+b PNG + Editable SVG'}
                  </button>
                  <button
                    disabled={!state.loaded || busy}
                    onClick={handleDownloadStandaloneHtml}
                    className="w-full py-2 rounded-xl bg-emerald-600 hover:bg-emerald-700 text-white font-semibold disabled:opacity-40 cursor-pointer flex items-center justify-center gap-1.5"
                  >
                    <FileCode2 className="w-3.5 h-3.5" />
                    {lang === 'zh' ? '导出单文件离线交互式 HTML（发导师/审稿人）' : 'Export Single-File Offline Interactive HTML'}
                  </button>
                </div>

                {state.methods_snippet && (
                  <div className="space-y-1.5 pt-2 border-t border-slate-200/80">
                    <div className="flex items-center justify-between">
                      <span className="font-semibold text-slate-700">论文 Methods 判据段落（自动对齐阈值）</span>
                      <button
                        onClick={() => copyText('methods', state.methods_snippet!)}
                        className="text-sky-600 flex items-center gap-1 cursor-pointer"
                      >
                        {copiedKey === 'methods' ? <Check className="w-3 h-3" /> : <Copy className="w-3 h-3" />}
                        复制
                      </button>
                    </div>
                    <p className="p-2.5 rounded-xl bg-slate-50 border border-slate-200 text-[11px] text-slate-600 leading-relaxed">
                      {state.methods_snippet}
                    </p>
                  </div>
                )}

                {state.equivalent_cli && (
                  <div className="space-y-1.5 pt-2 border-t border-slate-200/80">
                    <div className="flex items-center justify-between">
                      <span className="font-semibold text-slate-700 flex items-center gap-1">
                        <Terminal className="w-3.5 h-3.5" /> 等价无头 CLI 命令
                      </span>
                      <button
                        onClick={() => copyText('cli', state.equivalent_cli!)}
                        className="text-sky-600 flex items-center gap-1 cursor-pointer"
                      >
                        {copiedKey === 'cli' ? <Check className="w-3 h-3" /> : <Copy className="w-3 h-3" />}
                        复制
                      </button>
                    </div>
                    <pre className="p-2.5 rounded-xl bg-slate-900 text-sky-200 text-[10px] whitespace-pre-wrap break-all leading-relaxed">
                      {state.equivalent_cli}
                    </pre>
                  </div>
                )}

                <div className="space-y-1.5 pt-2 border-t border-slate-200/80">
                  <div className="font-semibold text-slate-700">一键接入 WorkBuddy / Claude / Cursor MCP</div>
                  <pre className="p-2.5 rounded-xl bg-slate-900 text-emerald-300 text-[10px] overflow-x-auto">
{`# 自动安全写入 ~/.workbuddy/mcp.json
figmol mcp install workbuddy`}
                  </pre>
                </div>
              </>
            )}
              </div>
            </>
          )}
            </div>
          </aside>
        )}
      </main>

      {/* Clean Full-Width Docked AI Natural-Language Command Bar (ZERO overlap, ZERO dead white space!) */}
      <footer className="h-11 shrink-0 bg-white border-t border-slate-200 px-3.5 flex items-center gap-2.5 z-30">
        <form onSubmit={handleNlSubmit} className="flex-1 flex items-center gap-2 min-w-0">
          <div className="flex-1 flex items-center gap-2 bg-slate-50 border border-slate-200 focus-within:border-sky-400 focus-within:bg-white rounded-lg px-2.5 py-1 transition min-w-0">
            <Sparkles className="w-3.5 h-3.5 text-sky-600 shrink-0" />
            <input
              id="figmol-nl-input"
              data-testid="nl-input"
              value={nlText}
              onChange={(e) => setNlText(e.target.value)}
              placeholder={
                lang === 'zh'
                  ? `口语直接改图（${SHORTCUT_KEY}）：如 "切换为 T6 环肽特写，600 DPI" 或 "Goodsell 插画风"`
                  : `Natural language edit (${SHORTCUT_KEY}): e.g. "Switch to T6 cyclic detail, 600 DPI"`
              }
              className="flex-1 bg-transparent text-xs text-slate-800 placeholder:text-slate-400 focus:outline-none min-w-0"
            />
          </div>
          <button
            type="submit"
            disabled={busy || !nlText.trim()}
            className="px-3 py-1 rounded-lg bg-slate-900 hover:bg-slate-800 text-white text-xs font-semibold disabled:opacity-35 transition cursor-pointer shrink-0"
          >
            {lang === 'zh' ? '执行' : 'Run'}
          </button>
        </form>

        {state?.loaded && (
          <div className="hidden md:flex items-center gap-1.5 pl-2 border-l border-slate-200 shrink-0">
            <button
              onClick={() => setShowSeqStrip((v) => !v)}
              className={`px-2 py-1 rounded-md text-[11px] font-semibold border transition cursor-pointer ${
                showSeqStrip
                  ? 'bg-sky-50 text-sky-700 border-sky-200'
                  : 'bg-white text-slate-600 border-slate-200 hover:bg-slate-50'
              }`}
            >
              {lang === 'zh' ? '1D 序列' : '1D Seq'}
            </button>
            <span className="text-[10.5px] text-slate-400">1–8 切母版 · J/K 切分诊</span>
          </div>
        )}
      </footer>

      {/* Crisp Status Toast */}
      {toast && (
        <div className="fixed bottom-14 left-1/2 -translate-x-1/2 z-40 px-4 py-2 rounded-xl bg-slate-900/92 text-white text-xs font-medium shadow-lg">
          {toast}
        </div>
      )}
    </div>
  );
}
