import React, { Suspense, lazy, useCallback, useEffect, useRef, useState } from 'react';
import {
  Sparkles,
  Upload,
  LayoutGrid,
  FlaskConical,
  Download,
  Undo2,
  Redo2,
  RotateCcw,
  Copy,
  X,
  Bookmark,
  BookmarkPlus,
  AlertTriangle,
  ShieldCheck,
  FolderSearch,
  Globe,
  Loader2,
  SlidersHorizontal,
  GitCompareArrows,
  Camera,
  Trash2,
  Table2,
  Lock,
  Unlock,
  Keyboard,
  History,
  Layers,
  BookOpen,
  Sun,
  Moon,
} from 'lucide-react';
import { studioApi } from '../api/client';
import { MolstarCore } from '../viewport/MolstarCore';
import {
  CameraPose,
  CuratedPaperItem,
  HistoryItem,
  PaperAnalysisResult,
  PickedAtomInfo,
  SavedScene,
  StudioStatePayload,
  TriageCandidate,
  TriageResponse,
} from '../types/studio';
import { InteractiveLabelOverlay } from './VectorOverlayStage';
import { Interactive2DPanel } from './Interactive2DPanel';
import { SequenceStrip } from './SequenceStrip';
import { AppearanceDrawer } from './AppearanceDrawer';
import type { StudioAutoRunRequest, StudioToolTab } from './StudioToolsDrawer';
import {
  DEFAULT_MOD_GOAL,
  IS_MAC,
  Lang,
  QUICK_PROMPTS,
  SHORTCUT_KEY,
  STRINGS,
  TemplateThumb,
  isDarkHex,
  templateThumbKind,
} from './i18n';
import { confirmedSplit } from './paperClaims';
import { ExportDrawer } from './ExportDrawer';
import { OverviewPipCard } from './OverviewPipCard';
import { ResidueActionBar } from './ResidueActionBar';
import { ViewportHud } from './ViewportHud';

const BatchTriageDrawer = lazy(() =>
  import('./BatchTriageDrawer').then((m) => ({ default: m.BatchTriageDrawer })),
);
const StudioToolsDrawer = lazy(() =>
  import('./StudioToolsDrawer').then((m) => ({ default: m.StudioToolsDrawer })),
);
const PaperCompanionPane = lazy(() =>
  import('./PaperCompanionPane').then((m) => ({ default: m.PaperCompanionPane })),
);

type ActiveDrawer = null | 'import' | 'style' | 'templates' | 'science' | 'triage' | 'studio' | 'export';

type PairEdit = {
  revision: number;
  run: (view: StudioStatePayload) => { response: Promise<StudioStatePayload>; message?: string } | undefined;
};

function mvsGeometryKey(mvs: Record<string, any> | undefined): string {
  if (!mvs) return '';
  // Strip volatile metadata.timestamp + camera/canvas nodes so Slab/Fog/Ortho/Outline/BG/Labels/Bookmarks NEVER trigger loadMVS!
  const children = (mvs.root?.children ?? []).filter((c: any) => c.kind !== 'camera' && c.kind !== 'canvas');
  return JSON.stringify(children);
}

export function StudioApp() {
  const [lang, setLang] = useState<Lang>('zh');
  const [state, setState] = useState<StudioStatePayload | null>(null);
  const [benchmarks, setBenchmarks] = useState<Array<{ name: string; path: string }>>([]);
  const [drawer, setDrawer] = useState<ActiveDrawer>(null);
  const [studioTab, setStudioTab] = useState<StudioToolTab>('lint');
  const [studioDiffTarget, setStudioDiffTarget] = useState<string>('');
  const [studioAutoRunReq, setStudioAutoRunReq] = useState<StudioAutoRunRequest | null>(null);
  const autoRunSeqRef = useRef<number>(0);
  const drawerRef = useRef<ActiveDrawer>(null);
  const [nlText, setNlText] = useState('');
  const [toast, setToast] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);
  const [pdbInput, setPdbInput] = useState('');
  const [saveName, setSaveName] = useState('');
  const [exportDpi, setExportDpi] = useState<number>(300);
  const [recordingPct, setRecordingPct] = useState<number | null>(null);
  const [welcomeDark, setWelcomeDark] = useState<boolean>(false);
  const [paperMode, setPaperMode] = useState<boolean>(false);
  const [paperBusy, setPaperBusy] = useState<boolean>(false);
  const [paperData, setPaperData] = useState<PaperAnalysisResult | null>(null);
  const [paperDocSeq, setPaperDocSeq] = useState<number>(0);
  const [curatedPapers, setCuratedPapers] = useState<CuratedPaperItem[]>([]);
  const [pdfBlobUrl, setPdfBlobUrl] = useState<string | null>(null);
  const [paperSplitPct, setPaperSplitPct] = useState<number>(43);
  const [paperRightView, setPaperRightView] = useState<'3d' | '2d'>('3d');
  const mainStageRef = useRef<HTMLElement | null>(null);
  const resizingPaperRef = useRef<boolean>(false);
  const pdfBlobUrlRef = useRef<string | null>(null);
  const [copiedKey, setCopiedKey] = useState<string | null>(null);
  const [modResult, setModResult] = useState<any | null>(null);
  const [modGoal, setModGoal] = useState(DEFAULT_MOD_GOAL.zh);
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
  const [nlFocused, setNlFocused] = useState(false);
  const [sceneNameDraft, setSceneNameDraft] = useState<string>('');
  const [hoveredAtom, setHoveredAtom] = useState<PickedAtomInfo | null>(null);
  const [hoveredResidue, setHoveredResidue] = useState<{ chain: string; authSeq: number; icode?: string } | null>(null);
  const [keepCameraOnTemplate, setKeepCameraOnTemplate] = useState<boolean>(false);
  const [webglLost, setWebglLost] = useState<boolean>(false);
  const [nlHistory, setNlHistory] = useState<string[]>([]);
  const [scenesOpen, setScenesOpen] = useState<boolean>(false);
  const [sceneRenameId, setSceneRenameId] = useState<string | null>(null);
  const [sceneRenameDraft, setSceneRenameDraft] = useState<string>('');
  const [shortcutsOpen, setShortcutsOpen] = useState<boolean>(false);
  const [historyOpen, setHistoryOpen] = useState<boolean>(false);
  const [activeResidue, setActiveResidue] = useState<{
    chain: string;
    authSeq: number;
    icode: string;
    resname?: string;
    coord?: [number, number, number];
  } | null>(null);
  const nlHistIdxRef = useRef<number>(-1);
  const rafProjRef = useRef<number | null>(null);
  const pendingMvsRef = useRef<{ mvs: Record<string, any>; post: any; cameraOverride: CameraPose | null } | null>(null);
  const mvsWorkerActiveRef = useRef<boolean>(false);

  const splitStageRef = useRef<HTMLDivElement | null>(null);
  const resizingSplitRef = useRef<boolean>(false);
  const measureModeRef = useRef<boolean>(false);
  const measureStartRef = useRef<PickedAtomInfo | null>(null);
  const latestStateRef = useRef<StudioStatePayload | null>(null);
  // Mirrors `lang` so long-lived Mol* subscriptions always flash in the CURRENT UI language.
  const langRef = useRef<Lang>('zh');
  const lastPostKeyRef = useRef<string>('');

  useEffect(() => {
    langRef.current = lang;
  }, [lang]);

  useEffect(() => {
    drawerRef.current = drawer;
  }, [drawer]);

  // Never leave the other language's default goal text behind when the user flips zh/en.
  useEffect(() => {
    setModGoal((cur) => (cur === DEFAULT_MOD_GOAL.zh || cur === DEFAULT_MOD_GOAL.en ? DEFAULT_MOD_GOAL[lang] : cur));
    document.documentElement.lang = lang === 'zh' ? 'zh-CN' : 'en';
  }, [lang]);

  useEffect(() => {
    measureModeRef.current = measureMode;
    if (!measureMode) {
      setMeasureStart(null);
      measureStartRef.current = null;
    }
  }, [measureMode]);

  useEffect(() => {
    latestStateRef.current = state;
    if (state?.spec?.layout?.dpi) {
      setExportDpi(state.spec.layout.dpi);
    }
    if (state && Object.prototype.hasOwnProperty.call(state, 'paper_analysis')) {
      setPaperData(state.paper_analysis ?? null);
    }
  }, [state]);

  const primaryHostRef = useRef<HTMLDivElement | null>(null);
  const primaryCoreRef = useRef<MolstarCore | null>(null);
  const latestAnchorsRef = useRef<Record<string, [number, number, number]>>({});
  const canvasDimsRef = useRef<{ w: number; h: number }>({ w: 960, h: 640 });
  const lastMvsKeyRef = useRef<string>('');

  // --- Manual camera preservation -------------------------------------------------------------
  // The researcher's hand-orbited viewpoint is the single most precious piece of transient state.
  // We mirror it locally (liveCameraRef) and push it to the backend on interaction settle, so that
  // style/surface/color/selection/measurement edits, Export, Undo and `equivalent_cli` all keep it.
  // Only opening a structure, Reset View, or a re-framing layout switch may auto-frame again.
  const liveCameraRef = useRef<CameraPose | null>(null);
  const initialAutoCameraRef = useRef<CameraPose | null>(null);
  const lastLoadedShaRef = useRef<string>('');
  const reframeRef = useRef<boolean>(true);
  const mvsLoadingRef = useRef<boolean>(false);
  const camSyncTimerRef = useRef<number | null>(null);
  const visibleTriageRef = useRef<TriageCandidate[] | null>(null);
  const activeCandPathRef = useRef<string | null>(null);
  activeCandPathRef.current = activeCandPath;

  const t = STRINGS[lang];

  const flash = useCallback((msg: string) => {
    setToast(msg);
    window.setTimeout(() => setToast((cur) => (cur === msg ? null : cur)), 3800);
  }, []);

  // Queue clicks, not patches. Resolve each swap against the preceding confirmed report.
  const [pairEdits, setPairEdits] = useState<PairEdit[]>([]);
  const revision = state?.structure_revision;
  const enqueuePairEdit = useCallback((run: PairEdit['run']) => {
    if (revision !== undefined) setPairEdits((edits) => [...edits, { revision, run }]);
  }, [revision]);
  const pendingPair = pairEdits[0];
  useEffect(() => {
    if (!pendingPair) return;
    const view = latestStateRef.current;
    if (!view || pendingPair.revision !== revision) {
      setPairEdits((edits) => edits.filter((edit) => edit.revision === revision));
      return;
    }
    let cancelled = false;
    const apply = async () => {
      try {
        const edit = pendingPair.run(view);
        if (!edit) return;
        const next = await edit.response;
        if (cancelled) return;
        setState(next);
        if (edit.message) flash(edit.message);
      } catch (error) {
        if (cancelled) return;
        flash(error instanceof Error ? error.message : String(error));
        // A lost response may still have committed. Resync before accepting another swap.
        const current = await studioApi.getState().catch(() => null);
        if (cancelled) return;
        if (current) setState(current);
        else setPairEdits([]);
      } finally {
        if (!cancelled) setPairEdits((edits) => edits.slice(1));
      }
    };
    void apply();
    return () => { cancelled = true; };
  }, [pendingPair, revision, flash]);

  const stepHistory = useCallback((action: 'undo' | 'redo') => {
    if (drawerRef.current === 'science' || drawerRef.current === 'export' || pendingPair) {
      enqueuePairEdit((view) => ({ response: studioApi[action](view.structure_revision) }));
    } else {
      studioApi[action]().then(setState).catch(() => {});
    }
  }, [enqueuePairEdit, pendingPair]);

  const refreshProjections = useCallback(() => {
    if (rafProjRef.current !== null) return;
    rafProjRef.current = window.requestAnimationFrame(() => {
      rafProjRef.current = null;
      const core = primaryCoreRef.current;
      const anchors = latestAnchorsRef.current;
      const dims = canvasDimsRef.current;
      if (!core || !anchors || !dims.w || !dims.h) return;
      setProjectedPrimary(core.projectAnchors(anchors, dims.w, dims.h));
    });
  }, []);

  /** Capture the live pose and (debounced) persist it to the backend without polluting Undo. */
  const captureCamera = useCallback(() => {
    const core = primaryCoreRef.current;
    if (!core) return;
    const pose = core.getCameraState();
    if (!pose) return;
    liveCameraRef.current = pose;
    if (mvsLoadingRef.current || !latestStateRef.current?.loaded) return;
    if (camSyncTimerRef.current !== null) window.clearTimeout(camSyncTimerRef.current);
    camSyncTimerRef.current = window.setTimeout(() => {
      camSyncTimerRef.current = null;
      const latest = liveCameraRef.current;
      if (!latest || mvsLoadingRef.current) return;
      // Fire-and-forget: the response intentionally does NOT re-enter React state, otherwise the
      // scene would reload on every mouse-up.
      studioApi.updateCamera(latest as unknown as Record<string, any>, false, false).catch(() => {});
    }, 650);
  }, []);

  // Mount Mol* bare viewport once (FIXED P0-8: synchronous cleanup of ResizeObserver, WebSocket, rAF & MolstarCore!)
  useEffect(() => {
    let alive = true;
    let ro: ResizeObserver | null = null;
    let ws: WebSocket | null = null;
    const setup = async () => {
      try {
        if (!primaryHostRef.current) return;
        const core = new MolstarCore();
        await core.mount(primaryHostRef.current);
        if (!alive) {
          core.dispose();
          return;
        }
        primaryCoreRef.current = core;
        core.onCameraChanged(() => {
          refreshProjections();
          captureCamera();
        });
        core.onHoverAtom((atom) => {
          setHoveredAtom(atom);
          setHoveredResidue(atom ? { chain: atom.chain, authSeq: atom.auth_seq, icode: atom.icode } : null);
        });
        core.onContextEvent(
          () => setWebglLost(true),
          () => {
            setWebglLost(false);
            lastMvsKeyRef.current = '';
            const cur = latestStateRef.current;
            if (cur) setState({ ...cur });
          },
        );
        core.onPickAtom((atom) => {
          if (!measureModeRef.current) {
            setHoveredAtom(atom);
            // Clicking an atom in 3D highlights its residue and raises the weightless micro-action pill.
            core.highlightResidue(atom.chain, atom.auth_seq, atom.icode ?? '');
            setActiveResidue({
              chain: atom.chain,
              authSeq: atom.auth_seq,
              icode: atom.icode ?? '',
              resname: atom.resname,
              coord: atom.coord,
            });
            return;
          }
          const start = measureStartRef.current;
          if (!start) {
            measureStartRef.current = atom;
            setMeasureStart(atom);
            flash(STRINGS[langRef.current].measureStartHint(atom.label));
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
              flash(STRINGS[langRef.current].measureDone(start.label, atom.label, dist.toFixed(2)));
            })
            .catch((e) => flash(STRINGS[langRef.current].measureFailed(e.message)));
        });

        ro = new ResizeObserver((entries) => {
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
        ws = new WebSocket(`${proto}//${location.host}/ws?token=${encodeURIComponent(tok)}`);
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
      } catch (err: any) {
        if (alive) flash(STRINGS[langRef.current].initHint(String(err?.message ?? err)));
      }
    };
    setup();
    return () => {
      alive = false;
      ro?.disconnect();
      ws?.close();
      if (camSyncTimerRef.current !== null) window.clearTimeout(camSyncTimerRef.current);
      if (rafProjRef.current !== null) window.cancelAnimationFrame(rafProjRef.current);
      primaryCoreRef.current?.dispose();
      primaryCoreRef.current = null;
    };
  }, [refreshProjections, captureCamera, flash]);

  // Reload MVS ONLY when geometry/components change (ignores volatile metadata.timestamp!); latest-wins coalescing!
  useEffect(() => {
    if (!state?.loaded || !state.mvs_primary || !primaryCoreRef.current) return;
    latestAnchorsRef.current = state.anchors_3d ?? {};
    const curSha = state.inspect?.sha256 ?? '';
    const shaChanged = Boolean(curSha && curSha !== lastLoadedShaRef.current);
    if (shaChanged) {
      lastLoadedShaRef.current = curSha;
      setActiveResidue(null);
      initialAutoCameraRef.current = state.spec.camera ?? null;
      reframeRef.current = true;
      liveCameraRef.current = null;
      if (camSyncTimerRef.current !== null) {
        window.clearTimeout(camSyncTimerRef.current);
        camSyncTimerRef.current = null;
      }
    }
    const mvsKey = mvsGeometryKey(state.mvs_primary);
    const postKey = JSON.stringify(state.spec.postprocessing);
    if (!shaChanged && mvsKey === lastMvsKeyRef.current) {
      if (postKey !== lastPostKeyRef.current) {
        lastPostKeyRef.current = postKey;
        primaryCoreRef.current.applyVisualStyle(state.spec.postprocessing, false);
      }
      if (reframeRef.current && state.spec.camera) {
        reframeRef.current = false;
        primaryCoreRef.current.setCameraPose(state.spec.camera, 240);
        liveCameraRef.current = state.spec.camera;
      }
      refreshProjections();
      return;
    }
    lastMvsKeyRef.current = mvsKey;
    lastPostKeyRef.current = postKey;
    const shouldReframe = reframeRef.current || shaChanged;
    reframeRef.current = false;
    const cameraOverride = shouldReframe ? null : liveCameraRef.current;

    pendingMvsRef.current = {
      mvs: state.mvs_primary,
      post: state.spec.postprocessing,
      cameraOverride,
    };

    const drainQueue = async () => {
      if (mvsWorkerActiveRef.current) return;
      mvsWorkerActiveRef.current = true;
      try {
        while (pendingMvsRef.current) {
          const job = pendingMvsRef.current;
          pendingMvsRef.current = null;
          mvsLoadingRef.current = true;
          try {
            await primaryCoreRef.current?.loadMVS(job.mvs, job.post, false, job.cameraOverride);
            refreshProjections();
          } catch (err: any) {
            flash(STRINGS[langRef.current].renderHint(String(err?.message ?? err)));
          } finally {
            mvsLoadingRef.current = false;
            const pose = primaryCoreRef.current?.getCameraState();
            if (pose) liveCameraRef.current = pose;
          }
        }
      } finally {
        mvsWorkerActiveRef.current = false;
      }
    };
    void drainQueue();
  }, [state?.mvs_primary, state?.spec.postprocessing, state?.anchors_3d, state?.loaded, refreshProjections, flash]);

  // Keyboard shortcuts: Ctrl+Z / Ctrl+Y / Cmd+K / Esc / 1-8 templates / J-K triage flip
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      const tag = document.activeElement?.tagName;
      const inInput = tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || (document.activeElement as HTMLElement | null)?.isContentEditable;
      if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'z' && !e.shiftKey) {
        if (inInput) return;
        e.preventDefault();
        stepHistory('undo');
      } else if ((e.ctrlKey || e.metaKey) && (e.key.toLowerCase() === 'y' || (e.shiftKey && e.key.toLowerCase() === 'z'))) {
        if (inInput) return;
        e.preventDefault();
        stepHistory('redo');
      } else if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'k') {
        e.preventDefault();
        document.getElementById('figmol-nl-input')?.focus();
      } else if (e.key === 'Escape') {
        if (shortcutsOpen || historyOpen || scenesOpen) {
          setShortcutsOpen(false);
          setHistoryOpen(false);
          setScenesOpen(false);
        } else if (activeResidue) {
          setActiveResidue(null);
        } else if (measureModeRef.current) {
          setMeasureMode(false);
        } else {
          setDrawer(null);
        }
      } else if (!inInput && e.key === '?') {
        e.preventDefault();
        setHistoryOpen(false);
        setShortcutsOpen((v) => !v);
      } else if (!inInput && !e.ctrlKey && !e.metaKey && !e.altKey) {
        if (e.key >= '1' && e.key <= '8' && state?.templates) {
          const idx = Number(e.key) - 1;
          const tpl = state.templates[idx];
          if (tpl && state.loaded) {
            reframeRef.current = !keepCameraOnTemplate;
            studioApi.applyTemplate(tpl.id, keepCameraOnTemplate).then((s) => {
              setState(s);
              flash(`${tpl.id.split('_')[0]} · ${lang === 'zh' ? tpl.name_zh : tpl.name}`);
            }).catch(() => {});
          }
        } else if ((e.key.toLowerCase() === 'j' || e.key.toLowerCase() === 'k') && triageData?.candidates.length) {
          const list = visibleTriageRef.current !== null ? visibleTriageRef.current : triageData.candidates;
          if (!list.length) return;
          const key = e.key.toLowerCase();
          const curIdx = list.findIndex((c) => c.path === activeCandPathRef.current);
          const base = curIdx < 0 ? (key === 'j' ? -1 : 0) : curIdx;
          const nextIdx = key === 'j' ? (base + 1) % list.length : (base - 1 + list.length) % list.length;
          const cand = list[nextIdx];
          if (cand) {
            reframeRef.current = true;
            liveCameraRef.current = null;
            activeCandPathRef.current = cand.path;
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
  }, [
    stepHistory,
    state?.templates,
    state?.loaded,
    triageData,
    activeCandPath,
    keepCameraOnTemplate,
    lang,
    flash,
    shortcutsOpen,
    historyOpen,
    scenesOpen,
    activeResidue,
  ]);

  // Draggable split divider listeners (3D/2D split & Left Paper Companion split)
  useEffect(() => {
    const onMove = (e: PointerEvent) => {
      if (resizingPaperRef.current && mainStageRef.current) {
        const rect = mainStageRef.current.getBoundingClientRect();
        const pct = ((e.clientX - rect.left) / Math.max(1, rect.width)) * 100;
        setPaperSplitPct(Math.max(28, Math.min(60, pct)));
        return;
      }
      if (!resizingSplitRef.current || !splitStageRef.current) return;
      const rect = splitStageRef.current.getBoundingClientRect();
      const pct = ((e.clientX - rect.left) / Math.max(1, rect.width)) * 100;
      setSplitPct(Math.max(35, Math.min(75, pct)));
    };
    const onUp = () => {
      resizingSplitRef.current = false;
      resizingPaperRef.current = false;
    };
    window.addEventListener('pointermove', onMove);
    window.addEventListener('pointerup', onUp);
    return () => {
      window.removeEventListener('pointermove', onMove);
      window.removeEventListener('pointerup', onUp);
    };
  }, []);

  // Load curated classic paper digests when Paper Companion opens & cleanup PDF blob URL on unmount
  useEffect(() => {
    if (paperMode && curatedPapers.length === 0) {
      studioApi
        .listCuratedPapers()
        .then((r) => setCuratedPapers(r.papers))
        .catch(() => {});
    }
  }, [paperMode, curatedPapers.length]);

  useEffect(() => {
    return () => {
      if (pdfBlobUrlRef.current) URL.revokeObjectURL(pdfBlobUrlRef.current);
    };
  }, []);

  // Note: StudioStatePayload now carries cached, atomically synced `paper_analysis` from StudioEngine,
  // eliminating redundant uncancelled `/api/paper/reground` calls and async race conditions!

  const handleUploadPaperPdf = async (file: File) => {
    setPaperMode(true);
    setDrawer(null);
    setPaperBusy(true);
    if (pdfBlobUrlRef.current) URL.revokeObjectURL(pdfBlobUrlRef.current);
    const nextUrl = URL.createObjectURL(file);
    pdfBlobUrlRef.current = nextUrl;
    setPdfBlobUrl(nextUrl);
    setPaperDocSeq((s) => s + 1);
    try {
      const res = await studioApi.analyzePaperPdf(file);
      setPaperData(res);
      flash(
        lang === 'zh'
          ? `已解析《${file.name}》· 命中 ${res.summary.verified_contact} 个实证残基`
          : `Analyzed ${file.name} · ${res.summary.verified_contact} verified residues`,
      );
    } catch (e: any) {
      flash(e.message);
    } finally {
      setPaperBusy(false);
    }
  };

  const handleAnalyzePaperText = async (text: string, title: string) => {
    setPaperMode(true);
    setDrawer(null);
    setPaperBusy(true);
    if (pdfBlobUrlRef.current) {
      URL.revokeObjectURL(pdfBlobUrlRef.current);
      pdfBlobUrlRef.current = null;
      setPdfBlobUrl(null);
    }
    try {
      const res = await studioApi.analyzePaperText(text, title);
      setPaperData(res);
      setPaperDocSeq((s) => s + 1);
      flash(
        lang === 'zh'
          ? `已验真摘录 · ${confirmedSplit(res.summary, lang)}`
          : `Verified excerpt · ${confirmedSplit(res.summary, lang)}`,
      );
    } catch (e: any) {
      flash(e.message);
    } finally {
      setPaperBusy(false);
    }
  };

  const handleOpenCuratedPaper = async (paperId: string) => {
    setPaperMode(true);
    setDrawer(null);
    setPaperBusy(true);
    if (pdfBlobUrlRef.current) {
      URL.revokeObjectURL(pdfBlobUrlRef.current);
      pdfBlobUrlRef.current = null;
      setPdfBlobUrl(null);
    }
    reframeRef.current = true;
    liveCameraRef.current = null;
    try {
      const res = await studioApi.openCuratedPaper(paperId, true);
      if (res.state) setState(res.state);
      setPaperData(res.paper);
      setPaperDocSeq((s) => s + 1);
      flash(
        lang === 'zh'
          ? `已打开经典论文 PDB ${paperId} · ${confirmedSplit(res.paper.summary, lang)}`
          : `Loaded classic paper PDB ${paperId} · ${confirmedSplit(res.paper.summary, lang)}`,
      );
    } catch (e: any) {
      flash(e.message);
    } finally {
      setPaperBusy(false);
    }
  };

  const handleOpen = async (pathOrId: string, templateId?: string, mobilePath?: string) => {
    setBusy(true);
    reframeRef.current = true;
    liveCameraRef.current = null;
    try {
      const next = await studioApi.openStructure({
        path_or_id: pathOrId,
        template_id: templateId,
        mobile_path_or_id: mobilePath,
      });
      setState(next);
      setDrawer(null);
      flash(t.openedAs(next.inspect?.source_path.split(/[\\/]/).pop() ?? '', next.spec.template_id));
    } catch (e: any) {
      flash(t.openFailed(e.message));
    } finally {
      setBusy(false);
    }
  };

  const handleDrop = async (e: React.DragEvent) => {
    e.preventDefault();
    const f = e.dataTransfer.files?.[0];
    if (!f) return;
    if (f.name.toLowerCase().endsWith('.pdf') || f.type === 'application/pdf') {
      await handleUploadPaperPdf(f);
      return;
    }
    setBusy(true);
    reframeRef.current = true;
    liveCameraRef.current = null;
    try {
      const next = await studioApi.uploadFile(f);
      setState(next);
      flash(t.dropLoaded(f.name));
    } catch (err: any) {
      flash(t.importFailed(err.message));
    } finally {
      setBusy(false);
    }
  };

  const handleNlSubmit = async (e: React.FormEvent) => {
    e.preventDefault();
    const cmd = nlText.trim();
    if (!cmd) return;
    setBusy(true);
    try {
      const next = await studioApi.nlCommand(cmd);
      setState(next);
      setNlHistory((prev) => [cmd, ...prev.filter((x) => x !== cmd)].slice(0, 25));
      nlHistIdxRef.current = -1;
      flash(next.nl_explanation || t.nlApplied);
      setNlText('');
    } catch (err: any) {
      flash(t.nlFailed(err.message));
    } finally {
      setBusy(false);
    }
  };

  /** Resolve `Met769`-style display text for any residue from the loaded sequence metadata. */
  const residueDisplay = useCallback((chain: string, authSeq: number, icode = '', resname?: string) => {
    let name = resname;
    if (!name) {
      const ch = latestStateRef.current?.inspect?.chains.find((c) => c.auth_asym_id === chain);
      name = ch?.sequence_residues?.find((r) => r.auth_seq_id === authSeq && (r.icode ?? '').trim() === icode.trim())?.resname;
    }
    const pretty = name ? name.charAt(0) + name.slice(1).toLowerCase() : '';
    return `${chain}:${pretty}${authSeq}${icode.trim()}`;
  }, []);

  const runModAdvisor = useCallback(
    async (chain: string, authSeq: number) => {
      try {
        const res = await studioApi.queryModifications(chain, authSeq, modGoal);
        setModResult(res);
        setBoltzYaml(null);
      } catch {
        /* advisor is optional: never block focusing a residue */
      }
    },
    [modGoal],
  );

  const handleFocusResidue = useCallback(
    async (chain: string, authSeq: number, coord?: [number, number, number], icode = '') => {
      // Focus ANY residue directly in Mol* (interface or non-interface!) + highlight pulse, WITHOUT hijacking right drawer!
      primaryCoreRef.current?.focusResidue(chain, authSeq, icode, coord);
      setActiveResidue({ chain, authSeq, icode: icode ?? '', coord });
      if (drawerRef.current === 'science') {
        await runModAdvisor(chain, authSeq);
      }
    },
    [runModAdvisor],
  );

  /** Focus a whole CDR / loop range in 3D (antibody ergonomics from the 1D strip). */
  const handleFocusRange = useCallback(
    (chain: string, startAuthSeq: number, endAuthSeq: number, label: string) => {
      const ok = primaryCoreRef.current?.focusResidueRange(chain, startAuthSeq, endAuthSeq);
      setActiveResidue(null);
      flash(
        ok
          ? `${label} · ${chain}:${startAuthSeq}–${endAuthSeq}`
          : langRef.current === 'zh'
            ? `未在 3D 中找到 ${label} 区段`
            : `${label} range not found in 3D`,
      );
    },
    [flash],
  );

  /** PyMOL `show sticks, A/769/` — a 1-click named selection straight from the residue pill. */
  const handleResidueSticks = useCallback(
    async (chain: string, authSeq: number, icode = '', resname?: string) => {
      const st = latestStateRef.current;
      if (!st?.loaded) return;
      const token = `${chain}:${authSeq}${icode.trim()}`;
      const existing = ((st.spec.layers?.custom_selections ?? []) as any[]).filter(
        (sel) => !(sel.residues?.length === 1 && sel.residues[0] === token),
      );
      const label = residueDisplay(chain, authSeq, icode, resname);
      const next = [
        ...existing,
        {
          id: `res_${chain}_${authSeq}${icode.trim()}`.replace(/[^A-Za-z0-9_]/g, '_'),
          name: label,
          residues: [token],
          representation: 'ball_and_stick',
          color: '#7C3AED',
          opacity: 1.0,
          visible: true,
        },
      ];
      try {
        setState(await studioApi.applyPatch(`Sticks ${label}`, { layers: { custom_selections: next } }));
        flash(STRINGS[langRef.current].sticksAdded(label));
      } catch (e: any) {
        flash(e.message);
      }
    },
    [flash, residueDisplay],
  );

  /** Toggle the co-registered 3D label pill for the clicked residue. */
  const handleResidueLabel = useCallback(
    async (chain: string, authSeq: number, icode = '', resname?: string) => {
      const st = latestStateRef.current;
      if (!st?.loaded) return;
      const key = `res:${chain}:${authSeq}${icode.trim()}`;
      const prev = st.spec.annotations.label_overrides?.[key];
      const nextHidden = !(prev?.hidden ?? false);
      try {
        setState(await studioApi.updateLabelOverride(key, prev?.dx ?? 0, prev?.dy ?? 0, nextHidden));
        const label = residueDisplay(chain, authSeq, icode, resname);
        const tt = STRINGS[langRef.current];
        flash(nextHidden ? tt.labelHidden(label) : tt.labelShown(label));
      } catch (e: any) {
        flash(e.message);
      }
    },
    [flash, residueDisplay],
  );

  const handleHoverResidueSync = useCallback((res: { chain: string; authSeq: number; icode?: string } | null) => {
    setHoveredResidue(res);
    if (res) {
      primaryCoreRef.current?.highlightResidue(res.chain, res.authSeq, res.icode ?? '');
    } else {
      primaryCoreRef.current?.highlightResidue(null);
    }
  }, []);

  const handleSelectTriageCandidate = async (cand: TriageCandidate) => {
    setActiveCandPath(cand.path);
    setBusy(true);
    reframeRef.current = true;
    liveCameraRef.current = null;
    try {
      const next = await studioApi.openStructure({ path_or_id: cand.path });
      setState(next);
      flash(`#${cand.rank} ${cand.name} · ΔSASA ${cand.buried_area_a2} Å²`);
    } catch (e: any) {
      flash(t.openFailed(e.message));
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
      window.setTimeout(() => URL.revokeObjectURL(url), 10000);
      flash(lang === 'zh' ? '已导出单文件离线交互式 HTML（双击浏览器可转 3D + 看 2D）' : 'Exported standalone offline interactive HTML');
    } catch (e: any) {
      flash(t.htmlFailed(e.message));
    } finally {
      setBusy(false);
    }
  };

  const handleDownloadEscapeHatch = async (fmt: 'pml' | 'cxc') => {
    if (!state?.loaded) return;
    setBusy(true);
    try {
      const text = await studioApi.exportEscapeHatch(fmt);
      const blob = new Blob([text], { type: 'text/plain;charset=utf-8' });
      const url = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = `${state.inspect?.sha256.slice(0, 8) ?? 'figmol'}_scene.${fmt}`;
      a.click();
      window.setTimeout(() => URL.revokeObjectURL(url), 10000);
      flash(fmt === 'pml' ? (lang === 'zh' ? '已下载 PyMOL (.pml) 复现脚本' : 'Downloaded PyMOL (.pml) script') : lang === 'zh' ? '已下载 ChimeraX (.cxc) 复现脚本' : 'Downloaded ChimeraX (.cxc) script');
    } catch (e: any) {
      flash(t.scriptFailed(e.message));
    } finally {
      setBusy(false);
    }
  };

  const captureCompositeFigure = async (
    dpiTarget: number,
    backgroundOverride?: string | null,
  ): Promise<{ dataUrl: string; layer3dDataUrl: string; svg: string }> => {
    if (!state?.loaded || !primaryCoreRef.current) {
      throw new Error('No loaded structure');
    }
    const scale = dpiTarget / (state.spec.layout.dpi || 300);
    const totalW = Math.round((state.layout_pixels?.width ?? 1400) * scale);
    const totalH = Math.round((state.layout_pixels?.height ?? 800) * scale);
    const pBox = state.layout_pixels?.panels?.primary;
    const oBox = state.layout_pixels?.panels?.overview;
    const pW = pBox ? Math.round(pBox[2] * scale) : totalW;
    const pH = pBox ? Math.round(pBox[3] * scale) : totalH;
    const pX = pBox ? Math.round(pBox[0] * scale) : 0;
    const pY = pBox ? Math.round(pBox[1] * scale) : 0;

    // For Print-Ready White exports from Obsidian Dark mode, temporarily apply white background to Mol*
    // so cameraFog and Goodsell/silhouette ink outlines match white paper instead of baking dark navy fog!
    const needTempPost =
      Boolean(backgroundOverride) &&
      (backgroundOverride || '').toUpperCase() !== (state.spec.postprocessing.background || '#FFFFFF').toUpperCase();
    const capturePost = needTempPost
      ? { ...state.spec.postprocessing, background: backgroundOverride! }
      : state.spec.postprocessing;

    let b64 = '';
    let proj: Record<string, number[]> = {};
    let b64Ov: string | null = null;
    let projOv: Record<string, number[]> | undefined;
    let insetBoxPx: number[] | undefined;

    try {
      if (needTempPost) {
        primaryCoreRef.current.applyVisualStyle(capturePost, true);
        await new Promise<void>((r) => requestAnimationFrame(() => requestAnimationFrame(() => r())));
      }
      b64 = await primaryCoreRef.current.capturePNG(pW, pH, true);
      proj = primaryCoreRef.current.projectAnchorsForExport(state.anchors_3d ?? {}, pW, pH);

      if (oBox && state.mvs_overview && state.mvs_primary) {
        const oW = Math.round(oBox[2] * scale);
        const oH = Math.round(oBox[3] * scale);
        const savedPose = primaryCoreRef.current.getCameraState() ?? liveCameraRef.current;
        try {
          mvsLoadingRef.current = true;
          await primaryCoreRef.current.loadMVS(state.mvs_overview, capturePost, true, null);
          b64Ov = await primaryCoreRef.current.capturePNG(oW, oH, true);
          projOv = primaryCoreRef.current.projectAnchorsForExport(state.anchors_3d ?? {}, oW, oH);
          const corners = Object.entries(projOv)
            .filter(([k]) => k.startsWith('pocket_corner_'))
            .map(([, v]) => v);
          if (corners.length >= 2) {
            const xs = corners.map((c) => c[0]);
            const ys = corners.map((c) => c[1]);
            const x0 = Math.max(8, Math.min(...xs) - 10);
            const y0 = Math.max(8, Math.min(...ys) - 10);
            const x1 = Math.min(oW - 8, Math.max(...xs) + 10);
            const y1 = Math.min(oH - 8, Math.max(...ys) + 10);
            insetBoxPx = [x0, y0, Math.max(24, x1 - x0), Math.max(24, y1 - y0)];
          }
        } finally {
          await primaryCoreRef.current.loadMVS(state.mvs_primary, state.spec.postprocessing, false, savedPose).catch(() => {});
          mvsLoadingRef.current = false;
        }
      }
    } finally {
      if (needTempPost) {
        primaryCoreRef.current.applyVisualStyle(state.spec.postprocessing, false);
      }
    }

    const { svg } = await studioApi.computeOverlaySvg({
      projected_primary: proj,
      projected_overview: projOv,
      inset_box_px: insetBoxPx,
      dpi_override: dpiTarget,
      background_override: backgroundOverride ?? null,
    });

    const loadImg = (src: string) =>
      new Promise<HTMLImageElement>((resolve, reject) => {
        const img = new Image();
        img.onload = () => resolve(img);
        img.onerror = reject;
        img.src = src;
      });

    // Layer A: transparent 3D-only canvas (fed to Vector PDF exporter so text/2D stay 100% pure PDF vector!)
    const off3d = document.createElement('canvas');
    off3d.width = totalW;
    off3d.height = totalH;
    const ctx3d = off3d.getContext('2d');
    if (!ctx3d) throw new Error('2D canvas unavailable');
    if (b64Ov && oBox) {
      const imgOv = await loadImg(`data:image/png;base64,${b64Ov}`);
      ctx3d.drawImage(imgOv, Math.round(oBox[0] * scale), Math.round(oBox[1] * scale), Math.round(oBox[2] * scale), Math.round(oBox[3] * scale));
    }
    const img3d = await loadImg(`data:image/png;base64,${b64}`);
    ctx3d.drawImage(img3d, pX, pY, pW, pH);
    const layer3dDataUrl = off3d.toDataURL('image/png');

    // Composite A+B PNG
    const off = document.createElement('canvas');
    off.width = totalW;
    off.height = totalH;
    const ctx = off.getContext('2d');
    if (!ctx) throw new Error('2D canvas unavailable');
    ctx.fillStyle = backgroundOverride || state.spec.postprocessing.background || '#FFFFFF';
    ctx.fillRect(0, 0, totalW, totalH);
    ctx.drawImage(off3d, 0, 0);
    const svgBlob = new Blob([svg], { type: 'image/svg+xml;charset=utf-8' });
    const svgUrl = URL.createObjectURL(svgBlob);
    try {
      const imgSvg = await loadImg(svgUrl);
      ctx.drawImage(imgSvg, 0, 0, totalW, totalH);
    } finally {
      URL.revokeObjectURL(svgUrl);
    }
    return { dataUrl: off.toDataURL('image/png'), layer3dDataUrl, svg };
  };

  const handleDownloadPdf = async (includeSheet: boolean, transparentBg?: boolean, printWhite?: boolean) => {
    if (!state?.loaded || !primaryCoreRef.current) return;
    setBusy(true);
    try {
      const bgOver = printWhite ? '#FFFFFF' : null;
      const { layer3dDataUrl, svg } = await captureCompositeFigure(exportDpi, bgOver);
      const base = state.inspect?.sha256.slice(0, 8) ?? 'figmol';
      const tag = printWhite ? '_printwhite' : '';
      const stem = includeSheet ? `${base}_manuscript_sheet${tag}` : `${base}_vector_${exportDpi}dpi${tag}`;
      const pdfBlob = await studioApi.exportPdf({
        layer_3d_png_base64: layer3dDataUrl,
        svg,
        stem,
        include_sheet: includeSheet,
        transparent_bg: transparentBg,
        background_override: bgOver,
      });
      const url = URL.createObjectURL(pdfBlob);
      const a = document.createElement('a');
      a.href = url;
      a.download = `${stem}.pdf`;
      a.click();
      window.setTimeout(() => URL.revokeObjectURL(url), 10000);
      flash(
        includeSheet
          ? lang === 'zh'
            ? `已导出 A4 论文审稿单 PDF（${exportDpi} DPI${printWhite ? ' · 印刷白底' : ''} · 分页附表 S1 + 完整 Methods）`
            : `Exported A4 Manuscript Review Sheet PDF (${stem}.pdf · ${exportDpi} DPI${printWhite ? ' · Print White' : ''})`
          : lang === 'zh'
            ? `已导出期刊矢量叠加 PDF (${exportDpi} DPI${printWhite ? ' · 印刷白底' : ''} · Illustrator 分层可编辑)`
            : `Exported Publication Vector PDF (${stem}.pdf · ${exportDpi} DPI${printWhite ? ' · Print White' : ''})`,
      );
    } catch (e: any) {
      flash(t.exportFailed(e.message));
    } finally {
      setBusy(false);
    }
  };

  const handleDownload3DAndSvg = async (printWhite?: boolean) => {
    if (!state?.loaded || !primaryCoreRef.current) return;
    setBusy(true);
    try {
      const bgOver = printWhite ? '#FFFFFF' : null;
      const { dataUrl, svg } = await captureCompositeFigure(exportDpi, bgOver);
      const tag = printWhite ? '_printwhite' : '';
      const compA = document.createElement('a');
      compA.href = dataUrl;
      compA.download = `${state.inspect?.sha256.slice(0, 8) ?? 'figmol'}_composite_${exportDpi}dpi${tag}.png`;
      compA.click();

      const blob = new Blob([svg], { type: 'image/svg+xml;charset=utf-8' });
      const url = URL.createObjectURL(blob);
      const b = document.createElement('a');
      b.href = url;
      b.download = `${state.inspect?.sha256.slice(0, 8) ?? 'figmol'}_annotations${tag}.svg`;
      b.click();
      window.setTimeout(() => URL.revokeObjectURL(url), 10000);
      flash(
        lang === 'zh'
          ? `已导出完整 a+b 合成论文图 PNG + 同坐标矢量 SVG (${exportDpi} DPI${printWhite ? ' · 印刷白底' : ''})`
          : `Exported complete a+b composite PNG + editable SVG (${exportDpi} DPI${printWhite ? ' · Print White' : ''})`,
      );
    } catch (e: any) {
      flash(t.exportFailed(e.message));
    } finally {
      setBusy(false);
    }
  };

  const handleDownloadPptx = async (printWhite?: boolean) => {
    if (!state?.loaded || !primaryCoreRef.current) return;
    setBusy(true);
    try {
      const bgOver = printWhite ? '#FFFFFF' : null;
      const { dataUrl } = await captureCompositeFigure(220, bgOver);
      const tag = printWhite ? '_printwhite' : '';
      const stem = `${state.inspect?.sha256.slice(0, 8) ?? 'figmol'}_slides${tag}`;
      const pptxBlob = await studioApi.exportPptx(dataUrl, stem, bgOver);
      const url = URL.createObjectURL(pptxBlob);
      const a = document.createElement('a');
      a.href = url;
      a.download = `${stem}.pptx`;
      a.click();
      window.setTimeout(() => URL.revokeObjectURL(url), 10000);
      flash(
        lang === 'zh'
          ? `已导出可编辑 PowerPoint (${stem}.pptx${printWhite ? ' · 印刷白底' : ''})，含矢量附表 S1 与 Methods 演讲者备注`
          : `Exported editable PowerPoint (${stem}.pptx${printWhite ? ' · Print White' : ''}) with Table S1 & Methods notes`,
      );
    } catch (e: any) {
      flash(t.exportFailed(e.message));
    } finally {
      setBusy(false);
    }
  };

  const handleRecordTurntable = async (durationSec: number) => {
    if (!state?.loaded || !primaryCoreRef.current) return;
    setRecordingPct(1);
    try {
      const blob = await primaryCoreRef.current.recordTurntableVideo({
        durationSec,
        fps: 30,
        onProgress: (pct) => setRecordingPct(pct),
      });
      const url = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = `${state.inspect?.sha256.slice(0, 8) ?? 'figmol'}_360_turntable.webm`;
      a.click();
      window.setTimeout(() => URL.revokeObjectURL(url), 10000);
      flash(
        lang === 'zh'
          ? `已导出 ${durationSec} 秒 360° 丝滑旋转视频 (.webm)`
          : `Exported ${durationSec}s 360° turntable video (.webm)`,
      );
    } catch (e: any) {
      flash(t.exportFailed(e.message));
    } finally {
      window.setTimeout(() => setRecordingPct(null), 500);
    }
  };

  const handleSwitchAssembly = async (mode: 'asu' | 'bioassembly') => {
    if (!state?.loaded || busy) return;
    setBusy(true);
    reframeRef.current = true;
    liveCameraRef.current = null;
    try {
      const next = await studioApi.switchAssembly(mode);
      setState(next);
      flash(
        mode === 'bioassembly'
          ? lang === 'zh'
            ? `已展开生物组装 BioAssembly ${next.inspect?.bioassembly_id ?? '1'} (${next.inspect?.bioassembly_chain_count ?? ''} 链)`
            : `Expanded BioAssembly ${next.inspect?.bioassembly_id ?? '1'} (${next.inspect?.bioassembly_chain_count ?? ''} chains)`
          : lang === 'zh'
            ? '已切换回晶体不对称单元 (ASU)'
            : 'Switched back to Asymmetric Unit (ASU)',
      );
    } catch (e: any) {
      flash(t.openFailed(e.message));
    } finally {
      setBusy(false);
    }
  };

  // --- Viewport HUD actions -------------------------------------------------------------------

  /** One-click 2× HD PNG straight into the OS clipboard (lab meeting → PowerPoint / Keynote / Feishu). */
  const handleCopyHdPng = useCallback(async () => {
    const core = primaryCoreRef.current;
    if (!core || !latestStateRef.current?.loaded) return;
    const { w, h } = canvasDimsRef.current;
    const targetW = Math.max(640, Math.round(w * 2));
    const targetH = Math.max(480, Math.round(h * 2));
    let capturedB64 = '';
    try {
      capturedB64 = await core.capturePNG(targetW, targetH, false);
      const blob = await (await fetch(`data:image/png;base64,${capturedB64}`)).blob();
      if (typeof ClipboardItem !== 'undefined' && navigator.clipboard?.write) {
        await navigator.clipboard.write([new ClipboardItem({ 'image/png': blob })]);
        flash(lang === 'zh' ? `已复制 ${targetW}×${targetH} 高清图到剪贴板，可直接粘贴` : `Copied ${targetW}×${targetH} HD PNG to clipboard`);
        return;
      }
      throw new Error('clipboard-unavailable');
    } catch {
      // Reuse already-captured PNG instead of rendering twice!
      try {
        const b64 = capturedB64 || (await core.capturePNG(targetW, targetH, false));
        const a = document.createElement('a');
        a.href = `data:image/png;base64,${b64}`;
        a.download = `${latestStateRef.current?.inspect?.sha256.slice(0, 8) ?? 'figmol'}_view_2x.png`;
        a.click();
        flash(lang === 'zh' ? '浏览器不支持剪贴板写图，已改为直接下载高清 PNG' : 'Clipboard image write unsupported — downloaded HD PNG instead');
      } catch (e: any) {
        flash(STRINGS[langRef.current].copyFailed(String(e?.message ?? e)));
      }
    }
  }, [flash, lang]);

  /** Re-center tightly onto the binding pocket without losing the current viewing direction. */
  const handlePocketFocus = useCallback(() => {
    const core = primaryCoreRef.current;
    const st = latestStateRef.current;
    if (!core || !st?.loaded) return;
    const anchors = st.anchors_3d ?? {};
    const pocket = anchors.partner_centroid;
    if (!pocket) {
      flash(lang === 'zh' ? '未检测到配体 / 多肽口袋中心' : 'No partner pocket centroid detected');
      return;
    }
    core.focusPoint(pocket, 9.5);
    flash(lang === 'zh' ? '已聚焦结合口袋 (F)' : 'Focused binding pocket (F)');
  }, [flash, lang]);

  const handleResetView = useCallback(() => {
    const core = primaryCoreRef.current;
    const st = latestStateRef.current;
    reframeRef.current = false;
    const targetCam = initialAutoCameraRef.current ?? st?.spec?.camera ?? null;
    if (targetCam && core) {
      core.setCameraPose(targetCam, 280);
      liveCameraRef.current = targetCam;
      studioApi.updateCamera(targetCam as unknown as Record<string, any>, false, false).catch(() => {});
    } else {
      liveCameraRef.current = null;
      core?.resetView();
    }
    flash(lang === 'zh' ? '已重置为自动取景视角 (R)' : 'Reset to auto-framed view (R)');
  }, [flash, lang]);

  const handleToggleOrtho = useCallback(() => {
    const st = latestStateRef.current;
    if (!st?.loaded) return;
    const next = (st.spec.postprocessing.camera_mode ?? 'perspective') === 'orthographic' ? 'perspective' : 'orthographic';
    studioApi
      .applyPatch(`Camera ${next}`, { postprocessing: { camera_mode: next } })
      .then((s) => {
        setState(s);
        flash(next === 'orthographic' ? (lang === 'zh' ? '已切换为正交投影' : 'Orthographic projection') : lang === 'zh' ? '已切换为透视投影' : 'Perspective projection');
      })
      .catch((e) => flash(e.message));
  }, [flash, lang]);

  const savedScenes: SavedScene[] = (state?.spec.saved_scenes ?? []) as SavedScene[];
  const historyItems: HistoryItem[] = (state?.history.items ?? []) as HistoryItem[];
  const activeHistoryItem = historyItems.find((h) => h.active) ?? null;
  const redoHistoryItem = activeHistoryItem
    ? (historyItems.find((h) => h.index === activeHistoryItem.index + 1) ?? null)
    : null;

  const handleSaveScene = useCallback(async () => {
    const core = primaryCoreRef.current;
    const st = latestStateRef.current;
    if (!core || !st?.loaded) return;
    const pose = core.getCameraState() ?? st.spec.camera;
    if (!pose) return;
    const existing = (st.spec.saved_scenes ?? []) as SavedScene[];
    const name = sceneNameDraft.trim() || `${lang === 'zh' ? '场景' : 'Scene'} ${existing.length + 1}`;
    // Capture a lightweight PyMOL-3-style visual thumbnail (128x76) for instant visual recognition!
    let thumbnail = '';
    try {
      const b64 = await core.capturePNG(128, 76, false);
      if (b64 && b64.length < 40000) thumbnail = `data:image/png;base64,${b64}`;
    } catch {
      /* optional thumbnail */
    }
    const scene: SavedScene = { id: `sc_${Date.now().toString(36)}`, name, camera: pose, note: '', thumbnail };
    studioApi
      .applyPatch(`Save scene ${name}`, { saved_scenes: [...existing, scene] })
      .then((s) => {
        setState(s);
        setSceneNameDraft('');
        flash(lang === 'zh' ? `已保存机位「${name}」(含缩略图，随 YAML 持久保存)` : `Saved scene "${name}"`);
      })
      .catch((e) => flash(e.message));
  }, [flash, lang, sceneNameDraft]);

  const handleApplyScene = useCallback(
    (scene: SavedScene) => {
      const core = primaryCoreRef.current;
      if (!core) return;
      core.setCameraPose(scene.camera, 420);
      liveCameraRef.current = scene.camera;
      reframeRef.current = false;
      studioApi.updateCamera(scene.camera as unknown as Record<string, any>, false, false).catch(() => {});
      flash(lang === 'zh' ? `已跳转到机位「${scene.name}」` : `Jumped to "${scene.name}"`);
    },
    [flash, lang],
  );

  const handleDeleteScene = useCallback(
    (id: string) => {
      const st = latestStateRef.current;
      if (!st?.loaded) return;
      const next = ((st.spec.saved_scenes ?? []) as SavedScene[]).filter((s) => s.id !== id);
      studioApi.applyPatch('Delete scene', { saved_scenes: next }).then(setState).catch(() => {});
    },
    [],
  );

  /** Re-shoot an existing bookmark (camera + thumbnail) from the live viewpoint. */
  const handleUpdateScene = useCallback(
    async (scene: SavedScene) => {
      const core = primaryCoreRef.current;
      const st = latestStateRef.current;
      if (!core || !st?.loaded) return;
      const pose = core.getCameraState() ?? st.spec.camera;
      if (!pose) return;
      let thumbnail = scene.thumbnail ?? '';
      try {
        const b64 = await core.capturePNG(128, 76, false);
        if (b64 && b64.length < 40000) thumbnail = `data:image/png;base64,${b64}`;
      } catch {
        /* optional thumbnail */
      }
      const next = ((st.spec.saved_scenes ?? []) as SavedScene[]).map((sc) =>
        sc.id === scene.id ? { ...sc, camera: pose, thumbnail } : sc,
      );
      try {
        setState(await studioApi.applyPatch(`Update scene ${scene.name}`, { saved_scenes: next }));
        flash(STRINGS[langRef.current].sceneUpdated(scene.name));
      } catch (e: any) {
        flash(e.message);
      }
    },
    [flash],
  );

  const handleRenameScene = useCallback(
    async (id: string, name: string) => {
      const st = latestStateRef.current;
      const clean = name.trim();
      setSceneRenameId(null);
      if (!st?.loaded || !clean) return;
      const next = ((st.spec.saved_scenes ?? []) as SavedScene[]).map((sc) => (sc.id === id ? { ...sc, name: clean } : sc));
      try {
        setState(await studioApi.applyPatch(`Rename scene ${clean}`, { saved_scenes: next }));
      } catch (e: any) {
        flash(e.message);
      }
    },
    [flash],
  );

  /** ChimeraX-style history jump: replay undo/redo until the chosen step is active again. */
  const handleHistoryJump = useCallback(
    async (targetIndex: number) => {
      const cur = latestStateRef.current?.history?.cursor;
      if (cur === undefined || cur === targetIndex) return;
      const steps = Math.abs(targetIndex - cur);
      const goBack = targetIndex < cur;
      let next: StudioStatePayload | null = null;
      try {
        for (let i = 0; i < steps; i++) {
          next = goBack ? await studioApi.undo() : await studioApi.redo();
        }
        if (next) setState(next);
      } catch (e: any) {
        flash(e.message);
      }
    },
    [flash],
  );

  const handleSuperposeCandidate = useCallback(
    async (cand: TriageCandidate) => {
      setBusy(true);
      reframeRef.current = true;
      liveCameraRef.current = null;
      try {
        const next = await studioApi.superposeStructure(cand.path);
        setState(next);
        flash(STRINGS[langRef.current].alignOk(String(next.superposition?.ca_rmsd ?? '?')));
      } catch (e: any) {
        flash(STRINGS[langRef.current].alignFailed(e.message));
      } finally {
        setBusy(false);
      }
    },
    [flash],
  );

  /** Supplementary Table S1 of every detected contact — Markdown to clipboard or CSV download. */
  const contactsDisabled = !state?.loaded || busy || !!pendingPair;
  const contactsRequest = useRef<AbortController | null>(null);
  // Discard an in-flight table if the structure, selected pair or history step changes.
  useEffect(() => () => contactsRequest.current?.abort(), [revision, pendingPair, state?.history.cursor]);

  const handleContactsTable = async (fmt: 'markdown' | 'csv') => {
    if (contactsDisabled) return;
    const request = new AbortController();
    contactsRequest.current = request;
    setBusy(true);
    try {
      const text = await studioApi.exportContactsTable(fmt, request.signal);
      if (request.signal.aborted) return;
      if (fmt === 'markdown') {
        await navigator.clipboard.writeText(text);
        flash(lang === 'zh' ? '已复制 Markdown 互作表（可直接粘贴进 Notion / 飞书 / 论文附表）' : 'Copied Markdown contacts table');
      } else {
        const blob = new Blob([`\ufeff${text}`], { type: 'text/csv;charset=utf-8' });
        const url = URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = `${state.inspect?.sha256.slice(0, 8) ?? 'figmol'}_contacts_tableS1.csv`;
        a.click();
        window.setTimeout(() => URL.revokeObjectURL(url), 10000);
        flash(lang === 'zh' ? '已下载 Supplementary Table S1 (CSV，Excel 直接打开)' : 'Downloaded Supplementary Table S1 (CSV)');
      }
    } catch (e: any) {
      if (!request.signal.aborted) flash(t.exportFailed(e.message));
    } finally {
      contactsRequest.current = null;
      setBusy(false);
    }
  };

  const copyText = (key: string, text: string) => {
    navigator.clipboard
      .writeText(text)
      .then(() => {
        setCopiedKey(key);
        window.setTimeout(() => setCopiedKey(null), 1800);
      })
      .catch(() => flash(t.clipboardBlocked));
  };

  // Viewport ergonomics shortcuts (declared after the handlers so the deps are initialized):
  // R = reset view, F = focus pocket, M = toggle measure mode, Ctrl/Cmd+Shift+C = copy HD PNG.
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      const el = document.activeElement;
      const inInput =
        el?.tagName === 'INPUT' ||
        el?.tagName === 'TEXTAREA' ||
        el?.tagName === 'SELECT' ||
        (el as HTMLElement | null)?.isContentEditable;
      if (inInput) return;
      if ((e.ctrlKey || e.metaKey) && e.shiftKey && e.key.toLowerCase() === 'c') {
        e.preventDefault();
        handleCopyHdPng();
        return;
      }
      if (e.ctrlKey || e.metaKey || e.altKey) return;
      const k = e.key.toLowerCase();
      if (k === 'r') {
        e.preventDefault();
        handleResetView();
      } else if (k === 'f') {
        e.preventDefault();
        handlePocketFocus();
      } else if (k === 'm') {
        e.preventDefault();
        setMeasureMode((v) => {
          flash(!v ? (lang === 'zh' ? '测距模式开启：依次点击两个原子' : 'Measure mode on: click two atoms') : lang === 'zh' ? '测距模式已关闭' : 'Measure mode off');
          return !v;
        });
      }
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [handleCopyHdPng, handleResetView, handlePocketFocus, flash, lang]);

  const isDarkCanvas = state?.loaded ? isDarkHex(state.spec.postprocessing.background) : welcomeDark;
  // The report resolves explicit chain lists and defaults. A blank PDB chain ('') is distinct from no chain.
  const receptorChain = state?.interactions?.receptor_chain ?? null;
  const partnerChain = state?.interactions?.partner_chain ?? null;
  const chainLabel = (id: string) => (id === '' ? (lang === 'zh' ? '（空白）' : '(blank)') : id);

  const handleToggleStudioTheme = () => {
    if (state?.loaded) {
      const nextBg = isDarkCanvas ? '#FFFFFF' : '#0F172A';
      studioApi
        .applyPatch(isDarkCanvas ? 'Light Porcelain Studio' : 'Dark Obsidian Studio', {
          postprocessing: { background: nextBg },
        })
        .then(setState)
        .catch(() => {});
    } else {
      setWelcomeDark((v) => !v);
    }
  };

  const hasSplit2DLayout =
    Boolean(state?.loaded) &&
    ['split_3d_2d', 'split_3d_pae', 'cyclic_detail'].includes(state?.spec.layout.mode ?? '');
  const showSplit2D = hasSplit2DLayout && !paperMode;
  const paperHighlightedIn3d = Boolean(
    (state?.spec.layers.custom_selections ?? []).some((s: any) => s.id === 'paper_companion_hl'),
  );

  return (
    <div
      data-theme={isDarkCanvas ? 'dark' : 'light'}
      className="h-screen w-screen overflow-hidden bg-[var(--fm-bg-app)] text-[var(--fm-ink-primary)] flex flex-col transition-colors duration-200"
      onDragOver={(e) => e.preventDefault()}
      onDrop={handleDrop}
    >
      {/* Precision Editorial Top Bar (Archival Porcelain / Luminous Obsidian · zero collision at 1280px–1920px) */}
      <header className="h-12 shrink-0 bg-[var(--fm-bg-chrome)] border-b border-[var(--fm-border-hairline)] px-3 flex items-center justify-between gap-2 z-30 select-none transition-colors duration-200">
        <div className="flex items-center gap-0.5 min-w-0">
          {/* Geometric Molecular-Hex F Monogram */}
          <div className="flex items-center gap-2 pr-2.5 mr-1 border-r border-[var(--fm-border-hairline)] shrink-0">
            <svg viewBox="0 0 28 28" className="w-6 h-6 shrink-0" aria-hidden="true">
              <rect width="28" height="28" rx="7" fill={isDarkCanvas ? '#182338' : '#141518'} />
              <polygon
                points="14,3.8 22.8,8.9 22.8,19.1 14,24.2 5.2,19.1 5.2,8.9"
                fill="none"
                stroke="#38BDF8"
                strokeWidth="1.25"
                strokeOpacity="0.65"
              />
              <circle cx="22.8" cy="8.9" r="1.9" fill="#38BDF8" />
              <text x="14" y="18.6" textAnchor="middle" fontFamily="Inter,Arial,sans-serif" fontSize="13.5" fontWeight="800" fill="#FFFFFF">
                F
              </text>
            </svg>
            <span className="font-semibold text-[13.5px] tracking-[-0.025em] text-[var(--fm-ink-primary)]">FigMOL</span>
          </div>

          {(
            [
              ['import', 'btn-import', Upload, lang === 'zh' ? '导入' : 'Open', null],
              ['style', 'btn-style', SlidersHorizontal, lang === 'zh' ? '外观' : 'Style', null],
              [
                'templates',
                'btn-templates',
                LayoutGrid,
                lang === 'zh' ? '母版' : 'Templates',
                state?.loaded ? state.spec.template_id.split('_')[0] : null,
              ],
              ['science', 'btn-science', FlaskConical, lang === 'zh' ? '互作' : 'Science', null],
              ['triage', 'btn-triage', FolderSearch, lang === 'zh' ? '选片' : 'Triage', null],
              ['studio', 'btn-studio-tools', ShieldCheck, lang === 'zh' ? '工具' : 'Studio', null],
            ] as Array<[ActiveDrawer, string, any, string, string | null]>
          ).map(([key, tid, Icon, lbl, badge]) => {
            const active = drawer === key;
            return (
              <button
                key={tid}
                data-testid={tid}
                onClick={() => {
                  const next = active ? null : key;
                  setDrawer(next);
                }}
                className={`px-2 py-1.5 rounded-lg text-[12px] flex items-center gap-1 transition cursor-pointer shrink-0 ${
                  active
                    ? 'bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] ring-1 ring-inset ring-[var(--fm-accent)]/25 font-semibold'
                    : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] font-medium'
                }`}
              >
                <Icon className="w-3.5 h-3.5" />
                <span>{lbl}</span>
                {badge && (
                  <span
                    className={`px-1 py-0.25 rounded text-[9.5px] fm-mono fm-num font-bold ${
                      active
                        ? 'bg-[var(--fm-accent)] text-white'
                        : 'bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)] border border-[var(--fm-border-hairline)]'
                    }`}
                  >
                    {badge}
                  </span>
                )}
              </button>
            );
          })}

          {/* Paper PDF Companion Atelier Toggle */}
          <button
            data-testid="btn-paper-companion"
            onClick={() => {
              const next = !paperMode;
              setPaperMode(next);
              if (next) setDrawer(null);
            }}
            className={`px-2 py-1.5 rounded-lg text-[12px] flex items-center gap-1 transition cursor-pointer shrink-0 ${
              paperMode
                ? 'bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] ring-1 ring-inset ring-[var(--fm-accent)]/25 font-semibold'
                : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] font-medium'
            }`}
          >
            <BookOpen className="w-3.5 h-3.5" />
            <span>{lang === 'zh' ? '论文伴读' : 'Paper'}</span>
            {paperData && <span className="w-1.5 h-1.5 rounded-full bg-[var(--fm-ok-ink)] shrink-0" />}
          </button>
        </div>

        {/* Right status chips, grouped utility capsule & sole Cobalt Primary Export CTA */}
        <div className="flex items-center gap-1.5 min-w-0 shrink-0">
          {busy && <Loader2 className="w-3.5 h-3.5 text-[var(--fm-accent-ink)] animate-spin" />}
          {state?.loaded && state.inspect && (
            <div className="flex items-center gap-1.5 pr-2 mr-0.5 border-r border-[var(--fm-border-hairline)] text-xs">
              <span className="hidden xl:inline fm-mono text-[11.5px] font-medium text-[var(--fm-ink-primary)] max-w-[96px] truncate">
                {state.inspect.source_path.split(/[\\/]/).pop()}
              </span>
              <span
                className={`hidden 2xl:inline-flex px-1.5 py-0.5 rounded-md text-[10px] font-semibold ${
                  state.inspect.source_kind === 'predicted'
                    ? 'bg-[var(--fm-warn-bg)] text-[var(--fm-warn-ink)] border border-[var(--fm-warn-border)]'
                    : 'bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)]'
                }`}
              >
                {state.inspect.source_kind === 'predicted' ? (lang === 'zh' ? 'AI 预测' : 'AI') : lang === 'zh' ? '实验' : 'Exp'}
              </span>
              {typeof state.interactions?.buried_area_a2 === 'number' && state.interactions.buried_area_a2 > 0 && (
                <span className="hidden 2xl:inline-flex px-1.5 py-0.5 rounded-md text-[10px] fm-mono fm-num font-semibold bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)] border border-[var(--fm-border-hairline)]">
                  ΔSASA {state.interactions.buried_area_a2.toFixed(0)} Å²
                </span>
              )}
              {(state.interactions?.steric_clashes?.length ?? 0) > 0 && (
                <span className="hidden xl:inline-flex px-1.5 py-0.5 rounded-md text-[10px] fm-num font-semibold bg-[var(--fm-danger-bg)] text-[var(--fm-danger-ink)] border border-[var(--fm-danger-border)]">
                  ⚠ {state.interactions!.steric_clashes!.length}
                </span>
              )}
              {state.inspect.has_bioassembly && (
                <button
                  data-testid="btn-assembly-toggle"
                  disabled={busy}
                  onClick={() =>
                    void handleSwitchAssembly(
                      state.inspect?.active_assembly_mode === 'bioassembly' ? 'asu' : 'bioassembly',
                    )
                  }
                  title={
                    lang === 'zh'
                      ? '切换晶体不对称单元 (ASU) 与生物组装 (BioAssembly 1)'
                      : 'Toggle Asymmetric Unit (ASU) vs Biological Assembly 1'
                  }
                  className={`inline-flex items-center gap-1 px-2 py-0.5 rounded-md text-[10px] fm-num font-semibold border cursor-pointer transition shrink-0 ${
                    state.inspect.active_assembly_mode === 'bioassembly'
                      ? 'bg-[var(--fm-special-bg)] text-[var(--fm-special-ink)] border-[var(--fm-special-border)] ring-1 ring-[var(--fm-special-ink)]/25'
                      : 'bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)] border-[var(--fm-border-hairline)] hover:border-[var(--fm-special-border)] hover:text-[var(--fm-special-ink)]'
                  }`}
                >
                  <Layers className="w-3 h-3" />
                  {state.inspect.active_assembly_mode === 'bioassembly'
                    ? `BioAsm (${state.inspect.bioassembly_chain_count})`
                    : `ASU→Bio (${state.inspect.bioassembly_chain_count})`}
                </button>
              )}
            </div>
          )}

          {/* Theme + Language Pair */}
          <button
            data-testid="btn-theme-toggle"
            title={isDarkCanvas ? (lang === 'zh' ? '切换瓷白浅色模式' : 'Switch to Archival Porcelain Light') : lang === 'zh' ? '切换曜石暗夜模式' : 'Switch to Luminous Obsidian Dark'}
            onClick={handleToggleStudioTheme}
            className="p-1.5 rounded-lg text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] cursor-pointer transition"
          >
            {isDarkCanvas ? <Sun className="w-3.5 h-3.5" /> : <Moon className="w-3.5 h-3.5" />}
          </button>
          <button
            title="Switch Chinese / English UI"
            onClick={() => setLang((l) => (l === 'zh' ? 'en' : 'zh'))}
            className="px-1.5 py-1 rounded-lg text-[11px] font-semibold text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] flex items-center gap-1 cursor-pointer transition"
          >
            <Globe className="w-3.5 h-3.5" />
            {lang === 'zh' ? 'EN' : '中文'}
          </button>

          {/* Grouped Utility Hairline Capsule: Undo / Redo / History / Shortcuts / Reset */}
          <div className="inline-flex items-center p-0.5 rounded-lg bg-[var(--fm-bg-subtle)]/80 border border-[var(--fm-border-hairline)]">
            <button
              title={t.undoTip(activeHistoryItem?.reason ?? null)}
              data-testid="btn-undo"
              disabled={!state?.history.can_undo}
              onClick={() => stepHistory('undo')}
              className="p-1 rounded-md text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-surface)] disabled:opacity-30 cursor-pointer transition"
            >
              <Undo2 className="w-3.5 h-3.5" />
            </button>
            <button
              title={t.redoTip(redoHistoryItem?.reason ?? null)}
              data-testid="btn-redo"
              disabled={!state?.history.can_redo}
              onClick={() => stepHistory('redo')}
              className="p-1 rounded-md text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-surface)] disabled:opacity-30 cursor-pointer transition"
            >
              <Redo2 className="w-3.5 h-3.5" />
            </button>
            <div className="relative">
              <button
                data-testid="btn-history"
                title={t.historyTitle}
                disabled={!state?.loaded || !!pendingPair}
                onClick={() => {
                  setHistoryOpen((v) => !v);
                  setShortcutsOpen(false);
                }}
                className={`p-1 rounded-md cursor-pointer disabled:opacity-30 transition-colors ${
                  historyOpen
                    ? 'bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)]'
                    : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-surface)]'
                }`}
              >
                <History className="w-3.5 h-3.5" />
              </button>
              {historyOpen && (
                <>
                  <div className="fixed inset-0 z-40" onClick={() => setHistoryOpen(false)} />
                  <div
                    data-testid="history-popover"
                    className="fm-popover absolute right-0 top-[calc(100%+8px)] z-50 w-[286px] max-h-[62vh] overflow-y-auto rounded-xl p-1.5 figmol-fade-in"
                  >
                    <div className="fm-eyebrow px-2 py-1">{t.historyTitle}</div>
                    {historyItems.length === 0 ? (
                      <p className="px-2 py-3 text-[11px] text-[var(--fm-ink-muted)]">{t.historyEmpty}</p>
                    ) : (
                      [...historyItems].reverse().map((h) => (
                        <button
                          key={h.index}
                          onClick={() => {
                            setHistoryOpen(false);
                            void handleHistoryJump(h.index);
                          }}
                          title={t.historyJump}
                          className={`w-full flex items-center gap-2 px-2 py-1.5 rounded-lg text-left text-[11.5px] cursor-pointer transition ${
                            h.active
                              ? 'bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] font-semibold'
                              : 'text-[var(--fm-ink-secondary)] hover:bg-[var(--fm-bg-hover)] hover:text-[var(--fm-ink-primary)]'
                          }`}
                        >
                          <span
                            className={`w-1.5 h-1.5 rounded-full shrink-0 ${h.active ? 'bg-[var(--fm-accent)]' : 'bg-[var(--fm-border-strong)]'}`}
                          />
                          <span className="truncate flex-1">{h.reason}</span>
                          <span className="text-[9.5px] text-[var(--fm-ink-muted)] shrink-0 fm-mono fm-num">
                            {h.timestamp.slice(11, 16)}
                          </span>
                        </button>
                      ))
                    )}
                  </div>
                </>
              )}
            </div>
            <div className="relative">
              <button
                data-testid="btn-shortcuts"
                title={`${t.shortcutsTitle} (?)`}
                onClick={() => {
                  setShortcutsOpen((v) => !v);
                  setHistoryOpen(false);
                }}
                className={`p-1 rounded-md cursor-pointer transition-colors ${
                  shortcutsOpen
                    ? 'bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)]'
                    : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-surface)]'
                }`}
              >
                <Keyboard className="w-3.5 h-3.5" />
              </button>
              {shortcutsOpen && (
                <>
                  <div className="fixed inset-0 z-40" onClick={() => setShortcutsOpen(false)} />
                  <div
                    data-testid="shortcuts-popover"
                    className="fm-popover absolute right-0 top-[calc(100%+8px)] z-50 w-[328px] rounded-xl p-3 figmol-fade-in"
                  >
                    <div className="flex items-center justify-between mb-2">
                      <span className="text-xs font-semibold text-[var(--fm-ink-primary)]">{t.shortcutsTitle}</span>
                      <button
                        onClick={() => setShortcutsOpen(false)}
                        className="p-0.5 rounded text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)] cursor-pointer"
                      >
                        <X className="w-3.5 h-3.5" />
                      </button>
                    </div>
                    {[
                      {
                        title: t.mouseTitle,
                        rows: [
                          [lang === 'zh' ? '左键拖拽' : 'Left drag', lang === 'zh' ? '旋转视角' : 'Orbit'],
                          [lang === 'zh' ? '右键 / 中键拖拽' : 'Right / middle drag', lang === 'zh' ? '平移' : 'Pan'],
                          [lang === 'zh' ? '滚轮' : 'Scroll', lang === 'zh' ? '缩放（2D 图同样支持）' : 'Zoom (2D map too)'],
                          [lang === 'zh' ? '单击原子' : 'Click atom', lang === 'zh' ? '选中残基 + 快捷操作条' : 'Select residue + action pill'],
                        ],
                      },
                      {
                        title: t.keyboardTitle,
                        rows: [
                          ['F', lang === 'zh' ? '聚焦结合口袋' : 'Focus binding pocket'],
                          ['R', lang === 'zh' ? '重置为自动取景' : 'Reset auto-framed view'],
                          ['M', lang === 'zh' ? '两点测距模式' : 'Two-point measure mode'],
                          ['1 – 8', lang === 'zh' ? '切换 T1–T8 论文母版' : 'Switch T1–T8 templates'],
                          ['J / K', lang === 'zh' ? '批量分诊上一个 / 下一个' : 'Prev / next triage pose'],
                          [SHORTCUT_KEY, lang === 'zh' ? '聚焦口语指令栏' : 'Focus the prompt bar'],
                          [IS_MAC ? '⌘⇧C' : 'Ctrl+Shift+C', lang === 'zh' ? '复制 2× 高清图' : 'Copy 2× HD PNG'],
                          [IS_MAC ? '⌘Z / ⌘⇧Z' : 'Ctrl+Z / Ctrl+Y', lang === 'zh' ? '撤销 / 重做' : 'Undo / redo'],
                          ['?', lang === 'zh' ? '打开本速查表' : 'Open this cheat-sheet'],
                          ['Esc', lang === 'zh' ? '退出测距 / 关闭面板' : 'Exit measure / close panels'],
                        ],
                      },
                    ].map((grp) => (
                      <div key={grp.title} className="mb-2.5 last:mb-0">
                        <div className="fm-eyebrow mb-1">{grp.title}</div>
                        <div className="space-y-1">
                          {grp.rows.map(([k, v]) => (
                            <div key={k} className="flex items-center gap-2 text-[11.5px]">
                              <kbd className="shrink-0 min-w-[54px] text-center px-1.5 py-0.5 rounded-md bg-[var(--fm-bg-subtle)] border border-[var(--fm-border-hairline)] fm-mono text-[10px] font-semibold text-[var(--fm-ink-primary)]">
                                {k}
                              </kbd>
                              <span className="text-[var(--fm-ink-secondary)] truncate">{v}</span>
                            </div>
                          ))}
                        </div>
                      </div>
                    ))}
                  </div>
                </>
              )}
            </div>
            <button
              title={lang === 'zh' ? '重置为自动取景视角 (R)' : 'Reset to auto-framed view (R)'}
              onClick={handleResetView}
              className="p-1 rounded-md text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-surface)] cursor-pointer transition-colors"
            >
              <RotateCcw className="w-3.5 h-3.5" />
            </button>
          </div>

          <button
            data-testid="btn-copy-hd"
            disabled={!state?.loaded}
            title={lang === 'zh' ? '复制当前 3D 视角 2× 高清图到剪贴板 (Ctrl+Shift+C)' : 'Copy 2× HD view to clipboard (Ctrl+Shift+C)'}
            onClick={handleCopyHdPng}
            className="px-2 py-1.5 rounded-lg text-xs font-medium text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)] hover:bg-[var(--fm-bg-hover)] disabled:opacity-30 flex items-center gap-1 cursor-pointer transition-colors"
          >
            <Camera className="w-3.5 h-3.5" />
            <span className="hidden xl:inline">{lang === 'zh' ? '高清图' : 'Copy'}</span>
          </button>

          <button
            data-testid="btn-export"
            onClick={() => {
              const next = drawer === 'export' ? null : 'export';
              setDrawer(next);
            }}
            className="px-3 py-1.5 rounded-lg text-xs font-semibold flex items-center gap-1.5 transition cursor-pointer bg-[var(--fm-accent)] hover:bg-[var(--fm-accent-hover)] text-white shadow-[var(--fm-shadow-xs)]"
          >
            <Download className="w-3.5 h-3.5" />
            {lang === 'zh' ? '导出' : 'Export'}
          </button>
        </div>
      </header>

      {/* Main Docked Stage: [Optional Paper PDF Companion | 3D & 2D Stage + 1D Ruler | Contextual Right Drawer] */}
      <main ref={mainStageRef} className="flex-1 min-h-0 w-full flex overflow-hidden">
        {paperMode && (
          <>
            <div className="h-full min-w-0 shrink-0" style={{ width: `${paperSplitPct}%` }}>
              <Suspense fallback={<div className="p-4 text-xs text-[var(--fm-ink-muted)]">{lang === 'zh' ? '正在载入论文伴读…' : 'Loading Paper Companion…'}</div>}>
                <PaperCompanionPane
                  lang={lang}
                  paper={paperData}
                  docSeq={paperDocSeq}
                  curatedPapers={curatedPapers}
                  pdfBlobUrl={pdfBlobUrl}
                  busy={paperBusy}
                  highlightedIn3d={paperHighlightedIn3d}
                  onUploadPdf={(f) => void handleUploadPaperPdf(f)}
                  onAnalyzeText={(txt, title) => void handleAnalyzePaperText(txt, title)}
                  onOpenCurated={(pid) => void handleOpenCuratedPaper(pid)}
                  onOpenPdbId={(pid) => void handleOpen(pid)}
                  onFocusResidue={(ch, seq, coord, ic) => void handleFocusResidue(ch, seq, coord, ic)}
                  onHoverResidue={handleHoverResidueSync}
                  onHighlightResidues={(residues, label) => {
                    if (!state?.loaded) return;
                    const existing = state.spec.layers.custom_selections ?? [];
                    const nextSel = [
                      ...existing.filter((s: any) => s.id !== 'paper_companion_hl'),
                      {
                        id: 'paper_companion_hl',
                        name: label,
                        residues,
                        representation: 'ball_and_stick',
                        color: '#7C3AED',
                        opacity: 1.0,
                        visible: true,
                      },
                    ];
                    studioApi
                      .applyPatch('Highlight paper residues in 3D', { layers: { custom_selections: nextSel } })
                      .then((next) => {
                        setState(next);
                        flash(lang === 'zh' ? `已在 3D 中标出 ${residues.length} 个论文关键残基` : `Highlighted ${residues.length} paper residues in 3D`);
                      })
                      .catch((e) => flash(e.message));
                  }}
                  onClearHighlight={() => {
                    if (!state?.loaded) return;
                    const nextSel = (state.spec.layers.custom_selections ?? []).filter((s: any) => s.id !== 'paper_companion_hl');
                    studioApi
                      .applyPatch('Clear paper residue highlight', { layers: { custom_selections: nextSel } })
                      .then(setState)
                      .catch(() => {});
                  }}
                  onInspectSiteTool={(res, tool) => {
                    if (res.chain && res.auth_seq_id !== null && res.auth_seq_id !== undefined) {
                      void handleFocusResidue(res.chain, res.auth_seq_id, res.coord ?? undefined, res.icode);
                    }
                    if (tool === 'mod' && res.chain && res.auth_seq_id !== null && res.auth_seq_id !== undefined) {
                      setDrawer('science');
                      void runModAdvisor(res.chain, res.auth_seq_id);
                    } else if (tool === 'lint' || tool === 'dev') {
                      setStudioTab(tool);
                      autoRunSeqRef.current += 1;
                      setStudioAutoRunReq({ id: autoRunSeqRef.current, tab: tool, chain: res.chain ?? null });
                      setDrawer('studio');
                    }
                  }}
                  onClose={() => setPaperMode(false)}
                />
              </Suspense>
            </div>
            <div
              role="separator"
              aria-orientation="vertical"
              aria-label={lang === 'zh' ? '调节论文伴读栏宽度' : 'Resize Paper Companion pane'}
              tabIndex={0}
              onPointerDown={() => {
                resizingPaperRef.current = true;
              }}
              onKeyDown={(e) => {
                if (e.key === 'ArrowLeft') setPaperSplitPct((v) => Math.max(24, v - 2));
                if (e.key === 'ArrowRight') setPaperSplitPct((v) => Math.min(62, v + 2));
              }}
              title={lang === 'zh' ? '拖拽或按左右键调节论文伴读栏宽度' : 'Drag or press Left/Right arrows to resize Paper pane'}
              className="w-[5px] h-full cursor-col-resize bg-transparent hover:bg-[var(--fm-accent)]/25 focus-visible:outline-none focus-visible:bg-[var(--fm-accent)]/35 relative shrink-0 z-20 transition-colors"
            >
              <div className="absolute inset-y-0 left-1/2 -translate-x-1/2 w-px bg-[var(--fm-border-hairline)]" />
            </div>
          </>
        )}

        <div className="flex-1 min-w-0 h-full flex flex-col overflow-hidden">
          {/* Anti-clutter toggle when both Paper Companion AND a 2D split template (T2/T5/T6) are active */}
          {paperMode && hasSplit2DLayout && (
            <div className="shrink-0 px-3 py-1 bg-[var(--fm-bg-chrome)] border-b border-[var(--fm-border-hairline)] flex items-center justify-center">
              <div className="inline-flex p-0.5 rounded-lg bg-[var(--fm-bg-subtle)] border border-[var(--fm-border-hairline)] text-[11px] font-semibold">
                {(['3d', '2d'] as const).map((v) => (
                  <button
                    key={v}
                    onClick={() => setPaperRightView(v)}
                    className={`px-3 py-0.5 rounded-md cursor-pointer transition ${
                      paperRightView === v
                        ? 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] shadow-[var(--fm-shadow-xs)]'
                        : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)]'
                    }`}
                  >
                    {v === '3d' ? (lang === 'zh' ? '3D 结构视图' : '3D Structure') : lang === 'zh' ? '2D 矢量互作图' : '2D Vector Map'}
                  </button>
                ))}
              </div>
            </div>
          )}

          <div ref={splitStageRef} className="flex-1 min-h-0 w-full flex overflow-hidden">
            <div
              className={`relative h-full min-w-0 overflow-hidden transition-colors duration-200 ${
                paperMode && hasSplit2DLayout && paperRightView === '2d' ? 'hidden' : ''
              }`}
              style={{
                width: showSplit2D ? `${splitPct}%` : '100%',
                backgroundColor: state?.loaded
                  ? state.spec.postprocessing.background || '#FFFFFF'
                  : isDarkCanvas
                    ? '#080D16'
                    : '#F6F5F0',
              }}
            >
              <div ref={primaryHostRef} className="molstar-host absolute inset-0 w-full h-full" />

              {state?.loaded && (
                <InteractiveLabelOverlay
                  state={state}
                  projectedPrimary={projectedPrimary}
                  canvasWidth={canvasDims.w}
                  canvasHeight={canvasDims.h}
                  onLabelDragEnd={(id, dx, dy) => {
                    studioApi.updateLabelOverride(id, dx, dy).then(setState).catch(() => {});
                  }}
                  onHideLabel={(id) => {
                    const prev = state.spec.annotations.label_overrides?.[id];
                    studioApi.updateLabelOverride(id, prev?.dx ?? 0, prev?.dy ?? 0, true).then(setState).catch(() => {});
                  }}
                  onSelectResidue={handleFocusResidue}
                  darkCanvas={isDarkCanvas}
                />
              )}

            {/* Live 3D Hover Atom HUD Readout (ChimeraX / Mol* style) */}
            {state?.loaded && hoveredAtom && (
              <div
                data-testid="hover-atom-hud"
                className={`absolute top-3 left-3 z-20 px-2.5 py-1 rounded-lg border text-[11px] font-mono font-semibold shadow-2xs backdrop-blur-md pointer-events-none figmol-fade-in ${
                  isDarkCanvas ? 'bg-slate-900/80 border-white/15 text-slate-100' : 'bg-white/90 border-slate-200/90 text-slate-800'
                }`}
              >
                <span>{hoveredAtom.label}</span>
                {hoveredAtom.bfactor !== undefined && (
                  <span className={isDarkCanvas ? 'text-sky-300 ml-2' : 'text-sky-700 ml-2'}>
                    {state.inspect?.source_kind === 'predicted' ? 'pLDDT' : 'B'} {hoveredAtom.bfactor}
                  </span>
                )}
                {measureMode && measureStart && (
                  <span className="text-rose-500 ml-2">
                    →{' '}
                    {Math.hypot(
                      hoveredAtom.coord[0] - measureStart.coord[0],
                      hoveredAtom.coord[1] - measureStart.coord[1],
                      hoveredAtom.coord[2] - measureStart.coord[2],
                    ).toFixed(2)}{' '}
                    Å
                  </span>
                )}
              </div>
            )}

            {/* WebGL Context Lost Recovery Banner */}
            {webglLost && (
              <div className="absolute top-3 left-1/2 -translate-x-1/2 z-30 px-3.5 py-1.5 rounded-xl bg-amber-600 text-white text-xs font-semibold shadow-md">
                {lang === 'zh' ? 'WebGL 上下文短暂中断，正在自动恢复 3D 视图…' : 'WebGL context interrupted — restoring 3D view…'}
              </div>
            )}

            {/* Non-Blocking Frosted Status Toast anchored top-center inside the 3D viewport (100% clear of 2D legend bar, 1D sequence strip & right drawer!) */}
            {toast && state?.loaded && (
              <div
                data-testid="studio-toast"
                className={`fm-glass absolute left-1/2 -translate-x-1/2 z-30 max-w-[calc(100%-24px)] px-3 py-1.5 rounded-xl text-[var(--fm-ink-primary)] text-[11.5px] font-medium pointer-events-none figmol-fade-in whitespace-nowrap truncate flex items-center gap-2 ${
                  webglLost ? 'top-12' : 'top-3'
                }`}
              >
                <span className="w-1.5 h-1.5 rounded-full bg-[var(--fm-accent)] shrink-0" />
                <span className="truncate">{toast}</span>
              </div>
            )}

            {/* Live 3D Δ-Diff Red-Lost / Green-Gained Active Status Pill */}
            {state?.loaded && state.active_diff && (
              <div
                data-testid="active-diff-3d-badge"
                className={`absolute top-3 left-3 z-20 flex items-center gap-2 px-2.5 py-1 rounded-xl border text-[11px] font-semibold shadow-sm backdrop-blur-md figmol-fade-in ${
                  hoveredAtom ? 'translate-y-8' : ''
                } ${
                  isDarkCanvas
                    ? 'bg-slate-900/85 border-emerald-500/40 text-slate-100'
                    : 'bg-white/95 border-emerald-300 text-slate-800'
                }`}
              >
                <span className="inline-flex items-center gap-1 text-emerald-600 font-bold">
                  +{state.active_diff.summary?.status_counts?.gained ?? 0}
                </span>
                <span className="inline-flex items-center gap-1 text-rose-600 font-bold">
                  −{state.active_diff.summary?.status_counts?.lost ?? 0}
                </span>
                <span className="text-slate-500 font-normal">
                  ΔΔSASA {Number(state.active_diff.summary?.delta_buried_area_a2 ?? 0) >= 0 ? '+' : ''}
                  {state.active_diff.summary?.delta_buried_area_a2 ?? 0} Å²
                </span>
                <button
                  data-testid="btn-clear-diff-badge"
                  onClick={() => {
                    studioApi
                      .clearDiff3d()
                      .then((next) => {
                        setState(next);
                        flash(lang === 'zh' ? '已清除 3D 差分视图' : 'Cleared 3D Δ-Diff overlay');
                      })
                      .catch(() => {});
                  }}
                  className="ml-1 px-1.5 py-0.5 rounded bg-rose-50 hover:bg-rose-100 text-rose-700 text-[10px] cursor-pointer"
                >
                  × {lang === 'zh' ? '清除' : 'Clear'}
                </button>
              </div>
            )}

            {/* Live Collapsible T1 Overview (a) Picture-in-Picture Preview */}
            {state?.loaded && state.spec.layout.mode === 'overview_inset' && state.mvs_overview && (
              <OverviewPipCard
                state={state}
                lang={lang}
                darkCanvas={isDarkCanvas}
                onFocusPocket={handlePocketFocus}
              />
            )}

            {/* Floating Quick-Viewpoint HUD (PyMOL-level control, near-zero visual footprint) */}
            {state?.loaded && (
              <ViewportHud
                lang={lang}
                t={t}
                darkCanvas={isDarkCanvas}
                isOrtho={(state.spec.postprocessing.camera_mode ?? 'perspective') === 'orthographic'}
                measureMode={measureMode}
                savedScenes={savedScenes}
                scenesOpen={scenesOpen}
                sceneRenameId={sceneRenameId}
                sceneRenameDraft={sceneRenameDraft}
                onToggleScenesOpen={() => setScenesOpen((v) => !v)}
                onCloseScenes={() => setScenesOpen(false)}
                onStartRename={(id, name) => {
                  setSceneRenameId(id);
                  setSceneRenameDraft(name);
                }}
                onChangeRenameDraft={setSceneRenameDraft}
                onCommitRename={(id, val) => void handleRenameScene(id, val)}
                onCancelRename={() => setSceneRenameId(null)}
                onApplyScene={handleApplyScene}
                onUpdateScene={(sc) => void handleUpdateScene(sc)}
                onDeleteScene={handleDeleteScene}
                onPocketFocus={handlePocketFocus}
                onResetView={handleResetView}
                onToggleOrtho={handleToggleOrtho}
                onToggleMeasure={() => setMeasureMode((v) => !v)}
                onCopyHdPng={handleCopyHdPng}
                onSaveScene={() => {
                  void handleSaveScene().then(() => setScenesOpen(true));
                }}
              />
            )}

            {/* Measure-mode affordance: unmistakable, yet weightless */}
            {state?.loaded && measureMode && (
              <div
                data-testid="measure-mode-pill"
                className="absolute top-3 left-1/2 -translate-x-1/2 z-20 px-3 py-1.5 rounded-full bg-rose-600/95 text-white text-[11px] font-semibold shadow-sm backdrop-blur-md figmol-fade-in"
              >
                {measureStart
                  ? lang === 'zh'
                    ? `起点 ${measureStart.label} · 请点击第二个原子`
                    : `Start ${measureStart.label} · click a second atom`
                  : lang === 'zh'
                    ? '测距模式 · 点击任意两个原子 (M / Esc 退出)'
                    : 'Measure mode · click any two atoms (M / Esc to exit)'}
              </div>
            )}

            {/* Weightless residue micro-action pill (3D / 2D / 1D click -> act in 1 click, zero drawer hijack) */}
            {state?.loaded && activeResidue && (
              <ResidueActionBar
                activeResidue={activeResidue}
                displayLabel={residueDisplay(
                  activeResidue.chain,
                  activeResidue.authSeq,
                  activeResidue.icode,
                  activeResidue.resname,
                )}
                darkCanvas={isDarkCanvas}
                t={t}
                onFocus={() =>
                  primaryCoreRef.current?.focusResidue(
                    activeResidue.chain,
                    activeResidue.authSeq,
                    activeResidue.icode,
                    activeResidue.coord,
                  )
                }
                onSticks={() =>
                  void handleResidueSticks(
                    activeResidue.chain,
                    activeResidue.authSeq,
                    activeResidue.icode,
                    activeResidue.resname,
                  )
                }
                onLabel={() =>
                  void handleResidueLabel(
                    activeResidue.chain,
                    activeResidue.authSeq,
                    activeResidue.icode,
                    activeResidue.resname,
                  )
                }
                onModAdvisor={() => {
                  setDrawer('science');
                  void runModAdvisor(activeResidue.chain, activeResidue.authSeq);
                }}
                onMeasure={() => {
                  setMeasureMode(true);
                  if (activeResidue.coord) primaryCoreRef.current?.focusPoint(activeResidue.coord, 9.0);
                }}
                onClose={() => {
                  setActiveResidue(null);
                  primaryCoreRef.current?.highlightResidue(null);
                }}
              />
            )}

            {/* Archival Drafting Plate Welcome Stage */}
            {!state?.loaded && (
              <div className="figmol-welcome absolute inset-0 z-20 flex flex-col items-center justify-center px-6">
                <div className="max-w-xl w-full text-center space-y-5 figmol-fade-in">
                  <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] text-[var(--fm-ink-secondary)] text-[11.5px] font-medium shadow-[var(--fm-shadow-xs)]">
                    <span className="w-1.5 h-1.5 rounded-full bg-[var(--fm-ok-ink)] shrink-0" />
                    {lang === 'zh'
                      ? '坐标与论文 PDF 100% 本地处理 · 绝不上传云端'
                      : 'Coordinates & Paper PDFs stay 100% local on 127.0.0.1'}
                  </div>
                  <h1 className="text-[2.1rem] leading-[1.15] font-semibold tracking-[-0.03em] text-[var(--fm-ink-primary)] text-balance">
                    {lang === 'zh' ? '拖入蛋白结构或论文 PDF，直出顶刊矢量图' : 'Drop a structure or paper PDF. Get a journal vector figure.'}
                  </h1>
                  <p className="text-[13px] text-[var(--fm-ink-secondary)] leading-relaxed max-w-lg mx-auto">
                    {lang === 'zh'
                      ? '支持 PDB / mmCIF / Boltz-2 / AF3，内置 8 套 Nature · JMC 母版、纯矢量 PDF 与可编辑 PPTX 导出、论文 PDF 伴读验真与 19 工具 MCP。'
                      : 'PDB / mmCIF / Boltz-2 / AF3 · 8 journal templates · native Vector PDF & editable PPTX · Paper PDF Companion · 19-tool MCP.'}
                  </p>

                  {/* Unified Spotlight Open Capsule */}
                  <div className="max-w-lg mx-auto p-1.5 rounded-2xl bg-[var(--fm-bg-surface)] border border-[var(--fm-border-strong)] shadow-[var(--fm-shadow-float)] flex items-center gap-1.5">
                    <input
                      value={pdbInput}
                      onChange={(e) => setPdbInput(e.target.value)}
                      placeholder={lang === 'zh' ? '输入本地 .cif/.pdb 路径，或 4 位公开 PDB ID…' : 'Local .cif/.pdb path, or 4-char PDB ID…'}
                      className="flex-1 px-3 py-2 bg-transparent text-sm text-[var(--fm-ink-primary)] placeholder:text-[var(--fm-ink-muted)] focus:outline-none min-w-0"
                      onKeyDown={(e) => e.key === 'Enter' && pdbInput.trim() && handleOpen(pdbInput.trim())}
                    />
                    <button
                      onClick={() => pdbInput.trim() && handleOpen(pdbInput.trim())}
                      className="px-4 py-2 rounded-xl bg-[var(--fm-accent)] hover:bg-[var(--fm-accent-hover)] text-white text-sm font-semibold shadow-[var(--fm-shadow-xs)] active:scale-[0.985] transition cursor-pointer shrink-0"
                    >
                      {lang === 'zh' ? '秒开查看' : 'Open'}
                    </button>
                  </div>

                  {benchmarks.length > 0 && (
                    <div className="pt-2 space-y-2.5">
                      <div className="fm-eyebrow">
                        {lang === 'zh' ? '本地预置金标准算例（纯离线，零联网）' : 'Bundled gold-standard benchmarks (offline)'}
                      </div>
                      <div className="flex flex-wrap justify-center gap-2">
                        {benchmarks.map((b) => (
                          <button
                            key={b.name}
                            onClick={() => handleOpen(b.path)}
                            className="px-3 py-1.5 rounded-xl bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] hover:border-[var(--fm-accent)] hover:text-[var(--fm-accent-ink)] hover:-translate-y-0.5 text-[11.5px] fm-mono font-semibold text-[var(--fm-ink-primary)] shadow-[var(--fm-shadow-xs)] transition cursor-pointer"
                          >
                            {b.name}
                          </button>
                        ))}
                      </div>
                    </div>
                  )}

                  <div className="pt-1 flex flex-col items-center gap-2">
                    <button
                      onClick={() => {
                        setPaperMode(true);
                        setDrawer(null);
                      }}
                      className="inline-flex items-center gap-1.5 px-3 py-1 rounded-full bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] border border-[var(--fm-accent)]/25 text-[11.5px] font-semibold hover:brightness-95 cursor-pointer transition"
                    >
                      <BookOpen className="w-3.5 h-3.5" />
                      {lang === 'zh' ? '或拖入一篇论文 PDF，体验「论文伴读 ↔ 3D 一键验真」 →' : 'Or drop a Paper PDF for side-by-side 3D fact-checking →'}
                    </button>
                    <div className="text-[10.5px] text-[var(--fm-ink-muted)] fm-mono">
                      {lang === 'zh'
                        ? `${SHORTCUT_KEY} 口语改图 · 1–8 切母版 · R 重置视角 · F 聚焦口袋 · M 测距`
                        : `${SHORTCUT_KEY} prompt · 1–8 templates · R reset · F focus · M measure`}
                    </div>
                  </div>
                </div>
              </div>
            )}
          </div>

          {/* Crisp Draggable Split Divider + Right Split Interactive 2D Vector Diagram / PAE Matrix */}
          {(showSplit2D || (paperMode && hasSplit2DLayout && paperRightView === '2d')) && state && (
            <>
              {showSplit2D && (
                <div
                  role="separator"
                  aria-orientation="vertical"
                  aria-label={lang === 'zh' ? '调节 3D/2D 分屏宽度' : 'Resize 3D/2D split'}
                  tabIndex={0}
                  onPointerDown={() => {
                    resizingSplitRef.current = true;
                  }}
                  onKeyDown={(e) => {
                    if (e.key === 'ArrowLeft') setSplitPct((v) => Math.max(32, v - 2));
                    if (e.key === 'ArrowRight') setSplitPct((v) => Math.min(76, v + 2));
                  }}
                  title={lang === 'zh' ? '拖拽或按左右键调节 3D/2D 分屏宽度' : 'Drag or press Left/Right arrows to resize 3D/2D split'}
                  className="w-[5px] h-full cursor-col-resize bg-transparent hover:bg-[var(--fm-accent)]/25 focus-visible:outline-none focus-visible:bg-[var(--fm-accent)]/35 relative shrink-0 z-20 transition-colors"
                >
                  <div className="absolute inset-y-0 left-1/2 -translate-x-1/2 w-px bg-[var(--fm-border-hairline)]" />
                </div>
              )}
              <div className="h-full min-w-0" style={{ width: showSplit2D ? `${100 - splitPct}%` : '100%' }}>
                <Interactive2DPanel
                  state={state}
                  lang={lang}
                  dark={isDarkCanvas}
                  hoveredResidue={hoveredResidue}
                  onHoverResidue={handleHoverResidueSync}
                  onFocusResidue={handleFocusResidue}
                  onSync3dTypes={(nextTypes) => {
                    studioApi.applyPatch('Sync 2D/3D interaction filter', { interactions: { show_types_3d: nextTypes } }).then(setState).catch(() => {});
                  }}
                  onSaveLayout2D={(nodeId, x, y) => {
                    studioApi.updateLayout2dOverride(nodeId, x, y).then(setState).catch(() => {});
                  }}
                  onResetLayout2D={() => {
                    studioApi.importLayout2dOverrides({}).then(setState).catch(() => {});
                  }}
                />
              </div>
            </>
          )}
          </div>

          {/* Synchronized 1D Sequence + ΔSASA + pLDDT + CDR + Cyclic NH Strip (cleanly docked, zero overlap!) */}
          {state?.loaded && showSeqStrip && (
            <SequenceStrip
              state={state}
              lang={lang}
              hoveredResidue={hoveredResidue}
              onHoverResidue={handleHoverResidueSync}
              onFocusResidue={handleFocusResidue}
              onFocusRange={handleFocusRange}
              onClose={() => setShowSeqStrip(false)}
            />
          )}
        </div>

        {/* Contextual Side Panel: docks flush on wide screens, overlays cleanly when Paper Companion is open so reading context is NEVER discarded! */}
        {drawer && (
          <aside
            className={
              paperMode
                ? 'fixed right-0 top-12 bottom-12 w-[356px] max-w-[85vw] border-l border-[var(--fm-border-hairline)] bg-[var(--fm-bg-chrome)] shadow-[var(--fm-shadow-popover)] z-40 flex flex-col overflow-hidden'
                : 'w-[356px] max-w-[34vw] shrink-0 h-full border-l border-[var(--fm-border-hairline)] bg-[var(--fm-bg-chrome)] z-20 flex flex-col overflow-hidden'
            }
          >
            <div className="flex-1 min-h-0 flex flex-col overflow-hidden">
          {drawer === 'triage' ? (
            <Suspense fallback={<div className="p-4 text-xs text-[var(--fm-ink-muted)]">{lang === 'zh' ? '正在载入批量选片台…' : 'Loading Batch Triage…'}</div>}>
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
                onResult={(res) => {
                  visibleTriageRef.current = null;
                  setTriageData(res);
                }}
                onVisibleCandidatesChange={(vis) => {
                  visibleTriageRef.current = vis;
                }}
                onSelectCandidate={handleSelectTriageCandidate}
                onSuperposeCandidate={handleSuperposeCandidate}
                onDiffCandidate={(cand) => {
                  setStudioDiffTarget(cand.path);
                  setStudioTab('diff');
                  setDrawer('studio');
                }}
                onClose={() => setDrawer(null)}
              />
            </Suspense>
          ) : drawer === 'studio' && state ? (
            <Suspense fallback={<div className="p-4 text-xs text-[var(--fm-ink-muted)]">{lang === 'zh' ? '正在载入科学工具箱…' : 'Loading Studio Tools…'}</div>}>
              <StudioToolsDrawer
                state={state}
                lang={lang}
                initialTab={studioTab}
                initialDiffTarget={studioDiffTarget}
                autoRunRequest={studioAutoRunReq}
                onAutoRunConsumed={(id) => setStudioAutoRunReq((cur) => (cur?.id === id ? null : cur))}
                benchmarks={benchmarks}
                onFocusResidue={(ch, seq, coord) => handleFocusResidue(ch, seq, coord)}
                onStateChange={setState}
                onFlash={flash}
                onHighlightResidues={(residues, label) => {
                  const existing = state.spec.layers.custom_selections ?? [];
                  const nextSel = [
                    ...existing.filter((s: any) => s.id !== 'dev_risk_heatmap'),
                    {
                      id: 'dev_risk_heatmap',
                      name: label,
                      residues,
                      representation: 'spacefill',
                      color: '#DC2626',
                      opacity: 0.78,
                      visible: true,
                    },
                  ];
                  studioApi
                    .applyPatch('Map developability risk hotspots to 3D', { layers: { custom_selections: nextSel } })
                    .then((next) => {
                      setState(next);
                      flash(lang === 'zh' ? `已将 ${residues.length} 个成药性风险位点高亮到 3D` : `Mapped ${residues.length} risk residues to 3D`);
                    })
                    .catch((e) => flash(e.message));
                }}
                onClose={() => setDrawer(null)}
              />
            </Suspense>
          ) : drawer === 'style' && state ? (
            <AppearanceDrawer
              state={state}
              lang={lang}
              measureMode={measureMode}
              measureStart={measureStart}
              onToggleMeasureMode={() => setMeasureMode((v) => !v)}
              onPreviewPostprocessing={(draft) => primaryCoreRef.current?.applyVisualStyle(draft, false)}
              onFocusChain={(ch) => primaryCoreRef.current?.focusChain(ch)}
              onStateChange={setState}
              onFlash={flash}
              onClose={() => setDrawer(null)}
            />
          ) : (
            <>
          <div className="flex items-center justify-between px-4 py-3 border-b border-slate-200/80">
            <h2 className="text-sm font-semibold text-slate-900">
              {drawer === 'import' && t.titleImport}
              {drawer === 'templates' && t.titleTemplates}
              {drawer === 'science' && t.titleScience}
              {drawer === 'export' && t.titleExport}
            </h2>
            <button onClick={() => setDrawer(null)} className="p-1 rounded-lg hover:bg-[var(--fm-bg-hover)] text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)] cursor-pointer">
              <X className="w-4 h-4" />
            </button>
          </div>

          <div className="flex-1 overflow-y-auto p-4 space-y-4 text-xs">
            {/* IMPORT DRAWER */}
            {drawer === 'import' && (
              <>
                <div className="space-y-2">
                  <label className="font-medium text-slate-700 block">{t.pdbOrPath}</label>
                  <div className="flex gap-2">
                    <input
                      value={pdbInput}
                      onChange={(e) => setPdbInput(e.target.value)}
                      placeholder={t.pdbPlaceholder}
                      className="flex-1 px-3 py-2 rounded-xl border border-slate-200 bg-white text-xs"
                    />
                    <button
                      onClick={() => pdbInput.trim() && handleOpen(pdbInput.trim())}
                      className="px-3.5 py-2 rounded-xl bg-slate-900 text-white font-medium cursor-pointer"
                    >
                      {t.open}
                    </button>
                  </div>
                </div>

                <label className="block border-2 border-dashed border-slate-200 hover:border-sky-400 rounded-xl p-4 text-center cursor-pointer transition">
                  <Upload className="w-5 h-5 text-slate-400 mx-auto mb-1" />
                  <span className="text-slate-600 font-medium">{t.dropZone}</span>
                  <input
                    type="file"
                    accept=".cif,.mmcif,.pdb,.ent"
                    className="hidden"
                    onChange={(e) => {
                      const f = e.target.files?.[0];
                      if (f) {
                        reframeRef.current = true;
                        liveCameraRef.current = null;
                        studioApi.uploadFile(f).then((s) => { setState(s); setDrawer(null); });
                      }
                    }}
                  />
                </label>

                <div className="space-y-2">
                  <div className="font-semibold text-slate-700">{t.benchmarksTitle}</div>
                  <div className="grid grid-cols-1 gap-1.5">
                    {benchmarks.map((b) => (
                      <button
                        key={b.name}
                        onClick={() => handleOpen(b.path)}
                        className="text-left px-3 py-2 rounded-xl bg-white border border-slate-200 hover:border-sky-400 hover:bg-sky-50/40 flex items-center justify-between cursor-pointer"
                      >
                        <span className="font-medium text-slate-800">{b.name}</span>
                        <span className="text-[10px] text-slate-400">{t.openArrow}</span>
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
                            reframeRef.current = true;
                            const next = await studioApi.superposeStructure(alignInput.trim());
                            setState(next);
                            setDrawer(null);
                            flash(t.alignOk(String(next.superposition?.ca_rmsd ?? '?')));
                          } catch (e: any) {
                            flash(t.alignFailed(e.message));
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
                            reframeRef.current = true;
                            const next = await studioApi.superposeUpload(f);
                            setState(next);
                            setDrawer(null);
                            flash(`${f.name} · ${t.alignOk(String(next.superposition?.ca_rmsd ?? '?'))}`);
                          } catch (err: any) {
                            flash(t.alignFailed(err.message));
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
                <div className="flex items-center justify-between px-2.5 py-2 rounded-xl bg-slate-50 border border-slate-200/80">
                  <span className="text-[11px] font-semibold text-slate-700 flex items-center gap-1.5">
                    {keepCameraOnTemplate ? <Lock className="w-3.5 h-3.5 text-sky-600" /> : <Unlock className="w-3.5 h-3.5 text-slate-400" />}
                    {lang === 'zh' ? '切换母版时保持当前手动视角' : 'Keep current camera on switch'}
                  </span>
                  <button
                    onClick={() => setKeepCameraOnTemplate((v) => !v)}
                    className={`px-2 py-0.5 rounded-md text-[10.5px] font-bold cursor-pointer transition ${
                      keepCameraOnTemplate ? 'bg-sky-600 text-white' : 'bg-white text-slate-500 border border-slate-200'
                    }`}
                  >
                    {keepCameraOnTemplate ? (lang === 'zh' ? '已锁定' : 'Locked') : lang === 'zh' ? '自动取景' : 'Auto'}
                  </button>
                </div>

                <div className="grid grid-cols-2 gap-2">
                  {state.templates.map((tpl) => {
                    const active = state.spec.template_id === tpl.id;
                    const kind = templateThumbKind(tpl.id, tpl.layout_mode);
                    const code = tpl.id.split('_')[0].toUpperCase();
                    const desc = lang === 'zh' ? tpl.description : (tpl.description_en || tpl.description);
                    return (
                      <button
                        key={tpl.id}
                        data-testid={`tpl-${tpl.id}`}
                        title={desc}
                        onClick={() => {
                          reframeRef.current = !keepCameraOnTemplate;
                          studioApi
                            .applyTemplate(tpl.id, keepCameraOnTemplate)
                            .then((st) => {
                              setState(st);
                              flash(t.tplApplied(lang === 'zh' ? tpl.name_zh : tpl.name));
                            })
                            .catch((e) => flash(e.message));
                        }}
                        className={`group text-left p-2 rounded-xl border transition cursor-pointer ${
                          active
                            ? 'bg-[var(--fm-bg-active-soft)] border-[var(--fm-accent)] ring-1 ring-[var(--fm-accent)]/25'
                            : 'bg-[var(--fm-bg-surface)] border-[var(--fm-border-hairline)] hover:border-[var(--fm-accent)]/60 hover:-translate-y-px hover:shadow-[var(--fm-shadow-xs)]'
                        }`}
                      >
                        <div className="relative rounded-lg overflow-hidden bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] mb-1.5">
                          <TemplateThumb kind={kind} active={active} dark={isDarkCanvas} />
                          <span
                            className={`absolute top-1 left-1 px-1 py-0.25 rounded text-[9px] fm-mono font-bold tracking-wide ${
                              active ? 'bg-[var(--fm-accent)] text-white' : 'bg-[var(--fm-bg-surface)]/90 text-[var(--fm-ink-secondary)] border border-[var(--fm-border-hairline)]'
                            }`}
                          >
                            {code}
                          </span>
                        </div>
                        <div className="min-w-0">
                          <span
                            className={`block text-[11.5px] font-semibold truncate ${
                              active ? 'text-[var(--fm-accent-ink)]' : 'text-[var(--fm-ink-primary)]'
                            }`}
                          >
                            {(lang === 'zh' ? tpl.name_zh : tpl.name).replace(/^T\d+\s*[·.\-]?\s*/, '')}
                          </span>
                        </div>
                        <p className="text-[10px] text-[var(--fm-ink-muted)] mt-0.5 leading-snug line-clamp-2">{desc}</p>
                      </button>
                    );
                  })}
                </div>

                {/* Journal Palette Picker */}
                <div className="pt-2 border-t border-slate-200/80 space-y-2">
                  <div className="font-semibold text-slate-700">{t.paletteTitle}</div>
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
                    {t.saveTplTitle}
                  </div>
                  <div className="flex gap-2">
                    <input
                      value={saveName}
                      onChange={(e) => setSaveName(e.target.value)}
                      placeholder={t.saveTplPlaceholder}
                      className="flex-1 px-2.5 py-1.5 rounded-lg border border-slate-200 bg-white"
                    />
                    <button
                      onClick={async () => {
                        if (!saveName.trim()) return;
                        const res = await studioApi.saveTemplate({ recipe_id: saveName.trim(), name: saveName.trim() });
                        flash(t.tplSaved(res.saved_path));
                        setSaveName('');
                        setState(await studioApi.getState());
                      }}
                      className="px-3 py-1.5 rounded-lg bg-sky-600 text-white font-medium cursor-pointer"
                    >
                      {t.save}
                    </button>
                  </div>
                </div>
              </>
            )}

            {/* SCIENCE & MODIFICATION ADVISOR DRAWER */}
            {drawer === 'science' && state?.loaded && (
              <>
                <div className="flex items-center justify-between bg-slate-50 rounded-xl p-2.5 border border-slate-200/80">
                  <span className="font-medium text-slate-700">{t.numbering}</span>
                  <div className="flex rounded-lg overflow-hidden border border-slate-200 bg-white">
                    {(['auth', 'label'] as const).map((m) => (
                      <button
                        key={m}
                        onClick={() => studioApi.applyPatch(`Numbering ${m}`, { numbering: m }).then(setState)}
                        className={`px-2.5 py-1 text-[11px] font-medium cursor-pointer ${
                          state.spec.numbering === m ? 'bg-slate-900 text-white' : 'text-slate-600'
                        }`}
                      >
                        {m === 'auth' ? t.numberingAuth : t.numberingLabel}
                      </button>
                    ))}
                  </div>
                </div>

                {/* Receptor / Partner / Ligand analysis-pair switcher (multi-chain & ternary complexes!) */}
                {(state.inspect?.chains?.length ?? 0) > 0 && (
                  <div aria-busy={!!pendingPair} className="space-y-2 p-2.5 rounded-xl border border-slate-200/80 bg-slate-50/70">
                    <div className="flex items-center justify-between">
                      <span className="font-semibold text-slate-800">
                        {lang === 'zh' ? '分析对象：受体 / 配体对' : 'Analysis pair: receptor / partner'}
                      </span>
                      <span className="text-[10px] text-slate-400">
                        {lang === 'zh' ? '任意链对，1 键切换' : 'any chain pair, 1 click'}
                      </span>
                    </div>

                    <div className="space-y-1">
                      <div className="text-[10.5px] font-semibold uppercase tracking-wider text-slate-400">
                        {lang === 'zh' ? '受体 (Receptor)' : 'Receptor'}
                      </div>
                      <div className="flex flex-wrap gap-1">
                        {state.inspect!.chains
                          .filter((ch) => ch.polymer_length > 0)
                          .map((ch) => {
                            const active = receptorChain === ch.auth_asym_id;
                            const label = chainLabel(ch.auth_asym_id);
                            return (
                              <button
                                key={`rec-${ch.auth_asym_id}`}
                                data-testid={`receptor-${ch.auth_asym_id}`}
                                aria-pressed={active}
                                onClick={() => enqueuePairEdit((view) => {
                                  // A chain can never be its own binding partner: swap the roles instead.
                                  const updates: Partial<StudioStatePayload['spec']> = {
                                    receptor_chain: ch.auth_asym_id,
                                    receptor_chains: [ch.auth_asym_id],
                                  };
                                  if (!view.spec.partner_resname && view.interactions?.partner_chain === ch.auth_asym_id) {
                                    const previous = view.interactions.receptor_chain;
                                    updates.partner_chain = previous;
                                    updates.partner_chains = previous === null ? [] : [previous];
                                  }
                                  return {
                                    response: studioApi.applyPatch(`Receptor chain ${label}`, updates, view.structure_revision),
                                    message: lang === 'zh' ? `受体切换为链 ${label}` : `Receptor → chain ${label}`,
                                  };
                                })}
                                className={`px-2 py-1 rounded-lg border text-[11px] font-semibold cursor-pointer transition ${
                                  active
                                    ? 'bg-slate-900 text-white border-slate-900'
                                    : 'bg-white text-slate-600 border-slate-200 hover:border-slate-300'
                                }`}
                              >
                                {label}
                                <span className={`ml-1 font-normal ${active ? 'text-white/60' : 'text-slate-400'}`}>{ch.polymer_length}</span>
                              </button>
                            );
                          })}
                      </div>
                    </div>

                    <div className="space-y-1">
                      <div className="text-[10.5px] font-semibold uppercase tracking-wider text-slate-400">
                        {lang === 'zh' ? '配体 / 伙伴链 (Partner)' : 'Partner / ligand'}
                      </div>
                      <div className="flex flex-wrap gap-1">
                        {state.inspect!.chains
                          .filter((ch) => ch.polymer_length > 0)
                          .map((ch) => {
                            const active = partnerChain === ch.auth_asym_id && !state.spec.partner_resname;
                            const label = chainLabel(ch.auth_asym_id);
                            return (
                              <button
                                key={`par-${ch.auth_asym_id}`}
                                data-testid={`partner-${ch.auth_asym_id}`}
                                aria-pressed={active}
                                onClick={() => enqueuePairEdit((view) => {
                                  const updates: Partial<StudioStatePayload['spec']> = {
                                    partner_chain: ch.auth_asym_id,
                                    partner_chains: [ch.auth_asym_id],
                                    partner_resname: null,
                                  };
                                  if (view.interactions?.receptor_chain === ch.auth_asym_id) {
                                    // Swap roles rather than analysing a chain against itself.
                                    const previous = view.interactions.partner_chain;
                                    const fallback =
                                      previous !== null && previous !== ch.auth_asym_id
                                        ? previous
                                        : view.inspect?.chains.find(
                                            (o) => o.polymer_length > 0 && o.auth_asym_id !== ch.auth_asym_id,
                                          )?.auth_asym_id;
                                    if (fallback === undefined) {
                                      flash(lang === 'zh' ? '该结构只有一条多肽链，无法自我配对' : 'Single-chain structure: no partner available');
                                      return;
                                    }
                                    updates.receptor_chain = fallback;
                                    updates.receptor_chains = [fallback];
                                  }
                                  const swapped = updates.receptor_chain == null ? null : chainLabel(updates.receptor_chain);
                                  return {
                                    response: studioApi.applyPatch(`Partner chain ${label}`, updates, view.structure_revision),
                                    message: lang === 'zh'
                                      ? `伙伴切换为链 ${label}${swapped ? ` · 受体自动改为链 ${swapped}` : ''}`
                                      : `Partner → chain ${label}${swapped ? ` · receptor → ${swapped}` : ''}`,
                                  };
                                })}
                                className={`px-2 py-1 rounded-lg border text-[11px] font-semibold cursor-pointer transition ${
                                  active
                                    ? 'bg-sky-600 text-white border-sky-600'
                                    : 'bg-white text-slate-600 border-slate-200 hover:border-slate-300'
                                }`}
                              >
                                {lang === 'zh' ? '链' : 'Chain'} {label}
                              </button>
                            );
                          })}
                        {state.inspect!.chains.flatMap((ch) => {
                          const ligs = ch.ligands.filter((lg) => lg.heavy_atoms >= 6);
                          // Count copies so duplicate ligands on one chain stay individually selectable.
                          const copies = new Map<string, number>();
                          for (const lg of ligs) copies.set(lg.resname, (copies.get(lg.resname) ?? 0) + 1);
                          return ligs.map((lg) => {
                            const ic = (lg.icode ?? '').trim();
                            const dup = (copies.get(lg.resname) ?? 0) > 1;
                            const active =
                              (state.spec.partner_chain ?? '') === ch.auth_asym_id &&
                              state.spec.partner_resname === lg.resname &&
                              // When duplicates exist, only the exact copy (auth_seq + icode) is the active one.
                              (!dup ||
                                ((state.spec.partner_auth_seq ?? null) === lg.auth_seq_id &&
                                  (state.spec.partner_icode ?? '').trim() === ic));
                            const display = dup ? `${lg.resname} ${lg.auth_seq_id}${ic}` : lg.resname;
                            return (
                              <button
                                key={`lig-${ch.auth_asym_id}-${lg.resname}-${lg.auth_seq_id}${ic}`}
                                data-testid={`ligand-${lg.resname}-${lg.auth_seq_id}${ic}`}
                                onClick={() => enqueuePairEdit((view) => ({
                                  response: studioApi.applyPatch(`Partner ligand ${lg.resname} ${lg.auth_seq_id}${ic}`, {
                                    partner_chain: ch.auth_asym_id,
                                    partner_resname: lg.resname,
                                    partner_auth_seq: lg.auth_seq_id,
                                    partner_icode: ic,
                                  }, view.structure_revision),
                                  message: lang === 'zh'
                                    ? `配体切换为 ${display} (链 ${ch.auth_asym_id})`
                                    : `Ligand → ${display} (chain ${ch.auth_asym_id})`,
                                }))}
                                className={`px-2 py-1 rounded-lg border text-[11px] font-semibold cursor-pointer transition ${
                                  active
                                    ? 'bg-teal-600 text-white border-teal-600'
                                    : 'bg-white text-slate-600 border-slate-200 hover:border-slate-300'
                                }`}
                                title={`${lg.resname} ${lg.auth_seq_id}${ic} · ${lg.heavy_atoms} heavy atoms · chain ${ch.auth_asym_id}${
                                  dup ? ` · ${t.duplicateLigandHint}` : ''
                                }`}
                              >
                                {display}
                                <span className={`ml-1 font-normal ${active ? 'text-white/60' : 'text-slate-400'}`}>
                                  {ch.auth_asym_id}
                                </span>
                              </button>
                            );
                          });
                        })}
                      </div>
                    </div>
                  </div>
                )}

                {/* Saved 3D camera scenes (PyMOL `scene F1/F2/F3`, persisted into the YAML recipe) */}
                <div className="space-y-2 p-2.5 rounded-xl border border-slate-200/80">
                  <div className="flex items-center justify-between">
                    <span className="font-semibold text-slate-800 flex items-center gap-1.5">
                      <Bookmark className="w-3.5 h-3.5 text-sky-600" />
                      {lang === 'zh' ? '机位书签 (Scene Bookmarks)' : 'Scene Bookmarks'}
                    </span>
                    <span className="text-[10px] text-slate-400">{savedScenes.length}</span>
                  </div>
                  <div className="flex gap-1.5">
                    <input
                      value={sceneNameDraft}
                      onChange={(e) => setSceneNameDraft(e.target.value)}
                      placeholder={lang === 'zh' ? '机位名，如「铰链口袋」' : 'Scene name, e.g. "Hinge pocket"'}
                      className="flex-1 px-2.5 py-1.5 rounded-lg border border-slate-200 bg-white"
                      onKeyDown={(e) => {
                        if (e.key === 'Enter') {
                          e.preventDefault();
                          handleSaveScene();
                        }
                      }}
                    />
                    <button
                      data-testid="btn-save-scene"
                      onClick={handleSaveScene}
                      className="px-3 py-1.5 rounded-lg bg-slate-900 hover:bg-slate-800 text-white font-semibold cursor-pointer transition-colors"
                    >
                      {lang === 'zh' ? '保存当前视角' : 'Save view'}
                    </button>
                  </div>
                  {savedScenes.length > 0 ? (
                    <div className="space-y-1">
                      {savedScenes.map((sc, i) => (
                        <div
                          key={sc.id}
                          className="group flex items-center justify-between px-2.5 py-1.5 rounded-lg bg-white border border-slate-200 hover:border-sky-400 transition"
                        >
                          <button onClick={() => handleApplyScene(sc)} className="flex items-center gap-2 min-w-0 cursor-pointer text-left">
                            <span className="w-5 h-5 shrink-0 rounded-md bg-slate-100 text-slate-500 text-[10px] font-bold flex items-center justify-center">
                              {i + 1}
                            </span>
                            <span className="font-semibold text-slate-800 truncate">{sc.name}</span>
                            <span className="text-[10px] text-slate-400 shrink-0">
                              {sc.camera.mode === 'orthographic' ? 'ortho' : 'persp'}
                            </span>
                          </button>
                          <button
                            onClick={() => handleDeleteScene(sc.id)}
                            className="p-1 text-slate-300 group-hover:text-slate-400 hover:!text-rose-600 cursor-pointer transition-colors"
                          >
                            <Trash2 className="w-3.5 h-3.5" />
                          </button>
                        </div>
                      ))}
                    </div>
                  ) : (
                    <p className="text-slate-400 leading-relaxed">
                      {lang === 'zh'
                        ? '手动转到满意的角度后点「保存当前视角」，即可像 PyMOL scene F1/F2 一样 1 键来回切换，并随 YAML 模板一起保存。'
                        : 'Orbit to a view you like, then save it — jump back any time, just like PyMOL scenes. Stored in the YAML recipe.'}
                    </p>
                  )}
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
                            {lang === 'zh' ? 'N-Me 候选' : 'N-Me site'}: {cand.resname}{cand.auth_seq_id} ({cand.free_nh_sasa_a2} Å²)
                          </button>
                        ))}
                      </div>
                    )}
                  </div>
                )}

                {/* Key Contacts List (clickable to focus + run Mod checkup) */}
                <div className="space-y-1.5">
                  <div className="flex items-center justify-between gap-2">
                    <span className="font-semibold text-slate-700">
                      {lang === 'zh' ? '关键互作（点击聚焦）' : 'Key contacts (click to focus)'}
                    </span>
                    <div className="flex items-center gap-1 shrink-0">
                      <button
                        data-testid="btn-contacts-md"
                        disabled={contactsDisabled}
                        onClick={() => handleContactsTable('markdown')}
                        title={lang === 'zh' ? '复制 Markdown 互作表 (Notion / 飞书 / 论文附表)' : 'Copy Markdown contacts table'}
                        className="px-2 py-1 rounded-lg border border-slate-200 bg-white hover:border-sky-400 hover:text-sky-700 text-[10.5px] font-semibold text-slate-600 flex items-center gap-1 disabled:opacity-40 cursor-pointer transition"
                      >
                        <Copy className="w-3 h-3" />
                        Markdown
                      </button>
                      <button
                        data-testid="btn-contacts-csv"
                        disabled={contactsDisabled}
                        onClick={() => handleContactsTable('csv')}
                        title={lang === 'zh' ? '下载 Supplementary Table S1 (CSV)' : 'Download Supplementary Table S1 (CSV)'}
                        className="px-2 py-1 rounded-lg border border-slate-200 bg-white hover:border-sky-400 hover:text-sky-700 text-[10.5px] font-semibold text-slate-600 flex items-center gap-1 disabled:opacity-40 cursor-pointer transition"
                      >
                        <Table2 className="w-3 h-3" />
                        CSV
                      </button>
                    </div>
                  </div>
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
                    <span className="font-semibold text-slate-800">{t.modAdvisorTitle}</span>
                    <span className="text-[10px] text-emerald-700 bg-emerald-50 px-1.5 py-0.5 rounded">
                      {t.modReadonly(state.mod_db.merged_modifications ?? 0)}
                    </span>
                  </div>
                  <div className="flex gap-1.5">
                    <input
                      value={modGoal}
                      onChange={(e) => setModGoal(e.target.value)}
                      placeholder={t.modGoalPlaceholder}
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
                          {modResult.residue.auth_seq_id} ({t.modRisk(modResult.risk_level)})
                        </div>
                        {modResult.interface_warning}
                      </div>
                      <div className="space-y-1.5 max-h-48 overflow-y-auto">
                        {(modResult.recommendations ?? []).slice(0, 4).map((m: any) => (
                          <div key={m.mod_id} className="p-2.5 rounded-xl bg-white border border-slate-200 space-y-1">
                            <div className="flex items-center justify-between gap-2">
                              <span className="font-semibold text-slate-900">
                                {lang === 'zh' ? m.method_name_zh : m.method_name_en || m.method_name_zh}
                              </span>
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
                        {t.boltzBtn}
                      </button>
                      {boltzYaml && (
                        <pre className="p-2.5 rounded-xl bg-slate-900 text-slate-100 text-[10px] overflow-x-auto max-h-36">
                          {boltzYaml}
                        </pre>
                      )}
                    </div>
                  ) : (
                    <p className="text-slate-400">{t.modEmpty}</p>
                  )}
                </div>
              </>
            )}

            {/* EXPORT & MCP DRAWER */}
            {drawer === 'export' && state && (
              <ExportDrawer
                state={state}
                lang={lang}
                t={t}
                busy={busy}
                exportDpi={exportDpi}
                copiedKey={copiedKey}
                recordingPct={recordingPct}
                onChangeDpi={(d) => {
                  setExportDpi(d);
                  if (state.loaded) {
                    studioApi.applyPatch(`DPI ${d}`, { layout: { dpi: d } }).then(setState).catch(() => {});
                  }
                }}
                onDownload3DAndSvg={(printWhite) => void handleDownload3DAndSvg(printWhite)}
                onDownloadPdf={(sheet, transparentBg, printWhite) => void handleDownloadPdf(sheet, transparentBg, printWhite)}
                onDownloadPptx={(printWhite) => void handleDownloadPptx(printWhite)}
                onRecordTurntable={handleRecordTurntable}
                onDownloadStandaloneHtml={handleDownloadStandaloneHtml}
                contactsDisabled={contactsDisabled}
                onContactsTable={handleContactsTable}
                onDownloadEscapeHatch={handleDownloadEscapeHatch}
                onCopyText={copyText}
              />
            )}
              </div>
            </>
          )}
            </div>
          </aside>
        )}
      </main>

      {/* Integrated Linear/Raycast Bottom AI Natural-Language Command Dock */}
      <footer className="relative h-12 shrink-0 bg-[var(--fm-bg-chrome)] border-t border-[var(--fm-border-hairline)] px-3.5 flex items-center gap-2.5 z-30 transition-colors duration-200">
        {/* Quick-prompt chips: frosted glass popover */}
        {nlFocused && !nlText.trim() && (
          <div className="fm-glass absolute bottom-[calc(100%+8px)] left-3.5 max-w-[calc(100%-28px)] z-40 inline-flex flex-wrap items-center gap-1.5 px-2.5 py-1.5 rounded-xl figmol-fade-in">
            <span className="fm-eyebrow mr-0.5">
              {lang === 'zh' ? '常用指令' : 'Try'}
            </span>
            {QUICK_PROMPTS.map((q) => (
              <button
                key={q.en}
                type="button"
                onMouseDown={(e) => e.preventDefault()}
                onClick={() => {
                  setNlText(lang === 'zh' ? q.zh : q.en);
                  document.getElementById('figmol-nl-input')?.focus();
                }}
                className="px-2.5 py-1 rounded-full bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] hover:border-[var(--fm-accent)] hover:text-[var(--fm-accent-ink)] text-[11px] font-medium text-[var(--fm-ink-secondary)] transition cursor-pointer"
              >
                {lang === 'zh' ? q.zh : q.en}
              </button>
            ))}
          </div>
        )}
        <form onSubmit={handleNlSubmit} className="flex-1 flex items-center min-w-0">
          <div className="flex-1 flex items-center gap-2 h-8 bg-[var(--fm-bg-subtle)] border border-[var(--fm-border-hairline)] focus-within:border-[var(--fm-accent)] focus-within:bg-[var(--fm-bg-surface)] focus-within:ring-3 focus-within:ring-[var(--fm-accent-ring)] rounded-xl pl-3 pr-1 transition min-w-0">
            <Sparkles className="w-3.5 h-3.5 text-[var(--fm-accent-ink)] shrink-0" />
            <input
              id="figmol-nl-input"
              data-testid="nl-input"
              value={nlText}
              onFocus={() => setNlFocused(true)}
              onBlur={() => window.setTimeout(() => setNlFocused(false), 120)}
              onChange={(e) => setNlText(e.target.value)}
              onKeyDown={(e) => {
                if (e.key === 'ArrowUp' && nlHistory.length > 0) {
                  e.preventDefault();
                  const nextIdx = Math.min(nlHistory.length - 1, nlHistIdxRef.current + 1);
                  nlHistIdxRef.current = nextIdx;
                  setNlText(nlHistory[nextIdx]);
                } else if (e.key === 'ArrowDown') {
                  e.preventDefault();
                  const nextIdx = nlHistIdxRef.current - 1;
                  nlHistIdxRef.current = nextIdx;
                  setNlText(nextIdx >= 0 ? nlHistory[nextIdx] : '');
                }
              }}
              placeholder={
                lang === 'zh'
                  ? `口语直接改图：如 "切换为 T6 环肽特写，600 DPI" 或 "Goodsell 插画风"`
                  : `Natural language edit: e.g. "Switch to T6 cyclic detail, 600 DPI"`
              }
              className="flex-1 bg-transparent text-xs text-[var(--fm-ink-primary)] placeholder:text-[var(--fm-ink-muted)] focus:outline-none min-w-0"
            />
            {nlText.trim() ? (
              <button
                type="submit"
                disabled={busy}
                className="h-6 px-2.5 rounded-lg bg-[var(--fm-accent)] hover:bg-[var(--fm-accent-hover)] text-white text-[11px] font-semibold disabled:opacity-40 transition cursor-pointer shrink-0"
              >
                {lang === 'zh' ? '↵ 执行' : '↵ Run'}
              </button>
            ) : (
              <kbd className="px-1.5 py-0.5 mr-1 rounded-md bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] fm-mono text-[10px] font-semibold text-[var(--fm-ink-muted)] shrink-0">
                {SHORTCUT_KEY}
              </kbd>
            )}
          </div>
        </form>

        {state?.loaded && (
          <div className="hidden md:flex items-center gap-2 pl-2.5 border-l border-[var(--fm-border-hairline)] shrink-0">
            <button
              onClick={() => setShowSeqStrip((v) => !v)}
              className={`px-2 py-1 rounded-md text-[11px] font-semibold border transition cursor-pointer ${
                showSeqStrip
                  ? 'bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] border-[var(--fm-accent)]/25'
                  : 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-secondary)] border-[var(--fm-border-hairline)] hover:text-[var(--fm-ink-primary)]'
              }`}
            >
              {lang === 'zh' ? '1D 序列' : '1D Seq'}
            </button>
            <span className="hidden lg:inline text-[10.5px] text-[var(--fm-ink-muted)] fm-mono">
              {lang === 'zh' ? '1–8 母版 · J/K 分诊 · R/F/M 视角' : '1–8 tpl · J/K triage · R/F/M'}
            </span>
          </div>
        )}
      </footer>

      {/* Fallback Frosted Status Toast when Welcome Screen or 2D-only Paper subview is active (3D canvas hidden) */}
      {toast && (!state?.loaded || (paperMode && hasSplit2DLayout && paperRightView === '2d')) && (
        <div
          data-testid="studio-toast"
          className="fm-glass fixed top-[60px] left-1/2 -translate-x-1/2 z-40 max-w-[calc(100vw-48px)] px-3 py-1.5 rounded-xl text-[var(--fm-ink-primary)] text-[11.5px] font-medium pointer-events-none figmol-fade-in whitespace-nowrap truncate flex items-center gap-2"
        >
          <span className="w-1.5 h-1.5 rounded-full bg-[var(--fm-accent)] shrink-0" />
          <span className="truncate">{toast}</span>
        </div>
      )}
    </div>
  );
}
