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
  Camera,
  Crosshair,
  Maximize2,
  Bookmark,
  Box,
  Trash2,
  Table2,
  Ruler,
  Lock,
  Unlock,
  Keyboard,
  History,
  Images,
  Tag,
  Atom,
  Pencil,
  RefreshCw,
  Pin,
} from 'lucide-react';
import { studioApi } from '../api/client';
import { MolstarCore } from '../viewport/MolstarCore';
import {
  CameraPose,
  HistoryItem,
  PickedAtomInfo,
  SavedScene,
  StudioStatePayload,
  TriageCandidate,
  TriageResponse,
} from '../types/studio';
import { InteractiveLabelOverlay } from './VectorOverlayStage';
import { Interactive2DPanel } from './Interactive2DPanel';
import { SequenceStrip } from './SequenceStrip';
import { BatchTriageDrawer } from './BatchTriageDrawer';
import { AppearanceDrawer } from './AppearanceDrawer';
import { StudioToolsDrawer, StudioToolTab } from './StudioToolsDrawer';

type ActiveDrawer = null | 'import' | 'style' | 'templates' | 'science' | 'triage' | 'studio' | 'export';


const IS_MAC =
  typeof navigator !== 'undefined' &&
  /Mac|iPhone|iPad/i.test((navigator as any).userAgentData?.platform || navigator.userAgent);
const SHORTCUT_KEY = IS_MAC ? '⌘K' : 'Ctrl+K';

const QUICK_PROMPTS: Array<{ zh: string; en: string }> = [
  { zh: '切换为 T2 3D+2D 双拼', en: 'Switch to T2 3D+2D split' },
  { zh: '结合表位表面', en: 'Epitope footprint surface' },
  { zh: '疏水表面 不透明度 0.9', en: 'Hydrophobic surface, opacity 0.9' },
  { zh: '隐藏水分子', en: 'Hide waters' },
  { zh: '色盲友好配色', en: 'Colorblind-safe palette' },
  { zh: '600 DPI 顶刊印刷', en: '600 DPI print' },
];

type Lang = 'zh' | 'en';

/** Default modification-advisor goal per UI language (swapped on language switch while untouched). */
const DEFAULT_MOD_GOAL: Record<Lang, string> = { zh: '半衰期延长', en: 'Extend half-life' };

/** Every user-visible StudioApp string, so switching to EN leaves zero Chinese behind. */
const STRINGS = {
  zh: {
    open: '打开',
    openedAs: (f: string, t: string) => `已载入 ${f} · ${t}`,
    openFailed: (m: string) => `打开失败: ${m}`,
    dropLoaded: (f: string) => `已拖入加载 ${f}`,
    importFailed: (m: string) => `导入失败: ${m}`,
    nlFailed: (m: string) => `指令执行失败: ${m}`,
    nlApplied: '已应用口语化指令',
    initHint: (m: string) => `初始化提示: ${m}`,
    renderHint: (m: string) => `渲染提示: ${m}`,
    measureStartHint: (l: string) => `测距起点: ${l}，请点击第二个原子`,
    measureFailed: (m: string) => `测距失败: ${m}`,
    measureDone: (a: string, b: string, d: string) => `测距: ${a} ↔ ${b} = ${d} Å`,
    copyFailed: (m: string) => `复制失败: ${m}`,
    htmlFailed: (m: string) => `HTML 导出失败: ${m}`,
    scriptFailed: (m: string) => `脚本导出失败: ${m}`,
    exportFailed: (m: string) => `导出失败: ${m}`,
    tplApplied: (n: string) => `已应用 ${n}`,
    tplSaved: (p: string) => `已保存模板至 ${p}`,
    alignOk: (r: string) => `已叠合对齐 · RMSD ${r} Å`,
    alignFailed: (m: string) => `叠合失败: ${m}`,
    clipboardBlocked: '剪贴板写入受限',
    // Drawer titles
    titleImport: '导入蛋白 / 多肽结构',
    titleTemplates: '顶刊论文出图母版 (T1–T8)',
    titleScience: '互作、透膜雷达与修饰顾问',
    titleExport: '出版级导出 · 离线 HTML · MCP',
    // Import drawer
    pdbOrPath: 'PDB / AlphaFold ID 或本地路径',
    pdbPlaceholder: '例如 1M17 / 5O45 / 本地 complex.cif 路径',
    dropZone: '点击上传或直接拖拽 .cif / .pdb 到画布',
    benchmarksTitle: '内置金标准算例（零等待实测）',
    openArrow: '打开 →',
    // Templates drawer
    paletteTitle: '学术配色色板',
    saveTplTitle: '把当前画风存为课题组 YAML 模板',
    saveTplPlaceholder: '例如 lab_jmc_cyclic',
    save: '保存',
    // Science drawer
    numbering: '残基编号体系',
    numberingAuth: 'auth (论文)',
    numberingLabel: 'label (AF3)',
    modAdvisorTitle: '本地已验证多肽修饰库顾问',
    modReadonly: (n: number) => `只读 · ${n} 条`,
    modGoalPlaceholder: '优化目标：半衰期 / 口服 / 环化…',
    modRisk: (r: string) => `风险: ${r}`,
    boltzBtn: '一键生成 Boltz-2 修饰共折叠 YAML',
    modEmpty: '点击 3D / 2D / 1D 中的任意残基，即可弹出界面体检与修饰推荐。',
    // Export drawer
    exportResTitle: '出版级分辨率 (透明 3D PNG + 同坐标 SVG)',
    dpiCommon: '(常用)',
    dpiPrint: '(顶刊印刷)',
    methodsTitle: '论文 Methods 判据段落（自动对齐阈值）',
    copy: '复制',
    cliTitle: '等价无头 CLI 命令',
    mcpTitle: '一键接入 WorkBuddy / Claude / Cursor MCP',
    mcpComment: '# 自动安全写入 ~/.workbuddy/mcp.json',
    // Scenes popover
    scenes: '机位',
    scenesTitle: '视觉机位书签',
    sceneUpdate: '更新为当前视角',
    sceneRename: '重命名',
    sceneDelete: '删除机位',
    sceneJump: '跳转到此机位',
    sceneEmpty: '手动转到满意的角度后保存，即可像 PyMOL scene F1/F2 一样 1 键来回切换。',
    sceneUpdated: (n: string) => `机位「${n}」已更新为当前视角`,
    // Residue micro action bar
    focus: '聚焦',
    sticks: '棒状',
    label: '标签',
    modAdvisor: '修饰顾问',
    measure: '测距',
    close: '关闭',
    sticksAdded: (r: string) => `已为 ${r} 创建棒状选区`,
    labelShown: (r: string) => `已显示 ${r} 的 3D 标签`,
    labelHidden: (r: string) => `已隐藏 ${r} 的 3D 标签`,
    // Shortcuts & history
    shortcutsTitle: '鼠标与键盘速查',
    mouseTitle: '鼠标',
    keyboardTitle: '键盘',
    historyTitle: '操作记录',
    historyEmpty: '暂无操作记录',
    historyJump: '回到这一步',
    undoTip: (r: string | null) => (r ? `撤销「${r}」(Ctrl+Z)` : '撤销 (Ctrl+Z)'),
    redoTip: (r: string | null) => (r ? `重做「${r}」(Ctrl+Y)` : '重做 (Ctrl+Y)'),
    duplicateLigandHint: '同链存在同名配体多个拷贝，已按残基编号区分',
  },
  en: {
    open: 'Open',
    openedAs: (f: string, t: string) => `Loaded ${f} · ${t}`,
    openFailed: (m: string) => `Open failed: ${m}`,
    dropLoaded: (f: string) => `Loaded ${f} by drag & drop`,
    importFailed: (m: string) => `Import failed: ${m}`,
    nlFailed: (m: string) => `Command failed: ${m}`,
    nlApplied: 'Natural-language edit applied',
    initHint: (m: string) => `Startup notice: ${m}`,
    renderHint: (m: string) => `Render notice: ${m}`,
    measureStartHint: (l: string) => `Measure start: ${l} — click a second atom`,
    measureFailed: (m: string) => `Measurement failed: ${m}`,
    measureDone: (a: string, b: string, d: string) => `Distance: ${a} ↔ ${b} = ${d} Å`,
    copyFailed: (m: string) => `Copy failed: ${m}`,
    htmlFailed: (m: string) => `HTML export failed: ${m}`,
    scriptFailed: (m: string) => `Script export failed: ${m}`,
    exportFailed: (m: string) => `Export failed: ${m}`,
    tplApplied: (n: string) => `Applied ${n}`,
    tplSaved: (p: string) => `Template saved to ${p}`,
    alignOk: (r: string) => `Superposed · RMSD ${r} Å`,
    alignFailed: (m: string) => `Superposition failed: ${m}`,
    clipboardBlocked: 'Clipboard write blocked',
    titleImport: 'Open Structure',
    titleTemplates: 'Publication Templates (T1–T8)',
    titleScience: 'Interactions, Radar & Mod Advisor',
    titleExport: 'Export · Offline HTML · MCP',
    pdbOrPath: 'PDB / AlphaFold ID or local path',
    pdbPlaceholder: 'e.g. 1M17 / 5O45 / local complex.cif path',
    dropZone: 'Click to upload, or drop a .cif / .pdb onto the canvas',
    benchmarksTitle: 'Bundled gold-standard benchmarks (instant, offline)',
    openArrow: 'Open →',
    paletteTitle: 'Journal palettes',
    saveTplTitle: 'Save current style as a lab YAML template',
    saveTplPlaceholder: 'e.g. lab_jmc_cyclic',
    save: 'Save',
    numbering: 'Residue numbering',
    numberingAuth: 'auth (paper)',
    numberingLabel: 'label (AF3)',
    modAdvisorTitle: 'Local verified peptide-modification advisor',
    modReadonly: (n: number) => `read-only · ${n} entries`,
    modGoalPlaceholder: 'Goal: half-life / oral / cyclization…',
    modRisk: (r: string) => `risk: ${r}`,
    boltzBtn: 'Generate Boltz-2 modified co-folding YAML',
    modEmpty: 'Click any residue in 3D / 2D / 1D to get an interface risk check and modification advice.',
    exportResTitle: 'Publication resolution (transparent 3D PNG + co-registered SVG)',
    dpiCommon: '(standard)',
    dpiPrint: '(print)',
    methodsTitle: 'Methods paragraph (thresholds auto-synced)',
    copy: 'Copy',
    cliTitle: 'Equivalent headless CLI',
    mcpTitle: 'Connect WorkBuddy / Claude / Cursor MCP',
    mcpComment: '# Safely writes ~/.workbuddy/mcp.json',
    scenes: 'Scenes',
    scenesTitle: 'Visual scene bookmarks',
    sceneUpdate: 'Update to current view',
    sceneRename: 'Rename',
    sceneDelete: 'Delete scene',
    sceneJump: 'Jump to this scene',
    sceneEmpty: 'Orbit to a view you like and save it — flip back any time, just like PyMOL scenes.',
    sceneUpdated: (n: string) => `Scene "${n}" updated to the current view`,
    focus: 'Focus',
    sticks: 'Sticks',
    label: 'Label',
    modAdvisor: 'Mod Advisor',
    measure: 'Measure',
    close: 'Close',
    sticksAdded: (r: string) => `Created a stick selection for ${r}`,
    labelShown: (r: string) => `3D label for ${r} shown`,
    labelHidden: (r: string) => `3D label for ${r} hidden`,
    shortcutsTitle: 'Mouse & keyboard controls',
    mouseTitle: 'Mouse',
    keyboardTitle: 'Keyboard',
    historyTitle: 'Action history',
    historyEmpty: 'No actions recorded yet',
    historyJump: 'Jump back to this step',
    undoTip: (r: string | null) => (r ? `Undo "${r}" (Ctrl+Z)` : 'Undo (Ctrl+Z)'),
    redoTip: (r: string | null) => (r ? `Redo "${r}" (Ctrl+Y)` : 'Redo (Ctrl+Y)'),
    duplicateLigandHint: 'Multiple copies of the same ligand on one chain — distinguished by residue number',
  },
} as const;

/** Map any template (built-in T1–T8 or custom YAML) onto a schematic archetype. */
function templateThumbKind(id: string, layoutMode: string): string {
  const m = /^T([1-8])\b/i.exec(id.trim());
  const byId: Record<string, string> = {
    '1': 'inset',
    '2': 'split2d',
    '3': 'esp',
    '4': 'superpose',
    '5': 'pae',
    '6': 'cyclic',
    '7': 'goodsell',
    '8': 'single',
  };
  if (m && byId[m[1]]) return byId[m[1]];
  const byMode: Record<string, string> = {
    overview_inset: 'inset',
    split_3d_2d: 'split2d',
    split_3d_pae: 'pae',
    superposition_compare: 'superpose',
    cyclic_detail: 'cyclic',
    single_3d: 'single',
  };
  return byMode[layoutMode] ?? 'single';
}

/** Crisp minimal inline schematics so every template card shows its panel layout at a glance. */
function TemplateThumb({ kind, active }: { kind: string; active: boolean }) {
  const frame = active ? '#0284C7' : '#CBD5E1';
  const fill = active ? '#E0F2FE' : '#F1F5F9';
  const ink = active ? '#0369A1' : '#94A3B8';
  const box = (x: number, y: number, w: number, h: number, f = fill) => (
    <rect x={x} y={y} width={w} height={h} rx={2.5} fill={f} stroke={frame} strokeWidth={1} />
  );
  return (
    <svg viewBox="0 0 64 40" className="w-full h-[40px]" aria-hidden="true">
      {kind === 'inset' && (
        <>
          {box(2, 2, 26, 36)}
          {box(31, 2, 31, 36)}
          <rect x={9} y={13} width={12} height={12} rx={1.5} fill="none" stroke={ink} strokeWidth={1.2} strokeDasharray="2,1.6" />
          <circle cx={46} cy={20} r={9} fill="none" stroke={ink} strokeWidth={1.4} />
        </>
      )}
      {kind === 'split2d' && (
        <>
          {box(2, 2, 30, 36)}
          {box(34, 2, 28, 36, '#FFFFFF')}
          <circle cx={17} cy={20} r={9} fill="none" stroke={ink} strokeWidth={1.4} />
          <circle cx={44} cy={14} r={3} fill="none" stroke={ink} strokeWidth={1.1} />
          <circle cx={54} cy={25} r={3} fill="none" stroke={ink} strokeWidth={1.1} />
          <line x1={46.5} y1={16.5} x2={51.5} y2={22.5} stroke={ink} strokeWidth={1} strokeDasharray="2,1.4" />
        </>
      )}
      {kind === 'esp' && (
        <>
          {box(2, 2, 60, 36)}
          <defs>
            <linearGradient id="figmol-esp-thumb" x1="0" y1="0" x2="1" y2="0">
              <stop offset="0%" stopColor="#DC2626" stopOpacity={active ? 0.85 : 0.45} />
              <stop offset="50%" stopColor="#F8FAFC" />
              <stop offset="100%" stopColor="#2563EB" stopOpacity={active ? 0.85 : 0.45} />
            </linearGradient>
          </defs>
          <circle cx={32} cy={20} r={12} fill="url(#figmol-esp-thumb)" stroke={frame} strokeWidth={1} />
        </>
      )}
      {kind === 'superpose' && (
        <>
          {box(2, 2, 60, 36)}
          <circle cx={27} cy={20} r={11} fill="none" stroke={ink} strokeWidth={1.4} />
          <circle cx={38} cy={20} r={11} fill="none" stroke={ink} strokeWidth={1.4} strokeDasharray="3,2" />
        </>
      )}
      {kind === 'pae' && (
        <>
          {box(2, 2, 30, 36)}
          {box(34, 2, 28, 36, '#FFFFFF')}
          <circle cx={17} cy={20} r={9} fill="none" stroke={ink} strokeWidth={1.4} />
          {[0, 1, 2, 3].map((r) =>
            [0, 1, 2, 3].map((c) => (
              <rect
                key={`${r}-${c}`}
                x={37 + c * 6}
                y={8 + r * 6}
                width={5}
                height={5}
                fill={ink}
                opacity={r === c ? 0.8 : 0.18 + 0.14 * Math.abs(r - c)}
              />
            )),
          )}
        </>
      )}
      {kind === 'cyclic' && (
        <>
          {box(2, 2, 30, 36)}
          {box(34, 2, 28, 36, '#FFFFFF')}
          <circle cx={17} cy={20} r={9} fill="none" stroke={ink} strokeWidth={1.4} />
          <circle cx={48} cy={20} r={8} fill="none" stroke={ink} strokeWidth={1.4} strokeDasharray="3.2,2.2" />
        </>
      )}
      {kind === 'goodsell' && (
        <>
          {box(2, 2, 60, 36)}
          {[
            [24, 16, 6],
            [33, 13, 5],
            [40, 20, 6.5],
            [28, 25, 5.5],
            [36, 28, 4.5],
          ].map(([cx, cy, r], i) => (
            <circle key={i} cx={cx} cy={cy} r={r} fill={ink} opacity={0.22 + i * 0.09} stroke={frame} strokeWidth={0.9} />
          ))}
        </>
      )}
      {kind === 'single' && (
        <>
          {box(19, 2, 26, 36)}
          <circle cx={32} cy={20} r={9} fill="none" stroke={ink} strokeWidth={1.5} />
          <circle cx={32} cy={20} r={3.2} fill={ink} opacity={0.35} />
        </>
      )}
    </svg>
  );
}

/** Perceptual luminance test so overlays stay crisp on both porcelain and #0F172A canvases. */
function isDarkHex(hex?: string | null): boolean {
  if (!hex) return false;
  const c = hex.replace('#', '').trim();
  if (!/^[0-9a-fA-F]{6}$/.test(c)) return false;
  const r = parseInt(c.slice(0, 2), 16) / 255;
  const g = parseInt(c.slice(2, 4), 16) / 255;
  const b = parseInt(c.slice(4, 6), 16) / 255;
  return 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.45;
}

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
  const drawerRef = useRef<ActiveDrawer>(null);
  const [nlText, setNlText] = useState('');
  const [toast, setToast] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);
  const [pdbInput, setPdbInput] = useState('');
  const [saveName, setSaveName] = useState('');
  const [exportDpi, setExportDpi] = useState<number>(300);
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

  const t = STRINGS[lang];

  const flash = useCallback((msg: string) => {
    setToast(msg);
    window.setTimeout(() => setToast((cur) => (cur === msg ? null : cur)), 3800);
  }, []);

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
        studioApi.undo().then(setState).catch(() => {});
      } else if ((e.ctrlKey || e.metaKey) && (e.key.toLowerCase() === 'y' || (e.shiftKey && e.key.toLowerCase() === 'z'))) {
        if (inInput) return;
        e.preventDefault();
        studioApi.redo().then(setState).catch(() => {});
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
          const list = triageData.candidates;
          const curIdx = list.findIndex((c) => c.path === activeCandPath);
          const nextIdx =
            e.key.toLowerCase() === 'j'
              ? (curIdx + 1) % list.length
              : (curIdx - 1 + list.length) % list.length;
          const cand = list[nextIdx];
          if (cand) {
            reframeRef.current = true;
            liveCameraRef.current = null;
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
          color: '#F59E0B',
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

  const handleDownload3DAndSvg = async () => {
    if (!state?.loaded || !primaryCoreRef.current) return;
    setBusy(true);
    try {
      // FIXED: state.layout_pixels is already computed at state.spec.layout.dpi (avoid 2x double-scaling at 600 DPI!)
      const scale = exportDpi / (state.spec.layout.dpi || 300);
      const totalW = Math.round((state.layout_pixels?.width ?? 1400) * scale);
      const totalH = Math.round((state.layout_pixels?.height ?? 800) * scale);
      const pBox = state.layout_pixels?.panels?.primary;
      const oBox = state.layout_pixels?.panels?.overview;
      const pW = pBox ? Math.round(pBox[2] * scale) : totalW;
      const pH = pBox ? Math.round(pBox[3] * scale) : totalH;
      const pX = pBox ? Math.round(pBox[0] * scale) : 0;
      const pY = pBox ? Math.round(pBox[1] * scale) : 0;

      // Project anchors through export-aspect-matched Camera so PNG and SVG align pixel-for-pixel!
      const b64 = await primaryCoreRef.current.capturePNG(pW, pH, true);
      const proj = primaryCoreRef.current.projectAnchorsForExport(state.anchors_3d ?? {}, pW, pH);

      // In T1_overview_inset, also render mvs_overview into Panel (a) so Panel (a) is NEVER blank white!
      let b64Ov: string | null = null;
      let projOv: Record<string, number[]> | undefined;
      let insetBoxPx: number[] | undefined;
      if (oBox && state.mvs_overview && state.mvs_primary) {
        const oW = Math.round(oBox[2] * scale);
        const oH = Math.round(oBox[3] * scale);
        const savedPose = primaryCoreRef.current.getCameraState() ?? liveCameraRef.current;
        try {
          mvsLoadingRef.current = true;
          await primaryCoreRef.current.loadMVS(state.mvs_overview, state.spec.postprocessing, true, null);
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
          // Always restore researcher's primary MVS & live camera pose even if overview capture threw!
          await primaryCoreRef.current.loadMVS(state.mvs_primary, state.spec.postprocessing, false, savedPose).catch(() => {});
          mvsLoadingRef.current = false;
        }
      }

      const { svg } = await studioApi.computeOverlaySvg({
        projected_primary: proj,
        projected_overview: projOv,
        inset_box_px: insetBoxPx,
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
        if (b64Ov && oBox) {
          const imgOv = await loadImg(`data:image/png;base64,${b64Ov}`);
          ctx.drawImage(imgOv, Math.round(oBox[0] * scale), Math.round(oBox[1] * scale), Math.round(oBox[2] * scale), Math.round(oBox[3] * scale));
        }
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
      window.setTimeout(() => URL.revokeObjectURL(url), 10000);
      flash(
        lang === 'zh'
          ? `已导出完整 a+b 合成论文图 PNG + 同坐标矢量 SVG (${exportDpi} DPI)`
          : `Exported complete a+b composite PNG + editable SVG (${exportDpi} DPI)`,
      );
    } catch (e: any) {
      flash(t.exportFailed(e.message));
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
  const handleContactsTable = async (fmt: 'markdown' | 'csv') => {
    if (!state?.loaded) return;
    setBusy(true);
    try {
      const text = await studioApi.exportContactsTable(fmt);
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
      flash(t.exportFailed(e.message));
    } finally {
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

  const isDarkCanvas = isDarkHex(state?.spec.postprocessing.background);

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
            {lang === 'zh' ? '选片台' : 'Triage'}
          </button>

          <button
            data-testid="btn-studio-tools"
            onClick={() => setDrawer(drawer === 'studio' ? null : 'studio')}
            className={`px-2.5 py-1.5 rounded-lg text-xs font-medium flex items-center gap-1.5 transition cursor-pointer shrink-0 ${
              drawer === 'studio' ? 'bg-slate-900 text-white' : 'text-slate-700 hover:bg-slate-100'
            }`}
          >
            <ShieldCheck className="w-3.5 h-3.5" />
            {lang === 'zh' ? '体检·成药·环肽' : 'Studio'}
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
            title={t.undoTip(activeHistoryItem?.reason ?? null)}
            data-testid="btn-undo"
            disabled={!state?.history.can_undo}
            onClick={() => studioApi.undo().then(setState)}
            className="p-1.5 rounded-lg text-slate-600 hover:bg-slate-100 disabled:opacity-30 cursor-pointer"
          >
            <Undo2 className="w-3.5 h-3.5" />
          </button>
          <button
            title={t.redoTip(redoHistoryItem?.reason ?? null)}
            data-testid="btn-redo"
            disabled={!state?.history.can_redo}
            onClick={() => studioApi.redo().then(setState)}
            className="p-1.5 rounded-lg text-slate-600 hover:bg-slate-100 disabled:opacity-30 cursor-pointer"
          >
            <Redo2 className="w-3.5 h-3.5" />
          </button>
          <div className="relative">
            <button
              data-testid="btn-history"
              title={t.historyTitle}
              disabled={!state?.loaded}
              onClick={() => {
                setHistoryOpen((v) => !v);
                setShortcutsOpen(false);
              }}
              className={`p-1.5 rounded-lg cursor-pointer disabled:opacity-30 transition-colors ${
                historyOpen ? 'bg-slate-900 text-white' : 'text-slate-600 hover:bg-slate-100'
              }`}
            >
              <History className="w-3.5 h-3.5" />
            </button>
            {historyOpen && (
              <>
                <div className="fixed inset-0 z-40" onClick={() => setHistoryOpen(false)} />
                <div
                  data-testid="history-popover"
                  className="absolute right-0 top-[calc(100%+8px)] z-50 w-[286px] max-h-[62vh] overflow-y-auto rounded-xl bg-white border border-slate-200 shadow-xl p-1.5 figmol-fade-in"
                >
                  <div className="px-2 py-1 text-[10.5px] font-semibold uppercase tracking-[0.12em] text-slate-400">
                    {t.historyTitle}
                  </div>
                  {historyItems.length === 0 ? (
                    <p className="px-2 py-3 text-[11px] text-slate-400">{t.historyEmpty}</p>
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
                          h.active ? 'bg-sky-50 text-sky-900 font-semibold' : 'text-slate-600 hover:bg-slate-50'
                        }`}
                      >
                        <span
                          className={`w-1.5 h-1.5 rounded-full shrink-0 ${h.active ? 'bg-sky-500' : 'bg-slate-300'}`}
                        />
                        <span className="truncate flex-1">{h.reason}</span>
                        <span className="text-[9.5px] text-slate-400 shrink-0 font-mono">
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
              className={`p-1.5 rounded-lg cursor-pointer transition-colors ${
                shortcutsOpen ? 'bg-slate-900 text-white' : 'text-slate-600 hover:bg-slate-100'
              }`}
            >
              <Keyboard className="w-3.5 h-3.5" />
            </button>
            {shortcutsOpen && (
              <>
                <div className="fixed inset-0 z-40" onClick={() => setShortcutsOpen(false)} />
                <div
                  data-testid="shortcuts-popover"
                  className="absolute right-0 top-[calc(100%+8px)] z-50 w-[324px] rounded-xl bg-white border border-slate-200 shadow-xl p-3 figmol-fade-in"
                >
                  <div className="flex items-center justify-between mb-2">
                    <span className="text-xs font-bold text-slate-900">{t.shortcutsTitle}</span>
                    <button
                      onClick={() => setShortcutsOpen(false)}
                      className="p-0.5 rounded text-slate-400 hover:text-slate-700 cursor-pointer"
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
                    <div key={grp.title} className="mb-2 last:mb-0">
                      <div className="text-[10px] font-semibold uppercase tracking-[0.12em] text-slate-400 mb-1">
                        {grp.title}
                      </div>
                      <div className="space-y-0.5">
                        {grp.rows.map(([k, v]) => (
                          <div key={k} className="flex items-center gap-2 text-[11.5px]">
                            <kbd className="shrink-0 min-w-[52px] text-center px-1.5 py-0.5 rounded-md bg-slate-100 border border-slate-200 font-mono text-[10.5px] font-semibold text-slate-700">
                              {k}
                            </kbd>
                            <span className="text-slate-600 truncate">{v}</span>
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
            className="p-1.5 rounded-lg text-slate-600 hover:bg-slate-100 cursor-pointer transition-colors"
          >
            <RotateCcw className="w-3.5 h-3.5" />
          </button>
          <button
            data-testid="btn-copy-hd"
            disabled={!state?.loaded}
            title={lang === 'zh' ? '复制当前 3D 视角 2× 高清图到剪贴板 (Ctrl+Shift+C)' : 'Copy 2× HD view to clipboard (Ctrl+Shift+C)'}
            onClick={handleCopyHdPng}
            className="px-2 py-1.5 mr-1 rounded-lg text-xs font-medium text-slate-700 hover:bg-slate-100 disabled:opacity-30 flex items-center gap-1.5 cursor-pointer transition-colors"
          >
            <Camera className="w-3.5 h-3.5" />
            <span className="hidden xl:inline">{lang === 'zh' ? '复制高清图' : 'Copy HD'}</span>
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
              className="relative h-full min-w-0 overflow-hidden transition-colors duration-200"
              style={{
                width: showSplit2D ? `${splitPct}%` : '100%',
                backgroundColor: state?.loaded ? state.spec.postprocessing.background || '#FFFFFF' : '#FFFFFF',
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

            {/* Floating Quick-Viewpoint HUD (PyMOL-level control, near-zero visual footprint) */}
            {state?.loaded && (
              <div className="absolute bottom-3 left-3 z-20 flex flex-col items-start gap-1.5 max-w-[calc(100%-24px)] figmol-fade-in">
                {savedScenes.length > 0 && (
                  <div className="relative">
                    <button
                      data-testid="btn-scenes"
                      onClick={() => setScenesOpen((v) => !v)}
                      className={`inline-flex items-center gap-1.5 pl-2 pr-2.5 py-1 rounded-full border text-[11px] font-semibold backdrop-blur-md cursor-pointer transition ${
                        scenesOpen
                          ? 'bg-sky-600 text-white border-sky-600'
                          : isDarkCanvas
                            ? 'bg-slate-900/75 border-white/15 text-slate-100 hover:border-sky-400/70'
                            : 'bg-white/88 border-slate-200 text-slate-700 hover:border-sky-400'
                      }`}
                      title={t.scenesTitle}
                    >
                      <Images className="w-3.5 h-3.5" />
                      {t.scenes} ({savedScenes.length})
                    </button>
                    {scenesOpen && (
                      <>
                        <div className="fixed inset-0 z-30" onClick={() => setScenesOpen(false)} />
                        <div
                          data-testid="scenes-popover"
                          className="absolute bottom-[calc(100%+8px)] left-0 z-40 w-[268px] max-h-[56vh] overflow-y-auto rounded-xl bg-white/97 backdrop-blur-md border border-slate-200 shadow-xl p-2 space-y-1.5 figmol-fade-in"
                        >
                          <div className="flex items-center justify-between px-0.5">
                            <span className="text-[10.5px] font-semibold uppercase tracking-[0.12em] text-slate-400">
                              {t.scenesTitle}
                            </span>
                            <button
                              onClick={() => setScenesOpen(false)}
                              className="p-0.5 rounded text-slate-400 hover:text-slate-700 cursor-pointer"
                            >
                              <X className="w-3.5 h-3.5" />
                            </button>
                          </div>
                          {savedScenes.map((sc, i) => (
                            <div
                              key={sc.id}
                              className="group rounded-lg border border-slate-200 bg-white hover:border-sky-300 transition overflow-hidden"
                            >
                              <div className="flex items-stretch gap-2">
                                <button
                                  onClick={() => handleApplyScene(sc)}
                                  title={t.sceneJump}
                                  className="shrink-0 cursor-pointer"
                                >
                                  {sc.thumbnail ? (
                                    <img src={sc.thumbnail} alt="" className="w-[74px] h-[46px] object-cover" />
                                  ) : (
                                    <div className="w-[74px] h-[46px] bg-slate-100 flex items-center justify-center text-[10px] font-bold text-slate-400">
                                      {i + 1}
                                    </div>
                                  )}
                                </button>
                                <div className="flex-1 min-w-0 py-1.5 pr-1.5 flex flex-col justify-between">
                                  {sceneRenameId === sc.id ? (
                                    <input
                                      autoFocus
                                      value={sceneRenameDraft}
                                      onChange={(e) => setSceneRenameDraft(e.target.value)}
                                      onBlur={() => handleRenameScene(sc.id, sceneRenameDraft)}
                                      onKeyDown={(e) => {
                                        if (e.key === 'Enter') handleRenameScene(sc.id, sceneRenameDraft);
                                        if (e.key === 'Escape') setSceneRenameId(null);
                                      }}
                                      className="w-full px-1.5 py-0.5 rounded border border-sky-400 text-[11.5px] font-semibold text-slate-800 focus:outline-none"
                                    />
                                  ) : (
                                    <button
                                      onClick={() => handleApplyScene(sc)}
                                      title={t.sceneJump}
                                      className="text-left text-[11.5px] font-semibold text-slate-800 truncate cursor-pointer hover:text-sky-700"
                                    >
                                      {sc.name}
                                    </button>
                                  )}
                                  <div className="flex items-center gap-0.5">
                                    <button
                                      onClick={() => void handleUpdateScene(sc)}
                                      title={t.sceneUpdate}
                                      className="p-1 rounded text-slate-400 hover:text-sky-700 hover:bg-sky-50 cursor-pointer"
                                    >
                                      <RefreshCw className="w-3 h-3" />
                                    </button>
                                    <button
                                      onClick={() => {
                                        setSceneRenameId(sc.id);
                                        setSceneRenameDraft(sc.name);
                                      }}
                                      title={t.sceneRename}
                                      className="p-1 rounded text-slate-400 hover:text-slate-800 hover:bg-slate-100 cursor-pointer"
                                    >
                                      <Pencil className="w-3 h-3" />
                                    </button>
                                    <button
                                      onClick={() => handleApplyScene(sc)}
                                      title={t.sceneJump}
                                      className="p-1 rounded text-slate-400 hover:text-sky-700 hover:bg-sky-50 cursor-pointer"
                                    >
                                      <Pin className="w-3 h-3" />
                                    </button>
                                    <button
                                      onClick={() => handleDeleteScene(sc.id)}
                                      title={t.sceneDelete}
                                      className="p-1 rounded text-slate-400 hover:text-rose-600 hover:bg-rose-50 cursor-pointer ml-auto"
                                    >
                                      <Trash2 className="w-3 h-3" />
                                    </button>
                                  </div>
                                </div>
                              </div>
                            </div>
                          ))}
                        </div>
                      </>
                    )}
                  </div>
                )}

                <div
                  data-testid="viewport-hud"
                  className={`flex items-center gap-0.5 p-1 rounded-xl border shadow-sm backdrop-blur-md transition ${
                    isDarkCanvas ? 'bg-slate-900/65 border-white/12' : 'bg-white/85 border-slate-200/90'
                  }`}
                >
                  {[
                    { key: 'focus', icon: Crosshair, label: lang === 'zh' ? '口袋聚焦' : 'Pocket', hint: 'F', fn: handlePocketFocus, active: false },
                    { key: 'overview', icon: Maximize2, label: lang === 'zh' ? '全景' : 'Overview', hint: 'R', fn: handleResetView, active: false },
                    {
                      key: 'ortho',
                      icon: Box,
                      label: lang === 'zh' ? '正交' : 'Ortho',
                      hint: '',
                      fn: handleToggleOrtho,
                      active: (state.spec.postprocessing.camera_mode ?? 'perspective') === 'orthographic',
                    },
                    {
                      key: 'measure',
                      icon: Ruler,
                      label: lang === 'zh' ? '测距' : 'Measure',
                      hint: 'M',
                      fn: () => setMeasureMode((v) => !v),
                      active: measureMode,
                    },
                    { key: 'copy', icon: Camera, label: lang === 'zh' ? '复制高清图' : 'Copy PNG', hint: '⇧C', fn: handleCopyHdPng, active: false },
                    {
                      key: 'scene',
                      icon: Bookmark,
                      label: lang === 'zh' ? '保存机位' : 'Save Scene',
                      hint: '',
                      fn: () => {
                        void handleSaveScene().then(() => setScenesOpen(true));
                      },
                      active: scenesOpen,
                    },
                  ].map(({ key, icon: Icon, label, hint, fn, active }) => (
                    <button
                      key={key}
                      data-testid={`hud-${key}`}
                      onClick={fn}
                      title={hint ? `${label} · ${hint}` : label}
                      className={`group/hud relative px-2 py-1.5 rounded-lg flex items-center gap-1.5 text-[11px] font-semibold cursor-pointer transition-colors ${
                        active
                          ? key === 'measure'
                            ? 'bg-rose-600 text-white'
                            : 'bg-sky-600 text-white'
                          : isDarkCanvas
                            ? 'text-slate-200 hover:bg-white/12'
                            : 'text-slate-600 hover:bg-slate-900/[0.06] hover:text-slate-900'
                      }`}
                    >
                      <Icon className="w-3.5 h-3.5" />
                      <span className="hidden 2xl:inline">{label}</span>
                    </button>
                  ))}
                </div>
              </div>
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
              <div
                data-testid="residue-action-bar"
                className={`absolute bottom-14 left-1/2 -translate-x-1/2 z-30 flex items-center gap-0.5 p-1 pl-2.5 rounded-full border shadow-lg backdrop-blur-md figmol-fade-in w-max max-w-[calc(100%-24px)] overflow-x-auto ${
                  isDarkCanvas ? 'bg-slate-900/88 border-white/15' : 'bg-white/95 border-slate-200'
                }`}
              >
                <span
                  className={`text-[11.5px] font-bold font-mono mr-1 shrink-0 ${
                    isDarkCanvas ? 'text-slate-100' : 'text-slate-900'
                  }`}
                >
                  {residueDisplay(activeResidue.chain, activeResidue.authSeq, activeResidue.icode, activeResidue.resname)}
                </span>
                {[
                  {
                    key: 'focus',
                    icon: Crosshair,
                    label: t.focus,
                    fn: () =>
                      primaryCoreRef.current?.focusResidue(
                        activeResidue.chain,
                        activeResidue.authSeq,
                        activeResidue.icode,
                        activeResidue.coord,
                      ),
                  },
                  {
                    key: 'sticks',
                    icon: Atom,
                    label: t.sticks,
                    fn: () =>
                      void handleResidueSticks(
                        activeResidue.chain,
                        activeResidue.authSeq,
                        activeResidue.icode,
                        activeResidue.resname,
                      ),
                  },
                  {
                    key: 'label',
                    icon: Tag,
                    label: t.label,
                    fn: () =>
                      void handleResidueLabel(
                        activeResidue.chain,
                        activeResidue.authSeq,
                        activeResidue.icode,
                        activeResidue.resname,
                      ),
                  },
                  {
                    key: 'mod',
                    icon: FlaskConical,
                    label: t.modAdvisor,
                    fn: () => {
                      setDrawer('science');
                      void runModAdvisor(activeResidue.chain, activeResidue.authSeq);
                    },
                  },
                  {
                    key: 'measure',
                    icon: Ruler,
                    label: t.measure,
                    fn: () => {
                      setMeasureMode(true);
                      if (activeResidue.coord) primaryCoreRef.current?.focusPoint(activeResidue.coord, 9.0);
                    },
                  },
                ].map(({ key, icon: Icon, label, fn }) => (
                  <button
                    key={key}
                    data-testid={`residue-action-${key}`}
                    onClick={fn}
                    title={label}
                    className={`px-2 py-1 rounded-full flex items-center gap-1 text-[11px] font-semibold whitespace-nowrap shrink-0 cursor-pointer transition-colors ${
                      isDarkCanvas ? 'text-slate-200 hover:bg-white/12' : 'text-slate-600 hover:bg-slate-900/[0.06] hover:text-slate-900'
                    }`}
                  >
                    <Icon className="w-3.5 h-3.5 shrink-0" />
                    <span className="hidden lg:inline whitespace-nowrap">{label}</span>
                  </button>
                ))}
                <button
                  data-testid="residue-action-close"
                  onClick={() => {
                    setActiveResidue(null);
                    primaryCoreRef.current?.highlightResidue(null);
                  }}
                  title={t.close}
                  className={`p-1.5 rounded-full cursor-pointer transition-colors ${
                    isDarkCanvas ? 'text-slate-400 hover:text-white hover:bg-white/12' : 'text-slate-400 hover:text-slate-900 hover:bg-slate-100'
                  }`}
                >
                  <X className="w-3.5 h-3.5" />
                </button>
              </div>
            )}

            {/* Clean Welcome Overlay when no structure loaded yet */}
            {!state?.loaded && (
              <div className="figmol-welcome absolute inset-0 z-20 flex flex-col items-center justify-center px-6">
                <div className="max-w-xl w-full text-center space-y-5 figmol-fade-in">
                  <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-white/80 border border-sky-200/80 text-sky-700 text-[11.5px] font-medium shadow-2xs backdrop-blur-sm">
                    <ShieldCheck className="w-3.5 h-3.5" />
                    {lang === 'zh'
                      ? '坐标与序列纯本地处理 · 绝不上传云端（输入 4 位 PDB ID 时仅请求该公开编号）'
                      : 'Coordinates stay 100% local — only a 4-char public PDB ID is ever fetched'}
                  </div>
                  <h1 className="text-[2rem] leading-[1.18] font-semibold tracking-[-0.02em] text-slate-900 text-balance">
                    {lang === 'zh' ? '拖入蛋白结构，一句口语直出顶刊配图' : 'Drop a structure. Speak one sentence. Get a journal figure.'}
                  </h1>
                  <p className="text-[13px] text-slate-500 leading-relaxed max-w-lg mx-auto">
                    {lang === 'zh'
                      ? '支持 PDB / mmCIF / Boltz-2 / AlphaFold 3，内置 8 套 Nature · JMC 论文母版、3D+2D 联动矢量互作图、结合表位表面、可写 YAML 模板与 WorkBuddy MCP 直连。'
                      : 'PDB / mmCIF / Boltz-2 / AlphaFold 3 · 8 Nature-grade templates · linked 3D+2D vector interaction maps · epitope footprint surfaces · YAML recipes · MCP.'}
                  </p>

                  <div className="flex items-center justify-center gap-2 pt-2">
                    <input
                      value={pdbInput}
                      onChange={(e) => setPdbInput(e.target.value)}
                      placeholder={lang === 'zh' ? '输入本地 .cif/.pdb 路径，或 4 位公开 PDB ID...' : 'Local .cif/.pdb path, or a 4-char PDB ID...'}
                      className="w-76 px-3.5 py-2.5 rounded-xl border border-slate-200 bg-white/90 text-sm shadow-2xs transition focus:outline-none focus:border-sky-400 focus:ring-4 focus:ring-sky-500/12"
                      onKeyDown={(e) => e.key === 'Enter' && pdbInput.trim() && handleOpen(pdbInput.trim())}
                    />
                    <button
                      onClick={() => pdbInput.trim() && handleOpen(pdbInput.trim())}
                      className="px-4 py-2.5 rounded-xl bg-slate-900 text-white text-sm font-medium shadow-2xs hover:bg-slate-800 active:scale-[0.985] transition cursor-pointer"
                    >
                      {lang === 'zh' ? '秒开查看' : 'Open'}
                    </button>
                  </div>

                  {benchmarks.length > 0 && (
                    <div className="pt-3">
                      <div className="text-[10.5px] font-semibold uppercase tracking-[0.14em] text-slate-400 mb-2.5">
                        {lang === 'zh' ? '本地预置金标准算例（纯离线，零联网）' : 'Bundled gold-standard benchmarks (fully offline)'}
                      </div>
                      <div className="flex flex-wrap justify-center gap-2">
                        {benchmarks.map((b) => (
                          <button
                            key={b.name}
                            onClick={() => handleOpen(b.path)}
                            className="px-3 py-1.5 rounded-xl bg-white/90 border border-slate-200 hover:border-sky-400 hover:text-sky-700 hover:-translate-y-px text-xs font-medium text-slate-700 shadow-2xs transition cursor-pointer"
                          >
                            {b.name}
                          </button>
                        ))}
                      </div>
                    </div>
                  )}

                  <div className="pt-1 text-[10.5px] text-slate-400">
                    {lang === 'zh'
                      ? `快捷键：${SHORTCUT_KEY} 口语改图 · 1–8 切母版 · R 重置视角 · F 聚焦口袋 · M 测距`
                      : `Shortcuts: ${SHORTCUT_KEY} prompt · 1–8 templates · R reset · F focus pocket · M measure`}
                  </div>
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
              onSuperposeCandidate={handleSuperposeCandidate}
              onDiffCandidate={(cand) => {
                setStudioDiffTarget(cand.path);
                setStudioTab('diff');
                setDrawer('studio');
              }}
              onClose={() => setDrawer(null)}
            />
          ) : drawer === 'studio' && state ? (
            <StudioToolsDrawer
              state={state}
              lang={lang}
              initialTab={studioTab}
              initialDiffTarget={studioDiffTarget}
              benchmarks={benchmarks}
              onFocusResidue={(ch, seq, coord) => handleFocusResidue(ch, seq, coord)}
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
            <button onClick={() => setDrawer(null)} className="p-1 rounded-lg hover:bg-slate-100 text-slate-500 cursor-pointer">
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
                            ? 'bg-sky-50/70 border-sky-500 ring-1 ring-sky-500/25'
                            : 'bg-white border-slate-200 hover:border-sky-300 hover:-translate-y-px hover:shadow-2xs'
                        }`}
                      >
                        <div className="rounded-lg overflow-hidden bg-white border border-slate-100 mb-1.5">
                          <TemplateThumb kind={kind} active={active} />
                        </div>
                        <div className="flex items-center gap-1.5 min-w-0">
                          <span
                            className={`shrink-0 px-1 py-0.5 rounded text-[9.5px] font-extrabold tracking-wide ${
                              active ? 'bg-sky-600 text-white' : 'bg-slate-100 text-slate-500'
                            }`}
                          >
                            {code}
                          </span>
                          <span
                            className={`text-[11.5px] font-semibold truncate ${active ? 'text-sky-950' : 'text-slate-800'}`}
                          >
                            {(lang === 'zh' ? tpl.name_zh : tpl.name).replace(/^T\d+\s*[·.\-]?\s*/, '')}
                          </span>
                        </div>
                        <p className="text-[10px] text-slate-400 mt-0.5 leading-snug line-clamp-2">{desc}</p>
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
                  <div className="space-y-2 p-2.5 rounded-xl border border-slate-200/80 bg-slate-50/70">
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
                            const active = (state.spec.receptor_chain ?? '') === ch.auth_asym_id;
                            return (
                              <button
                                key={`rec-${ch.auth_asym_id}`}
                                data-testid={`receptor-${ch.auth_asym_id}`}
                                onClick={() => {
                                  // A chain can never be its own binding partner: swap the roles instead.
                                  const updates: Record<string, any> = { receptor_chain: ch.auth_asym_id };
                                  if (!state.spec.partner_resname && state.spec.partner_chain === ch.auth_asym_id) {
                                    updates.partner_chain = state.spec.receptor_chain;
                                  }
                                  studioApi
                                    .applyPatch(`Receptor chain ${ch.auth_asym_id}`, updates)
                                    .then((s) => {
                                      setState(s);
                                      flash(lang === 'zh' ? `受体切换为链 ${ch.auth_asym_id}` : `Receptor → chain ${ch.auth_asym_id}`);
                                    })
                                    .catch((e) => flash(e.message));
                                }}
                                className={`px-2 py-1 rounded-lg border text-[11px] font-semibold cursor-pointer transition ${
                                  active
                                    ? 'bg-slate-900 text-white border-slate-900'
                                    : 'bg-white text-slate-600 border-slate-200 hover:border-slate-300'
                                }`}
                              >
                                {ch.auth_asym_id}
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
                            const active =
                              (state.spec.partner_chain ?? '') === ch.auth_asym_id && !state.spec.partner_resname;
                            return (
                              <button
                                key={`par-${ch.auth_asym_id}`}
                                data-testid={`partner-${ch.auth_asym_id}`}
                                onClick={() => {
                                  const updates: Record<string, any> = {
                                    partner_chain: ch.auth_asym_id,
                                    partner_resname: null,
                                  };
                                  if (state.spec.receptor_chain === ch.auth_asym_id) {
                                    // Swap roles rather than analysing a chain against itself.
                                    const fallback =
                                      (state.spec.partner_chain && state.spec.partner_chain !== ch.auth_asym_id
                                        ? state.spec.partner_chain
                                        : state.inspect?.chains.find(
                                            (o) => o.polymer_length > 0 && o.auth_asym_id !== ch.auth_asym_id,
                                          )?.auth_asym_id) ?? null;
                                    if (!fallback) {
                                      flash(lang === 'zh' ? '该结构只有一条多肽链，无法自我配对' : 'Single-chain structure: no partner available');
                                      return;
                                    }
                                    updates.receptor_chain = fallback;
                                  }
                                  studioApi
                                    .applyPatch(`Partner chain ${ch.auth_asym_id}`, updates)
                                    .then((s) => {
                                      setState(s);
                                      flash(
                                        lang === 'zh'
                                          ? `伙伴切换为链 ${ch.auth_asym_id}${updates.receptor_chain ? ` · 受体自动改为链 ${updates.receptor_chain}` : ''}`
                                          : `Partner → chain ${ch.auth_asym_id}${updates.receptor_chain ? ` · receptor → ${updates.receptor_chain}` : ''}`,
                                      );
                                    })
                                    .catch((e) => flash(e.message));
                                }}
                                className={`px-2 py-1 rounded-lg border text-[11px] font-semibold cursor-pointer transition ${
                                  active
                                    ? 'bg-sky-600 text-white border-sky-600'
                                    : 'bg-white text-slate-600 border-slate-200 hover:border-slate-300'
                                }`}
                              >
                                {lang === 'zh' ? '链' : 'Chain'} {ch.auth_asym_id}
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
                                onClick={() =>
                                  studioApi
                                    .applyPatch(`Partner ligand ${lg.resname} ${lg.auth_seq_id}${ic}`, {
                                      partner_chain: ch.auth_asym_id,
                                      partner_resname: lg.resname,
                                      partner_auth_seq: lg.auth_seq_id,
                                      partner_icode: ic,
                                    })
                                    .then((st) => {
                                      setState(st);
                                      flash(
                                        lang === 'zh'
                                          ? `配体切换为 ${display} (链 ${ch.auth_asym_id})`
                                          : `Ligand → ${display} (chain ${ch.auth_asym_id})`,
                                      );
                                    })
                                    .catch((e) => flash(e.message))
                                }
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
                            N-Me 候选: {cand.resname}{cand.auth_seq_id} ({cand.free_nh_sasa_a2} Å²)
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
                        disabled={busy}
                        onClick={() => handleContactsTable('markdown')}
                        title={lang === 'zh' ? '复制 Markdown 互作表 (Notion / 飞书 / 论文附表)' : 'Copy Markdown contacts table'}
                        className="px-2 py-1 rounded-lg border border-slate-200 bg-white hover:border-sky-400 hover:text-sky-700 text-[10.5px] font-semibold text-slate-600 flex items-center gap-1 disabled:opacity-40 cursor-pointer transition"
                      >
                        <Copy className="w-3 h-3" />
                        Markdown
                      </button>
                      <button
                        data-testid="btn-contacts-csv"
                        disabled={busy}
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
                          {modResult.residue.auth_seq_id}（{t.modRisk(modResult.risk_level)}）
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
              <>
                <div className="space-y-2">
                  <div className="font-semibold text-slate-700">{t.exportResTitle}</div>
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
                        {d} DPI {d === 600 ? t.dpiPrint : t.dpiCommon}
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
                  <div className="flex gap-2">
                    <button
                      disabled={!state.loaded || busy}
                      onClick={() => handleContactsTable('csv')}
                      className="flex-1 py-2 rounded-xl border border-slate-200 bg-white hover:border-sky-400 hover:text-sky-700 text-slate-700 font-semibold disabled:opacity-40 cursor-pointer flex items-center justify-center gap-1.5 transition"
                    >
                      <Table2 className="w-3.5 h-3.5" />
                      {lang === 'zh' ? '附表 S1 · CSV' : 'Table S1 · CSV'}
                    </button>
                    <button
                      disabled={!state.loaded || busy}
                      onClick={() => handleContactsTable('markdown')}
                      className="flex-1 py-2 rounded-xl border border-slate-200 bg-white hover:border-sky-400 hover:text-sky-700 text-slate-700 font-semibold disabled:opacity-40 cursor-pointer flex items-center justify-center gap-1.5 transition"
                    >
                      <Copy className="w-3.5 h-3.5" />
                      {lang === 'zh' ? '附表 S1 · Markdown' : 'Table S1 · Markdown'}
                    </button>
                  </div>
                  <div className="flex gap-2">
                    <button
                      disabled={!state.loaded || busy}
                      onClick={() => handleDownloadEscapeHatch('pml')}
                      className="flex-1 py-1.5 rounded-xl border border-slate-200 bg-slate-50 hover:border-sky-400 hover:bg-white text-slate-700 font-semibold disabled:opacity-40 cursor-pointer text-[11px] transition"
                    >
                      {lang === 'zh' ? '导出 PyMOL (.pml)' : 'PyMOL (.pml)'}
                    </button>
                    <button
                      disabled={!state.loaded || busy}
                      onClick={() => handleDownloadEscapeHatch('cxc')}
                      className="flex-1 py-1.5 rounded-xl border border-slate-200 bg-slate-50 hover:border-sky-400 hover:bg-white text-slate-700 font-semibold disabled:opacity-40 cursor-pointer text-[11px] transition"
                    >
                      {lang === 'zh' ? '导出 ChimeraX (.cxc)' : 'ChimeraX (.cxc)'}
                    </button>
                  </div>
                  <p className="text-[10.5px] text-slate-400 leading-relaxed">
                    {lang === 'zh'
                      ? '附表含：类型 / 伙伴 / 受体 / 距离 Å / 供体·受体角度 / 证据等级 / 埋藏 ΔSASA / pLDDT / 桥联水。'
                      : 'Columns: type, partner, receptor, distance Å, donor & acceptor angles, evidence level, buried ΔSASA, pLDDT, bridging water.'}
                  </p>
                </div>

                {state.methods_snippet && (
                  <div className="space-y-1.5 pt-2 border-t border-slate-200/80">
                    <div className="flex items-center justify-between">
                      <span className="font-semibold text-slate-700">{t.methodsTitle}</span>
                      <button
                        onClick={() => copyText('methods', state.methods_snippet!)}
                        className="text-sky-600 flex items-center gap-1 cursor-pointer"
                      >
                        {copiedKey === 'methods' ? <Check className="w-3 h-3" /> : <Copy className="w-3 h-3" />}
                        {t.copy}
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
                        <Terminal className="w-3.5 h-3.5" /> {t.cliTitle}
                      </span>
                      <button
                        onClick={() => copyText('cli', state.equivalent_cli!)}
                        className="text-sky-600 flex items-center gap-1 cursor-pointer"
                      >
                        {copiedKey === 'cli' ? <Check className="w-3 h-3" /> : <Copy className="w-3 h-3" />}
                        {t.copy}
                      </button>
                    </div>
                    <pre className="p-2.5 rounded-xl bg-slate-900 text-sky-200 text-[10px] whitespace-pre-wrap break-all leading-relaxed">
                      {state.equivalent_cli}
                    </pre>
                  </div>
                )}

                <div className="space-y-1.5 pt-2 border-t border-slate-200/80">
                  <div className="font-semibold text-slate-700">{t.mcpTitle}</div>
                  <pre className="p-2.5 rounded-xl bg-slate-900 text-emerald-300 text-[10px] overflow-x-auto">
{`${t.mcpComment}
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
      <footer className="relative h-11 shrink-0 bg-white border-t border-slate-200 px-3.5 flex items-center gap-2.5 z-30">
        {/* Quick-prompt chips: discoverable natural-language starters, zero permanent clutter */}
        {nlFocused && !nlText.trim() && (
          <div className="absolute bottom-[calc(100%+8px)] left-3.5 max-w-[calc(100%-28px)] z-40 inline-flex flex-wrap items-center gap-1.5 px-2.5 py-1.5 rounded-xl bg-white/96 backdrop-blur-md border border-slate-200/90 shadow-lg figmol-fade-in">
            <span className="text-[10.5px] font-semibold uppercase tracking-wider text-slate-400 mr-0.5">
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
                className="px-2.5 py-1 rounded-full bg-slate-50 border border-slate-200 hover:border-sky-400 hover:bg-sky-50 hover:text-sky-700 text-[11px] font-medium text-slate-700 transition cursor-pointer"
              >
                {lang === 'zh' ? q.zh : q.en}
              </button>
            ))}
          </div>
        )}
        <form onSubmit={handleNlSubmit} className="flex-1 flex items-center gap-2 min-w-0">
          <div className="flex-1 flex items-center gap-2 bg-slate-50 border border-slate-200 focus-within:border-sky-400 focus-within:bg-white focus-within:ring-4 focus-within:ring-sky-500/10 rounded-lg px-2.5 py-1 transition min-w-0">
            <Sparkles className="w-3.5 h-3.5 text-sky-600 shrink-0" />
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
            <span className="text-[10.5px] text-slate-400">
              {lang === 'zh' ? '1–8 切母版 · J/K 切分诊 · R/F/M 视角与测距' : '1–8 templates · J/K triage · R/F/M view & measure'}
            </span>
          </div>
        )}
      </footer>

      {/* Crisp Status Toast (top-right below header so it NEVER overlaps 1D sequence strip, top labels, or bottom-left HUD!) */}
      {toast && (
        <div className="fixed top-14 right-4 z-40 px-3.5 py-2 rounded-xl bg-slate-900/92 text-white text-xs font-medium shadow-lg pointer-events-none figmol-fade-in">
          {toast}
        </div>
      )}
    </div>
  );
}
