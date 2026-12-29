import React from 'react';

export type Lang = 'zh' | 'en';

export const IS_MAC =
  typeof navigator !== 'undefined' &&
  /Mac|iPhone|iPad/i.test((navigator as any).userAgentData?.platform || navigator.userAgent);
export const SHORTCUT_KEY = IS_MAC ? '⌘K' : 'Ctrl+K';

export const QUICK_PROMPTS: Array<{ zh: string; en: string }> = [
  { zh: '切换为 T2 3D+2D 双拼', en: 'Switch to T2 3D+2D split' },
  { zh: '结合表位表面', en: 'Epitope footprint surface' },
  { zh: '疏水表面 不透明度 0.9', en: 'Hydrophobic surface, opacity 0.9' },
  { zh: '隐藏水分子', en: 'Hide waters' },
  { zh: '色盲友好配色', en: 'Colorblind-safe palette' },
  { zh: '600 DPI 顶刊印刷', en: '600 DPI print' },
];

/** Default modification-advisor goal per UI language (swapped on language switch while untouched). */
export const DEFAULT_MOD_GOAL: Record<Lang, string> = { zh: '半衰期延长', en: 'Extend half-life' };

/** Every user-visible StudioApp string, so switching to EN leaves zero Chinese behind. */
export const STRINGS = {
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
    titleExport: '出版级矢量 PDF · PPTX · 360° 视频 · MCP',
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
    titleExport: 'Vector PDF · PPTX · 360° Video · MCP',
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

export type StudioStrings = (typeof STRINGS)[Lang];

/** Map any template (built-in T1–T8 or custom YAML) onto a schematic archetype. */
export function templateThumbKind(id: string, layoutMode: string): string {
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

/** Crisp minimal inline schematics so every template card shows its panel layout at a glance (light & dark adaptive). */
export function TemplateThumb({ kind, active, dark = false }: { kind: string; active: boolean; dark?: boolean }) {
  const frame = active ? (dark ? '#38BDF8' : '#0B6BCB') : dark ? '#334155' : '#CBD5E1';
  const fill = active ? (dark ? '#172E4C' : '#E6F2FE') : dark ? '#182338' : '#F3F2EC';
  const card = dark ? '#0F172A' : '#FFFFFF';
  const ink = active ? (dark ? '#7DD3FC' : '#084E96') : dark ? '#64748B' : '#94A3B8';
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
          {box(34, 2, 28, 36, card)}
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
              <stop offset="50%" stopColor={card} />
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
          {box(34, 2, 28, 36, card)}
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
          {box(34, 2, 28, 36, card)}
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
export function isDarkHex(hex?: string | null): boolean {
  if (!hex) return false;
  const c = hex.replace('#', '').trim();
  if (!/^[0-9a-fA-F]{6}$/.test(c)) return false;
  const r = parseInt(c.slice(0, 2), 16) / 255;
  const g = parseInt(c.slice(2, 4), 16) / 255;
  const b = parseInt(c.slice(4, 6), 16) / 255;
  return 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.45;
}
