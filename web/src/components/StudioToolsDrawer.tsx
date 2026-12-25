import React, { useEffect, useRef, useState } from 'react';
import {
  Activity,
  AlertTriangle,
  Check,
  CheckCircle2,
  Copy,
  Dna,
  Download,
  GitCompareArrows,
  ShieldCheck,
  Wrench,
  X,
} from 'lucide-react';
import { studioApi } from '../api/client';
import { StudioStatePayload } from '../types/studio';

export type StudioToolTab = 'lint' | 'diff' | 'dev' | 'peptide';

export interface StudioAutoRunRequest {
  id: number;
  tab: 'lint' | 'dev';
  chain?: string | null;
}

interface Props {
  state: StudioStatePayload;
  lang: 'zh' | 'en';
  initialTab?: StudioToolTab;
  initialDiffTarget?: string;
  autoRunRequest?: StudioAutoRunRequest | null;
  onAutoRunConsumed?: (id: number) => void;
  benchmarks: Array<{ name: string; path: string }>;
  onFocusResidue: (chain: string, authSeq: number, coord?: [number, number, number]) => void;
  onHighlightResidues: (residues: string[], label: string) => void;
  onStateChange?: (next: StudioStatePayload) => void;
  onFlash?: (msg: string) => void;
  onClose: () => void;
}

export function StudioToolsDrawer({
  state,
  lang,
  initialTab = 'lint',
  initialDiffTarget = '',
  autoRunRequest = null,
  onAutoRunConsumed,
  benchmarks,
  onFocusResidue,
  onHighlightResidues,
  onStateChange,
  onFlash,
  onClose,
}: Props) {
  const [tab, setTab] = useState<StudioToolTab>(initialTab);
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState<string | null>(null);
  const [copied, setCopied] = useState<string | null>(null);
  const runGenRef = useRef(0);

  // StructLint state
  const [lintRes, setLintRes] = useState<any | null>(null);
  // Δ-Diff state
  const [diffTarget, setDiffTarget] = useState(initialDiffTarget);
  const [diffRes, setDiffRes] = useState<any | null>(null);
  // Developability state
  const [devRes, setDevRes] = useState<any | null>(null);
  const [pocketsRes, setPocketsRes] = useState<any | null>(null);
  // Peptide-to-CoFold state
  const [pepName, setPepName] = useState('cyclic_design_1');
  const [pepSeq, setPepSeq] = useState('ACDEFGHIKLC');
  const [pepCyclic, setPepCyclic] = useState<'none' | 'head_to_tail' | 'disulfide' | 'thioether'>('head_to_tail');
  const [pepMods, setPepMods] = useState<Array<{ position: number; ccd_code?: string; custom_smiles?: string }>>([
    { position: 2, ccd_code: 'AIB' },
  ]);
  const [monomers, setMonomers] = useState<any[]>([]);
  const [monomerQuery, setMonomerQuery] = useState('');
  const [selectedPos, setSelectedPos] = useState<number>(2);
  const [ketcherSmiles, setKetcherSmiles] = useState('');
  const [compiled, setCompiled] = useState<any | null>(null);
  const [compileFormat, setCompileFormat] = useState<'boltz2' | 'protenix' | 'af3' | 'cro'>('boltz2');
  const [auditRes, setAuditRes] = useState<any | null>(null);

  useEffect(() => {
    setTab(initialTab);
  }, [initialTab]);

  useEffect(() => {
    if (!autoRunRequest || !state.loaded) return;
    setTab(autoRunRequest.tab);
    onAutoRunConsumed?.(autoRunRequest.id);
    if (autoRunRequest.tab === 'lint') {
      void runLint();
    } else if (autoRunRequest.tab === 'dev') {
      void runDev(autoRunRequest.chain ?? null);
    }
  }, [autoRunRequest, state.loaded]);

  useEffect(() => {
    if (initialDiffTarget) {
      setDiffTarget(initialDiffTarget);
    }
  }, [initialDiffTarget]);

  // Seed peptide sequence from loaded partner chain when opening peptide tab
  useEffect(() => {
    if (!state.inspect) return;
    const pChain = state.spec.partner_chain || state.inspect.default_partner_chain;
    const ch = state.inspect.chains.find((c) => c.auth_asym_id === pChain);
    if (ch && ch.sequence_residues && ch.sequence_residues.length >= 4 && ch.sequence_residues.length <= 40) {
      setPepSeq(ch.sequence_residues.map((r) => r.aa1).join(''));
      setPepName(`${state.inspect.source_path.split(/[\\/]/).pop()?.replace(/\.[^.]+$/, '') ?? 'peptide'}_cofold`);
    }
  }, [state.inspect?.sha256]);

  useEffect(() => {
    if (tab === 'peptide' && monomers.length === 0) {
      studioApi
        .listPeptideMonomers('', 40)
        .then((r) => setMonomers(r.monomers))
        .catch(() => {});
    }
  }, [tab]);

  const copyOut = (key: string, text: string) => {
    navigator.clipboard?.writeText(text).then(() => {
      setCopied(key);
      window.setTimeout(() => setCopied(null), 1500);
    });
  };

  const downloadFile = (filename: string, text: string, mime = 'text/plain;charset=utf-8') => {
    const blob = new Blob([text], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    a.click();
    window.setTimeout(() => URL.revokeObjectURL(url), 10000);
  };

  const runLint = async () => {
    const gen = ++runGenRef.current;
    setBusy(true);
    setErr(null);
    try {
      const res = await studioApi.runStructLint();
      if (runGenRef.current === gen) setLintRes(res);
    } catch (e: any) {
      if (runGenRef.current === gen) setErr(e?.message || 'Lint failed');
    } finally {
      if (runGenRef.current === gen) setBusy(false);
    }
  };

  const runDiff = async (targetOverride?: string) => {
    const t = (targetOverride ?? diffTarget).trim();
    if (!t) return;
    setBusy(true);
    setErr(null);
    try {
      setDiffRes(await studioApi.diffInteractions(t));
    } catch (e: any) {
      setErr(e?.message || 'Diff failed');
    } finally {
      setBusy(false);
    }
  };

  const applyDiff3D = async (targetOverride?: string) => {
    const t = (targetOverride ?? diffTarget).trim();
    if (!t) return;
    setBusy(true);
    setErr(null);
    try {
      const next = await studioApi.overlayDiff3d(t);
      onStateChange?.(next);
      onFlash?.(
        lang === 'zh'
          ? '已在 3D 画布叠加红减绿增差分管柱与 ΔΔSASA 热图表面'
          : 'Overlaid 3D red-lost / green-gained diff tubes + ΔΔSASA surface heatmap',
      );
    } catch (e: any) {
      setErr(e?.message || '3D Diff overlay failed');
    } finally {
      setBusy(false);
    }
  };

  const clearDiff3D = async () => {
    setBusy(true);
    setErr(null);
    try {
      const next = await studioApi.clearDiff3d();
      onStateChange?.(next);
      onFlash?.(lang === 'zh' ? '已清除 3D 差分视图，恢复常规显示' : 'Cleared 3D Δ-Diff overlay');
    } catch (e: any) {
      setErr(e?.message || 'Failed to clear 3D diff');
    } finally {
      setBusy(false);
    }
  };

  const runDev = async (targetChain?: string | null) => {
    const gen = ++runGenRef.current;
    setBusy(true);
    setErr(null);
    try {
      const [d, p] = await Promise.all([
        studioApi.runDevelopability(targetChain ?? null),
        studioApi.detectPockets().catch(() => null),
      ]);
      if (runGenRef.current === gen) {
        setDevRes(d);
        setPocketsRes(p);
      }
    } catch (e: any) {
      if (runGenRef.current === gen) setErr(e?.message || 'Developability assessment failed');
    } finally {
      if (runGenRef.current === gen) setBusy(false);
    }
  };

  const runCompilePeptide = async () => {
    setBusy(true);
    setErr(null);
    try {
      const cleanSeq = pepSeq.replace(/[^A-Za-z]/g, '').toUpperCase();
      const bridges =
        pepCyclic === 'none'
          ? []
          : [
              {
                bridge_type: pepCyclic,
                pos1: 1,
                pos2: cleanSeq.length,
              },
            ];
      const recChain = state.inspect?.chains.find((c) => c.auth_asym_id === (state.spec.receptor_chain || state.inspect?.default_receptor_chain));
      const receptors =
        recChain && recChain.sequence_residues && recChain.sequence_residues.length > 0
          ? [{ id: recChain.auth_asym_id, sequence: recChain.sequence_residues.map((r) => r.aa1).join('') }]
          : [];
      const res = await studioApi.compilePeptideCofold({
        name: pepName || 'cyclic_design',
        sequence: cleanSeq,
        modifications: pepMods.filter((m) => m.position <= cleanSeq.length),
        bridges,
        receptors,
      });
      setCompiled(res);
    } catch (e: any) {
      setErr(e?.message || 'Compile failed');
    } finally {
      setBusy(false);
    }
  };

  const runPeptideAudit = async () => {
    setBusy(true);
    setErr(null);
    try {
      setAuditRes(await studioApi.auditPeptideStructure());
    } catch (e: any) {
      setErr(e?.message || 'Audit failed');
    } finally {
      setBusy(false);
    }
  };

  return (
    <div className="h-full flex flex-col bg-[var(--fm-bg-chrome)]">
      <div className="h-11 flex items-center justify-between px-4 border-b border-[var(--fm-border-hairline)] shrink-0">
        <div className="flex items-center gap-2">
          <Wrench className="w-4 h-4 text-[var(--fm-accent-ink)]" />
          <h3 className="text-[13px] font-semibold tracking-[-0.01em] text-[var(--fm-ink-primary)]">
            {lang === 'zh' ? 'FigMOL Studio 科学工具箱' : 'FigMOL Studio Workbench'}
          </h3>
        </div>
        <button onClick={onClose} className="p-1 rounded-lg hover:bg-[var(--fm-bg-hover)] text-[var(--fm-ink-muted)] cursor-pointer">
          <X className="w-4 h-4" />
        </button>
      </div>

      {/* Sub-tab bar (segmented track instead of harsh black pill) */}
      <div className="px-3 py-2 border-b border-[var(--fm-border-hairline)]">
        <div className="grid grid-cols-4 gap-0.5 p-0.5 rounded-xl bg-[var(--fm-bg-subtle)] border border-[var(--fm-border-hairline)] text-[11px] font-semibold">
          {(
            [
              ['lint', lang === 'zh' ? '结构体检' : 'StructLint'],
              ['diff', lang === 'zh' ? 'Δ-互作' : 'Δ-Diff'],
              ['dev', lang === 'zh' ? '成药性' : 'Develop.'],
              ['peptide', lang === 'zh' ? '环肽编译' : 'Peptide'],
            ] as Array<[StudioToolTab, string]>
          ).map(([k, lbl]) => (
            <button
              key={k}
              data-testid={`studio-tab-${k}`}
              onClick={() => setTab(k)}
              className={`py-1.5 rounded-lg transition cursor-pointer ${
                tab === k
                  ? 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] shadow-[var(--fm-shadow-xs)]'
                  : 'text-[var(--fm-ink-secondary)] hover:text-[var(--fm-ink-primary)]'
              }`}
            >
              {lbl}
            </button>
          ))}
        </div>
      </div>

      {err && (
        <div className="mx-3 mt-2 px-2.5 py-1.5 rounded-lg bg-rose-50 border border-rose-200 text-[11px] text-rose-700 font-medium">
          {err}
        </div>
      )}

      <div className="flex-1 overflow-y-auto p-3.5 space-y-3 text-xs">
        {/* TAB 1: STRUCTLINT & FIXER */}
        {tab === 'lint' && (
          <>
            <div className="flex items-center justify-between gap-2">
              <button
                data-testid="btn-run-lint"
                disabled={!state.loaded || busy}
                onClick={runLint}
                className="flex-1 py-2 rounded-xl bg-slate-900 hover:bg-slate-800 text-white font-semibold disabled:opacity-40 cursor-pointer"
              >
                {busy ? (lang === 'zh' ? '体检中…' : 'Linting…') : lang === 'zh' ? '一键运行 StructLint (SARIF)' : 'Run StructLint (SARIF)'}
              </button>
              {lintRes && (
                <button
                  onClick={() => downloadFile(`${lintRes.source_name}.sarif.json`, JSON.stringify(lintRes.sarif, null, 2), 'application/json')}
                  title={lang === 'zh' ? '下载 SARIF 体检报告' : 'Download SARIF report'}
                  className="px-2.5 py-2 rounded-xl border border-slate-200 hover:bg-[var(--fm-bg-hover)] font-semibold cursor-pointer"
                >
                  <Download className="w-3.5 h-3.5" />
                </button>
              )}
            </div>
            {lintRes && (
              <div className="space-y-2.5">
                <div className="p-3 rounded-xl border border-slate-200 bg-slate-50 flex items-center justify-between">
                  <div>
                    <div className="text-[11px] text-slate-500">{lang === 'zh' ? '结构健康评级' : 'StructLint Grade'}</div>
                    <div className="text-xl font-black text-slate-900">
                      {lintRes.grade} <span className="text-sm font-semibold text-slate-500">({lintRes.score}/100)</span>
                    </div>
                  </div>
                  <div className="text-right text-[10.5px] space-y-0.5">
                    <div>{lang === 'zh' ? '碰撞指数' : 'Clashscore'}: <b>{lintRes.stats.clashscore}</b></div>
                    <div>{lang === 'zh' ? '拉氏优区' : 'Rama favored'}: <b>{lintRes.stats.rama_favored_pct}%</b></div>
                    <div>{lang === 'zh' ? '断链 / 手性' : 'Breaks / Chirality'}: <b>{lintRes.stats.backbone_breaks} / {lintRes.stats.chirality_inversions}</b></div>
                  </div>
                </div>

                <div className="space-y-1.5 max-h-[380px] overflow-y-auto">
                  {lintRes.diagnostics.length === 0 ? (
                    <div className="p-3 rounded-xl bg-emerald-50 border border-emerald-200 text-emerald-800 flex items-center gap-2">
                      <CheckCircle2 className="w-4 h-4" />
                      {lang === 'zh' ? '零异常！结构几何与手性全部通过。' : 'All geometry & chirality checks passed.'}
                    </div>
                  ) : (
                    lintRes.diagnostics.slice(0, 40).map((d: any, i: number) => (
                      <button
                        key={`${d.rule_id}-${i}`}
                        onClick={() => d.chain && d.auth_seq && onFocusResidue(d.chain, d.auth_seq, d.coord)}
                        className="w-full text-left p-2 rounded-lg border border-slate-200 hover:border-sky-400 bg-white cursor-pointer"
                      >
                        <div className="flex items-center justify-between text-[10px]">
                          <span
                            className={`px-1.5 py-0.5 rounded font-bold ${
                              d.level === 'error'
                                ? 'bg-rose-100 text-rose-700'
                                : d.level === 'warning'
                                ? 'bg-amber-100 text-amber-800'
                                : 'bg-slate-100 text-slate-600'
                            }`}
                          >
                            {d.rule_id} · {d.category}
                          </span>
                          {d.chain && d.auth_seq && <span className="font-mono text-sky-700">{d.chain}:{d.auth_seq} →</span>}
                        </div>
                        <p className="mt-1 text-[11px] text-slate-700 leading-snug">{d.message}</p>
                      </button>
                    ))
                  )}
                </div>
              </div>
            )}
          </>
        )}

        {/* TAB 2: Δ-DIFFERENCE INTERACTIONS */}
        {tab === 'diff' && (
          <>
            <div className="space-y-1.5">
              <label className="text-[11px] font-semibold text-slate-700">
                {lang === 'zh' ? '对比变体结构（与当前载入参考结构计算 Δ-差分互作）' : 'Variant structure (Δ-diff vs active reference)'}
              </label>
              <div className="flex gap-1.5">
                <input
                  value={diffTarget}
                  onChange={(e) => setDiffTarget(e.target.value)}
                  placeholder={lang === 'zh' ? '输入变体 .cif/.pdb 路径或 PDB ID' : 'Variant .cif/.pdb path or PDB ID'}
                  className="flex-1 px-2.5 py-1.5 rounded-lg border border-slate-200 text-xs"
                />
                <button
                  disabled={!state.loaded || !diffTarget.trim() || busy}
                  onClick={() => void runDiff()}
                  className="px-3 py-1.5 rounded-lg bg-slate-900 text-white font-semibold disabled:opacity-40 cursor-pointer"
                >
                  <GitCompareArrows className="w-3.5 h-3.5" />
                </button>
              </div>
              {benchmarks.length > 0 && (
                <div className="flex flex-wrap gap-1 pt-0.5">
                  {benchmarks.slice(0, 4).map((b) => (
                    <button
                      key={b.name}
                      onClick={() => {
                        setDiffTarget(b.path);
                        void runDiff(b.path);
                      }}
                      className="px-2 py-0.5 rounded bg-slate-100 hover:bg-sky-50 text-[10.5px] font-medium text-slate-700 cursor-pointer"
                    >
                      vs {b.name}
                    </button>
                  ))}
                </div>
              )}
            </div>

            {diffRes && (
              <div className="space-y-2.5">
                <div className="grid grid-cols-3 gap-1.5 text-center">
                  <div className="p-2 rounded-lg bg-emerald-50 border border-emerald-200">
                    <div className="text-[10px] text-emerald-700">{lang === 'zh' ? '+ 新增接触' : '+ Gained'}</div>
                    <div className="text-sm font-black text-emerald-800">{diffRes.summary.status_counts.gained}</div>
                  </div>
                  <div className="p-2 rounded-lg bg-rose-50 border border-rose-200">
                    <div className="text-[10px] text-rose-700">{lang === 'zh' ? '− 丢失接触' : '− Lost'}</div>
                    <div className="text-sm font-black text-rose-800">{diffRes.summary.status_counts.lost}</div>
                  </div>
                  <div className="p-2 rounded-lg bg-sky-50 border border-sky-200">
                    <div className="text-[10px] text-sky-700">ΔΔSASA</div>
                    <div className="text-sm font-black text-sky-800">
                      {diffRes.summary.delta_buried_area_a2 >= 0 ? '+' : ''}
                      {diffRes.summary.delta_buried_area_a2} Å²
                    </div>
                  </div>
                </div>
                <div className="space-y-1.5">
                  <button
                    data-testid="btn-diff-overlay-3d"
                    disabled={busy || !diffTarget.trim()}
                    onClick={() => void applyDiff3D()}
                    className="w-full py-2 px-3 rounded-xl bg-[var(--fm-accent)] hover:bg-[var(--fm-accent-hover)] text-white text-[11.5px] font-semibold disabled:opacity-40 cursor-pointer transition whitespace-nowrap"
                  >
                    {lang === 'zh' ? '在 3D 叠加差分管柱 + ΔΔSASA 热图' : 'Overlay 3D Δ-Diff + ΔΔSASA Heatmap'}
                  </button>
                  <div className="grid grid-cols-2 gap-1.5">
                    <button
                      data-testid="btn-diff-clear-3d"
                      disabled={busy || !state.active_diff}
                      onClick={() => void clearDiff3D()}
                      className="py-1.5 px-2.5 rounded-lg border border-[var(--fm-danger-border)] bg-[var(--fm-danger-bg)] text-[var(--fm-danger-ink)] text-[11px] font-semibold disabled:opacity-35 cursor-pointer transition"
                    >
                      {lang === 'zh' ? '清除 3D 差分' : 'Clear 3D Diff'}
                    </button>
                    <button
                      onClick={() => downloadFile('delta_interactions.svg', diffRes.delta_svg, 'image/svg+xml')}
                      className="inline-flex items-center justify-center gap-1 py-1.5 px-2.5 rounded-lg bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] hover:border-[var(--fm-accent)] text-[11px] font-semibold text-[var(--fm-ink-primary)] cursor-pointer transition"
                    >
                      <Download className="w-3 h-3" /> {lang === 'zh' ? '导出 Δ-SVG' : 'Export Δ-SVG'}
                    </button>
                  </div>
                </div>
                {diffRes.diff_contacts && diffRes.diff_contacts.length > 0 && (
                  <div className="space-y-1 max-h-40 overflow-y-auto">
                    {diffRes.diff_contacts.slice(0, 12).map((dc: any, idx: number) => (
                      <button
                        key={idx}
                        onClick={() => onFocusResidue(dc.receptor_chain, dc.receptor_auth_seq, dc.receptor_coord)}
                        className="w-full text-left px-2 py-1.5 rounded-lg border border-slate-200 hover:border-sky-400 bg-white flex items-center justify-between text-[10.5px] cursor-pointer"
                      >
                        <span className="font-medium text-slate-800 truncate">
                          <span
                            className={`inline-block px-1 py-0.2 rounded font-bold mr-1 text-[9.5px] ${
                              dc.status === 'gained'
                                ? 'bg-emerald-100 text-emerald-800'
                                : dc.status === 'lost'
                                  ? 'bg-rose-100 text-rose-800'
                                  : dc.status === 'mutated'
                                    ? 'bg-violet-100 text-violet-800'
                                    : dc.status === 'strengthened'
                                      ? 'bg-sky-100 text-sky-800'
                                      : dc.status === 'weakened'
                                        ? 'bg-amber-100 text-amber-800'
                                        : 'bg-slate-100 text-slate-600'
                            }`}
                          >
                            {dc.status}
                          </span>
                          {dc.partner_label}.{dc.partner_atom} ↔ {dc.receptor_label}.{dc.receptor_atom}
                        </span>
                        <span className="text-slate-500 shrink-0 ml-1">{dc.kind}</span>
                      </button>
                    ))}
                  </div>
                )}
                <div
                  className="border border-slate-200 rounded-xl p-1.5 bg-white overflow-x-auto [&_svg]:w-full [&_svg]:h-auto"
                  dangerouslySetInnerHTML={{ __html: diffRes.delta_svg }}
                />
              </div>
            )}
          </>
        )}

        {/* TAB 3: GREEN-LIGHT DEVELOPABILITY DRAWER */}
        {tab === 'dev' && (
          <>
            <div className="p-2 rounded-lg bg-emerald-50/80 border border-emerald-200 text-[10.5px] text-emerald-900 flex items-start gap-1.5">
              <ShieldCheck className="w-3.5 h-3.5 shrink-0 mt-0.5 text-emerald-600" />
              <span>
                {lang === 'zh'
                  ? '全绿灯合规成药性引擎（Static SASA + TAP PSH/PPC/PNC，已规避 MIT/Novartis SAP 专利 US9922164B2）'
                  : '100% Green-Light Developability (Static SASA + TAP PSH/PPC/PNC; MIT SAP patent US9922164B2 avoided)'}
              </span>
            </div>
            <button
              data-testid="btn-run-dev"
              disabled={!state.loaded || busy}
              onClick={() => void runDev()}
              className="w-full py-2 rounded-xl bg-slate-900 hover:bg-slate-800 text-white font-semibold disabled:opacity-40 cursor-pointer flex items-center justify-center gap-1.5"
            >
              <Activity className="w-3.5 h-3.5" />
              {busy ? (lang === 'zh' ? '评估中…' : 'Assessing…') : lang === 'zh' ? '一键成药性体检 & 口袋扫描' : 'Run Developability & Pocket Scan'}
            </button>

            {devRes && (
              <div className="space-y-2.5">
                <div className="p-2.5 rounded-xl border border-slate-200 bg-slate-50 space-y-1.5">
                  <div className="flex items-center justify-between">
                    <span className="font-bold text-slate-900">
                      Chain {devRes.chain} ({devRes.role})
                    </span>
                    <span
                      className={`px-2 py-0.5 rounded-full text-[10px] font-black ${
                        devRes.overall_status === 'GREEN'
                          ? 'bg-emerald-100 text-emerald-800'
                          : devRes.overall_status === 'AMBER'
                          ? 'bg-amber-100 text-amber-800'
                          : 'bg-rose-100 text-rose-800'
                      }`}
                    >
                      {devRes.overall_status}
                    </span>
                  </div>
                  <div className="grid grid-cols-2 gap-1 text-[10.5px] text-slate-700">
                    <div>MW: <b>{devRes.physicochem.mw_da} Da</b></div>
                    <div>pI: <b>{devRes.physicochem.pi}</b></div>
                    <div>Charge (7.4): <b>{devRes.physicochem.charge_ph74}</b></div>
                    <div>GRAVY: <b>{devRes.physicochem.gravy}</b></div>
                    <div>TAP PSH: <b>{devRes.tap_surface_patches.psh_proxy}</b></div>
                    <div>PPC / PNC: <b>{devRes.tap_surface_patches.ppc_proxy} / {devRes.tap_surface_patches.pnc_proxy}</b></div>
                  </div>
                  {devRes.surface_heatmap.high_risk_residues.length > 0 && (
                    <button
                      onClick={() =>
                        onHighlightResidues(
                          devRes.surface_heatmap.high_risk_residues,
                          lang === 'zh' ? '成药性高风险热力位点' : 'Developability Risk Hotspots',
                        )
                      }
                      className="w-full mt-1 py-1.5 rounded-lg bg-rose-600 hover:bg-rose-700 text-white text-[11px] font-semibold cursor-pointer"
                    >
                      {lang === 'zh'
                        ? `将 ${devRes.surface_heatmap.high_risk_residues.length} 个风险位点映射至 3D`
                        : `Map ${devRes.surface_heatmap.high_risk_residues.length} Risk Sites to 3D`}
                    </button>
                  )}
                </div>

                {devRes.liabilities.length > 0 && (
                  <div className="space-y-1">
                    <div className="font-semibold text-slate-700">
                      {lang === 'zh' ? `化学不稳定热点 (${devRes.liabilities.length})` : `Chemical Liabilities (${devRes.liabilities.length})`}
                    </div>
                    {devRes.liabilities.slice(0, 12).map((l: any, idx: number) => (
                      <button
                        key={idx}
                        onClick={() => onFocusResidue(l.chain, l.auth_seq_id, l.coord)}
                        className="w-full text-left p-2 rounded-lg border border-slate-200 hover:border-sky-400 bg-white cursor-pointer"
                      >
                        <div className="flex items-center justify-between text-[10.5px]">
                          <span className="font-bold text-slate-900">
                            {l.motif} @ {l.chain}:{l.resname}{l.auth_seq_id}
                          </span>
                          <span className="text-[10px] text-slate-500">
                            SASA {l.sasa_a2} Å²{' '}
                            {l.in_interface
                              ? lang === 'zh'
                                ? '· 界面'
                                : '· Interface'
                              : lang === 'zh'
                                ? '· 非界面'
                                : '· Surface'}
                          </span>
                        </div>
                        <p className="text-[10px] text-slate-600 mt-0.5">{l.mitigation}</p>
                      </button>
                    ))}
                  </div>
                )}

                {pocketsRes && pocketsRes.pockets?.length > 0 && (
                  <div className="space-y-1 pt-1 border-t border-slate-200">
                    <div className="font-semibold text-slate-700">
                      {lang === 'zh' ? `可药性口袋 (${pocketsRes.pockets.length})` : `Druggable Pockets (${pocketsRes.pockets.length})`}
                    </div>
                    {pocketsRes.pockets.slice(0, 3).map((p: any) => (
                      <div key={p.pocket_id} className="p-2 rounded-lg bg-slate-50 border border-slate-200 text-[10.5px]">
                        <div className="flex justify-between font-semibold">
                          <span>{p.pocket_id} · Vol {p.volume_a3} Å³</span>
                          <span className="text-sky-700">DrugScore {p.druggability_score}</span>
                        </div>
                        <div className="text-[10px] text-slate-500 font-mono">
                          Box center: [{p.center.join(', ')}]
                        </div>
                      </div>
                    ))}
                  </div>
                )}
              </div>
            )}
          </>
        )}

        {/* TAB 4: PEPTIDE-TO-COFOLD COMPILER */}
        {tab === 'peptide' && (
          <>
            <div className="space-y-2">
              <div className="grid grid-cols-2 gap-1.5">
                <input
                  value={pepName}
                  onChange={(e) => setPepName(e.target.value)}
                  placeholder="Design name"
                  className="px-2 py-1.5 rounded-lg border border-slate-200 text-xs"
                />
                <select
                  value={pepCyclic}
                  onChange={(e) => setPepCyclic(e.target.value as any)}
                  className="px-2 py-1.5 rounded-lg border border-slate-200 text-xs bg-white"
                >
                  <option value="head_to_tail">{lang === 'zh' ? '头尾大环 (Head-to-Tail)' : 'Head-to-Tail Macrocycle'}</option>
                  <option value="disulfide">{lang === 'zh' ? '二硫键成环 (Cys-Cys)' : 'Disulfide (Cys-Cys)'}</option>
                  <option value="thioether">{lang === 'zh' ? '硫醚成环 (ClAc-Cys)' : 'Thioether (ClAc-Cys)'}</option>
                  <option value="none">{lang === 'zh' ? '线性肽 (Linear)' : 'Linear'}</option>
                </select>
              </div>
              <input
                value={pepSeq}
                onChange={(e) => setPepSeq(e.target.value.toUpperCase())}
                placeholder="Peptide 1-letter sequence (e.g. ACDEFGHIKLC)"
                className="w-full px-2.5 py-1.5 rounded-lg border border-slate-200 font-mono text-xs"
              />

              {/* Sequence block strip */}
              <div className="flex flex-wrap gap-1 p-2 rounded-xl bg-slate-50 border border-slate-200">
                {pepSeq
                  .replace(/[^A-Za-z]/g, '')
                  .split('')
                  .slice(0, 32)
                  .map((aa, idx) => {
                    const pos = idx + 1;
                    const mod = pepMods.find((m) => m.position === pos);
                    return (
                      <button
                        key={pos}
                        onClick={() => setSelectedPos(pos)}
                        className={`px-1.5 py-1 rounded-md border text-[10px] font-mono font-bold cursor-pointer ${
                          selectedPos === pos
                            ? 'bg-slate-900 text-white border-slate-900'
                            : mod
                            ? 'bg-violet-100 text-violet-800 border-violet-300'
                            : 'bg-white text-slate-700 border-slate-200'
                        }`}
                      >
                        {pos}:{mod ? mod.ccd_code || 'USR' : aa}
                      </button>
                    );
                  })}
              </div>

              {/* Clean catalog monomer picker + custom Ketcher SMILES */}
              <div className="p-2 rounded-xl border border-slate-200 space-y-1.5">
                <div className="flex items-center justify-between text-[10.5px]">
                  <span className="font-semibold text-slate-700">
                    {lang === 'zh' ? `为位点 #${selectedPos} 挂载合规单体 (CC0/Public Domain)` : `Attach Clean Monomer at #${selectedPos}`}
                  </span>
                  <button
                    onClick={() => setPepMods((prev) => prev.filter((m) => m.position !== selectedPos))}
                    className="text-rose-600 font-semibold cursor-pointer"
                  >
                    {lang === 'zh' ? '清除' : 'Clear'}
                  </button>
                </div>
                <input
                  value={monomerQuery}
                  onChange={(e) => {
                    setMonomerQuery(e.target.value);
                    studioApi.listPeptideMonomers(e.target.value, 30).then((r) => setMonomers(r.monomers)).catch(() => {});
                  }}
                  placeholder={lang === 'zh' ? '检索净室单体（如 AIB / MLE / DAL / DPR / SAR）' : 'Search clean catalog (AIB, MLE, DAL, DPR...)'}
                  className="w-full px-2 py-1 rounded border border-slate-200 text-[11px]"
                />
                <div className="flex flex-wrap gap-1 max-h-20 overflow-y-auto">
                  {monomers.slice(0, 14).map((m) => (
                    <button
                      key={m.struct_key}
                      onClick={() => {
                        const isCcd = String(m.struct_key || '').startsWith('RCSB:');
                        setPepMods((prev) => [
                          ...prev.filter((x) => x.position !== selectedPos),
                          isCcd
                            ? { position: selectedPos, ccd_code: m.code_or_cid }
                            : { position: selectedPos, custom_smiles: m.smiles },
                        ]);
                      }}
                      title={`${m.name} (${m.license})`}
                      className="px-1.5 py-0.5 rounded bg-sky-50 hover:bg-sky-100 text-sky-800 border border-sky-200 text-[10px] font-semibold cursor-pointer"
                    >
                      {m.code_or_cid}
                    </button>
                  ))}
                </div>
                <div className="flex gap-1">
                  <input
                    value={ketcherSmiles}
                    onChange={(e) => setKetcherSmiles(e.target.value)}
                    placeholder={lang === 'zh' ? '粘贴自定义单体 SMILES（可从 Ketcher / PubChem 复制）' : 'Paste monomer SMILES (copy from Ketcher / PubChem)'}
                    className="flex-1 px-2 py-1 rounded border border-slate-200 text-[10.5px] font-mono"
                  />
                  <button
                    disabled={!ketcherSmiles.trim()}
                    onClick={() => {
                      setPepMods((prev) => [
                        ...prev.filter((x) => x.position !== selectedPos),
                        { position: selectedPos, custom_smiles: ketcherSmiles.trim() },
                      ]);
                      setKetcherSmiles('');
                    }}
                    className="px-2 py-1 rounded bg-violet-600 text-white text-[10px] font-semibold disabled:opacity-40 cursor-pointer"
                  >
                    +userCCD
                  </button>
                </div>
              </div>

              <div className="flex gap-1.5">
                <button
                  data-testid="btn-compile-peptide"
                  disabled={busy}
                  onClick={runCompilePeptide}
                  className="flex-1 py-2 rounded-xl bg-slate-900 hover:bg-slate-800 text-white font-semibold cursor-pointer flex items-center justify-center gap-1.5"
                >
                  <Dna className="w-3.5 h-3.5" />
                  {lang === 'zh' ? '编译 Boltz-2 / Protenix-v1 / AF3' : 'Compile CoFold Jobs'}
                </button>
                <button
                  disabled={!state.loaded || busy}
                  onClick={runPeptideAudit}
                  title={lang === 'zh' ? '审计当前 3D 折叠产物的手性与闭环键长' : 'Audit active 3D chirality & ring closure'}
                  className="px-2.5 py-2 rounded-xl border border-slate-200 hover:bg-[var(--fm-bg-hover)] font-semibold cursor-pointer"
                >
                  {lang === 'zh' ? '3D审计' : 'Audit'}
                </button>
              </div>
            </div>

            {auditRes && (
              <div
                className={`p-2.5 rounded-xl border text-[11px] ${
                  auditRes.passed ? 'bg-emerald-50 border-emerald-200 text-emerald-900' : 'bg-rose-50 border-rose-200 text-rose-900'
                }`}
              >
                <div className="font-bold flex items-center gap-1.5">
                  {auditRes.passed ? <CheckCircle2 className="w-3.5 h-3.5" /> : <AlertTriangle className="w-3.5 h-3.5" />}
                  {auditRes.passed
                    ? lang === 'zh' ? `3D 手性与闭环审计通过 (Chain ${auditRes.chain})` : `3D Chirality & Ring Audit PASS (${auditRes.chain})`
                    : lang === 'zh' ? `检出 ${auditRes.chirality_issue_count} 处手性异常` : `${auditRes.chirality_issue_count} chirality issue(s)`}
                </div>
              </div>
            )}

            {compiled && (
              <div className="space-y-1.5">
                <div className="text-[10.5px] text-slate-600 font-mono break-all">
                  HELM: {compiled.helm} · MW≈{compiled.estimated_mw_da} Da
                </div>
                <div className="flex items-center justify-between gap-1">
                  <div className="flex gap-1">
                    {(['boltz2', 'protenix', 'af3', 'cro'] as const).map((f) => (
                      <button
                        key={f}
                        onClick={() => setCompileFormat(f)}
                        className={`px-2 py-0.5 rounded text-[10px] font-bold cursor-pointer ${
                          compileFormat === f ? 'bg-sky-600 text-white' : 'bg-slate-100 text-slate-600'
                        }`}
                      >
                        {f === 'boltz2' ? 'Boltz-2' : f === 'protenix' ? 'Protenix-v1' : f === 'af3' ? 'AF3' : 'CRO CSV'}
                      </button>
                    ))}
                  </div>
                  <button
                    onClick={() => {
                      const txt =
                        compileFormat === 'boltz2'
                          ? compiled.boltz2_yaml
                          : compileFormat === 'protenix'
                          ? compiled.protenix_v1_json
                          : compileFormat === 'af3'
                          ? compiled.af3_json
                          : compiled.cro_synthesis_csv;
                      copyOut(compileFormat, txt);
                    }}
                    className="inline-flex items-center gap-1 text-sky-600 font-semibold cursor-pointer"
                  >
                    {copied === compileFormat ? <Check className="w-3 h-3" /> : <Copy className="w-3 h-3" />} Copy
                  </button>
                </div>
                <pre className="p-2.5 rounded-xl bg-slate-900 text-sky-100 text-[10px] max-h-56 overflow-auto">
                  {compileFormat === 'boltz2'
                    ? compiled.boltz2_yaml
                    : compileFormat === 'protenix'
                    ? compiled.protenix_v1_json
                    : compileFormat === 'af3'
                    ? compiled.af3_json
                    : compiled.cro_synthesis_csv}
                </pre>
              </div>
            )}
          </>
        )}
      </div>
    </div>
  );
}
