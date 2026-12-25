import React, { useMemo, useState } from 'react';
import {
  AlertTriangle,
  Ban,
  CheckCircle2,
  ChevronDown,
  ChevronRight,
  Download,
  FileText,
  FolderSearch,
  GitCompareArrows,
  Star,
  X,
} from 'lucide-react';
import { studioApi } from '../api/client';
import { TriageCandidate, TriageResponse } from '../types/studio';

interface Props {
  lang: 'zh' | 'en';
  triageData: TriageResponse | null;
  activeCandidatePath: string | null;
  starredPaths: Set<string>;
  onToggleStar: (path: string) => void;
  onResult: (res: TriageResponse) => void;
  onSelectCandidate: (cand: TriageCandidate) => void;
  /** 1-click T4 superposition of a candidate against the currently active pose. */
  onSuperposeCandidate?: (cand: TriageCandidate) => void;
  /** 1-click Δ-difference interaction compare against the currently active pose. */
  onDiffCandidate?: (cand: TriageCandidate) => void;
  onClose: () => void;
}

const VETO_LABELS: Record<string, { zh: string; en: string }> = {
  steric_clash: { zh: '空间穿模', en: 'Clash' },
  wrong_epitope: { zh: '表位偏离', en: 'Wrong epitope' },
  poor_packing: { zh: '界面空洞', en: 'Poor packing' },
  low_plddt: { zh: 'pLDDT 过低', en: 'Low pLDDT' },
  exposed_nh: { zh: '暴露 NH', en: 'Exposed NH' },
  developability_risk: { zh: '成药性红灯', en: 'Dev risk' },
};

export function BatchTriageDrawer({
  lang,
  triageData,
  activeCandidatePath,
  starredPaths,
  onToggleStar,
  onResult,
  onSelectCandidate,
  onSuperposeCandidate,
  onDiffCandidate,
  onClose,
}: Props) {
  const [folder, setFolder] = useState('');
  const [anchors, setAnchors] = useState('');
  const [loading, setLoading] = useState(false);
  const [err, setErr] = useState<string | null>(null);
  const [viewMode, setViewMode] = useState<'list' | 'pareto' | 'heatmap'>('list');
  const [showErrors, setShowErrors] = useState(false);
  const [vetoOpenPath, setVetoOpenPath] = useState<string | null>(null);
  const [filterDecision, setFilterDecision] = useState<'all' | 'active' | 'accept' | 'veto'>('all');

  const runScan = async () => {
    setLoading(true);
    setErr(null);
    try {
      const anchorList = anchors
        .split(',')
        .map((s) => s.trim())
        .filter(Boolean);
      const res = await studioApi.runBatchTriage({
        folder: folder.trim() || null,
        anchor_residues: anchorList,
        recursive: true,
      });
      onResult(res);
    } catch (e: any) {
      setErr(e?.message || 'Scan failed');
    } finally {
      setLoading(false);
    }
  };

  const downloadText = (filename: string, content: string, mime: string) => {
    const blob = new Blob([content], { type: mime });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = filename;
    a.click();
    URL.revokeObjectURL(a.href);
  };

  const handleDownloadCsv = async () => {
    if (!triageData) return;
    const csv = await studioApi.exportBatchTriageCsv({
      folder: triageData.folder,
      anchor_residues: anchors
        .split(',')
        .map((s) => s.trim())
        .filter(Boolean),
    });
    downloadText('triage_summary.csv', csv, 'text/csv;charset=utf-8');
  };

  const handleExportShortlistFasta = async () => {
    if (!triageData) return;
    // Use server-persisted ledger state (decision === 'accept' || starred) so exported FASTA strictly matches backend!
    const hasAccepted = triageData.candidates.some((c) => c.decision === 'accept' || c.starred);
    const fasta = await studioApi.exportShortlistFasta({
      folder: triageData.folder,
      anchor_residues: anchors
        .split(',')
        .map((s) => s.trim())
        .filter(Boolean),
      only_accepted_or_starred: hasAccepted,
      top_n: 96,
    });
    downloadText('figmol_shortlist_for_seqclone.fasta', fasta, 'text/plain;charset=utf-8');
  };

  const setCandidateDecision = async (
    cand: TriageCandidate,
    decision: 'accept' | 'hold' | 'veto' | 'unreviewed',
    reasons: string[] = [],
  ) => {
    if (!triageData) return;
    try {
      await studioApi.updateTriageLedger({
        folder: triageData.folder,
        candidate_key: cand.path,
        decision,
        reasons,
        starred: decision === 'accept',
      });
      const updated: TriageResponse = {
        ...triageData,
        candidates: triageData.candidates.map((c) =>
          c.path === cand.path ? { ...c, decision, veto_reasons: reasons, starred: decision === 'accept' } : c,
        ),
      };
      onResult(updated);
      if (decision !== 'veto') setVetoOpenPath(null);
    } catch (e: any) {
      setErr(e?.message || 'Ledger update failed');
    }
  };

  const visibleCandidates = useMemo(() => {
    if (!triageData) return [];
    return triageData.candidates.filter((c) => {
      if (filterDecision === 'active') return c.decision !== 'veto';
      if (filterDecision === 'accept') return c.decision === 'accept' || c.starred || starredPaths.has(c.path);
      if (filterDecision === 'veto') return c.decision === 'veto';
      return true;
    });
  }, [triageData, filterDecision, starredPaths]);

  // Pareto scatter plot geometry (ΔSASA vs Composite/ipSAE score)
  const paretoSvgModel = useMemo(() => {
    if (!triageData || triageData.candidates.length === 0) return null;
    const cands = triageData.candidates;
    const maxSasa = Math.max(400, ...cands.map((c) => c.buried_area_a2 || 0)) * 1.08;
    const maxScore = Math.max(1.0, ...cands.map((c) => c.composite_score || 0)) * 1.05;
    const W = 310;
    const H = 195;
    const padL = 36;
    const padR = 14;
    const padT = 16;
    const padB = 28;
    const plotW = W - padL - padR;
    const plotH = H - padT - padB;
    const pts = cands.map((c) => ({
      cand: c,
      x: padL + ((c.buried_area_a2 || 0) / maxSasa) * plotW,
      y: padT + plotH - ((c.composite_score || 0) / maxScore) * plotH,
    }));
    const frontier = pts.filter((p) => p.cand.is_pareto_optimal).sort((a, b) => a.x - b.x);
    return { W, H, padL, padT, plotW, plotH, maxSasa, maxScore, pts, frontier };
  }, [triageData]);

  return (
    <div className="h-full flex flex-col bg-white">
      <div className="flex items-center justify-between px-4 py-3 border-b border-slate-200">
        <div className="flex items-center gap-2">
          <FolderSearch className="w-4 h-4 text-sky-600" />
          <h3 className="text-sm font-bold text-slate-900">
            {lang === 'zh' ? 'Lightroom 选片台 · 聚类与否决账本' : 'Lightroom Triage & Veto Ledger'}
          </h3>
        </div>
        <button onClick={onClose} className="p-1 rounded hover:bg-slate-100 text-slate-500 cursor-pointer">
          <X className="w-4 h-4" />
        </button>
      </div>

      <div className="p-3 border-b border-slate-200 space-y-2 bg-slate-50/70">
        <input
          value={folder}
          onChange={(e) => setFolder(e.target.value)}
          placeholder={lang === 'zh' ? '本地目录（支持 Boltz-2/RFD3/BindCraft/Chai-1/Protenix-v1）' : 'Folder (Boltz-2 / RFD3 / BindCraft / Chai-1 / Protenix-v1)'}
          className="w-full px-2.5 py-1.5 text-xs rounded-lg border border-slate-200 bg-white focus:outline-none focus:ring-2 ring-sky-500"
        />
        <div className="flex gap-1.5">
          <input
            value={anchors}
            onChange={(e) => setAnchors(e.target.value)}
            placeholder={lang === 'zh' ? '关键热点锚点（可选，如 Tyr56,Met769）' : 'Anchor hotspots (optional: Tyr56,Met769)'}
            className="flex-1 px-2.5 py-1.5 text-xs rounded-lg border border-slate-200 bg-white focus:outline-none focus:ring-2 ring-sky-500"
          />
          <button
            onClick={runScan}
            disabled={loading}
            className="px-3 py-1.5 rounded-lg text-xs font-bold bg-slate-900 text-white hover:bg-slate-800 disabled:opacity-50 cursor-pointer"
          >
            {loading ? (lang === 'zh' ? '扫描中…' : 'Scanning…') : lang === 'zh' ? '扫描聚类' : 'Scan'}
          </button>
        </div>
        {err && <p className="text-[11px] text-rose-600 font-medium">{err}</p>}
        {triageData && triageData.error_count > 0 && (
          <div className="rounded-lg border border-amber-200 bg-amber-50/80 overflow-hidden">
            <button
              onClick={() => setShowErrors((v) => !v)}
              className="w-full flex items-center gap-1.5 px-2 py-1.5 text-[11px] font-semibold text-amber-900 hover:bg-amber-100/70 cursor-pointer"
            >
              {showErrors ? <ChevronDown className="w-3.5 h-3.5" /> : <ChevronRight className="w-3.5 h-3.5" />}
              <AlertTriangle className="w-3.5 h-3.5" />
              {lang === 'zh'
                ? `${triageData.error_count} 个文件解析失败（已跳过）`
                : `${triageData.error_count} file(s) failed to parse (skipped)`}
            </button>
            {showErrors && (
              <ul className="max-h-28 overflow-y-auto px-2.5 pb-2 space-y-1">
                {triageData.errors.map((e) => (
                  <li key={e.file} className="text-[10.5px] leading-snug text-amber-900/90">
                    <span className="font-mono font-semibold">{e.file}</span>
                    <span className="text-amber-800/80"> — {e.error}</span>
                  </li>
                ))}
              </ul>
            )}
          </div>
        )}
        {triageData && (
          <div className="space-y-1.5 pt-1">
            <div className="flex flex-wrap items-center justify-between gap-1 text-[10.5px] text-slate-600">
              <span>
                {lang === 'zh'
                  ? `已评 ${triageData.succeeded_count} · 序列 ${triageData.sequence_clustering?.cluster_count ?? 0} 簇 · 表位 ${triageData.epitope_clustering?.cluster_count ?? 0} 簇`
                  : `${triageData.succeeded_count} poses · ${triageData.sequence_clustering?.cluster_count ?? 0} seq / ${triageData.epitope_clustering?.cluster_count ?? 0} epi clusters`}
              </span>
              <div className="flex items-center gap-1">
                {(['list', 'pareto', 'heatmap'] as const).map((vm) => (
                  <button
                    key={vm}
                    onClick={() => setViewMode(vm)}
                    className={`px-2 py-0.5 rounded font-semibold border cursor-pointer ${
                      viewMode === vm
                        ? 'bg-slate-900 text-white border-slate-900'
                        : 'bg-white text-slate-600 border-slate-200 hover:bg-slate-50'
                    }`}
                  >
                    {vm === 'list' ? (lang === 'zh' ? '列表' : 'List') : vm === 'pareto' ? 'Pareto' : 'IFP'}
                  </button>
                ))}
              </div>
            </div>
            <div className="flex flex-wrap items-center justify-between gap-1 text-[10.5px]">
              <div className="flex items-center gap-1">
                {(['all', 'active', 'accept', 'veto'] as const).map((f) => (
                  <button
                    key={f}
                    onClick={() => setFilterDecision(f)}
                    className={`px-1.5 py-0.5 rounded text-[10px] font-semibold cursor-pointer ${
                      filterDecision === f ? 'bg-sky-100 text-sky-800' : 'text-slate-500 hover:bg-slate-100'
                    }`}
                  >
                    {f === 'all'
                      ? lang === 'zh' ? '全部' : 'All'
                      : f === 'active'
                      ? lang === 'zh' ? '未否决' : 'Active'
                      : f === 'accept'
                      ? lang === 'zh' ? '入选' : 'Accept'
                      : lang === 'zh' ? '已否决' : 'Veto'}
                  </button>
                ))}
              </div>
              <div className="flex items-center gap-1">
                <button
                  onClick={handleExportShortlistFasta}
                  title={lang === 'zh' ? '导出优选序列 FASTA 直接导入 SeqClone 96孔板克隆' : 'Export shortlist FASTA for SeqClone'}
                  className="inline-flex items-center gap-1 px-2 py-0.5 rounded bg-emerald-50 text-emerald-800 border border-emerald-200 font-semibold hover:bg-emerald-100 cursor-pointer"
                >
                  <FileText className="w-3 h-3" /> FASTA→SeqClone
                </button>
                <button
                  onClick={handleDownloadCsv}
                  className="inline-flex items-center gap-1 px-1.5 py-0.5 rounded bg-white border border-slate-200 font-semibold hover:bg-slate-50 cursor-pointer"
                >
                  <Download className="w-3 h-3" /> CSV
                </button>
              </div>
            </div>
          </div>
        )}
      </div>

      <div className="flex-1 overflow-y-auto p-3">
        {!triageData ? (
          <div className="text-center py-10 text-xs text-slate-500 space-y-2">
            <p className="font-semibold text-slate-700">
              {lang === 'zh' ? '异构多模型本地零泄密 Lightroom 选片台' : 'Local-First Multi-Model Lightroom Triage'}
            </p>
            <p>
              {lang === 'zh'
                ? '自动识别 Boltz-2 / BoltzGen / RFD3 / BindCraft / Chai-1 / Protenix-v1，执行序列+表位聚类、Pareto 筛片、J/K 切图与否决理由账本。'
                : 'Auto-imports Boltz-2 / BoltzGen / RFD3 / BindCraft / Chai-1 / Protenix-v1 with sequence/epitope clustering, Pareto frontier & veto ledger.'}
            </p>
          </div>
        ) : viewMode === 'heatmap' ? (
          <div className="space-y-2">
            <div className="flex justify-end">
              <button
                onClick={() => downloadText('ifp_heatmap.svg', triageData.ifp_heatmap_svg, 'image/svg+xml')}
                className="inline-flex items-center gap-1 px-2 py-0.5 rounded text-[11px] bg-white border border-slate-200 font-semibold hover:bg-slate-50 cursor-pointer"
              >
                <Download className="w-3 h-3" /> {lang === 'zh' ? '下载矢量 SVG' : 'Download SVG'}
              </button>
            </div>
            <div
              className="border border-slate-200 rounded-xl p-2 bg-white overflow-x-auto"
              dangerouslySetInnerHTML={{ __html: triageData.ifp_heatmap_svg }}
            />
          </div>
        ) : viewMode === 'pareto' && paretoSvgModel ? (
          <div className="space-y-2">
            <div className="text-[11px] text-slate-600 font-medium">
              {lang === 'zh'
                ? 'Pareto 前沿散点（点击任意点秒切 3D）：横轴 ΔSASA，纵轴综合评分，实线为非支配前沿'
                : 'Pareto Frontier Scatter (click any dot): X = ΔSASA, Y = Composite Score'}
            </div>
            <svg
              viewBox={`0 0 ${paretoSvgModel.W} ${paretoSvgModel.H}`}
              className="w-full rounded-xl border border-slate-200 bg-slate-50/50"
            >
              <line
                x1={paretoSvgModel.padL}
                y1={paretoSvgModel.padT}
                x2={paretoSvgModel.padL}
                y2={paretoSvgModel.padT + paretoSvgModel.plotH}
                stroke="#94A3B8"
                strokeWidth={1}
              />
              <line
                x1={paretoSvgModel.padL}
                y1={paretoSvgModel.padT + paretoSvgModel.plotH}
                x2={paretoSvgModel.padL + paretoSvgModel.plotW}
                y2={paretoSvgModel.padT + paretoSvgModel.plotH}
                stroke="#94A3B8"
                strokeWidth={1}
              />
              {paretoSvgModel.frontier.length >= 2 && (
                <polyline
                  fill="none"
                  stroke="#0284C7"
                  strokeWidth={1.6}
                  strokeDasharray="4,2"
                  points={paretoSvgModel.frontier.map((p) => `${p.x.toFixed(1)},${p.y.toFixed(1)}`).join(' ')}
                />
              )}
              {paretoSvgModel.pts.map(({ cand, x, y }) => {
                const isAct = activeCandidatePath === cand.path;
                const fill =
                  cand.decision === 'veto'
                    ? '#CBD5E1'
                    : cand.decision === 'accept' || cand.starred
                    ? '#059669'
                    : cand.is_pareto_optimal
                    ? '#0284C7'
                    : '#64748B';
                return (
                  <g key={cand.path} className="cursor-pointer" onClick={() => onSelectCandidate(cand)}>
                    <title>{`#${cand.rank} ${cand.name} · Score ${cand.composite_score} · ΔSASA ${cand.buried_area_a2} Å²`}</title>
                    <circle
                      cx={x}
                      cy={y}
                      r={isAct ? 6 : cand.is_pareto_optimal ? 4.8 : 3.6}
                      fill={fill}
                      stroke={isAct ? '#0F172A' : '#FFFFFF'}
                      strokeWidth={isAct ? 2 : 1}
                    />
                  </g>
                );
              })}
              <text
                x={paretoSvgModel.padL + paretoSvgModel.plotW / 2}
                y={paretoSvgModel.H - 6}
                textAnchor="middle"
                fontSize={9.5}
                fill="#475569"
              >
                ΔSASA (Å²)
              </text>
              <text
                x={12}
                y={paretoSvgModel.padT + paretoSvgModel.plotH / 2}
                transform={`rotate(-90 12 ${paretoSvgModel.padT + paretoSvgModel.plotH / 2})`}
                textAnchor="middle"
                fontSize={9.5}
                fill="#475569"
              >
                Score
              </text>
            </svg>
          </div>
        ) : (
          <div className="space-y-1.5">
            {visibleCandidates.map((c) => {
              const active = activeCandidatePath === c.path;
              const starred = starredPaths.has(c.path) || c.starred || c.decision === 'accept';
              const vetoed = c.decision === 'veto';
              return (
                <div
                  key={c.path}
                  onClick={() => onSelectCandidate(c)}
                  className={`p-2.5 rounded-xl border cursor-pointer transition ${
                    vetoed
                      ? 'border-slate-200 bg-slate-50/70 opacity-65'
                      : active
                      ? 'border-sky-500 bg-sky-50/70 ring-1 ring-sky-400'
                      : 'border-slate-200 bg-white hover:border-slate-300 hover:bg-slate-50/60'
                  }`}
                >
                  <div className="flex items-center justify-between gap-1.5">
                    <div className="flex items-center gap-1.5 min-w-0">
                      <span className="text-[11px] font-bold text-sky-700 bg-sky-100 px-1.5 py-0.5 rounded">#{c.rank}</span>
                      <span className={`text-xs font-bold truncate ${vetoed ? 'line-through text-slate-400' : 'text-slate-900'}`}>
                        {c.name}
                      </span>
                      {c.is_pareto_optimal && (
                        <span className="px-1 py-0.5 rounded bg-sky-600 text-white text-[9px] font-bold">Pareto</span>
                      )}
                    </div>
                    <div className="flex items-center gap-0.5 shrink-0">
                      {!active && onDiffCandidate && (
                        <button
                          onClick={(e) => {
                            e.stopPropagation();
                            onDiffCandidate(c);
                          }}
                          title={lang === 'zh' ? '与当前结构做 Δ-差分互作对比' : 'Δ-Diff interactions vs active pose'}
                          className="px-1.5 py-0.5 rounded text-[10px] font-bold text-violet-700 bg-violet-50 hover:bg-violet-100 border border-violet-200 cursor-pointer"
                        >
                          Δ
                        </button>
                      )}
                      {!active && onSuperposeCandidate && (
                        <button
                          onClick={(e) => {
                            e.stopPropagation();
                            onSuperposeCandidate(c);
                          }}
                          title={lang === 'zh' ? 'T4 叠合到当前结构对比' : 'Superpose onto active pose (T4)'}
                          className="p-1 rounded text-slate-500 hover:text-sky-700 hover:bg-sky-50 cursor-pointer"
                        >
                          <GitCompareArrows className="w-3.5 h-3.5" />
                        </button>
                      )}
                      <button
                        onClick={(e) => {
                          e.stopPropagation();
                          onToggleStar(c.path);
                          void setCandidateDecision(c, starred ? 'unreviewed' : 'accept');
                        }}
                        title={lang === 'zh' ? '标记入选 (Accept)' : 'Accept / Star'}
                        className={`p-1 rounded cursor-pointer ${starred ? 'text-emerald-600' : 'text-slate-300 hover:text-emerald-500'}`}
                      >
                        {starred ? <CheckCircle2 className="w-3.5 h-3.5" /> : <Star className="w-3.5 h-3.5" />}
                      </button>
                      <button
                        onClick={(e) => {
                          e.stopPropagation();
                          setVetoOpenPath(vetoOpenPath === c.path ? null : c.path);
                        }}
                        title={lang === 'zh' ? '否决并记入理由账本' : 'Veto with reason'}
                        className={`p-1 rounded cursor-pointer ${vetoed ? 'text-rose-600 bg-rose-50' : 'text-slate-300 hover:text-rose-500'}`}
                      >
                        <Ban className="w-3.5 h-3.5" />
                      </button>
                    </div>
                  </div>
                  <div className="flex flex-wrap items-center gap-1 mt-1.5 text-[10px]">
                    <span className="px-1.5 py-0.5 rounded bg-slate-900 text-white font-bold">S {c.composite_score.toFixed(2)}</span>
                    {c.model_family && (
                      <span className="px-1.5 py-0.5 rounded bg-indigo-50 text-indigo-700 font-semibold">{c.model_family}</span>
                    )}
                    {c.seq_cluster_id && c.seq_cluster_id !== 'S0' && (
                      <span className="px-1 py-0.5 rounded bg-teal-50 text-teal-800 font-mono font-semibold">{c.seq_cluster_id}</span>
                    )}
                    {c.epitope_cluster_id && c.epitope_cluster_id !== 'E0' && (
                      <span className="px-1 py-0.5 rounded bg-amber-50 text-amber-800 font-mono font-semibold">{c.epitope_cluster_id}</span>
                    )}
                    <span className="px-1.5 py-0.5 rounded bg-slate-100 text-slate-700 font-semibold">
                      ΔSASA {c.buried_area_a2.toFixed(0)}
                    </span>
                    {c.ipsae != null && (
                      <span className="px-1.5 py-0.5 rounded bg-violet-50 text-violet-700 font-semibold">
                        ipSAE {c.ipsae.toFixed(2)}
                      </span>
                    )}
                    <span
                      className={`px-1.5 py-0.5 rounded font-semibold ${
                        c.steric_clashes > 0 ? 'bg-rose-50 text-rose-700' : 'bg-emerald-50 text-emerald-700'
                      }`}
                    >
                      {c.steric_clashes > 0 ? `Clash ${c.steric_clashes}` : '0 Clash'}
                    </span>
                  </div>
                  {c.veto_reasons && c.veto_reasons.length > 0 && (
                    <div className="mt-1 flex flex-wrap gap-1">
                      {c.veto_reasons.map((r) => (
                        <span key={r} className="px-1.5 py-0.5 rounded bg-rose-100 text-rose-800 text-[9.5px] font-semibold">
                          {VETO_LABELS[r]?.[lang] ?? r}
                        </span>
                      ))}
                    </div>
                  )}
                  {vetoOpenPath === c.path && (
                    <div
                      className="mt-2 pt-2 border-t border-slate-200 flex flex-wrap gap-1"
                      onClick={(e) => e.stopPropagation()}
                    >
                      {Object.entries(VETO_LABELS).map(([key, lbl]) => (
                        <button
                          key={key}
                          onClick={() => void setCandidateDecision(c, 'veto', [key])}
                          className="px-1.5 py-0.5 rounded bg-rose-50 hover:bg-rose-100 text-rose-700 border border-rose-200 text-[10px] font-semibold cursor-pointer"
                        >
                          {lbl[lang]}
                        </button>
                      ))}
                      {vetoed && (
                        <button
                          onClick={() => void setCandidateDecision(c, 'unreviewed', [])}
                          className="px-1.5 py-0.5 rounded bg-slate-100 hover:bg-slate-200 text-slate-700 text-[10px] font-semibold cursor-pointer"
                        >
                          {lang === 'zh' ? '撤销否决' : 'Undo veto'}
                        </button>
                      )}
                    </div>
                  )}
                </div>
              );
            })}
          </div>
        )}
      </div>
    </div>
  );
}
