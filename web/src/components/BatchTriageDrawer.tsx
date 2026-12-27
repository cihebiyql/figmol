import React, { useEffect, useMemo, useState } from 'react';
import {
  AlertTriangle,
  ArrowUpDown,
  Ban,
  CheckCircle2,
  ChevronDown,
  ChevronRight,
  Download,
  FileText,
  FlaskConical,
  FolderSearch,
  GitCompareArrows,
  ShieldCheck,
  Star,
  X,
} from 'lucide-react';
import { studioApi } from '../api/client';
import { TriageCandidate, TriageResponse } from '../types/studio';
import {
  ASSESSMENT_META,
  CONCORDANCE_META,
  PENDING_BADGE_CLASS,
  compareByAssessment,
  compareByWetAffinity,
  fmtNm,
  hasRealAssay,
  headlineConcordance,
  pendingCaveat,
  isPendingAssessment,
  wetReadout,
} from '../lib/wetPotency';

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
  /** Keep global J/K keyboard shortcuts synchronized with the active filtered & sorted view. */
  onVisibleCandidatesChange?: (visible: TriageCandidate[]) => void;
  onClose: () => void;
}

type SortKey = 'default' | 'wet_affinity' | 'concordance' | 'vina';

const VETO_LABELS: Record<string, { zh: string; en: string }> = {
  steric_clash: { zh: '空间穿模', en: 'Clash' },
  wrong_epitope: { zh: '表位偏离', en: 'Wrong epitope' },
  poor_packing: { zh: '界面空洞', en: 'Poor packing' },
  low_plddt: { zh: 'pLDDT 过低', en: 'Low pLDDT' },
  exposed_nh: { zh: '暴露 NH', en: 'Exposed NH' },
  developability_risk: { zh: '成药性红灯', en: 'Dev risk' },
};

/** Explain, in the row, why a measured number is not being used as a potency call. */
function affinityCaveat(
  af: NonNullable<TriageCandidate['assay_feedback']>,
  lang: 'zh' | 'en',
): { label: string; title: string; tone: 'warn' | 'ok' } | null {
  if (af.affinity_censored && af.censor_reason) {
    return {
      tone: 'ok',
      label:
        lang === 'zh'
          ? `Kd ≤ ${fmtNm(af.kd_nm_upper_bound ?? 0)}（解离过慢，上界）`
          : `Kd ≤ ${fmtNm(af.kd_nm_upper_bound ?? 0)} (slow off-rate, bound)`,
      title:
        lang === 'zh'
          ? `${af.censor_reason}：拟合出的 k_off 是上界，因此动力学 Kd 是真实 Kd 的上界——至少这么紧，可能更紧。报告值 ${af.reported_kinetic_kd_nm ?? '-'} nM。`
          : `${af.censor_reason}: the fitted k_off is an upper bound, so the kinetic Kd bounds the true Kd from above - at least this tight, possibly tighter. Reported ${af.reported_kinetic_kd_nm ?? '-'} nM.`,
    };
  }
  if (af.affinity_unavailable_kinetic) {
    return {
      tone: 'warn',
      label:
        lang === 'zh'
          ? `动力学 Kd 不可用（报告 ${af.reported_kinetic_kd_nm ?? '-'} nM）`
          : `Kinetic Kd unusable (reported ${af.reported_kinetic_kd_nm ?? '-'} nM)`,
      title: af.affinity_unavailable_reason ?? '',
    };
  }
  return null;
}

/** Human-readable account of an unresolved assay identity, with both candidate values and sources. */
function assayConflictTitle(af: NonNullable<TriageCandidate['assay_feedback']>, lang: 'zh' | 'en'): string {
  const head =
    lang === 'zh'
      ? '两条同等强度的实验记录互相矛盾，因此没有取值：'
      : 'Two equally-strong assay records contradict each other, so no value was published:';
  const lines = (af.assay_conflicts ?? []).map(
    (k) =>
      `${k.kind} · ${k.field}: ${String(k.overlay_value)} @ ${k.overlay_source ?? '?'} (${k.overlay_match_tier ?? '-'})` +
      ` vs ${String(k.base_value)} @ ${k.base_source ?? '?'} (${k.base_match_tier ?? '-'})`,
  );
  return [head, ...lines].join('\n');
}
function toneBadgeClass(tone: 'ok' | 'warn' | 'danger' | 'special' | 'muted'): string {
  if (tone === 'ok') return 'bg-[var(--fm-ok-bg)] text-[var(--fm-ok-ink)] border border-[var(--fm-ok-border)]';
  if (tone === 'warn') return 'bg-[var(--fm-warn-bg)] text-[var(--fm-warn-ink)] border border-[var(--fm-warn-border)]';
  if (tone === 'danger') return 'bg-[var(--fm-danger-bg)] text-[var(--fm-danger-ink)] border border-[var(--fm-danger-border)]';
  if (tone === 'special') return 'bg-[var(--fm-special-bg)] text-[var(--fm-special-ink)] border border-[var(--fm-special-border)]';
  return 'bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)] border border-[var(--fm-border-hairline)]';
}

function assayQcTone(status?: string | null): 'ok' | 'warn' | 'danger' | 'muted' {
  const s = (status || '').toUpperCase();
  if (s === 'PASS' || s === 'CONFIRMED_HIT' || s === 'HIT') return 'ok';
  if (s === 'WARN' || s === 'WEAK' || s === 'BORDERLINE') return 'warn';
  if (s === 'FAIL' || s === 'REJECT' || s === 'INACTIVE') return 'danger';
  // `INDETERMINATE (...)` comes from the backend label ceiling: the verdict is unknown, so the badge
  // must stay neutral. It already falls through to 'muted'; named here so the intent is visible.
  if (s.startsWith('INDETERMINATE')) return 'muted';
  return 'muted';
}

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
  onVisibleCandidatesChange,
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
  const [onlyPbPass, setOnlyPbPass] = useState(false);
  const [onlyWithAssay, setOnlyWithAssay] = useState(false);
  const [seqClusterFilter, setSeqClusterFilter] = useState<string>('all');
  const [epiClusterFilter, setEpiClusterFilter] = useState<string>('all');
  const [sortBy, setSortBy] = useState<SortKey>('default');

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
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    a.click();
    window.setTimeout(() => URL.revokeObjectURL(url), 10000);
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

  // Detect whether batch includes real wet-lab AssayLink or FigDock fields so N/A disclosures stay honest & contextual
  const batchFlags = useMemo(() => {
    const cands = triageData?.candidates ?? [];
    const assayCount = cands.filter((c) => hasRealAssay(c.assay_feedback)).length;
    const pbEvaluatedCount = cands.filter((c) => c.pb_valid !== null && c.pb_valid !== undefined).length;
    const pbPassCount = cands.filter((c) => c.pb_valid === true).length;
    const vinaCount = cands.filter((c) => c.vina_kcal_mol != null && Number.isFinite(c.vina_kcal_mol)).length;
    const seqClusters = Array.from(new Set(cands.map((c) => c.seq_cluster_id).filter(Boolean) as string[])).sort();
    const epiClusters = Array.from(new Set(cands.map((c) => c.epitope_cluster_id).filter(Boolean) as string[])).sort();
    return {
      hasAnyAssay: assayCount > 0,
      assayCount,
      hasAnyFigDock: pbEvaluatedCount > 0 || vinaCount > 0 || cands.some((c) => c.model_family === 'figdock'),
      pbEvaluatedCount,
      pbPassCount,
      vinaCount,
      seqClusters,
      epiClusters,
    };
  }, [triageData]);

  const visibleCandidates = useMemo(() => {
    if (!triageData) return [];
    const filtered = triageData.candidates.filter((c) => {
      if (filterDecision === 'active' && c.decision === 'veto') return false;
      if (filterDecision === 'accept' && !(c.decision === 'accept' || c.starred || starredPaths.has(c.path))) return false;
      if (filterDecision === 'veto' && c.decision !== 'veto') return false;
      if (onlyPbPass && c.pb_valid !== true) return false;
      if (onlyWithAssay && !hasRealAssay(c.assay_feedback)) return false;
      if (seqClusterFilter !== 'all' && c.seq_cluster_id !== seqClusterFilter) return false;
      if (epiClusterFilter !== 'all' && c.epitope_cluster_id !== epiClusterFilter) return false;
      return true;
    });
    if (sortBy === 'default') return filtered;

    return [...filtered].sort((a, b) => {
      // Both comparators live in `../lib/wetPotency` so they can be unit-tested without React.
      if (sortBy === 'wet_affinity') return compareByWetAffinity(a, b);
      if (sortBy === 'concordance') return compareByAssessment(a, b);
      if (sortBy === 'vina') {
        const va = a.vina_kcal_mol != null && Number.isFinite(a.vina_kcal_mol) ? a.vina_kcal_mol : null;
        const vb = b.vina_kcal_mol != null && Number.isFinite(b.vina_kcal_mol) ? b.vina_kcal_mol : null;
        if (va != null && vb == null) return -1;
        if (va == null && vb != null) return 1;
        if (va != null && vb != null && va !== vb) return va - vb;
        return a.rank - b.rank;
      }
      return a.rank - b.rank;
    });
  }, [
    triageData,
    filterDecision,
    onlyPbPass,
    onlyWithAssay,
    seqClusterFilter,
    epiClusterFilter,
    sortBy,
    starredPaths,
  ]);

  useEffect(() => {
    onVisibleCandidatesChange?.(visibleCandidates);
  }, [visibleCandidates, onVisibleCandidatesChange]);

  // Pareto scatter plot geometry driven strictly by active `visibleCandidates` (honors PB / Assay / Cluster / Decision filters!)
  const paretoSvgModel = useMemo(() => {
    if (!triageData || visibleCandidates.length === 0) return null;
    const cands = visibleCandidates;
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
      sasa: c.buried_area_a2 || 0,
      score: c.composite_score || 0,
      x: padL + ((c.buried_area_a2 || 0) / maxSasa) * plotW,
      y: padT + plotH - ((c.composite_score || 0) / maxScore) * plotH,
    }));
    // Recompute non-dominated Pareto front dynamically over active visibleCandidates (strictly monotonic under filters!)
    const frontier = pts
      .filter((p) => {
        if (p.cand.decision === 'veto') return false;
        return !pts.some(
          (o) =>
            o !== p &&
            o.cand.decision !== 'veto' &&
            o.sasa >= p.sasa &&
            o.score >= p.score &&
            (o.sasa > p.sasa || o.score > p.score),
        );
      })
      .sort((a, b) => a.x - b.x || a.y - b.y);
    return { W, H, padL, padT, plotW, plotH, maxSasa, maxScore, pts, frontier };
  }, [triageData, visibleCandidates]);

  return (
    <div data-testid="batch-triage-drawer" className="h-full flex flex-col bg-[var(--fm-bg-chrome)] text-[var(--fm-ink-primary)]">
      <div className="flex items-center justify-between px-4 py-3 border-b border-[var(--fm-border-hairline)]">
        <div className="flex items-center gap-2 min-w-0">
          <FolderSearch className="w-4 h-4 text-[var(--fm-accent-ink)] shrink-0" />
          <h3 className="text-[13px] font-bold text-[var(--fm-ink-primary)] truncate">
            {lang === 'zh' ? '干湿融合选片台 · 聚类与账本' : 'Dry-Wet Triage & Veto Ledger'}
          </h3>
        </div>
        <button
          type="button"
          aria-label={lang === 'zh' ? '关闭选片台' : 'Close Triage Drawer'}
          onClick={onClose}
          className="p-1 rounded-lg hover:bg-[var(--fm-bg-hover)] text-[var(--fm-ink-muted)] hover:text-[var(--fm-ink-primary)] cursor-pointer transition"
        >
          <X className="w-4 h-4" />
        </button>
      </div>

      <div className="p-3 border-b border-[var(--fm-border-hairline)] space-y-2 bg-[var(--fm-bg-subtle)]/60">
        <input
          data-testid="triage-folder-input"
          value={folder}
          onChange={(e) => setFolder(e.target.value)}
          placeholder={
            lang === 'zh'
              ? '本地目录（Boltz-2 / FigDock / AssayLink / BindCraft / AF3）'
              : 'Folder (Boltz-2 / FigDock / AssayLink / BindCraft / AF3)'
          }
          className="w-full px-2.5 py-1.5 text-xs rounded-lg border border-[var(--fm-border-strong)] bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] focus:outline-none focus:ring-2 ring-[var(--fm-accent)]"
        />
        <div className="flex gap-1.5">
          <input
            value={anchors}
            onChange={(e) => setAnchors(e.target.value)}
            placeholder={lang === 'zh' ? '关键热点锚点（可选，如 Tyr56,Met769）' : 'Anchor hotspots (optional: Tyr56,Met769)'}
            className="flex-1 px-2.5 py-1.5 text-xs rounded-lg border border-[var(--fm-border-strong)] bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] focus:outline-none focus:ring-2 ring-[var(--fm-accent)]"
          />
          <button
            type="button"
            data-testid="btn-triage-scan"
            onClick={runScan}
            disabled={loading}
            className="px-3 py-1.5 rounded-lg text-xs font-semibold bg-[var(--fm-accent)] hover:bg-[var(--fm-accent-hover)] text-white disabled:opacity-50 cursor-pointer transition shrink-0"
          >
            {loading ? (lang === 'zh' ? '扫描中…' : 'Scanning…') : lang === 'zh' ? '扫描聚类' : 'Scan'}
          </button>
        </div>
        {err && <p className="text-[11px] text-[var(--fm-danger-ink)] font-medium">{err}</p>}
        {triageData && triageData.error_count > 0 && (
          <div className="rounded-lg border border-[var(--fm-warn-border)] bg-[var(--fm-warn-bg)] overflow-hidden">
            <button
              type="button"
              onClick={() => setShowErrors((v) => !v)}
              className="w-full flex items-center gap-1.5 px-2 py-1.5 text-[11px] font-semibold text-[var(--fm-warn-ink)] hover:brightness-95 cursor-pointer"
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
                  <li key={e.file} className="text-[10.5px] leading-snug text-[var(--fm-warn-ink)]">
                    <span className="font-mono font-semibold">{e.file}</span>
                    <span> — {e.error}</span>
                  </li>
                ))}
              </ul>
            )}
          </div>
        )}

        {triageData && (
          <div className="space-y-1.5 pt-1">
            {/* Dry-Wet / FigDock Telemetry Ribbon */}
            {(batchFlags.hasAnyAssay || batchFlags.hasAnyFigDock) && (
              <div
                data-testid="triage-fusion-summary"
                className="flex flex-wrap items-center gap-1.5 px-2 py-1 rounded-lg bg-[var(--fm-bg-surface)] border border-[var(--fm-border-hairline)] text-[10px] fm-num"
              >
                {batchFlags.hasAnyAssay && (
                  <span className="inline-flex items-center gap-1 font-semibold text-[var(--fm-ok-ink)]">
                    <FlaskConical className="w-3 h-3" />
                    {lang === 'zh'
                      ? `AssayLink 湿实验 ${batchFlags.assayCount}/${triageData.succeeded_count}`
                      : `AssayLink ${batchFlags.assayCount}/${triageData.succeeded_count}`}
                  </span>
                )}
                {/* Explicit denominator disclosure: without it a concordance rate silently gets
                    computed on a shrunken set that excludes every unassessable candidate. */}
                {triageData.wet_assessment_summary && (
                  <span
                    data-testid="triage-assessment-disclosure"
                    title={`${triageData.wet_assessment_summary.disclosure}${
                      triageData.wet_potency_policy
                        ? `\n${
                            lang === 'zh' ? 'Kd/Ki 阈值' : 'Kd/Ki threshold'
                          }: ${triageData.wet_potency_policy.affinity_threshold_nm} nM (${
                            triageData.wet_potency_policy.affinity_threshold_source
                          }) · ${triageData.wet_potency_policy.affinity_threshold_basis}`
                        : ''
                    }`}
                    className="inline-flex items-center gap-1 font-semibold text-[var(--fm-ink-secondary)]"
                  >
                    {lang === 'zh'
                      ? `已判定 ${triageData.wet_assessment_summary.concordance_denominator}/${triageData.wet_assessment_summary.total_candidates} · ${triageData.wet_assessment_summary.not_assessed_count} 个因缺阈值、实验上下文或抑制模式未判定`
                      : `Assessed ${triageData.wet_assessment_summary.concordance_denominator}/${triageData.wet_assessment_summary.total_candidates} · ${triageData.wet_assessment_summary.not_assessed_count} not assessed (no threshold, assay context or comparable mode)`}
                  </span>
                )}
                {/* Only ONE number may be shown, and it must be the direct tier: a mixed
                    denominator is not homogeneous in evidence quality, and Cheng-Prusoff shifts a
                    whole batch in one direction rather than merely adding noise. */}
                {triageData.wet_assessment_summary && (
                  <span
                    data-testid="triage-concordance-direct"
                    title={triageData.wet_assessment_summary.disclosure}
                    className="inline-flex items-center gap-1 font-semibold text-[var(--fm-ink-secondary)]"
                  >
                    {(() => {
                      const h = headlineConcordance(triageData.wet_assessment_summary);
                      const incl = triageData.wet_assessment_summary.concordance_rate_including_derived;
                      const pct = h.rate == null ? 'n/a' : `${Math.round(h.rate * 100)}%`;
                      const inclPct = incl.rate == null ? 'n/a' : `${Math.round(incl.rate * 100)}%`;
                      return lang === 'zh'
                        ? `一致率(实测) ${pct} n=${h.n} · 含推导 ${inclPct} n=${incl.n}`
                        : `Concordance (direct) ${pct} n=${h.n} · incl. derived ${inclPct} n=${incl.n}`;
                    })()}
                  </span>
                )}
                {triageData.wet_potency_policy && (
                  <span
                    data-testid="triage-threshold-line"
                    className="inline-flex items-center gap-1 font-semibold text-[var(--fm-ink-muted)]"
                  >
                    {lang === 'zh'
                      ? `Kd/Ki 线 ${triageData.wet_potency_policy.affinity_threshold_nm} nM (${
                          triageData.wet_potency_policy.affinity_threshold_source === 'user' ? '项目设定' : '默认约定'
                        })`
                      : `Kd/Ki line ${triageData.wet_potency_policy.affinity_threshold_nm} nM (${triageData.wet_potency_policy.affinity_threshold_source})`}
                  </span>
                )}
                {batchFlags.hasAnyFigDock && (
                  <span className="inline-flex items-center gap-1 font-semibold text-[var(--fm-accent-ink)]">
                    <ShieldCheck className="w-3 h-3" />
                    {batchFlags.pbEvaluatedCount > 0
                      ? lang === 'zh'
                        ? `PB 通过 ${batchFlags.pbPassCount}/${batchFlags.pbEvaluatedCount}`
                        : `PB PASS ${batchFlags.pbPassCount}/${batchFlags.pbEvaluatedCount}`
                      : 'PB N/A'}
                  </span>
                )}
                {(triageData.sidecar_warning_total ?? triageData.sidecar_warning_count ?? 0) > 0 && (
                  <span
                    data-testid="triage-sidecar-warning-badge"
                    title={[
                      ...(triageData.sidecar_warnings ?? []).map((w) => `${w.file}: ${w.error}`),
                      ...(triageData.sidecar_warnings_truncated &&
                      !(triageData.sidecar_warnings ?? []).some((w) => w.file === '(sidecar warning cap)')
                        ? [
                            lang === 'zh'
                              ? `（仅显示前 ${triageData.sidecar_warnings?.length ?? 0} 条，共 ${triageData.sidecar_warning_total} 条）`
                              : `(showing first ${triageData.sidecar_warnings?.length ?? 0} of ${triageData.sidecar_warning_total})`,
                          ]
                        : []),
                    ].join('\n')}
                    className="inline-flex items-center gap-1 font-semibold text-[var(--fm-warn-ink)]"
                  >
                    <AlertTriangle className="w-3 h-3" />
                    {lang === 'zh'
                      ? `边车告警 ${triageData.sidecar_warning_total ?? triageData.sidecar_warning_count}${triageData.sidecar_warnings_truncated ? '（已截断）' : ''}`
                      : `Sidecar Warn ${triageData.sidecar_warning_total ?? triageData.sidecar_warning_count}${triageData.sidecar_warnings_truncated ? ' (truncated)' : ''}`}
                  </span>
                )}
                {triageData.files_truncated && (
                  <span
                    data-testid="triage-scan-truncated-badge"
                    title={
                      lang === 'zh'
                        ? `文件夹内共发现 ${triageData.discovered_count} 个结构，仅扫描了前 ${triageData.scanned_count} 个`
                        : `${triageData.discovered_count} structures found, only the first ${triageData.scanned_count} scanned`
                    }
                    className="inline-flex items-center gap-1 font-semibold text-[var(--fm-warn-ink)]"
                  >
                    <AlertTriangle className="w-3 h-3" />
                    {lang === 'zh'
                      ? `扫描截断 ${triageData.scanned_count}/${triageData.discovered_count}`
                      : `Scan truncated ${triageData.scanned_count}/${triageData.discovered_count}`}
                  </span>
                )}
              </div>
            )}

            <div className="flex flex-wrap items-center justify-between gap-1 text-[10.5px] text-[var(--fm-ink-secondary)]">
              <span className="fm-num">
                {lang === 'zh'
                  ? `显示 ${visibleCandidates.length}/${triageData.succeeded_count} · 序列 ${triageData.sequence_clustering?.cluster_count ?? 0} 簇 · 表位 ${triageData.epitope_clustering?.cluster_count ?? 0} 簇`
                  : `${visibleCandidates.length}/${triageData.succeeded_count} poses · ${triageData.sequence_clustering?.cluster_count ?? 0} seq / ${triageData.epitope_clustering?.cluster_count ?? 0} epi`}
              </span>
              <div className="flex items-center gap-1">
                {(['list', 'pareto', 'heatmap'] as const).map((vm) => (
                  <button
                    key={vm}
                    type="button"
                    aria-pressed={viewMode === vm}
                    onClick={() => setViewMode(vm)}
                    className={`px-2 py-0.5 rounded font-semibold border cursor-pointer transition ${
                      viewMode === vm
                        ? 'bg-[var(--fm-accent)] text-white border-[var(--fm-accent)]'
                        : 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-secondary)] border-[var(--fm-border-hairline)] hover:text-[var(--fm-ink-primary)]'
                    }`}
                  >
                    {vm === 'list' ? (lang === 'zh' ? '列表' : 'List') : vm === 'pareto' ? 'Pareto' : 'IFP'}
                  </button>
                ))}
              </div>
            </div>

            {/* Sort & Scientific Gating Bar (Wet Affinity / Dry-Wet Concordance / Vina + PB PASS / Has Assay) */}
            <div className="flex flex-wrap items-center gap-1.5 text-[10.5px]">
              <div className="inline-flex items-center gap-1 flex-1 min-w-[140px]">
                <ArrowUpDown className="w-3 h-3 text-[var(--fm-ink-muted)] shrink-0" />
                <select
                  data-testid="triage-sort-select"
                  aria-label={lang === 'zh' ? '候选排序方式' : 'Sort candidates'}
                  value={sortBy}
                  onChange={(e) => setSortBy(e.target.value as SortKey)}
                  className="flex-1 px-1.5 py-0.5 rounded-md border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-surface)] text-[10.5px] font-semibold text-[var(--fm-ink-primary)] cursor-pointer"
                >
                  <option value="default">{lang === 'zh' ? '排序：综合评分' : 'Sort: Composite'}</option>
                  <option value="wet_affinity">{lang === 'zh' ? '排序：湿实验亲和力优先' : 'Sort: Wet-Lab Affinity ↑'}</option>
                  <option value="concordance">{lang === 'zh' ? '排序：干湿一致性优先' : 'Sort: Dry-Wet Concordance'}</option>
                  <option value="vina">{lang === 'zh' ? '排序：Vina 结合能优先' : 'Sort: Vina kcal/mol ↑'}</option>
                </select>
              </div>
              <button
                type="button"
                data-testid="filter-pb-pass"
                aria-pressed={onlyPbPass}
                onClick={() => setOnlyPbPass((v) => !v)}
                className={`px-2 py-0.5 rounded-md text-[10px] font-semibold border cursor-pointer transition ${
                  onlyPbPass
                    ? 'bg-[var(--fm-ok-bg)] text-[var(--fm-ok-ink)] border-[var(--fm-ok-border)]'
                    : 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-secondary)] border-[var(--fm-border-hairline)] hover:text-[var(--fm-ink-primary)]'
                }`}
              >
                {lang === 'zh' ? '仅 PB 通过' : 'PB PASS'}
              </button>
              <button
                type="button"
                data-testid="filter-has-assay"
                aria-pressed={onlyWithAssay}
                onClick={() => setOnlyWithAssay((v) => !v)}
                className={`px-2 py-0.5 rounded-md text-[10px] font-semibold border cursor-pointer transition ${
                  onlyWithAssay
                    ? 'bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] border-[var(--fm-accent)]/40'
                    : 'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-secondary)] border-[var(--fm-border-hairline)] hover:text-[var(--fm-ink-primary)]'
                }`}
              >
                {lang === 'zh' ? '仅含湿实验' : 'Has Assay'}
              </button>
            </div>

            {(batchFlags.seqClusters.length > 1 || batchFlags.epiClusters.length > 1) && (
              <div className="flex flex-wrap items-center gap-1.5 text-[10px]">
                {batchFlags.seqClusters.length > 1 && (
                  <select
                    data-testid="filter-seq-cluster"
                    aria-label={lang === 'zh' ? '按序列簇筛选' : 'Filter by sequence cluster'}
                    value={seqClusterFilter}
                    onChange={(e) => setSeqClusterFilter(e.target.value)}
                    className="flex-1 min-w-[110px] px-1.5 py-0.5 rounded-md border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-surface)] text-[10px] font-semibold text-[var(--fm-ink-primary)] cursor-pointer"
                  >
                    <option value="all">{lang === 'zh' ? '序列簇：全部' : 'Seq Cluster: All'}</option>
                    {batchFlags.seqClusters.map((cl) => (
                      <option key={cl} value={cl}>
                        {lang === 'zh' ? `序列簇 ${cl}` : `Seq ${cl}`}
                      </option>
                    ))}
                  </select>
                )}
                {batchFlags.epiClusters.length > 1 && (
                  <select
                    data-testid="filter-epi-cluster"
                    aria-label={lang === 'zh' ? '按表位簇筛选' : 'Filter by epitope cluster'}
                    value={epiClusterFilter}
                    onChange={(e) => setEpiClusterFilter(e.target.value)}
                    className="flex-1 min-w-[110px] px-1.5 py-0.5 rounded-md border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-surface)] text-[10px] font-semibold text-[var(--fm-ink-primary)] cursor-pointer"
                  >
                    <option value="all">{lang === 'zh' ? '表位簇：全部' : 'Epi Cluster: All'}</option>
                    {batchFlags.epiClusters.map((cl) => (
                      <option key={cl} value={cl}>
                        {lang === 'zh' ? `表位簇 ${cl}` : `Epi ${cl}`}
                      </option>
                    ))}
                  </select>
                )}
              </div>
            )}

            <div className="flex flex-wrap items-center justify-between gap-1 text-[10.5px]">
              <div className="flex items-center gap-1">
                {(['all', 'active', 'accept', 'veto'] as const).map((f) => (
                  <button
                    key={f}
                    type="button"
                    aria-pressed={filterDecision === f}
                    onClick={() => setFilterDecision(f)}
                    className={`px-1.5 py-0.5 rounded text-[10px] font-semibold cursor-pointer transition ${
                      filterDecision === f
                        ? 'bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)]'
                        : 'text-[var(--fm-ink-muted)] hover:bg-[var(--fm-bg-hover)] hover:text-[var(--fm-ink-primary)]'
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
                  type="button"
                  onClick={handleExportShortlistFasta}
                  title={lang === 'zh' ? '导出优选序列 FASTA 直接导入 SeqClone 96孔板克隆' : 'Export shortlist FASTA for SeqClone'}
                  className="inline-flex items-center gap-1 px-2 py-0.5 rounded bg-[var(--fm-ok-bg)] text-[var(--fm-ok-ink)] border border-[var(--fm-ok-border)] font-semibold hover:brightness-95 cursor-pointer"
                >
                  <FileText className="w-3 h-3" /> FASTA→SeqClone
                </button>
                <button
                  type="button"
                  data-testid="btn-triage-csv"
                  onClick={handleDownloadCsv}
                  className="inline-flex items-center gap-1 px-1.5 py-0.5 rounded bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] border border-[var(--fm-border-hairline)] font-semibold hover:bg-[var(--fm-bg-hover)] cursor-pointer"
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
          <div className="text-center py-10 text-xs text-[var(--fm-ink-secondary)] space-y-2">
            <p className="font-semibold text-[var(--fm-ink-primary)]">
              {lang === 'zh' ? '异构多模型干湿融合 Lightroom 选片台' : 'Local-First Dry-Wet Fusion Triage Workbench'}
            </p>
            <p className="leading-relaxed">
              {lang === 'zh'
                ? '自动接入 Boltz-2 / FigDock (Vina + PoseBusters) / AssayLink (Kd·IC50·Tm·QC) / BindCraft / AF3，执行序列+表位聚类、干湿一致性排序、J/K 切图与防注入 CSV 导出。'
                : 'Auto-ingests Boltz-2 / FigDock (Vina + PoseBusters) / AssayLink (Kd·IC50·Tm·QC) / BindCraft / AF3 with clustering, dry-wet concordance sorting & formula-safe CSV.'}
            </p>
          </div>
        ) : viewMode === 'heatmap' ? (
          <div className="space-y-2">
            <div className="flex justify-end">
              <button
                type="button"
                onClick={() => downloadText('ifp_heatmap.svg', triageData.ifp_heatmap_svg, 'image/svg+xml')}
                className="inline-flex items-center gap-1 px-2 py-0.5 rounded text-[11px] bg-[var(--fm-bg-surface)] text-[var(--fm-ink-primary)] border border-[var(--fm-border-hairline)] font-semibold hover:bg-[var(--fm-bg-hover)] cursor-pointer"
              >
                <Download className="w-3 h-3" /> {lang === 'zh' ? '下载矢量 SVG' : 'Download SVG'}
              </button>
            </div>
            <div
              className="border border-[var(--fm-border-hairline)] rounded-xl p-2 bg-[var(--fm-bg-surface)] overflow-x-auto [&_svg]:min-w-max [&_svg]:h-auto"
              dangerouslySetInnerHTML={{ __html: triageData.ifp_heatmap_svg }}
            />
          </div>
        ) : viewMode === 'pareto' && paretoSvgModel ? (
          <div className="space-y-2">
            <div className="text-[11px] text-[var(--fm-ink-secondary)] font-medium">
              {lang === 'zh'
                ? 'Pareto 前沿散点（点击任意点秒切 3D）：横轴 ΔSASA，纵轴综合评分，实线为非支配前沿'
                : 'Pareto Frontier Scatter (click any dot): X = ΔSASA, Y = Composite Score'}
            </div>
            <svg
              viewBox={`0 0 ${paretoSvgModel.W} ${paretoSvgModel.H}`}
              className="w-full rounded-xl border border-[var(--fm-border-hairline)] bg-[var(--fm-bg-surface)]"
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
                  stroke="#0B6BCB"
                  strokeWidth={1.6}
                  strokeDasharray="4,2"
                  points={paretoSvgModel.frontier.map((p) => `${p.x.toFixed(1)},${p.y.toFixed(1)}`).join(' ')}
                />
              )}
              {paretoSvgModel.pts.map(({ cand, x, y }) => {
                const isAct = activeCandidatePath === cand.path;
                const fill =
                  cand.decision === 'veto'
                    ? '#94A3B8'
                    : cand.decision === 'accept' || cand.starred
                    ? '#10B981'
                    : cand.is_pareto_optimal
                    ? '#0B6BCB'
                    : '#64748B';
                return (
                  <g
                    key={cand.path}
                    role="button"
                    tabIndex={0}
                    aria-label={`#${cand.rank} ${cand.name}`}
                    className="cursor-pointer focus:outline-none"
                    onClick={() => onSelectCandidate(cand)}
                    onKeyDown={(ev) => {
                      if (ev.key === 'Enter' || ev.key === ' ') {
                        ev.preventDefault();
                        onSelectCandidate(cand);
                      }
                    }}
                  >
                    <title>{`#${cand.rank} ${cand.name} · Score ${cand.composite_score} · ΔSASA ${cand.buried_area_a2} Å²`}</title>
                    <circle
                      cx={x}
                      cy={y}
                      r={isAct ? 6 : cand.is_pareto_optimal ? 4.8 : 3.6}
                      fill={fill}
                      stroke={isAct ? '#38BDF8' : '#FFFFFF'}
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
                fill="#64748B"
              >
                ΔSASA (Å²)
              </text>
              <text
                x={12}
                y={paretoSvgModel.padT + paretoSvgModel.plotH / 2}
                transform={`rotate(-90 12 ${paretoSvgModel.padT + paretoSvgModel.plotH / 2})`}
                textAnchor="middle"
                fontSize={9.5}
                fill="#64748B"
              >
                Score
              </text>
            </svg>
          </div>
        ) : visibleCandidates.length === 0 ? (
          <div className="text-center py-8 text-xs text-[var(--fm-ink-muted)]">
            {lang === 'zh' ? '当前筛选条件下无匹配候选，请放宽 PB / 湿实验筛选。' : 'No candidates match the active filters.'}
          </div>
        ) : (
          <div className="space-y-1.5">
            {visibleCandidates.map((c) => {
              const active = activeCandidatePath === c.path;
              const starred = starredPaths.has(c.path) || c.starred || c.decision === 'accept';
              const vetoed = c.decision === 'veto';
              // Every number and metric comes from the backend row; the UI never re-derives them.
              const wetAff = wetReadout(c);
              const concMeta =
                c.dry_wet_concordance && c.dry_wet_concordance !== 'unpaired'
                  ? CONCORDANCE_META[c.dry_wet_concordance]
                  : null;
              const pendingMeta =
                !concMeta && isPendingAssessment(c.wet_assessment_status)
                  ? ASSESSMENT_META[c.wet_assessment_status as string]
                  : null;
              const pbFailedList = c.pb_failed_checks ?? [];
              const showFigDockRow =
                batchFlags.hasAnyFigDock || c.vina_kcal_mol != null || c.pb_valid !== undefined || c.pb_status != null;
              const hasAssay = hasRealAssay(c.assay_feedback);
              const showAssayRow = batchFlags.hasAnyAssay || hasAssay;

              return (
                <div
                  key={c.path}
                  role="button"
                  tabIndex={0}
                  aria-pressed={active}
                  data-testid={`triage-cand-${c.name}`}
                  onClick={() => onSelectCandidate(c)}
                  onKeyDown={(ev) => {
                    if (ev.target === ev.currentTarget && (ev.key === 'Enter' || ev.key === ' ')) {
                      ev.preventDefault();
                      onSelectCandidate(c);
                    }
                  }}
                  className={`p-2.5 rounded-xl border cursor-pointer transition focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-[var(--fm-accent)] ${
                    vetoed
                      ? 'border-[var(--fm-border-hairline)] bg-[var(--fm-bg-subtle)]/50 opacity-65'
                      : active
                      ? 'border-[var(--fm-accent)] bg-[var(--fm-bg-active-soft)] ring-1 ring-[var(--fm-accent)]/35'
                      : 'border-[var(--fm-border-hairline)] bg-[var(--fm-bg-surface)] hover:border-[var(--fm-border-strong)] hover:bg-[var(--fm-bg-hover)]'
                  }`}
                >
                  <div className="flex items-center justify-between gap-1.5">
                    <div className="flex items-center gap-1.5 min-w-0">
                      <span className="text-[11px] fm-num font-bold text-[var(--fm-accent-ink)] bg-[var(--fm-bg-active-soft)] px-1.5 py-0.5 rounded">
                        #{c.rank}
                      </span>
                      <span
                        className={`text-xs font-bold truncate ${
                          vetoed ? 'line-through text-[var(--fm-ink-muted)]' : 'text-[var(--fm-ink-primary)]'
                        }`}
                      >
                        {c.name}
                      </span>
                      {c.is_pareto_optimal && (
                        <span
                          title={
                            c.assay_feedback?.qc_pass === false
                              ? lang === 'zh'
                                ? 'Pareto 前沿只由干端指标（composite/ΔSASA/冲突）决定，不含湿实验 QC——这一行的实验 QC 未通过'
                                : 'The Pareto frontier is computed from dry metrics only (composite/ΔSASA/clashes) and ignores wet-lab QC - this row FAILED assay QC'
                              : undefined
                          }
                          className={`px-1 py-0.5 rounded text-[9px] font-bold shrink-0 ${
                            c.assay_feedback?.qc_pass === false
                              ? 'bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-muted)] line-through'
                              : 'bg-[var(--fm-accent)] text-white'
                          }`}
                        >
                          Pareto
                        </span>
                      )}
                    </div>
                    <div className="flex items-center gap-0.5 shrink-0">
                      {!active && onDiffCandidate && (
                        <button
                          type="button"
                          onClick={(e) => {
                            e.stopPropagation();
                            onDiffCandidate(c);
                          }}
                          title={lang === 'zh' ? '与当前结构做 Δ-差分互作对比' : 'Δ-Diff interactions vs active pose'}
                          className="px-1.5 py-0.5 rounded text-[10px] font-bold bg-[var(--fm-special-bg)] text-[var(--fm-special-ink)] border border-[var(--fm-special-border)] hover:brightness-95 cursor-pointer"
                        >
                          Δ
                        </button>
                      )}
                      {!active && onSuperposeCandidate && (
                        <button
                          type="button"
                          onClick={(e) => {
                            e.stopPropagation();
                            onSuperposeCandidate(c);
                          }}
                          title={lang === 'zh' ? 'T4 叠合到当前结构对比' : 'Superpose onto active pose (T4)'}
                          className="p-1 rounded text-[var(--fm-ink-muted)] hover:text-[var(--fm-accent-ink)] hover:bg-[var(--fm-bg-active-soft)] cursor-pointer"
                        >
                          <GitCompareArrows className="w-3.5 h-3.5" />
                        </button>
                      )}
                      <button
                        type="button"
                        onClick={(e) => {
                          e.stopPropagation();
                          onToggleStar(c.path);
                          void setCandidateDecision(c, starred ? 'unreviewed' : 'accept');
                        }}
                        title={lang === 'zh' ? '标记入选 (Accept)' : 'Accept / Star'}
                        className={`p-1 rounded cursor-pointer ${
                          starred ? 'text-[var(--fm-ok-ink)]' : 'text-[var(--fm-ink-muted)] hover:text-[var(--fm-ok-ink)]'
                        }`}
                      >
                        {starred ? <CheckCircle2 className="w-3.5 h-3.5" /> : <Star className="w-3.5 h-3.5" />}
                      </button>
                      <button
                        type="button"
                        onClick={(e) => {
                          e.stopPropagation();
                          setVetoOpenPath(vetoOpenPath === c.path ? null : c.path);
                        }}
                        title={lang === 'zh' ? '否决并记入理由账本' : 'Veto with reason'}
                        className={`p-1 rounded cursor-pointer ${
                          vetoed
                            ? 'text-[var(--fm-danger-ink)] bg-[var(--fm-danger-bg)]'
                            : 'text-[var(--fm-ink-muted)] hover:text-[var(--fm-danger-ink)]'
                        }`}
                      >
                        <Ban className="w-3.5 h-3.5" />
                      </button>
                    </div>
                  </div>

                  {/* Row 1: Core Structure & AI Confidence Metrics */}
                  <div className="flex flex-wrap items-center gap-1 mt-1.5 text-[10px] fm-num">
                    <span className="px-1.5 py-0.5 rounded bg-[var(--fm-accent)] text-white font-bold">
                      S {c.composite_score.toFixed(2)}
                    </span>
                    {c.model_family && (
                      <span className="px-1.5 py-0.5 rounded bg-[var(--fm-special-bg)] text-[var(--fm-special-ink)] border border-[var(--fm-special-border)] font-semibold">
                        {c.model_family}
                      </span>
                    )}
                    {c.seq_cluster_id && c.seq_cluster_id !== 'S0' && (
                      <span className="px-1 py-0.5 rounded bg-[var(--fm-ok-bg)] text-[var(--fm-ok-ink)] fm-mono font-semibold">
                        {c.seq_cluster_id}
                      </span>
                    )}
                    {c.epitope_cluster_id && c.epitope_cluster_id !== 'E0' && (
                      <span className="px-1 py-0.5 rounded bg-[var(--fm-warn-bg)] text-[var(--fm-warn-ink)] fm-mono font-semibold">
                        {c.epitope_cluster_id}
                      </span>
                    )}
                    <span className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)] font-semibold">
                      ΔSASA {c.buried_area_a2.toFixed(0)}
                    </span>
                    {c.ipsae != null && (
                      <span className="px-1.5 py-0.5 rounded bg-[var(--fm-special-bg)] text-[var(--fm-special-ink)] font-semibold">
                        ipSAE {c.ipsae.toFixed(2)}
                      </span>
                    )}
                    <span className={`px-1.5 py-0.5 rounded font-semibold ${toneBadgeClass(c.steric_clashes > 0 ? 'danger' : 'ok')}`}>
                      {c.steric_clashes > 0 ? `Clash ${c.steric_clashes}` : '0 Clash'}
                    </span>
                  </div>

                  {/* Row 2: FigDock Docking Energy & PoseBusters Gating (honest N/A when unmeasured!) */}
                  {showFigDockRow && (
                    <div className="flex flex-wrap items-center gap-1 mt-1.5 pt-1.5 border-t border-[var(--fm-border-hairline)] text-[10px] fm-num">
                      <span className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-primary)] border border-[var(--fm-border-hairline)] font-semibold">
                        Vina {c.vina_kcal_mol != null ? `${c.vina_kcal_mol.toFixed(2)} kcal/mol` : 'N/A'}
                      </span>
                      <span
                        title={
                          pbFailedList.length > 0
                            ? `${lang === 'zh' ? 'PoseBusters 未通过项' : 'PoseBusters failed'}: ${pbFailedList.join(', ')}`
                            : undefined
                        }
                        className={`px-1.5 py-0.5 rounded font-semibold ${toneBadgeClass(
                          c.pb_valid === true ? 'ok' : c.pb_valid === false ? 'danger' : 'muted',
                        )}`}
                      >
                        {c.pb_valid === true
                          ? 'PB PASS'
                          : c.pb_valid === false
                          ? `PB FAIL${pbFailedList.length ? ` (${pbFailedList.length})` : ''}`
                          : 'PB N/A'}
                      </span>
                      {c.dual_paradigm_consensus && (
                        <span className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-active-soft)] text-[var(--fm-accent-ink)] font-semibold">
                          {lang === 'zh' ? '双范式一致' : 'Dual Consensus'}
                        </span>
                      )}
                    </div>
                  )}

                  {/* Row 3: AssayLink Wet-Lab Experimental Overlay (Kd / IC50 / Ki / Tm / QC — NEVER fabricated!) */}
                  {showAssayRow && (
                    <div
                      data-testid={`triage-assay-row-${c.name}`}
                      className="flex flex-wrap items-center gap-1 mt-1.5 pt-1.5 border-t border-[var(--fm-border-hairline)] text-[10px] fm-num"
                    >
                      {hasAssay && c.assay_feedback ? (
                        <>
                          <span
                            title={c.assay_feedback.assay_note ?? undefined}
                            className={`px-1.5 py-0.5 rounded font-bold ${toneBadgeClass(assayQcTone(c.assay_feedback.assay_status))}`}
                          >
                            QC {c.assay_feedback.assay_status || 'N/A'}
                          </span>
                          <span className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-primary)] border border-[var(--fm-border-hairline)] font-semibold">
                            {wetAff ? wetAff.label : 'Kd/IC50 N/A'}
                          </span>
                          {/* Evidence tier, shown on the row so a derived Ki is never mistaken for
                              a measurement when scanning the list. */}
                          {wetAff?.isDerived && (
                            <span
                              data-testid={`triage-derived-${c.name}`}
                              title={
                                lang === 'zh'
                                  ? '经 Cheng-Prusoff 推导，不计入头条一致率'
                                  : 'Cheng-Prusoff derived; excluded from the headline concordance rate'
                              }
                              className={`px-1.5 py-0.5 rounded font-semibold ${PENDING_BADGE_CLASS}`}
                            >
                              {lang === 'zh' ? '推导值' : 'derived'}
                              {wetAff.assumedCompetitive ? (lang === 'zh' ? '·假定竞争性' : ' · assumed competitive') : ''}
                            </span>
                          )}
                          {c.assay_feedback.affinity_range_nm && (
                            <span
                              data-testid={`triage-assay-range-${c.name}`}
                              title={
                                lang === 'zh'
                                  ? `${c.assay_feedback.replicate_n ?? 2} 次重复，发布区间而非挑选其一；槽位里的单值是几何均值`
                                  : `${c.assay_feedback.replicate_n ?? 2} replicates; the interval is published rather than one value selected (slot value is the geometric mean)`
                              }
                              className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)] font-semibold"
                            >
                              {fmtNm(c.assay_feedback.affinity_range_nm[0])}–{fmtNm(c.assay_feedback.affinity_range_nm[1])}
                            </span>
                          )}
                          {(() => {
                            const caveat = affinityCaveat(c.assay_feedback!, lang);
                            return caveat ? (
                              <span
                                data-testid={`triage-assay-caveat-${c.name}`}
                                title={caveat.title}
                                className={`px-1.5 py-0.5 rounded font-semibold ${toneBadgeClass(caveat.tone)}`}
                              >
                                {caveat.label}
                              </span>
                            ) : null;
                          })()}
                          {(c.assay_feedback.unreadable_status_tokens ?? []).length > 0 && (
                            <span
                              data-testid={`triage-assay-unreadable-${c.name}`}
                              title={
                                (lang === 'zh'
                                  ? '实验室给出的判定词本工具无法识别，已原样保留，结论按未知处理：'
                                  : 'The lab gave a verdict this tool cannot classify; kept verbatim, conclusion left unknown: ') +
                                (c.assay_feedback.unreadable_status_tokens ?? []).join(', ')
                              }
                              className={`px-1.5 py-0.5 rounded font-bold ${toneBadgeClass('warn')}`}
                            >
                              {lang === 'zh' ? '判定词无法识别' : 'Verdict unreadable'}
                            </span>
                          )}
                          {c.assay_feedback.assay_identity_status && (
                            <span
                              data-testid={`triage-assay-ambiguous-${c.name}`}
                              title={assayConflictTitle(c.assay_feedback, lang)}
                              className={`px-1.5 py-0.5 rounded font-bold ${toneBadgeClass('danger')}`}
                            >
                              {lang === 'zh' ? '身份存疑 · 未取值' : 'Identity ambiguous · no value'}
                            </span>
                          )}
                          {c.assay_feedback.match_tier && (
                            <span
                              title={
                                `overlay: ${c.assay_feedback.overlay_source ?? '-'} (${c.assay_feedback.overlay_match_tier ?? '-'})\n` +
                                `base: ${c.assay_feedback.base_source ?? '-'} (${c.assay_feedback.base_match_tier ?? '-'})`
                              }
                              className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-muted)] font-medium"
                            >
                              {lang === 'zh' ? `配对 ${c.assay_feedback.match_tier}` : `match ${c.assay_feedback.match_tier}`}
                            </span>
                          )}
                          {c.assay_feedback.tm_c != null && (
                            <span className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)] font-semibold">
                              Tm {c.assay_feedback.tm_c.toFixed(1)}°C
                            </span>
                          )}
                          {c.assay_feedback.monomer_pct != null && (
                            <span className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-secondary)] font-semibold">
                              Mono {c.assay_feedback.monomer_pct.toFixed(0)}%
                            </span>
                          )}
                          {concMeta && (
                            <span className={`px-1.5 py-0.5 rounded font-semibold ${toneBadgeClass(concMeta.tone)}`}>
                              {lang === 'zh' ? concMeta.zh : concMeta.en}
                            </span>
                          )}
                          {/* Neutral "awaiting an input" badge: carries the actual value so
                              EC50=0.85 nM and EC50=5000 nM can never look identical, names the
                              missing input rather than judging the candidate, and uses a dashed
                              pending outline instead of a warning or failure colour. */}
                          {pendingMeta && (
                            <span
                              data-testid={`triage-pending-${c.name}`}
                              data-assessment-status={c.wet_assessment_status}
                              title={(c.wet_assessment_detail ?? '') + pendingCaveat(c.wet_assessment_status, lang)}
                              className={`px-1.5 py-0.5 rounded font-semibold ${PENDING_BADGE_CLASS}`}
                            >
                              {wetAff ? `${wetAff.label} · ` : ''}
                              {lang === 'zh' ? pendingMeta.zh : pendingMeta.en}
                            </span>
                          )}
                        </>
                      ) : (
                        <span
                          data-testid={c.assay_identity_rejected ? `triage-assay-rejected-${c.name}` : undefined}
                          title={c.assay_identity_rejected_source ?? undefined}
                          className={`px-1.5 py-0.5 rounded font-medium ${
                            c.assay_identity_rejected
                              ? toneBadgeClass('warn')
                              : 'bg-[var(--fm-bg-subtle)] text-[var(--fm-ink-muted)]'
                          }`}
                        >
                          {c.assay_identity_rejected
                            ? lang === 'zh'
                              ? '湿实验记录因仅能靠文件名词干匹配而被拒'
                              : 'Wet-lab record refused: bare-stem match only'
                            : lang === 'zh'
                              ? '湿实验 Assay: N/A'
                              : 'Wet-Lab Assay: N/A'}
                        </span>
                      )}
                    </div>
                  )}

                  {c.veto_reasons && c.veto_reasons.length > 0 && (
                    <div className="mt-1 flex flex-wrap gap-1">
                      {c.veto_reasons.map((r) => (
                        <span
                          key={r}
                          className="px-1.5 py-0.5 rounded bg-[var(--fm-danger-bg)] text-[var(--fm-danger-ink)] border border-[var(--fm-danger-border)] text-[9.5px] font-semibold"
                        >
                          {VETO_LABELS[r]?.[lang] ?? r}
                        </span>
                      ))}
                    </div>
                  )}
                  {vetoOpenPath === c.path && (
                    <div
                      className="mt-2 pt-2 border-t border-[var(--fm-border-hairline)] flex flex-wrap gap-1"
                      onClick={(e) => e.stopPropagation()}
                    >
                      {Object.entries(VETO_LABELS).map(([key, lbl]) => (
                        <button
                          key={key}
                          type="button"
                          onClick={() => void setCandidateDecision(c, 'veto', [key])}
                          className="px-1.5 py-0.5 rounded bg-[var(--fm-danger-bg)] hover:brightness-95 text-[var(--fm-danger-ink)] border border-[var(--fm-danger-border)] text-[10px] font-semibold cursor-pointer"
                        >
                          {lbl[lang]}
                        </button>
                      ))}
                      {vetoed && (
                        <button
                          type="button"
                          onClick={() => void setCandidateDecision(c, 'unreviewed', [])}
                          className="px-1.5 py-0.5 rounded bg-[var(--fm-bg-subtle)] hover:bg-[var(--fm-bg-hover)] text-[var(--fm-ink-secondary)] text-[10px] font-semibold cursor-pointer"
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
