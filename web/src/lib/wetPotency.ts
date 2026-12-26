/**
 * Wet-lab potency presentation rules, kept out of the component so they are unit-testable.
 *
 * Two invariants this module exists to enforce:
 *  1. The frontend NEVER re-derives which metric a number belongs to. The backend precedence
 *     (Kd, Ki, IC50, EC50, censored Kd) is authoritative and arrives pre-resolved in
 *     `wet_affinity_metric` / `wet_affinity_value_nm`. An earlier local re-derivation disagreed
 *     with it: with both `ic50_nm` and `kd_nm_upper_bound` present the label read `IC50=0.85 nM`
 *     while the sort key used the 1000 nM censored Kd.
 *  2. "FigMOL could not judge this" is a statement about a missing INPUT, not about the candidate,
 *     so it never shares a channel, a colour, or a terminal sort bucket with a verdict.
 */

import type { TriageCandidate } from '../types/studio';

export type Tone = 'ok' | 'warn' | 'danger' | 'special' | 'muted';

/**
 * `dry_wet_concordance` holds ONLY conclusions about the candidate.
 * Band 0 = conclusive verdict, band 2 = hard gate failure, band 3 = never paired.
 * Band 1 is deliberately absent here: it belongs to {@link ASSESSMENT_META}.
 */
export const CONCORDANCE_META: Record<string, { zh: string; en: string; group: number; rank: number; tone: Tone }> = {
  concordant_hit: { zh: '干湿一致命中', en: 'Dry-Wet Hit', group: 0, rank: 0, tone: 'ok' },
  wet_surprise: { zh: '湿实验惊喜', en: 'Wet Hit', group: 0, rank: 1, tone: 'special' },
  concordant_inactive: { zh: '干湿一致弱', en: 'Both Weak', group: 0, rank: 2, tone: 'muted' },
  dry_false_positive: { zh: '干湿背离', en: 'Dry FP', group: 0, rank: 3, tone: 'warn' },
  dry_pose_fail: { zh: '构象质检未过', en: 'PB Fail', group: 2, rank: 0, tone: 'danger' },
  assay_qc_fail: { zh: '实验 QC 不通过', en: 'Assay FAIL', group: 2, rank: 1, tone: 'danger' },
  unpaired: { zh: '未配对', en: 'Unpaired', group: 3, rank: 0, tone: 'muted' },
};

/**
 * Neutral channel (sort band 1). Wording names the missing input and, for IC50, is actionable.
 * These never get a warning colour and never get the "failure grey" of `concordant_inactive`.
 */
export const ASSESSMENT_META: Record<string, { zh: string; en: string; rank: number }> = {
  context_incomplete: { zh: '可换算·待补实验参数', en: 'Convertible - add [S] & Km', rank: 0 },
  ambiguous_band: { zh: '灰带·实验上不可区分', en: 'Grey band - not distinguishable', rank: 1 },
  assessed_functional: { zh: '功能效价·已单独判定', en: 'Functional potency (separate)', rank: 2 },
  threshold_undeclared: { zh: '功能效价判据未设定', en: 'No criterion declared', rank: 3 },
  censored_above_threshold: { zh: '仅知上界·无法判定', en: 'Upper bound only', rank: 4 },
};

/** Dashed, low-contrast outline: visually "pending", not "warning" and not "failed". */
export const PENDING_BADGE_CLASS =
  'bg-[var(--fm-bg-surface)] text-[var(--fm-ink-secondary)] border border-dashed border-[var(--fm-border-strong)]';

export function fmtNm(v: number): string {
  if (v >= 1000) return `${(v / 1000).toFixed(2)} µM`;
  if (v >= 10) return `${v.toFixed(1)} nM`;
  return `${v.toFixed(2)} nM`;
}

/** Statuses meaning "FigMOL lacked an input", never "this candidate is weak". */
export function isPendingAssessment(status?: string | null): boolean {
  return Boolean(status && status in ASSESSMENT_META);
}

export interface WetReadout {
  value: number;
  metric: string;
  reportedMetric: string;
  censored: boolean;
  call: string | null;
  label: string;
  pending: boolean;
}

/** Read the backend's already-resolved wet readout. Does no metric selection of its own. */
export function wetReadout(c: TriageCandidate): WetReadout | null {
  const value = c.wet_affinity_value_nm;
  if (value == null || !Number.isFinite(value) || value <= 0) return null;
  const metric = c.wet_affinity_metric ?? c.wet_affinity_reported_metric ?? '?';
  return {
    value,
    metric,
    reportedMetric: c.wet_affinity_reported_metric ?? metric,
    censored: Boolean(c.wet_affinity_censored),
    call: c.wet_potency_call ?? c.functional_potency_call ?? null,
    label: c.wet_affinity_label ?? `${metric}=${fmtNm(value)}`,
    pending: isPendingAssessment(c.wet_assessment_status),
  };
}

/** `[band, rankWithinBand]`: 0 conclusive, 1 awaiting an input, 2 gate failure, 3 unpaired. */
export function assessmentGroupRank(c: TriageCandidate): [number, number] {
  const conc = c.dry_wet_concordance;
  if (conc && CONCORDANCE_META[conc]) {
    const meta = CONCORDANCE_META[conc];
    return [meta.group, meta.rank];
  }
  if (isPendingAssessment(c.wet_assessment_status)) {
    return [1, ASSESSMENT_META[c.wet_assessment_status as string].rank];
  }
  return [3, 0];
}

/**
 * Sort by measured potency alone. Metrics are NOT bucketed: a pending IC50 of 0.85 nM must not fall
 * behind a judged Kd of 5000 nM, because the number carries information even when the verdict does
 * not. Only rows with no measured value go last.
 */
export function compareByWetAffinity(a: TriageCandidate, b: TriageCandidate): number {
  const wa = wetReadout(a);
  const wb = wetReadout(b);
  if (wa && !wb) return -1;
  if (!wa && wb) return 1;
  if (wa && wb) {
    if (wa.value !== wb.value) return wa.value - wb.value;
    // An exact value beats an upper bound at the same number.
    if (wa.censored !== wb.censored) return wa.censored ? 1 : -1;
  }
  return a.rank - b.rank;
}

/** Band first, then measured potency inside the band. "Awaiting an input" is band 1, not a tail bucket. */
export function compareByAssessment(a: TriageCandidate, b: TriageCandidate): number {
  const ga = assessmentGroupRank(a);
  const gb = assessmentGroupRank(b);
  if (ga[0] !== gb[0]) return ga[0] - gb[0];
  if (ga[1] !== gb[1]) return ga[1] - gb[1];
  return compareByWetAffinity(a, b);
}

/** True when the row carries any genuine AssayLink measurement (never fabricated placeholders). */
export function hasRealAssay(af: TriageCandidate['assay_feedback']): boolean {
  if (!af || typeof af !== 'object') return false;
  return (
    (af.kd_nm != null && Number.isFinite(af.kd_nm) && af.kd_nm > 0) ||
    (af.kd_nm_upper_bound != null && Number.isFinite(af.kd_nm_upper_bound) && af.kd_nm_upper_bound > 0) ||
    (af.ki_nm != null && Number.isFinite(af.ki_nm) && af.ki_nm > 0) ||
    (af.ic50_nm != null && Number.isFinite(af.ic50_nm) && af.ic50_nm > 0) ||
    (af.ec50_nm != null && Number.isFinite(af.ec50_nm) && af.ec50_nm > 0) ||
    (af.tm_c != null && Number.isFinite(af.tm_c)) ||
    (af.monomer_pct != null && Number.isFinite(af.monomer_pct)) ||
    Boolean(af.assay_status && af.assay_status.trim()) ||
    Boolean(af.qc_status && af.qc_status.trim()) ||
    Boolean(af.qc_alarms && af.qc_alarms.length > 0)
  );
}
