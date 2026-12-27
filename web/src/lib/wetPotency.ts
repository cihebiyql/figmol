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

import type { TriageCandidate, TriageResponse } from '../types/studio';

export type Tone = 'ok' | 'warn' | 'danger' | 'special' | 'muted';

/**
 * `dry_wet_concordance` holds ONLY conclusions about the candidate.
 * Band 0 = conclusive verdict, band 2 = hard gate failure, band 3 = never paired.
 * Band 1 is deliberately absent here: it belongs to {@link ASSESSMENT_META}.
 */
export const CONCORDANCE_META: Record<string, { zh: string; en: string; group: number; rank: number; tone: Tone }> = {
  concordant_hit: { zh: '干湿一致命中', en: 'Dry-Wet Hit', group: 0, rank: 0, tone: 'ok' },
  // Calls resting on a censored bound (slow dissociation): real, but kept apart from headline point concordance.
  concordant_hit_censored: { zh: '干湿一致（删失界）', en: 'Hit (censored)', group: 0, rank: 0.5, tone: 'ok' },
  wet_surprise: { zh: '湿实验惊喜', en: 'Wet Hit', group: 0, rank: 1, tone: 'special' },
  wet_surprise_censored: { zh: '湿实验惊喜（删失界）', en: 'Wet Hit (censored)', group: 0, rank: 1.5, tone: 'special' },
  concordant_inactive: { zh: '干湿一致弱', en: 'Both Weak', group: 0, rank: 2, tone: 'muted' },
  dry_false_positive: { zh: '干湿背离', en: 'Dry FP', group: 0, rank: 3, tone: 'warn' },
  dry_pose_fail: { zh: '构象质检未过', en: 'PB Fail', group: 2, rank: 0, tone: 'danger' },
  assay_qc_fail: { zh: '实验 QC 不通过', en: 'Assay FAIL', group: 2, rank: 1, tone: 'danger' },
  assay_identity_ambiguous: { zh: '实验身份存疑', en: 'Assay Ambiguous', group: 2, rank: 2, tone: 'danger' },
  unpaired: { zh: '未配对', en: 'Unpaired', group: 3, rank: 0, tone: 'muted' },
};

/**
 * Neutral channel (sort band 1). Wording names the missing input and, for IC50, is actionable.
 * These never get a warning colour and never get the "failure grey" of `concordant_inactive`.
 */
export const ASSESSMENT_META: Record<string, { zh: string; en: string; rank: number }> = {
  context_incomplete: { zh: '可换算·待补实验参数', en: 'Convertible - add [S] & Km', rank: 0 },
  // A context WAS supplied but cannot be trusted, so "add [S] and Km" would be the wrong advice.
  // Supplied but unreadable, which is NOT the same as missing -- the advice must differ.
  context_unparseable: { zh: '换算参数无法解析·请修正而非补填', en: 'Context unparseable - fix the value', rank: 1 },
  implausible_context: { zh: '换算参数不合理·未换算', en: 'Implausible context - not converted', rank: 2 },
  conversion_context_conflict: { zh: '两套换算参数冲突·需人工定夺', en: 'Two contexts conflict - pick one', rank: 3 },
  ambiguous_band: { zh: '灰带·不构成有意义区分', en: 'Grey band - not a meaningful distinction', rank: 4 },
  // Only a competitive inhibitor's Ki is the same quantity as Kd; this is an admission gate.
  inhibition_mode_not_comparable: { zh: '抑制模式不可比·不进亲和力通道', en: 'Inhibition mode not comparable', rank: 5 },
  assessed_functional: { zh: '功能效价·已单独判定', en: 'Functional potency (separate)', rank: 6 },
  threshold_undeclared: { zh: '功能效价判据未设定', en: 'No criterion declared', rank: 7 },
  censored_above_threshold: { zh: '仅知上界·无法判定', en: 'Upper bound only', rank: 8 },
};

/** Why a value landed in the ambiguous band. The band is a UNION, never a fallback. */
export const AMBIGUOUS_REASON_META: Record<string, { zh: string; en: string }> = {
  soft_zone: { zh: '阈值软区内', en: 'inside the soft zone' },
  reported_ci_crosses_threshold: { zh: '报告区间跨过阈值', en: 'reported interval crosses the threshold' },
  ci_and_soft_zone: { zh: '区间跨阈值且落在软区', en: 'interval crosses the threshold and inside the soft zone' },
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
  /** Cheng-Prusoff derived Ki: carries a wider error budget AND a systematic-shift risk. */
  isDerived: boolean;
  /** Inhibition mode was not reported and competition was assumed. */
  assumedCompetitive: boolean;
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
    isDerived: Boolean(c.wet_affinity_is_derived),
    assumedCompetitive: Boolean(c.wet_assumed_competitive),
  };
}

/**
 * Pick the concordance rate to display. When only one number can be shown it must be the DIRECT
 * one: a derived Ki carries the IC50 error, the Km error, the accuracy of [S] and the assumption of
 * competitive inhibition, and Cheng-Prusoff shifts a whole batch in one direction rather than just
 * adding noise, so a mixed denominator is not homogeneous in evidence quality.
 */
export function headlineConcordance(
  summary: TriageResponse['wet_assessment_summary'],
): { rate: number | null; n: number; tier: 'direct' | 'none' } {
  if (!summary) return { rate: null, n: 0, tier: 'none' };
  const direct = summary.concordance_rate_direct;
  return { rate: direct?.rate ?? null, n: direct?.n ?? 0, tier: 'direct' };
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
    Boolean(af.qc_alarms && af.qc_alarms.length > 0) ||
    Boolean(af.assay_identity_status) ||
    Boolean(af.assay_conflicts && af.assay_conflicts.length > 0) ||
    // Evidence we declined to USE is still evidence, and must not render as "never tested".
    (af.reported_kinetic_kd_nm != null && Number.isFinite(af.reported_kinetic_kd_nm)) ||
    Boolean(af.unreadable_status_tokens && af.unreadable_status_tokens.length > 0)
  );
}

/**
 * Caveat appended to a pending row's tooltip. It must match the actual reason: telling someone that
 * "no threshold declared does not mean weak" is wrong for a grey-band row, where a threshold very
 * much exists and the value simply is not distinguishable from it.
 */
export function pendingCaveat(status: string | null | undefined, lang: 'zh' | 'en'): string {
  const zh = lang === 'zh';
  switch (status) {
    case 'threshold_undeclared':
      return zh ? ' 【未设阈值不等于弱结合】' : ' [No threshold declared does NOT mean weak]';
    case 'ambiguous_band':
      return zh ? ' 【不可区分不等于弱结合】' : ' [Not distinguishable does NOT mean weak]';
    case 'censored_above_threshold':
      return zh ? ' 【仅知上界不等于弱结合】' : ' [An upper bound alone does NOT mean weak]';
    case 'context_incomplete':
    case 'context_unparseable':
    case 'implausible_context':
    case 'conversion_context_conflict':
      return zh ? ' 【未换算不等于弱结合】' : ' [Not converted does NOT mean weak]';
    case 'inhibition_mode_not_comparable':
      return zh ? ' 【不可比不等于弱结合】' : ' [Not comparable does NOT mean weak]';
    default:
      return zh ? ' 【未判定不等于弱结合】' : ' [Not assessed does NOT mean weak]';
  }
}
