/**
 * Wet-lab potency presentation rules, kept out of the component so they are unit-testable.
 *
 * Two invariants this module exists to enforce:
 *  1. The frontend NEVER re-derives which metric a number belongs to. The backend precedence
 *     (Kd, Ki, IC50, EC50, censored Kd) is authoritative and arrives pre-resolved in
 *     `wet_affinity_metric` / `wet_affinity_value_nm`. An earlier local re-derivation disagreed
 *     with it: with both `ic50_nm` and `kd_nm_upper_bound` present the label read `IC50=0.85 nM`
 *     while the sort key used the 1000 nM censored Kd.
 *  2. Missing inputs and inconclusive measurements stay separate from potency verdicts.
 */

import type {
  DryEvidenceStratum,
  DryEvidenceType,
  HeadlineConcordance,
  TriageCandidate,
  TriageResponse,
} from '../types/studio';

export const DRY_EVIDENCE_ORDER: readonly DryEvidenceType[] = ['vina', 'ipsae', 'iptm', 'composite', 'unknown'];

export const DRY_EVIDENCE_META: Record<string, { zh: string; en: string; short: string }> = {
  vina: { zh: 'Vina 结合能', en: 'Vina energy', short: 'Vina' },
  ipsae: { zh: 'ipSAE 界面置信', en: 'ipSAE', short: 'ipSAE' },
  iptm: { zh: 'ipTM 界面置信', en: 'ipTM', short: 'ipTM' },
  composite: { zh: '几何综合分', en: 'Composite geometry', short: 'Composite' },
  unknown: { zh: '未知干端', en: 'Unknown dry', short: 'Unknown' },
};

const BASIS_TO_DRY_TYPE: Record<string, DryEvidenceType> = {
  vina_kcal_mol: 'vina',
  vina: 'vina',
  ipsae: 'ipsae',
  iptm: 'iptm',
  composite_score: 'composite',
  composite: 'composite',
};

export function resolveDryEvidenceType(
  rawType?: string | null,
  rawBasis?: string | null,
): DryEvidenceType | null {
  const key = (rawType || rawBasis || '').trim().toLowerCase();
  if (!key) return null;
  return BASIS_TO_DRY_TYPE[key] ?? 'unknown';
}

export function dryEvidenceLabel(
  type: string | null | undefined,
  lang: 'zh' | 'en',
  compact = false,
): string {
  if (!type) return lang === 'zh' ? '干端' : 'Dry';
  const meta = DRY_EVIDENCE_META[type];
  if (!meta) return type;
  if (compact) return meta.short;
  return lang === 'zh' ? meta.zh : meta.en;
}

export type Tone = 'ok' | 'warn' | 'danger' | 'special' | 'muted';

/** Older results may flag an excluded row as dry-optimal or omit the reason entirely. */
function paretoExclusion(c: TriageCandidate) {
  if (
    c.pareto_excluded_reason === 'assay_qc_fail' ||
    c.dry_wet_concordance === 'assay_qc_fail' ||
    c.assay_feedback?.qc_pass === false ||
    c.assay_feedback?.fdr_pass === false
  ) return 'assay_qc_fail';
  if (c.pareto_excluded_reason) return c.pareto_excluded_reason;
  return c.assay_feedback?.unreadable_status_tokens?.length ? 'assay_qc_unrecognized' : null;
}

export function paretoStatus(c: TriageCandidate) {
  return paretoExclusion(c) ?? (c.is_pareto_optimal ? 'frontier' : null);
}

export function paretoQcBadge(status: ReturnType<typeof paretoStatus>) {
  if (status === 'assay_qc_fail') return { label: 'QC FAIL', tone: 'danger' } as const;
  if (status === 'assay_qc_unrecognized') return { label: 'QC UNREC', tone: 'warn' } as const;
  return null;
}

/** The filtered 2D projection keeps all dots visible but compares eligible points only. */
export function scatterFrontier<T extends { cand: TriageCandidate; sasa: number; score: number }>(points: T[]): T[] {
  const eligible = points.filter(({ cand }) => cand.decision !== 'veto' && !paretoExclusion(cand));
  return eligible
    .filter((p) => !eligible.some((o) =>
      o.sasa >= p.sasa && o.score >= p.score && (o.sasa > p.sasa || o.score > p.score),
    ))
    .sort((a, b) => a.sasa - b.sasa || b.score - a.score);
}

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
  assay_qc_fail: { zh: '实验 QC 不通过 · 已排除出前沿', en: 'Assay FAIL · excluded from frontier', group: 2, rank: 1, tone: 'danger' },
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
  missing_dry_evidence: { zh: '缺少干端证据·不计入一致率', en: 'Missing dry evidence · excluded from concordance', rank: 9 },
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

export interface HeadlineConcordanceView {
  rate: number | null;
  n: number;
  tier: 'direct' | 'none';
  homogeneous?: boolean;
  dryEvidenceType?: DryEvidenceType | null;
  scope?: HeadlineConcordance['scope'];
}

export interface StratifiedConcordanceView {
  homogeneous: boolean;
  isMixed: boolean;
  /** True when a legacy response omitted dry-side stratification and homogeneity could not be verified. */
  unverifiedLegacy: boolean;
  dryTypes: DryEvidenceType[];
  strata: DryEvidenceStratum[];
  headline: HeadlineConcordance | null;
}

/** Match the CLI's exact half-up rule whenever the integer counts are available. */
export function formatConcordancePct(
  rate: number | null | undefined,
  concordant?: number,
  n?: number,
): string {
  if (rate == null || !Number.isFinite(rate)) return 'n/a';
  if (typeof concordant === 'number' && typeof n === 'number') {
    return n > 0 ? Math.floor((200 * concordant + n) / (2 * n)) + '%' : 'n/a';
  }
  // Compare the original scalar to the half-percent boundary. Multiplying 0.145 by 100
  // before rounding loses the tie, and adding an epsilon rounds some smaller values up.
  const whole = Math.floor(rate * 100);
  return (rate >= (2 * whole + 1) / 200 ? whole + 1 : whole) + '%';
}

function compareDryEvidenceType(a: string, b: string): number {
  const ia = DRY_EVIDENCE_ORDER.indexOf(a as DryEvidenceType);
  const ib = DRY_EVIDENCE_ORDER.indexOf(b as DryEvidenceType);
  const oa = ia === -1 ? DRY_EVIDENCE_ORDER.length : ia;
  const ob = ib === -1 ? DRY_EVIDENCE_ORDER.length : ib;
  if (oa !== ob) return oa - ob;
  return a.localeCompare(b);
}

/**
 * Pick the concordance rate to display. When only one number can be shown it must be the DIRECT
 * tier AND homogeneous on the dry side:
 *  - Wet side: derived Ki carries IC50/Km/[S]/competitive-mode error and systematic batch shift.
 *  - Dry side: Vina docking energy, ipSAE, ipTM and geometry-only composite scores are distinct
 *    modalities; when a batch mixes them — or when a legacy response omits dry stratification and
 *    candidate rows cannot prove single-modality homogeneity — never return a pooled headline rate.
 */
export function headlineConcordance(
  summary: TriageResponse['wet_assessment_summary'],
  candidates?: readonly TriageCandidate[],
): HeadlineConcordanceView {
  if (!summary) return { rate: null, n: 0, tier: 'none' };
  const strat = stratifiedConcordanceView(summary, candidates);
  const hc = strat.headline;
  if (hc) {
    return {
      rate: hc.scope === 'mixed_unpooled' ? null : hc.rate,
      n: hc.scope === 'mixed_unpooled' ? 0 : hc.n,
      tier: 'direct',
      homogeneous: hc.dry_evidence_homogeneous,
      dryEvidenceType: hc.dry_evidence_type,
      scope: hc.scope,
    };
  }
  if (!strat.homogeneous || strat.isMixed || strat.unverifiedLegacy) {
    return {
      rate: null,
      n: 0,
      tier: 'none',
      homogeneous: false,
      dryEvidenceType: null,
      scope: 'mixed_unpooled',
    };
  }
  const direct = summary.concordance_rate_direct;
  return {
    rate: direct?.rate ?? null,
    n: direct?.n ?? 0,
    tier: 'direct',
    homogeneous: true,
    dryEvidenceType: strat.dryTypes.length === 1 ? strat.dryTypes[0] : null,
    scope: summary.concordance_denominator <= 0 ? 'empty' : 'homogeneous_batch',
  };
}

/**
 * Extract deterministically ordered dry-evidence strata for UI rendering and homogeneity gating.
 * When replaying a legacy response that lacks `by_dry_evidence_type` / `dry_evidence_homogeneous`,
 * inspects candidate rows' `dry_strength_basis` / `dry_evidence_type` and refuses to treat
 * mixed or unverifiable batches as homogeneous.
 */
export function stratifiedConcordanceView(
  summary: TriageResponse['wet_assessment_summary'],
  candidates?: readonly TriageCandidate[],
): StratifiedConcordanceView {
  if (!summary) {
    return {
      homogeneous: true,
      isMixed: false,
      unverifiedLegacy: false,
      dryTypes: [],
      strata: [],
      headline: null,
    };
  }
  const headline = summary.headline_concordance;
  if (summary.concordance_denominator <= 0) {
    return {
      homogeneous: true,
      isMixed: false,
      unverifiedLegacy: false,
      dryTypes: [],
      strata: [],
      headline: headline?.scope === 'empty' ? headline : null,
    };
  }

  // A field may be present but empty on replay. Require populated, reconciled strata
  // and a matching headline before trusting the backend instead of checking the rows.
  const map = summary.by_dry_evidence_type ?? {};
  const keys = Object.keys(map).sort(compareDryEvidenceType);
  const strata = keys.map((key) => map[key]);
  const homogeneous = keys.length === 1;
  const lead = headline?.dry_evidence_type ? map[headline.dry_evidence_type]?.direct : null;
  const validHeadline = headline && (
    headline.scope === 'mixed_unpooled'
      ? !homogeneous && headline.n === 0 && headline.rate === null
      : headline.scope === (homogeneous ? 'homogeneous_batch' : 'largest_homogeneous_stratum') &&
        lead && lead.n === headline.n && lead.concordant === headline.concordant && lead.rate === headline.rate
  );
  if (
    validHeadline &&
    headline.dry_evidence_homogeneous === homogeneous &&
    summary.dry_evidence_homogeneous === homogeneous &&
    strata.every((s, i) => s?.dry_evidence_type === keys[i] && s.direct && s.including_derived?.n > 0) &&
    strata.reduce((n, s) => n + s.direct.n, 0) === summary.concordance_rate_direct.n &&
    strata.reduce((n, s) => n + s.including_derived.n, 0) === summary.concordance_denominator
  ) {
    return {
      homogeneous,
      isMixed: !homogeneous,
      unverifiedLegacy: false,
      dryTypes: strata.map((s) => s.dry_evidence_type),
      strata,
      headline,
    };
  }

  const allCands = candidates ?? [];
  const assessedCands = allCands.filter((c) => c.wet_assessment_status === 'assessed');
  const inspectPool = assessedCands.length > 0 ? assessedCands : allCands;
  const resolvedTypes = new Set<DryEvidenceType>();
  let hasUnresolved =
    inspectPool.length === 0 ||
    (assessedCands.length > 0 && assessedCands.length < summary.concordance_denominator);

  for (const c of inspectPool) {
    const t = resolveDryEvidenceType(c.dry_evidence_type, c.dry_strength_basis);
    if (!t || t === 'unknown') {
      hasUnresolved = true;
    } else {
      resolvedTypes.add(t);
    }
  }
  const dryTypes = Array.from(resolvedTypes).sort(compareDryEvidenceType);
  const verifiedHomogeneous =
    !hasUnresolved &&
    summary.dry_evidence_homogeneous !== false &&
    dryTypes.length === 1 &&
    keys.every((key) => key === dryTypes[0]) &&
    (summary.dry_evidence_types ?? []).every((type) => type === dryTypes[0]) &&
    assessedCands.length === summary.concordance_denominator;
  const isMixed = dryTypes.length > 1;

  return {
    homogeneous: verifiedHomogeneous,
    isMixed,
    unverifiedLegacy: !verifiedHomogeneous,
    dryTypes,
    strata: [],
    headline: null,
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
    case 'missing_dry_evidence':
      return zh ? ' 【无独立评分，也无可评估的受体与伙伴界面】' : ' [No independent score or evaluable receptor-partner interface]';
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
