/**
 * Frontend regression tests for wet-potency presentation.
 *
 * Run with the repo's bundled Node (type stripping, no extra dependencies):
 *   node --test web/src/lib/wetPotency.test.ts
 *
 * Each case here fails on the pre-rework drawer: it re-derived the winning metric locally
 * (disagreeing with the backend), put "cannot judge" into the concordance channel with a muted
 * failure tone, and bucketed IC50/EC50 behind every Kd/Ki regardless of the measured number.
 */

import assert from 'node:assert/strict';
import test from 'node:test';

import type { TriageCandidate } from '../types/studio.ts';
import {
  AMBIGUOUS_REASON_META,
  ASSESSMENT_META,
  CONCORDANCE_META,
  PENDING_BADGE_CLASS,
  assessmentGroupRank,
  compareByAssessment,
  compareByWetAffinity,
  dryEvidenceLabel,
  formatConcordancePct,
  headlineConcordance,
  isPendingAssessment,
  paretoQcBadge,
  paretoStatus,
  pendingCaveat,
  resolveDryEvidenceType,
  scatterFrontier,
  stratifiedConcordanceView,
  wetReadout,
} from './wetPotency.ts';

function cand(over: Partial<TriageCandidate>): TriageCandidate {
  return {
    rank: 1,
    name: 'c',
    path: '/c.cif',
    filename: 'c.cif',
    source_kind: 'predicted',
    composite_score: 0.5,
    buried_area_a2: 800,
    apolar_buried_a2: 400,
    hbonds: 3,
    salt_bridges: 1,
    pi_stacking: 0,
    water_bridges: 0,
    hydrophobic: 5,
    steric_clashes: 0,
    ...over,
  } as TriageCandidate;
}

test('failed assays cannot take a Pareto badge or displace eligible scatter points', () => {
  const warn = { cand: cand({ assay_feedback: { qc_status: 'WARN' }, is_pareto_optimal: true }), sasa: 500, score: 0.8 };
  const unmeasured = { cand: cand({ wet_assessment_status: 'unmeasured' }), sasa: 800, score: 0.6 };
  const veto = { cand: cand({ decision: 'veto' }), sasa: 950, score: 1 };
  const dominated = { cand: cand({}), sasa: 450, score: 0.7 };
  assert.equal(paretoStatus(warn.cand), 'frontier');
  for (const fields of [
    { pareto_excluded_reason: 'assay_qc_fail' },
    { dry_wet_concordance: 'assay_qc_fail' },
    { assay_feedback: { qc_pass: false } },
    { assay_feedback: { fdr_pass: false } },
  ] as const) {
    // A cached response may still carry the old dry-only Pareto flag.
    const fail = { cand: cand({ ...fields, is_pareto_optimal: true }), sasa: 900, score: 0.99 };
    assert.equal(paretoStatus(fail.cand), 'assay_qc_fail');
    assert.deepEqual(scatterFrontier([fail, unmeasured, veto, warn, dominated]), [warn, unmeasured]);
    assert.deepEqual(scatterFrontier([fail]), []);
  }
});

test('unknown QC is distinct from FAIL and never dominates the visible scatter frontier', () => {
  const runner = { cand: cand({ is_pareto_optimal: true }), sasa: 500, score: 0.75 };
  for (const fields of [
    { pareto_excluded_reason: 'assay_qc_unrecognized' },
    { assay_feedback: { qc_pass: null, unreadable_status_tokens: ['assay_status=INACTIVE'] } },
    { dry_wet_concordance: 'dry_pose_fail', assay_feedback: { unreadable_status_tokens: ['fdr_pass=maybe'] } },
  ] satisfies Partial<TriageCandidate>[]) {
    const unknown = { cand: cand({ ...fields, is_pareto_optimal: true }), sasa: 900, score: 0.99 };
    assert.equal(paretoStatus(unknown.cand), 'assay_qc_unrecognized');
    assert.deepEqual(paretoQcBadge(paretoStatus(unknown.cand)), { label: 'QC UNREC', tone: 'warn' });
    assert.deepEqual(scatterFrontier([unknown, runner]), [runner]);
    assert.deepEqual(scatterFrontier([unknown]), []);
  }
  const fail = cand({ assay_feedback: { fdr_pass: false, unreadable_status_tokens: ['overall_qc=TOXIC'] } });
  assert.equal(paretoStatus(fail), 'assay_qc_fail');
  assert.deepEqual(paretoQcBadge(paretoStatus(fail)), { label: 'QC FAIL', tone: 'danger' });
  const unset = cand({ is_pareto_optimal: true, assay_feedback: { qc_pass: null, unreadable_status_tokens: [] } });
  assert.equal(paretoStatus(unset), 'frontier');
  const future = { cand: cand(JSON.parse('{"pareto_excluded_reason":"future_reason"}')), sasa: 900, score: 1 };
  assert.deepEqual(scatterFrontier([future, runner]), [runner]);
});

test('wetReadout reads the backend-resolved metric instead of re-deriving it', () => {
  // The exact collision that used to desync label and sort key: an IC50 point value coexisting
  // with a censored Kd bound. The backend resolves IC50/0.85; the UI must not reach for 1000.
  const c = cand({
    assay_feedback: { ic50_nm: 0.85, kd_nm_upper_bound: 1000, affinity_metric: 'IC50' },
    wet_affinity_metric: 'IC50',
    wet_affinity_reported_metric: 'IC50',
    wet_affinity_value_nm: 0.85,
    wet_affinity_censored: false,
    wet_affinity_label: 'IC50=0.85 nM',
    wet_assessment_status: 'context_incomplete',
  });
  const r = wetReadout(c);
  assert.ok(r);
  assert.equal(r.value, 0.85, 'sort value must be the IC50, not the 1000 nM censored Kd bound');
  assert.equal(r.metric, 'IC50');
  assert.equal(r.label, 'IC50=0.85 nM');
  assert.equal(r.pending, true);
});

test('wetReadout surfaces a Cheng-Prusoff derived Ki without hiding the reported IC50', () => {
  const r = wetReadout(
    cand({
      wet_affinity_metric: 'Ki',
      wet_affinity_reported_metric: 'IC50',
      wet_affinity_value_nm: 0.85,
      wet_affinity_reported_value_nm: 8.5,
      wet_affinity_label: 'IC50=8.5 nM -> Ki~0.85 nM (Cheng-Prusoff, 10x)',
      wet_affinity_derived_from: 'IC50 via Cheng-Prusoff',
      wet_potency_call: 'strong',
      wet_assessment_status: 'assessed',
    }),
  );
  assert.ok(r);
  assert.equal(r.metric, 'Ki');
  assert.equal(r.reportedMetric, 'IC50', 'the reported metric must never be dropped');
  assert.match(r.label, /Cheng-Prusoff/);
  assert.equal(r.pending, false);
});

test('unjudgeable statuses are a separate neutral channel, not concordance values', () => {
  for (const status of [
    'context_incomplete',
    'ambiguous_band',
    'threshold_undeclared',
    'censored_above_threshold',
  ]) {
    assert.ok(isPendingAssessment(status), `${status} must be a pending status`);
    assert.ok(!(status in CONCORDANCE_META), `${status} must NOT be a concordance value`);
  }
  // `assessed` and the gates are conclusions / hard failures, not "awaiting an input".
  assert.equal(isPendingAssessment('assessed'), false);
  assert.equal(isPendingAssessment('gated'), false);
  assert.equal(isPendingAssessment('unmeasured'), false);
  assert.equal(isPendingAssessment(null), false);
});

test('pending badge styling is neither a warning colour nor the shared failure grey', () => {
  assert.ok(PENDING_BADGE_CLASS.includes('border-dashed'), 'pending state should read as provisional');
  assert.ok(!PENDING_BADGE_CLASS.includes('fm-warn'), 'must not use the warning palette');
  assert.ok(!PENDING_BADGE_CLASS.includes('fm-danger'), 'must not use the danger palette');
  // `concordant_inactive` and `unpaired` share tone `muted`; pending must not look like either.
  assert.equal(CONCORDANCE_META.concordant_inactive.tone, 'muted');
  assert.ok(!PENDING_BADGE_CLASS.includes('fm-bg-subtle'), 'must not reuse the muted/failure grey surface');
});

test('pending wording points at the missing input and stays actionable for IC50', () => {
  assert.match(ASSESSMENT_META.context_incomplete.en, /add \[S\] & Km/i);
  assert.match(ASSESSMENT_META.context_incomplete.zh, /待补实验参数/);
  // Not a verdict on the candidate: no "not assessed" / "no call" phrasing about the molecule.
  assert.ok(!/not assessed|no verdict|weak/i.test(ASSESSMENT_META.threshold_undeclared.en));
  assert.match(ASSESSMENT_META.threshold_undeclared.en, /criterion/i);
});

test('awaiting-an-input sorts as its own band between verdicts and gate failures', () => {
  const hit = cand({ dry_wet_concordance: 'concordant_hit' });
  const dryFp = cand({ dry_wet_concordance: 'dry_false_positive' });
  const pending = cand({ wet_assessment_status: 'context_incomplete', wet_affinity_value_nm: 0.85 });
  const pbFail = cand({ dry_wet_concordance: 'dry_pose_fail' });
  const unpaired = cand({ dry_wet_concordance: 'unpaired' });

  assert.equal(assessmentGroupRank(hit)[0], 0);
  assert.equal(assessmentGroupRank(dryFp)[0], 0);
  assert.equal(assessmentGroupRank(pending)[0], 1);
  assert.equal(assessmentGroupRank(pbFail)[0], 2);
  assert.equal(assessmentGroupRank(unpaired)[0], 3);

  const order = [unpaired, pbFail, pending, dryFp, hit].sort(compareByAssessment);
  assert.deepEqual(
    order.map(assessmentGroupRank).map((g) => g[0]),
    [0, 0, 1, 2, 3],
    'pending must sit after all verdicts but ahead of gate failures, never in a terminal bucket',
  );
});

test('potency sorting uses the measured number, so a pending IC50 beats a judged weak Kd', () => {
  const weakKd = cand({
    rank: 1,
    name: 'kd_weak',
    wet_affinity_metric: 'Kd',
    wet_affinity_value_nm: 5000,
    wet_potency_call: 'weak',
    wet_assessment_status: 'assessed',
  });
  const pendingIc50 = cand({
    rank: 2,
    name: 'ic50_pending',
    wet_affinity_metric: 'IC50',
    wet_affinity_value_nm: 0.85,
    wet_assessment_status: 'context_incomplete',
  });
  const sorted = [weakKd, pendingIc50].sort(compareByWetAffinity);
  assert.equal(sorted[0].name, 'ic50_pending', 'IC50 0.85 nM must outrank Kd 5000 nM');
});

test('within the pending band, stronger measured potency ranks first', () => {
  const strongEc50 = cand({
    rank: 2,
    name: 'ec50_strong',
    wet_affinity_value_nm: 0.85,
    wet_assessment_status: 'threshold_undeclared',
  });
  const weakEc50 = cand({
    rank: 1,
    name: 'ec50_weak',
    wet_affinity_value_nm: 5000,
    wet_assessment_status: 'threshold_undeclared',
  });
  const sorted = [weakEc50, strongEc50].sort(compareByAssessment);
  assert.equal(sorted[0].name, 'ec50_strong', 'EC50 0.85 nM must lead the pending group');
});

test('rows with no measured value sort last even against a pending row', () => {
  const pending = cand({ rank: 9, name: 'pending', wet_affinity_value_nm: 900, wet_assessment_status: 'ambiguous_band' });
  const none = cand({ rank: 1, name: 'none', wet_affinity_value_nm: null });
  assert.equal([none, pending].sort(compareByWetAffinity)[0].name, 'pending');
});

test('an exact value outranks an upper bound at the same number', () => {
  const exact = cand({ rank: 2, name: 'exact', wet_affinity_value_nm: 100, wet_affinity_censored: false });
  const bound = cand({ rank: 1, name: 'bound', wet_affinity_value_nm: 100, wet_affinity_censored: true });
  assert.equal([bound, exact].sort(compareByWetAffinity)[0].name, 'exact');
});

// --- Round-3 rulings -------------------------------------------------------

test('the neutral channel covers every non-judgeable backend status', () => {
  // Each of these is a statement about a missing or untrustworthy INPUT, never about the candidate.
  for (const status of [
    'implausible_context',
    'conversion_context_conflict',
    'inhibition_mode_not_comparable',
  ]) {
    assert.ok(isPendingAssessment(status), `${status} must render in the neutral channel`);
    assert.ok(!(status in CONCORDANCE_META), `${status} must NOT be a concordance value`);
    assert.equal(assessmentGroupRank(cand({ wet_assessment_status: status as never }))[0], 1);
  }
});

test('an untrustworthy conversion context is not told to "add [S] and Km"', () => {
  // Those fields ARE present; the problem is that they cannot be believed.
  assert.match(ASSESSMENT_META.context_incomplete.en, /add \[S\] & Km/i);
  assert.ok(!/add /i.test(ASSESSMENT_META.implausible_context.en));
  assert.match(ASSESSMENT_META.implausible_context.en, /implausible/i);
  assert.match(ASSESSMENT_META.conversion_context_conflict.en, /pick one/i);
  assert.match(ASSESSMENT_META.inhibition_mode_not_comparable.en, /not comparable/i);
});

test('grey-band copy names the convention, not the measurement', () => {
  // The threshold is a convention, not a physical boundary: even a perfect 105 vs 95 nM is not a
  // meaningful distinction, and the wording must not imply the lab measured badly.
  assert.match(ASSESSMENT_META.ambiguous_band.en, /not a meaningful distinction/i);
  assert.ok(AMBIGUOUS_REASON_META.soft_zone);
  assert.ok(AMBIGUOUS_REASON_META.reported_ci_crosses_threshold);
  assert.ok(AMBIGUOUS_REASON_META.ci_and_soft_zone);
});

test('wetReadout exposes the evidence tier of a derived Ki', () => {
  const derived = wetReadout(
    cand({
      wet_affinity_metric: 'Ki',
      wet_affinity_reported_metric: 'IC50',
      wet_affinity_value_nm: 0.85,
      wet_affinity_is_derived: true,
      wet_assumed_competitive: true,
      wet_potency_call: 'strong',
      wet_assessment_status: 'assessed',
    }),
  );
  assert.ok(derived);
  assert.equal(derived.isDerived, true);
  assert.equal(derived.assumedCompetitive, true);

  const measured = wetReadout(
    cand({ wet_affinity_metric: 'Kd', wet_affinity_value_nm: 0.85, wet_potency_call: 'strong' }),
  );
  assert.ok(measured);
  assert.equal(measured.isDerived, false);
  assert.equal(measured.assumedCompetitive, false);
});

test('the single displayed concordance number is always the direct tier', () => {
  // A derived Ki carries the IC50 error, the Km error, the accuracy of [S] and the competitive
  // assumption, and Cheng-Prusoff shifts a whole batch in one direction rather than adding noise.
  const summary = {
    total_candidates: 10,
    by_status: {},
    concordance_denominator: 8,
    concordance_rate_direct: { n: 2, concordant: 1, discordant: 1, rate: 0.5 },
    concordance_rate_including_derived: { n: 8, concordant: 7, discordant: 1, rate: 0.875 },
    headline_rate_key: 'concordance_rate_direct' as const,
    dry_evidence_homogeneous: true,
    direct_count: 2,
    derived_count: 6,
    assumed_competitive_count: 3,
    functional_only_count: 0,
    not_assessed_count: 2,
    mode_blocked_count: 1,
    gated_count: 0,
    unmeasured_count: 0,
    disclosure: 'n=2 direct',
  };
  const rows = Array.from({ length: 8 }, () =>
    cand({ wet_assessment_status: 'assessed', dry_strength_basis: 'vina_kcal_mol' }),
  );
  const h = headlineConcordance(summary, rows);
  assert.equal(h.tier, 'direct');
  assert.equal(h.rate, 0.5, 'must not show the flattering 0.875 mixed-denominator number');
  assert.equal(h.n, 2, 'the headline n must be the direct n, not the pooled one');
  assert.notEqual(h.n, summary.concordance_rate_including_derived.n);
  assert.deepEqual(headlineConcordance(undefined), { rate: null, n: 0, tier: 'none' });
});

test('missing dry evidence keeps the measured Ki and its assumption in the neutral channel', () => {
  const row = cand({
    wet_assessment_status: 'missing_dry_evidence',
    wet_affinity_value_nm: 10,
    wet_affinity_metric: 'Ki',
    wet_assumed_competitive: true,
    wet_potency_call: 'strong',
    dry_strong: null,
    dry_wet_concordance: null,
  });
  const readout = wetReadout(row);
  assert.equal(readout?.pending, true);
  assert.equal(readout?.value, 10);
  assert.equal(readout?.assumedCompetitive, true);
  assert.equal(readout?.isDerived, false);
  assert.equal(assessmentGroupRank(row)[0], 1);
  assert.match(ASSESSMENT_META.missing_dry_evidence.zh, /缺少干端证据/);
  assert.match(ASSESSMENT_META.missing_dry_evidence.en, /missing dry evidence/i);
});

test('the tooltip caveat matches the actual reason', () => {
  // "No threshold declared does NOT mean weak" is simply wrong for a grey-band row, where a
  // threshold does exist and the value merely is not distinguishable from it.
  assert.match(pendingCaveat('threshold_undeclared', 'en'), /No threshold declared/);
  assert.match(pendingCaveat('ambiguous_band', 'en'), /Not distinguishable/);
  assert.ok(!/No threshold declared/.test(pendingCaveat('ambiguous_band', 'en')));
  assert.match(pendingCaveat('censored_above_threshold', 'en'), /upper bound/i);
  assert.match(pendingCaveat('implausible_context', 'en'), /Not converted/);
  assert.match(pendingCaveat('inhibition_mode_not_comparable', 'en'), /Not comparable/);
  // Every branch still ends in the same reassurance: this is not a weak-binding verdict.
  for (const st of [
    'threshold_undeclared', 'ambiguous_band', 'censored_above_threshold',
    'context_incomplete', 'implausible_context', 'conversion_context_conflict',
    'inhibition_mode_not_comparable', null,
  ]) {
    assert.match(pendingCaveat(st, 'en'), /does NOT mean weak/);
    assert.match(pendingCaveat(st, 'zh'), /不等于弱结合/);
  }
});

test('"filled in badly" gets different advice from "left blank"', () => {
  // km_uM="abc" is not a missing field; telling the user to add Km sends them hunting wrongly.
  assert.ok(isPendingAssessment('context_unparseable'));
  assert.ok(!('context_unparseable' in CONCORDANCE_META));
  assert.match(ASSESSMENT_META.context_unparseable.en, /fix the value/i);
  assert.ok(!/add /i.test(ASSESSMENT_META.context_unparseable.en));
  assert.match(ASSESSMENT_META.context_incomplete.en, /add \[S\] & Km/i);
  assert.notEqual(ASSESSMENT_META.context_unparseable.en, ASSESSMENT_META.context_incomplete.en);
  assert.equal(assessmentGroupRank(cand({ wet_assessment_status: 'context_unparseable' }))[0], 1);
  assert.match(pendingCaveat('context_unparseable', 'en'), /does NOT mean weak/);
});

test('every pending status has a distinct rank so the neutral band has a stable order', () => {
  const ranks = Object.values(ASSESSMENT_META).map((m) => m.rank);
  assert.equal(new Set(ranks).size, ranks.length, 'duplicate ranks make the pending order unstable');
});

// --- Item 41: dry-side evidence stratification ------------------------------

test('dry-side evidence type resolution and labels cover all scoring modalities', () => {
  assert.equal(resolveDryEvidenceType('vina', null), 'vina');
  assert.equal(resolveDryEvidenceType(null, 'vina_kcal_mol'), 'vina');
  assert.equal(resolveDryEvidenceType(null, 'ipsae'), 'ipsae');
  assert.equal(resolveDryEvidenceType(null, 'iptm'), 'iptm');
  assert.equal(resolveDryEvidenceType(null, 'composite_score'), 'composite');
  assert.equal(resolveDryEvidenceType(null, null), null);

  assert.equal(dryEvidenceLabel('vina', 'en', true), 'Vina');
  assert.equal(dryEvidenceLabel('ipsae', 'zh', true), 'ipSAE');
  assert.match(dryEvidenceLabel('composite', 'zh'), /几何综合分/);
});

test('homogeneous dry summary reports single headline with dry evidence type', () => {
  const summary = {
    total_candidates: 2,
    by_status: { assessed: 2 },
    concordance_denominator: 2,
    concordance_rate_direct: { n: 2, concordant: 2, discordant: 0, rate: 1.0 },
    concordance_rate_including_derived: { n: 2, concordant: 2, discordant: 0, rate: 1.0 },
    headline_rate_key: 'concordance_rate_direct' as const,
    dry_evidence_homogeneous: true,
    dry_evidence_types: ['vina' as const],
    by_dry_evidence_type: {
      vina: {
        dry_evidence_type: 'vina' as const,
        dry_strength_basis: 'vina_kcal_mol',
        label: 'Vina (docking energy)',
        criterion: 'vina_kcal_mol <= -7.5 kcal/mol',
        candidate_count: 2,
        direct_count: 2,
        derived_count: 0,
        direct: { n: 2, concordant: 2, discordant: 0, rate: 1.0 },
        including_derived: { n: 2, concordant: 2, discordant: 0, rate: 1.0 },
      },
    },
    headline_concordance: {
      scope: 'homogeneous_batch' as const,
      dry_evidence_homogeneous: true,
      dry_evidence_type: 'vina' as const,
      dry_strength_basis: 'vina_kcal_mol',
      wet_tier: 'direct' as const,
      n: 2,
      concordant: 2,
      discordant: 0,
      rate: 1.0,
      pooled_warning: null,
      note: 'Homogeneous vina batch',
    },
    direct_count: 2,
    derived_count: 0,
    assumed_competitive_count: 0,
    functional_only_count: 0,
    not_assessed_count: 0,
    mode_blocked_count: 0,
    gated_count: 0,
    unmeasured_count: 0,
    disclosure: 'Homogeneous vina',
  };
  const h = headlineConcordance(summary);
  assert.equal(h.rate, 1.0);
  assert.equal(h.n, 2);
  assert.equal(h.homogeneous, true);
  assert.equal(h.dryEvidenceType, 'vina');

  const view = stratifiedConcordanceView(summary);
  assert.equal(view.isMixed, false);
  assert.equal(view.homogeneous, true);
  assert.equal(view.strata.length, 1);
  assert.equal(view.strata[0].dry_evidence_type, 'vina');
});

test('mixed dry summary never surfaces a pooled cross-modality headline rate', () => {
  const summary = {
    total_candidates: 4,
    by_status: { assessed: 4 },
    concordance_denominator: 4,
    concordance_rate_direct: { n: 4, concordant: 3, discordant: 1, rate: 0.75 },
    concordance_rate_including_derived: { n: 4, concordant: 3, discordant: 1, rate: 0.75 },
    headline_rate_key: 'by_dry_evidence_type' as const,
    dry_evidence_homogeneous: false,
    dry_evidence_types: ['vina' as const, 'ipsae' as const, 'iptm' as const],
    by_dry_evidence_type: {
      iptm: {
        dry_evidence_type: 'iptm' as const,
        dry_strength_basis: 'iptm',
        label: 'ipTM',
        candidate_count: 1,
        direct_count: 1,
        derived_count: 0,
        direct: { n: 1, concordant: 1, discordant: 0, rate: 1.0 },
        including_derived: { n: 1, concordant: 1, discordant: 0, rate: 1.0 },
      },
      vina: {
        dry_evidence_type: 'vina' as const,
        dry_strength_basis: 'vina_kcal_mol',
        label: 'Vina',
        candidate_count: 2,
        direct_count: 2,
        derived_count: 0,
        direct: { n: 2, concordant: 2, discordant: 0, rate: 1.0 },
        including_derived: { n: 2, concordant: 2, discordant: 0, rate: 1.0 },
      },
      ipsae: {
        dry_evidence_type: 'ipsae' as const,
        dry_strength_basis: 'ipsae',
        label: 'ipSAE',
        candidate_count: 1,
        direct_count: 1,
        derived_count: 0,
        direct: { n: 1, concordant: 0, discordant: 1, rate: 0.0 },
        including_derived: { n: 1, concordant: 0, discordant: 1, rate: 0.0 },
      },
    },
    headline_concordance: {
      scope: 'largest_homogeneous_stratum' as const,
      dry_evidence_homogeneous: false,
      dry_evidence_type: 'vina' as const,
      dry_strength_basis: 'vina_kcal_mol',
      wet_tier: 'direct' as const,
      n: 2,
      concordant: 2,
      discordant: 0,
      rate: 1.0,
      excluded_dry_evidence_types: ['ipsae' as const, 'iptm' as const],
      excluded_direct_n: 2,
      pooled_warning: 'Mixed dry sources',
      note: 'Largest homogeneous stratum: vina',
    },
    direct_count: 4,
    derived_count: 0,
    assumed_competitive_count: 0,
    functional_only_count: 0,
    not_assessed_count: 0,
    mode_blocked_count: 0,
    gated_count: 0,
    unmeasured_count: 0,
    disclosure: 'Heterogeneous dry sources',
  };

  const h = headlineConcordance(summary);
  assert.equal(h.rate, 1.0, 'must report the largest homogeneous stratum, not the pooled 0.75');
  assert.equal(h.n, 2, 'must report n=2 for vina, not pooled n=4');
  assert.equal(h.homogeneous, false);
  assert.equal(h.dryEvidenceType, 'vina');
  assert.equal(h.scope, 'largest_homogeneous_stratum');

  const view = stratifiedConcordanceView(summary);
  assert.equal(view.isMixed, true);
  assert.deepEqual(
    view.strata.map((s) => s.dry_evidence_type),
    ['vina', 'ipsae', 'iptm'],
    'strata must follow deterministic canonical modality ordering',
  );
});

test('mixed_unpooled tied strata emits null headline rate instead of arbitrary tie-breaking', () => {
  const summary = {
    total_candidates: 2,
    by_status: { assessed: 2 },
    concordance_denominator: 2,
    concordance_rate_direct: { n: 2, concordant: 1, discordant: 1, rate: 0.5 },
    concordance_rate_including_derived: { n: 2, concordant: 1, discordant: 1, rate: 0.5 },
    headline_rate_key: 'by_dry_evidence_type' as const,
    dry_evidence_homogeneous: false,
    dry_evidence_types: ['vina' as const, 'ipsae' as const],
    by_dry_evidence_type: {
      vina: {
        dry_evidence_type: 'vina' as const,
        dry_strength_basis: 'vina_kcal_mol',
        label: 'Vina',
        candidate_count: 1,
        direct_count: 1,
        derived_count: 0,
        direct: { n: 1, concordant: 1, discordant: 0, rate: 1.0 },
        including_derived: { n: 1, concordant: 1, discordant: 0, rate: 1.0 },
      },
      ipsae: {
        dry_evidence_type: 'ipsae' as const,
        dry_strength_basis: 'ipsae',
        label: 'ipSAE',
        candidate_count: 1,
        direct_count: 1,
        derived_count: 0,
        direct: { n: 1, concordant: 0, discordant: 1, rate: 0.0 },
        including_derived: { n: 1, concordant: 0, discordant: 1, rate: 0.0 },
      },
    },
    headline_concordance: {
      scope: 'mixed_unpooled' as const,
      dry_evidence_homogeneous: false,
      dry_evidence_type: null,
      dry_strength_basis: null,
      wet_tier: 'direct' as const,
      n: 0,
      concordant: 0,
      discordant: 0,
      rate: null,
      tied_dry_evidence_types: ['vina' as const, 'ipsae' as const],
      pooled_warning: 'Tied mixed dry sources',
      note: 'Do not pool',
    },
    direct_count: 2,
    derived_count: 0,
    assumed_competitive_count: 0,
    functional_only_count: 0,
    not_assessed_count: 0,
    mode_blocked_count: 0,
    gated_count: 0,
    unmeasured_count: 0,
    disclosure: 'Heterogeneous tied',
  };
  const h = headlineConcordance(summary);
  assert.equal(h.rate, null);
  assert.equal(h.n, 0);
  assert.equal(h.scope, 'mixed_unpooled');
  assert.equal(h.homogeneous, false);
});

// --- Round-2 audit regressions: legacy replay & rounding parity ------------

test('legacy heterogeneous response without by_dry_evidence_type must not emit pooled headline rate', () => {
  // Mirrors a pre-Item-41 (4694480) backend payload with 4 distinct dry_strength_basis values
  // and pooled concordance_rate_direct (4/12 = 33%), but no dry stratification fields.
  const legacySummary = {
    total_candidates: 12,
    by_status: { assessed: 12 },
    concordance_denominator: 12,
    concordance_rate_direct: { n: 12, concordant: 4, discordant: 8, rate: 4 / 12 },
    concordance_rate_including_derived: { n: 12, concordant: 4, discordant: 8, rate: 4 / 12 },
    headline_rate_key: 'concordance_rate_direct' as const,
    direct_count: 12,
    derived_count: 0,
    assumed_competitive_count: 0,
    functional_only_count: 0,
    not_assessed_count: 0,
    mode_blocked_count: 0,
    gated_count: 0,
    unmeasured_count: 0,
    disclosure: 'Headline dry-wet concordance uses directly measured Kd/Ki only (n=12).',
  };
  const legacyCandidates = [
    ...Array.from({ length: 6 }, (_, i) =>
      cand({ rank: i + 1, name: `v${i}`, wet_assessment_status: 'assessed', dry_strength_basis: 'vina_kcal_mol' }),
    ),
    ...Array.from({ length: 2 }, (_, i) =>
      cand({ rank: 7 + i, name: `s${i}`, wet_assessment_status: 'assessed', dry_strength_basis: 'ipsae' }),
    ),
    ...Array.from({ length: 2 }, (_, i) =>
      cand({ rank: 9 + i, name: `t${i}`, wet_assessment_status: 'assessed', dry_strength_basis: 'iptm' }),
    ),
    ...Array.from({ length: 2 }, (_, i) =>
      cand({ rank: 11 + i, name: `c${i}`, wet_assessment_status: 'assessed', dry_strength_basis: 'composite_score' }),
    ),
  ];

  const view = stratifiedConcordanceView(legacySummary, legacyCandidates);
  assert.equal(view.homogeneous, false);
  assert.equal(view.isMixed, true);
  assert.equal(view.unverifiedLegacy, true);
  assert.deepEqual(view.dryTypes, ['vina', 'ipsae', 'iptm', 'composite']);

  const h = headlineConcordance(legacySummary, legacyCandidates);
  assert.equal(h.rate, null, 'legacy mixed batch must never surface pooled 33% rate');
  assert.equal(h.n, 0, 'legacy mixed batch must never surface pooled n=12');
  assert.equal(h.homogeneous, false);

  // A partial field or a stray headline must not bypass the row-level legacy check.
  for (const partial of [
    { by_dry_evidence_type: {} },
    { dry_evidence_homogeneous: true },
    { dry_evidence_types: ['vina' as const], by_dry_evidence_type: {} },
    { headline_concordance: {
      scope: 'homogeneous_batch' as const, dry_evidence_homogeneous: true,
      dry_evidence_type: 'vina' as const, dry_strength_basis: 'vina_kcal_mol',
      wet_tier: 'direct' as const, ...legacySummary.concordance_rate_direct, pooled_warning: null, note: '',
    } },
  ]) {
    const incomplete = { ...legacySummary, ...partial };
    const view = stratifiedConcordanceView(incomplete, legacyCandidates);
    assert.equal(view.homogeneous, false);
    assert.equal(view.isMixed, true);
    assert.equal(view.unverifiedLegacy, true);
    const hidden = headlineConcordance(incomplete, legacyCandidates);
    assert.equal(hidden.rate, null);
    assert.equal(hidden.n, 0);
    assert.equal(headlineConcordance(incomplete).rate, null);
  }
});

test('legacy response with missing dry_strength_basis cannot verify homogeneity and hides pooled rate', () => {
  const legacySummary = {
    total_candidates: 2,
    by_status: { assessed: 2 },
    concordance_denominator: 2,
    concordance_rate_direct: { n: 2, concordant: 1, discordant: 1, rate: 0.5 },
    concordance_rate_including_derived: { n: 2, concordant: 1, discordant: 1, rate: 0.5 },
    headline_rate_key: 'concordance_rate_direct' as const,
    direct_count: 2,
    derived_count: 0,
    assumed_competitive_count: 0,
    functional_only_count: 0,
    not_assessed_count: 0,
    mode_blocked_count: 0,
    gated_count: 0,
    unmeasured_count: 0,
    disclosure: 'Legacy summary without dry basis',
  };
  const missingBasis = [
    cand({ rank: 1, name: 'a', wet_assessment_status: 'assessed' }),
    cand({ rank: 2, name: 'b', wet_assessment_status: 'assessed' }),
  ];

  const view = stratifiedConcordanceView(legacySummary, missingBasis);
  assert.equal(view.homogeneous, false);
  assert.equal(view.unverifiedLegacy, true);

  const h = headlineConcordance(legacySummary, missingBasis);
  assert.equal(h.rate, null);
  assert.equal(h.n, 0);
});

test('legacy response whose assessed rows are provably single-modality still allows direct headline', () => {
  const legacySummary = {
    total_candidates: 2,
    by_status: { assessed: 2 },
    concordance_denominator: 2,
    concordance_rate_direct: { n: 2, concordant: 1, discordant: 1, rate: 0.5 },
    concordance_rate_including_derived: { n: 2, concordant: 1, discordant: 1, rate: 0.5 },
    headline_rate_key: 'concordance_rate_direct' as const,
    direct_count: 2,
    derived_count: 0,
    assumed_competitive_count: 0,
    functional_only_count: 0,
    not_assessed_count: 0,
    mode_blocked_count: 0,
    gated_count: 0,
    unmeasured_count: 0,
    disclosure: 'Legacy homogeneous vina',
  };
  const allVina = [
    cand({ rank: 1, name: 'v1', wet_assessment_status: 'assessed', dry_strength_basis: 'vina_kcal_mol' }),
    cand({ rank: 2, name: 'v2', wet_assessment_status: 'assessed', dry_strength_basis: 'vina_kcal_mol' }),
  ];

  const view = stratifiedConcordanceView(legacySummary, allVina);
  assert.equal(view.homogeneous, true);
  assert.equal(view.isMixed, false);
  assert.equal(view.unverifiedLegacy, false);
  assert.deepEqual(view.dryTypes, ['vina']);

  const h = headlineConcordance(legacySummary, allVina);
  assert.equal(h.rate, 0.5);
  assert.equal(h.n, 2);
  assert.equal(h.homogeneous, true);
  assert.equal(h.dryEvidenceType, 'vina');
});

test('formatConcordancePct uses exact decimal half-up rounding matching Python CLI', () => {
  for (const [c, n, expected] of [
    [1, 8, '13%'],
    [3, 8, '38%'],
    [5, 8, '63%'],
    [7, 8, '88%'],
    [29, 200, '15%'],
    [57, 200, '29%'],
    [113, 200, '57%'],
    [23, 40, '58%'],
  ] as const) {
    assert.equal(formatConcordancePct(c / n, c, n), expected);
    assert.equal(formatConcordancePct(c / n), expected);
  }
  for (let n = 1; n <= 500; n++) {
    for (let c = 0; c <= n; c++) {
      const expected = Math.floor((200 * c + n) / (2 * n)) + '%';
      assert.equal(formatConcordancePct(c / n, c, n), expected);
      assert.equal(formatConcordancePct(c / n), expected);
    }
  }
  assert.equal(formatConcordancePct(0.004999999999999999), '0%');
  assert.equal(formatConcordancePct(0), '0%');
  assert.equal(formatConcordancePct(1), '100%');
  assert.equal(formatConcordancePct(null), 'n/a');
  assert.equal(formatConcordancePct(undefined), 'n/a');
  assert.equal(formatConcordancePct(null, 0, 0), 'n/a');
});
