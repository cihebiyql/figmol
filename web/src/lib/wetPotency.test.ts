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
  headlineConcordance,
  isPendingAssessment,
  pendingCaveat,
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
  const h = headlineConcordance(summary);
  assert.equal(h.tier, 'direct');
  assert.equal(h.rate, 0.5, 'must not show the flattering 0.875 mixed-denominator number');
  assert.equal(h.n, 2, 'the headline n must be the direct n, not the pooled one');
  assert.notEqual(h.n, summary.concordance_rate_including_derived.n);
  assert.deepEqual(headlineConcordance(undefined), { rate: null, n: 0, tier: 'none' });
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
