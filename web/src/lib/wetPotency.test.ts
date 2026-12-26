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
  ASSESSMENT_META,
  CONCORDANCE_META,
  PENDING_BADGE_CLASS,
  assessmentGroupRank,
  compareByAssessment,
  compareByWetAffinity,
  isPendingAssessment,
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
