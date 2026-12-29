# Wet-Lab Potency Policy

How FigMOL turns an AssayLink measurement into a dry-wet verdict — and, just as often, into an
explicit refusal to give one.

## The one rule

**There is exactly one numeric threshold, and it acts only on directly comparable equilibrium
constants.** Everything else is handled at the data layer, not by adding more thresholds.

| Metric | Gated by | Why |
| --- | --- | --- |
| `Kd` | `affinity_threshold_nm` | Equilibrium dissociation constant — a property of the molecule. |
| `Ki` | `affinity_threshold_nm` | Equilibrium inhibition constant — comparable to `Kd`. |
| `IC50` | Only after Cheng-Prusoff conversion to `Ki` | Not a property of the molecule (see below). |
| `EC50` | `functional_threshold_nm`, **undeclared by default** | No conversion to affinity exists. |

### What we explicitly do *not* do

A per-assay lookup table (`{SPR: 50, FP: 200, BLI: 100}`) is **not** the answer. Those numbers have
no more justification than the single number they replace; the table only moves the guesswork into
configuration, where it becomes invisible. Assay dependence must be carried by each record's own
context parameters and enter the calculation explicitly, so that "which experiment this depended on"
is written in the data and travels with it.

## `AFFINITY_THRESHOLD_DEFAULT_NM = 100.0`

This is **not a scientific constant.** It is a declared, overridable project convention.

- **Basis:** `small-molecule lead-like / de novo mini-binder hit gate`. For a small-molecule lead
  series or a de novo mini-binder campaign, 100 nM is a reasonable hit/lead gate.
- **Where it is wrong:** therapeutic antibodies are routinely sub-nanomolar, so 100 nM is *weak*
  there; for macrocyclic peptides it is a decent hit. FigMOL serves all of these modalities, so no
  single value can be right for all of them.
- **Provenance:** the `<= 100.0` comparison entered the codebase in `8784406` with no citation,
  configuration, or parameter. Naming it and making it overridable is the fix for that.

### Overriding it

```python
triage_folder(folder, affinity_threshold_nm=1.0)          # e.g. an antibody campaign
triage_folder(folder, functional_threshold_nm=50.0)       # declare an EC50 criterion
```

Also available on `POST /api/triage` (`affinity_threshold_nm`, `functional_threshold_nm`,
`ambiguous_band_factor`), on the `figmol triage` CLI (`--affinity-threshold-nm`,
`--functional-threshold-nm`), and on the `triage_folder` MCP tool.

### Where it ends up

Every row records the line it was judged against, so no figure is ever ambiguous about its criterion:

| Field | Values |
| --- | --- |
| `wet_potency_threshold_nm` | the number actually applied |
| `wet_potency_threshold_source` | `default` \| `user` \| `undeclared` |

The whole policy is echoed once per scan in `result["wet_potency_policy"]`, and both fields are
exported as CSV columns.

### Kd and Ki share this line — and that is correct, not an approximation

An earlier draft of this document called the shared line "a knowingly made approximation". **That
was wrong and has been retracted.** For a competitive inhibitor, Ki *is* the dissociation constant
of the inhibitor–target complex: the inhibitor binds at the substrate site, and its Ki for the free
enzyme is by definition the Kd of that inhibitor. They are the same thermodynamic quantity. Giving
Ki a different number would assert that "strong binding" means something different for Ki than for
Kd, and that proposition is false.

What genuinely differs is the **error budget**, not the central quantity. A Ki arrives by a dirtier
route — the inhibition mode must be correctly identified, Km must be accurate, and a Cheng-Prusoff
conversion drags in the errors of [S] and Km as well — so its confidence interval is wider while its
centre is unchanged. The right places to express "wider interval" are the ambiguous band and the
direct-vs-derived concordance split. Not the threshold.

### Why `ki_threshold_nm` is deliberately left empty

`WetPotencyPolicy.ki_threshold_nm` exists and is always `None`. It is kept precisely so that this
question stays answered instead of being re-opened every few releases, and **its emptiness is the
answer, not a gap waiting to be filled.** The policy dict echoes it back as `null` together with
`ki_threshold_note` explaining why. Do not fill it in.

### The real gate for Ki is the inhibition mode

This is an **admission** question, not a threshold question.

| Reported `inhibition_mode` | Behaviour |
| --- | --- |
| `competitive` (incl. `ATP-competitive`, `substrate competitive`) | Admitted to the affinity channel normally. |
| `non_competitive` / `uncompetitive` / `mixed` | **Refused.** Status `inhibition_mode_not_comparable`. |
| Not reported | Admitted, but flagged `assumed_competitive` so it can be peeled out of any statistic. |
| Reported but unrecognized | Refused — "reported but unverifiable" is not the same as "unreported". |

For the refused modes the quoted "Ki" may be the constant of the ES complex (`Ki′` / `αKi`) rather
than a dissociation constant for the free target. It is not comparable to Kd and its error is not
quantifiable, so no amount of threshold tuning fixes it. The gate applies to a Cheng-Prusoff derived
Ki too, since that conversion also assumes competition.

### Exception worth recording: physiological competitors

When the design goal is occupancy **in the presence of a physiological competitor**, the practical
meanings of Kd and Ki diverge. ATP-competitive kinase inhibitors are the standard case:
intracellular [ATP] of 1–5 mM is far above Km_ATP, so a 100 nM Ki corresponds to much weaker
apparent cellular potency. This is a **project-level** consideration and is handled by overriding
the single `affinity_threshold_nm`, never by globally splitting Ki from Kd.

## The ambiguous band is a union, not a fallback

Two different questions get conflated here and must be kept apart:

1. **Measurement uncertainty** — "is this value distinguishable from the threshold?" That is
   answered by the error the experiment actually reported, and the correct phrasing is *does the
   confidence interval cross the threshold?*
2. **Softness of the threshold itself** — "does a 2× difference in Kd mean anything for which design
   to push forward?" This has nothing to do with measurement error. The threshold is a convention,
   not a physical boundary, so **even a perfectly measured 105 nM against 95 nM is not a meaningful
   distinction** at a 100 nM convention line.

So the rule is a **union**:

> `ambiguous` **iff** the reported interval crosses the threshold **or** the value falls inside the
> soft zone — whichever is wider.

| Condition | `wet_potency_call` |
| --- | --- |
| `value <= threshold` and no interval crossing | `strong` |
| interval crosses the threshold, **or** `threshold < value < threshold * factor` | `ambiguous` |
| `value >= threshold * factor` and no interval crossing | `weak` |
| censored upper bound above the threshold | `indeterminate` |

`wet_ambiguous_reason` records which arm fired: `soft_zone`, `reported_ci_crosses_threshold`, or
`ci_and_soft_zone`.

### Why not a fallback

A fallback rule — "use the reported interval if there is one, otherwise fall back to a 10× soft
zone" — hands labs that report **no** error the *wider* ambiguous band and penalises labs that
report error carefully with a *narrower* one. The sloppier the report, the harder it becomes to call
a candidate weak. That incentive is backwards. Under the union, reporting an interval can only ever
widen the ambiguous zone, never narrow it, and the inversion disappears.

### The soft-zone width

`AMBIGUOUS_BAND_FACTOR` defaults to **10×**. That number is a **judgement call, not a derived
quantity**. The defensible floor is **3×** (`AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR`), the commonly
cited order of magnitude for cross-platform / cross-lab Kd reproducibility, for projects that want
to be more decisive.

What matters is not whether the answer is 10 or 3: it is that this bound **exists, has a name, can
be overridden, and is written back into the output** — exactly the requirements placed on the
threshold itself. `triage_folder(ambiguous_band_factor=3.0)` records
`ambiguous_band_source: "user"`.

The floor is **enforced, not merely documented**:

| Value | Behaviour |
| --- | --- |
| `> 1` and `>= 3` | Accepted silently. |
| `> 1` but `< 3` | Accepted, but emits a `UserWarning` and sets `ambiguous_band_below_floor: true` plus `ambiguous_band_warning` in the policy block and in every CSV row. |
| `<= 1` | **Refused.** A factor of 1 collapses the soft zone to nothing, switching off the convention-softness half of the band entirely. Disabling a safeguard must not be reachable by passing an innocuous-looking number. |

### Reporting an interval

Put `ci_low_nm` / `ci_high_nm` on the AssayLink record. For a converted IC50 the interval is scaled
by the same Cheng-Prusoff shift factor as the point estimate.

## Cheng-Prusoff: making IC50 judgeable

IC50 is not a property of the molecule. It is a joint product of the molecule and the assay design:

```
enzyme inhibition     IC50 = Ki * (1 + [S]/Km)
competition binding   IC50 = Ki * (1 + [L*]/Kd*)
```

The bracketed factor is set by the concentration the experimenter chose, and ranges from ~1× to
>100× in practice. **One honest molecule can therefore report IC50 values spanning two orders of
magnitude**, which is why no fixed IC50 threshold can be correct. The only sound fix is to convert
using the record's own context.

### Field contract

Supply **either** pair on the AssayLink record (units are named by the field and are never guessed):

| Mode | Required fields | Conversion |
| --- | --- | --- |
| `enzyme_inhibition` | `substrate_conc_uM`, `km_uM` | `Ki = IC50 / (1 + [S]/Km)` |
| `competition_binding` | `tracer_conc_nM`, `tracer_kd_nM` | `Ki = IC50 / (1 + [L*]/Kd*)` |

When both pairs are present, the enzyme form wins (it matches an IC50 measured in a turnover assay).

### Behaviour when fields are missing

**Partial context is no context.** If either member of a pair is absent, or `km_uM` / `tracer_kd_nM`
is non-positive, no conversion happens: the IC50 is reported verbatim, `wet_potency_call` is `null`,
and `wet_assessment_status` is `context_incomplete`. Nothing is estimated or defaulted.

This is the point of the design: "not assessed" stops being a dead end and becomes **a condition
that can be satisfied**. The `wet_assessment_detail` text names the exact fields to add.

### Honesty of the result

A converted value is never laundered into a measurement:

- `wet_affinity_metric` becomes `Ki`, but `wet_affinity_reported_metric` stays `IC50`.
- `wet_affinity_derived_from` is set to `IC50 via Cheng-Prusoff`.
- `wet_affinity_conversion` carries the mode, the shift factor, and the context used.
- The measured `assay_feedback.ki_nm` field stays `null`.
- The label reads `IC50=8.5 nM -> Ki~0.85 nM (Cheng-Prusoff, 10x)`.

## EC50 is permanently separate

There is **no conversion formula** between EC50 and affinity. Receptor reserve, signal
amplification, intrinsic activity and permeability each sit in between, and each is an unknown.

- EC50 never enters the affinity channel, even when a full Cheng-Prusoff context is attached.
- With a criterion declared, EC50 gets a call in `functional_potency_call` — a separate field from
  `wet_potency_call`, which stays `null` for EC50 by construction.
- EC50 **never** contributes to `dry_wet_concordance` and is excluded from the concordance
  denominator, so it can never be pooled with Kd/Ki in a concordance rate.

### A declaration must carry its own scope

There is deliberately **no default EC50 value of any kind**. This whole review round started because
an unsourced `100` was inherited across three releases; shipping a default EC50 number would simply
manufacture the next inherited constant.

But requiring a declaration creates friction, and friction tempts people to type any number just to
stop the UI saying "not assessed". The answer is not to relax the requirement — it is to make a
declaration **carry its own scope**:

```python
triage_folder(folder, ec50_criterion={
    "value_nm": 50.0,
    "readout": "cAMP accumulation",
    "cell_system": "HEK293-GPCR",
})
```

| Field | Required | Why |
| --- | --- | --- |
| `value_nm` | yes | The criterion itself. |
| `readout` | yes | Which functional readout it was set for. |
| `cell_system` | yes | Which cell system it was set in. |

A bare number is **rejected** with a message telling you what to pass instead. Any missing or blank
field is rejected by name. This both discourages careless reuse and makes figure captions
self-describing — the scope travels with the number into `wet_potency_policy.ec50_criterion` and
into each row's `wet_assessment_detail`.

### Explicitly forbidden: "soft defaults"

Do **not** add hedged pseudo-criteria such as flagging `EC50 > 10 µM` as *"probably inactive in most
functional contexts"*. That is still an undeclared criterion, only reworded. FigMOL emits no call at
any magnitude without a declaration, and the detail text contains no "probably" / "likely" /
"presumed" hedging. There is a regression test asserting exactly this.

### Exception worth recording: antimicrobial MIC breakpoints

EUCAST / CLSI breakpoints *are* a published standard — but they are **MIC, not EC50**, and the
breakpoints are defined per organism and must cite both the standard and the species. That is not a
counter-example to the rule; it proves it. Any default must carry its scope, and once it carries its
scope it is a declaration, not a default.

## Reporting rules

### Two channels, never one

`dry_wet_concordance` carries **only statements about the candidate**. Anything FigMOL could not
judge goes to `wet_assessment_status`, a separate neutral channel, and `dry_wet_concordance` is
`null`. "We lack an input" is a fact about the tool and must not sit in a column whose other values
are facts about the molecule.

| `wet_assessment_status` | Meaning |
| --- | --- |
| `assessed` | Point-estimate affinity verdict made; counts toward the concordance denominator. |
| `missing_dry_evidence` | A wet affinity call is available, but there is no independent dry score or evaluable interface. The wet value and call remain visible. Both concordance tiers exclude the row. |
| `assessed_censored` | Censored upper bound below threshold (`concordant_hit_censored` / `wet_surprise_censored`); tracked separately in `censored_strong_count` so upper bounds never inflate point-estimate concordance. |
| `assessed_functional` | EC50 judged against a declared criterion; excluded from concordance. |
| `context_incomplete` | IC50 without Cheng-Prusoff context — **fixable by adding fields**. |
| `threshold_undeclared` | EC50 with no declared functional criterion. |
| `ambiguous_band` | Interval crosses the threshold, or the value is in the soft zone. |
| `implausible_context` | Conversion parameters fail the plausibility check — nothing was converted. |
| `conversion_context_conflict` | Both conversion contexts supplied; a human must pick one. |
| `inhibition_mode_not_comparable` | Reported mode is non/un/mixed-competitive, or unrecognized. |
| `censored_above_threshold` | Only an upper bound, above the line. |
| `context_unparseable` | A context field was filled in with something unreadable — fix the value, don't re-add the field. |
| `gated` | Assay QC/FDR or PoseBusters gate fired; no strength call is emitted. |
| `unmeasured` | No wet value reported. |

### Wording points at the missing input

Copy names what is absent, never the candidate. `EC50=0.85 nM · 功能效价判据未设定`, not
"not assessed". For IC50 the text is actionable: *"Add [S] and Km (`substrate_conc_uM` + `km_uM`),
or tracer and tracer Kd (`tracer_conc_nM` + `tracer_kd_nM`), to convert to Ki via Cheng-Prusoff."*

### Presentation

- Pending rows get a **dashed, low-contrast badge** — deliberately not a warning colour, and not the
  muted grey shared by `concordant_inactive` / `unpaired`, so "awaiting an input" never reads as
  "failed".
- Badges **carry the value**, so `EC50=0.85 nM` and `EC50=5000 nM` can never look identical.
- Sorting places pending rows in **their own band** (after verdicts, ahead of gate failures), and
  orders by measured potency *within* the band. Potency sort ignores metric buckets entirely, so a
  pending `IC50=0.85 nM` ranks ahead of a judged `Kd=5000 nM`: the number carries information even
  when the conclusion does not.
- The summary ribbon shows coverage and names missing dry evidence separately, for example
  `纳入一致率 3/5 · 缺少干端证据 2`. The headline uses only its indicated direct stratum.

## Concordance is reported at two evidence tiers

A concordance rate is a headline number, so **its denominator must be homogeneous in evidence
quality** or the number means nothing.

A Cheng-Prusoff derived Ki carries the IC50 measurement error, the Km measurement error, the
accuracy of [S], **and** the assumption that inhibition is competitive. Worse, the conversion
produces a **systematic shift, not just extra noise**: if one batch's [S]/Km is wrong by 2×, every
derived Ki in that batch moves ~2× in the *same* direction, and a subset of the denominator shifting
as a block can manufacture apparent agreement or apparent divergence wholesale.

Excluding derived values entirely is equally wrong: it discards real information and creates a
selection effect, because "happens to have direct binding data" correlates with how well resourced
the experiment was — a biased denominator again.

So both are reported, each with its own `n`:

| Key | Denominator | Status |
| --- | --- | --- |
| `concordance_rate_direct` | directly measured Kd / Ki | **The headline claim when dry-side evidence is homogeneous** (batch-wide unpooled count total otherwise). |
| `concordance_rate_including_derived` | plus Cheng-Prusoff derived Ki | Secondary. |

Each is `{n, concordant, discordant, rate}`. When dry-side evidence in the concordance denominator is
homogeneous (`dry_evidence_homogeneous: true`), `headline_rate_key` names `"concordance_rate_direct"`;
when multiple dry-side modalities coexist (`dry_evidence_homogeneous: false`), `headline_rate_key`
switches to `"by_dry_evidence_type"` so cross-modality totals are never treated as a single headline
(see the dry-side stratification section below).

- **When only one number can be shown, show the direct tier within a homogeneous dry-side stratum**
  (or decline to emit a single number when top mixed strata tie). The UI enforces this via
  `headlineConcordance()`.
- Every derived row keeps its conversion inputs ([S], Km, tracer concentration, tracer Kd) so the
  conversion can be audited and re-corrected later.
- Direct and derived Ki rows admitted under an unreported mechanism carry
  `wet_assumed_competitive` in JSON and CSV. This flag survives exclusion from concordance.
  The legacy `assumed_competitive_count` covers **all candidates**, as indicated by
  `assumed_competitive_count_scope="all_candidates"`.
- The summary and each dry stratum report `assumed_competitive_counts` among admitted records.
  `direct` counts flagged direct Ki, `derived` counts flagged conversions, and
  `including_derived` is their sum. The headline's own `assumed_competitive_count` counts
  only flagged direct Ki in the selected stratum and is zero when there is no headline.
  Report each count with its corresponding denominator. A count of zero in an empty cohort
  supplies no estimate of concordance.
- **If these numbers reach a figure or a paper, the caption must state the split.**

The design that makes this possible — leaving the measured `ki_nm` empty and tagging only the
derived value with `derived_from` — is deliberate. Do not change it.

## Dry-side evidence stratification (never pool Vina / ipSAE / ipTM / composite)

Denominator homogeneity applies on the **dry side** just as strictly as on the wet side. A batch
can mix candidates evaluated by distinct physical and statistical scoring modalities:

| `dry_evidence_type` | `dry_strength_basis` | Current dry-strong rule | Modality |
| --- | --- | --- | --- |
| `vina` | `vina_kcal_mol` | `vina_kcal_mol <= -7.5` | Physics/empirical docking energy |
| `ipsae` | `ipsae` | `ipsae >= 0.55` | PAE interface confidence (Dunbrack 2025) |
| `iptm` | `iptm` | `iptm >= 0.65` | Global interface TM-score confidence |
| `composite` | `composite_score` | `composite_score >= 0.55` | Geometry-only interface heuristic fallback |

Use the first available basis in the order above. Geometry is eligible only when the interaction
engine evaluated both receptor and partner atoms. An evaluated interface can score zero or
have no classified contacts and still qualify. An empty selection has a numeric ranking default
but supplies no dry verdict. In the absence of an independent basis, `dry_strong` and
`dry_strength_basis` are null, `dry_evidence_type` is `unknown`, and
`dry_evidence_missing_reason` explains why. A missing partner does not invalidate an independent
Vina, ipSAE or ipTM score. Other wet exclusions and gates keep their own statuses.
`missing_dry_evidence_count` counts rows excluded for this reason within `not_assessed_count`.

Every candidate row records both `dry_strength_basis` and `dry_evidence_type` (exported in JSON and
CSV), and `wet_assessment_summary` stratifies concordance in `by_dry_evidence_type` (each stratum
carrying its own `direct` and `including_derived` `{n, concordant, discordant, rate}`, strictly
reconciling to the batch totals):

- **Homogeneous batch (`dry_evidence_homogeneous: true`)**: a single dry evidence type populates the
  concordance denominator. `headline_rate_key` is `"concordance_rate_direct"`, and
  `headline_concordance` names that dry evidence type over directly measured Kd/Ki.
- **Heterogeneous batch (`dry_evidence_homogeneous: false`)**: multiple dry evidence types coexist
  in the denominator. `headline_rate_key` switches to `"by_dry_evidence_type"` so pooled numbers are
  never mistaken for a homogeneous headline. `headline_concordance` reports only the uniquely
  largest homogeneous direct stratum (`scope: "largest_homogeneous_stratum"`) or declines to emit a
  single number when top strata tie (`scope: "mixed_unpooled"`), while preserving the legacy
  `concordance_rate_direct` and `concordance_rate_including_derived` totals for backward
  compatibility. Both `disclosure` and `triage_summary.policy.json`'s `caption_note` state the
  two-sided (wet direct/derived × dry evidence type) stratification.

## Conversion sanity checks

A conversion that cannot be sanity-checked is not performed. `Km = 1e-9 µM` once produced
`Ki = 1.25e-8 nM` and sailed through as `strong`; plausibility envelopes now stop that.

| Check | Envelope |
| --- | --- |
| `substrate_conc_uM`, `km_uM` | 1e-3 .. 1e5 µM |
| `tracer_conc_nM`, `tracer_kd_nM` | 1e-3 .. 1e8 nM |
| resulting shift factor | ≤ 1e4× |

On failure: status `implausible_context`, no conversion, and a reason naming the offending
parameter. **The default direction is deliberate — when in doubt, do not convert.**

### Both contexts supplied

A record carrying enzyme-inhibition *and* competition-binding parameters is itself evidence of a
data problem (mis-entered fields, or two experiments merged). FigMOL does **not** silently pick one.
It emits `conversion_context_conflict` and states what each context would have given, so the
discrepancy is visible and a human decides.

## Overrides fail loudly

An override that is supplied but unparseable (`nan`, `"abc"`, `""`, `inf`) raises. It is never
swallowed, and in particular a failed override is **never** recorded as `source: "default"` — that
would tell the user the project convention was applied when their value had in fact been dropped.
Omitting a parameter entirely is the only way to ask for the default.

## QC failure is one gate, not a set of per-field patches

A QC failure suppresses the potency values — and therefore any strength call — regardless of which
field carried the failure. The gate is keyed on the **single resolved `qc_pass` verdict**, which
already subsumes every route into it: `fdr_pass=False` (which forces `qc_status="FAIL"`), a
FAIL-classified `assay_status`, and a FAIL-classified `overall_qc`. Suppressed rows carry the
`qc_failed_potency_suppressed` alarm.

Gating on `fdr_pass` alone previously let an `assay_status=FAIL` row keep
`wet_potency_call="strong"` in the row and in the exported CSV, with only `wet_assessment_status`
disclosing that it had been gated. Any future QC route that lands in `qc_pass` is covered by the
same predicate, with no new per-field patch.

## Field identity: protection hangs on what a field is, not how it is spelled

Every allow/deny decision resolves a spelling to a **canonical identity** first. `_squash_key`
lowercases a name and keeps only alphanumerics, folding case, hyphens, underscores, camelCase and
stray whitespace into one key; `ASSAY_FIELD_ALIASES` then maps every accepted spelling to its
canonical identity, so synonyms cannot land on opposite sides of the two lists.

This existed because they did. `status` sat in the correctable list while its synonym
`assay_status` sat in the protected one, so an overlay could launder a base `status="INVALID"`
into a PASS — and the anti-laundering test did not catch it, because it only exercised the
`assay_status` spelling.

Two rules follow, and both are tested:

- the two sets are disjoint **by canonical identity**, and their union is the whole alias table, so
  no field is implicitly correctable by omission;
- the anti-laundering sweep walks **every known spelling of every protected field**, including the
  cross-spelling case where the base fails under one alias and the overlay passes under the other.

## Layer precedence: match strength, conflict honesty & overlay context corrections

When `*_wetlab_overlay.json` and `assay_link.json` both match a candidate:

- **Stronger identity match tier wins** (`rel_path` > `rel_path_noext` > `dir_scoped` > `bare_stem`),
  recording the suppressed weaker value in `assay_conflicts` (`weak_match_suppressed`). Wet-lab
  layers refuse cross-directory bare-stem matching outright (`wetlab_bare_stem_match_rejected`).
- **At equal match strength**:
  - **Assay context & auxiliary biophysical fields** (`substrate_conc_uM`, `km_uM`, `tracer_conc_nM`,
    `tracer_kd_nM`, `ci_low_nm`, `ci_high_nm`, `tm_c`, `monomer_pct`, `spr_model`, `xc50_metric`,
    `kd_method`): the overlay corrects the base layer.
  - **Concentration measurements** (`kd_nm`, `ki_nm`, `ic50_nm`, `ec50_nm`, `xc50_nm`,
    `kd_nm_upper_bound`): never silently overwritten. A sub-2x spread publishes the replicate
    interval (`<field>_range`) and geometric mean (`replicate_disagreement`), while a >2x spread
    publishes no value and flags `ambiguous_assay_identity`.
  - **Sample identity fields** (`plate`, `well`, `barcode`, etc.): exact-string comparison; an
    equal-strength divergence drops the field and records `identity_field_divergence` (while a
    stronger-tier overlay still wins with trace).

**Not** correctable, by design — an overlay may correct assay context but may never relax a safety
verdict (enforced via the single-exit `_resolve_assay_gate` over all raw layers and colliding
records):

| Field | Rule that keeps winning |
| --- | --- |
| `fdr_pass`, `k_off_identifiable` | Strictest wins (`FAIL > UNRECOGNIZED > PASS > UNSET`), **in both directions**. |
| `assay_status`, `overall_qc`, `qc_status`, `qc_pass` | Strictest QC verdict wins (`FAIL > UNRECOGNIZED > WARN > PASS > UNSET`), **in both directions**. |
| `inhibition_mode` | The stricter mode wins. An overlay may close the gate, never re-open it. |
| `qc_alarms`, `assay_note` | Unioned / concatenated across all spellings — neither layer can erase the other. |

Strictness is **bidirectional**, and identity canonicalization applies identically to single-layer
records (base-only or overlay-only) as well as two-layer merges so non-canonical spellings
(`FDR_PASS`, `fdr-pass`, `K_OFF_IDENTIFIABLE`, `QC_ALARMS`, `ASSAY_NOTE`, `NOTE`, ...) never bypass
a gate or drop alarms/notes when no overlay is present. Previously a FAIL newly reported by the
overlay was silently dropped whenever the base said PASS or WARN, and an unrecognized token in the
base could be overwritten by an overlay PASS — both are now closed because unrecognized non-empty
tokens outrank PASS while an explicit FAIL still outranks everything.

`inhibition_mode` is in this group rather than among the correctable data fields because the
inhibition-mode gate rests entirely on it: an overlay flipping `non_competitive` back to
`competitive` would re-open the affinity channel the gate exists to close. Tightening still works,
which is the direction a correction layer legitimately needs.

### QC verdicts are read in every shape, from every field

One classifier (`_classify_qc_value`) handles strings, booleans and `0`/`1`, and it drives
`assay_status`, `overall_qc`, `qc_status`, `qc_pass`, `fdr_pass` and `k_off_identifiable` alike.
`overall_qc: false` used to vanish entirely, because `str(value or "")` turns `False` and `0` into
the empty string — a boolean FAIL was simply not a failure route. `qc_status` and `qc_pass` are read
as inputs because they are part of the schema FigMOL itself emits, so a round-tripped or
lab-authored record can carry them; ignoring them would mean discarding a verdict the lab stated
outright. Explicit negative tokens (`False`, `0`, `"false"`, `"no"`, `"fail"`, `"invalid"`,
`"reject"`, ...) in `fdr_pass` or `k_off_identifiable` trigger the corresponding gate, and any
unrecognizable non-empty value in any of these six fields raises an `unrecognized_<field>:<value>`
alarm rather than passing silently.

### Reported-but-empty is not unreported

`inhibition_mode: ""` (or whitespace, or `None`, or a falsy `0`) means the upstream record is
broken. It is refused from the affinity channel rather than taking the benign
`assumed_competitive` path that genuine silence takes.

## Unparseable is not missing

A context field that was supplied but cannot be parsed (`km_uM: "abc"`) is reported as
`context_unparseable`, raises an `unparseable_<field>:<value>` alarm quoting the offending text, and
gets advice to *correct* the value. Telling someone to "add Km" when they already typed one sends
them looking for the wrong problem. A genuinely absent field keeps the original `context_incomplete`
advice.

## Provenance in the exports

Two levels, because a CSV row cannot carry a batch-level fact:

- **Per row** — `wet_potency_threshold_nm`, `wet_potency_threshold_source`,
  `wet_ambiguous_band_factor`, `wet_ambiguous_band_source`, `wet_ambiguous_band_below_floor`. A CSV
  read in isolation can always state which lines produced its calls.
- **Per batch** — `triage_summary.policy.json`, written beside `triage_summary.csv` by the CLI and
  the MCP tool (`export_triage_policy_sidecar`). It carries the full `wet_potency_policy`, the
  `wet_assessment_summary` with both concordance denominators, and a caption note reminding the
  reader to state the direct vs derived split.

## Settled questions

These were open in an earlier revision and have since been ruled on. Recorded so they are not
re-litigated:

1. **Should Ki have its own line, separate from Kd?** No. They are the same thermodynamic quantity
   for a competitive inhibitor. The gate is the inhibition mode; `ki_threshold_nm` stays empty.
2. **Should any EC50 criterion be declared by default?** No — always an explicit, scoped
   declaration. No soft defaults either.
3. **Is 10× the right ambiguous-band width?** 10× is a judgement call and stays the default; 3× is
   the documented defensible floor. The band is a union of the reported interval and the soft zone,
   never a fallback between them.
