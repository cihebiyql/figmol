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

### Known residual

`Kd` and `Ki` share one line. They are both equilibrium constants, but `Ki` also depends on the
inhibition mode, so treating them as numerically interchangeable is an approximation we are making
knowingly. Splitting them needs a project-owner decision, not a code change — the policy object
already has room for a separate `Ki` entry if that decision is ever made.

## The grey band

A single hard cut is wrong *independently of its value*: measured `Kd` reproducibility across
batches and labs is typically 2–3×, so 95 nM and 105 nM are experimentally indistinguishable.
Calls are banded:

| Condition | `wet_potency_call` |
| --- | --- |
| `value <= threshold` | `strong` |
| `threshold < value < threshold * AMBIGUOUS_BAND_FACTOR` (default 10×) | `ambiguous` |
| `value >= threshold * AMBIGUOUS_BAND_FACTOR` | `weak` |
| censored upper bound above the threshold | `indeterminate` |

`ambiguous` and `indeterminate` are **not verdicts**: they do not produce a `dry_wet_concordance`
value and they do not enter the concordance denominator.

`Kd <= 1000 nM` deserves special mention. An upper bound above the line says nothing at all — it is
equally consistent with 0.1 nM — so it yields `indeterminate`, never `weak`, and never
`dry_false_positive`.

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
- With `functional_threshold_nm` declared, EC50 gets a call in `functional_potency_call` — a
  separate field from `wet_potency_call`, which stays `null` for EC50 by construction.
- EC50 **never** contributes to `dry_wet_concordance` and is excluded from
  `wet_assessment_summary["concordance_denominator"]`, so it can never be pooled with Kd/Ki in a
  concordance rate.

## Reporting rules

### Two channels, never one

`dry_wet_concordance` carries **only statements about the candidate**. Anything FigMOL could not
judge goes to `wet_assessment_status`, a separate neutral channel, and `dry_wet_concordance` is
`null`. "We lack an input" is a fact about the tool and must not sit in a column whose other values
are facts about the molecule.

| `wet_assessment_status` | Meaning |
| --- | --- |
| `assessed` | Affinity verdict made; counts toward the concordance denominator. |
| `assessed_functional` | EC50 judged against a declared criterion; excluded from concordance. |
| `context_incomplete` | IC50 without Cheng-Prusoff context — **fixable by adding fields**. |
| `threshold_undeclared` | EC50 with no declared functional criterion. |
| `ambiguous_band` | Inside the grey band; not experimentally distinguishable. |
| `censored_above_threshold` | Only an upper bound, above the line. |
| `gated` | Assay QC/FDR or PoseBusters gate fired. |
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
- The summary ribbon states the denominator outright
  (`已判定 1/5 · 4 个因缺阈值或实验上下文未判定`), because a concordance rate computed on a quietly
  shrunken denominator is worse than no rate at all.

## Open questions for the project owner

1. Should `Ki` have its own line, separate from `Kd`?
2. Should any `EC50` functional criterion be declared by default for particular campaigns?
3. Is 10× the right width for the ambiguous band, or should it track per-assay reported error?
