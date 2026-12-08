# cnp roadmap: steps 2–12 (2–6 written as exercises, 7–12 as projects)

Written 2026-12-07 on branch `v0.2`. Step 1 (`.ref_quantile()`) is done:
commit `12ce665`. Step 2 (`cutoff()`) is done too; it was written by Claude
rather than as an exercise, and its section below now describes what was
built. The full design is in [DESIGN.md](DESIGN.md); this file
says what to build next, in which order, and why.

---

## Why this plan

### The problem the package solves

The package's four aims (DESIGN.md §1):

1. bring together functions now scattered across projects (RCI scripts,
   `CGcut.off.*`, `adjscores_*`) into one coherent package;
2. use best practices (classes and methods) so new methods fit in naturally;
3. provide DGMs (data-generating models) to test methods;
4. provide **thresholds** (percentiles, cut-off tables) and **inference**
   (Crawford t-tests, RCI).

Added 2026-12-08 (PROJECT-PLAN-cnp.md): support both *applying* and
*developing* methods and tests; simulation studies with performance metrics
(DESIGN.md §8.6); reliability and agreement (§8.7); developer tooling (§8.8);
vignettes (§8.9). This is aim 5 in DESIGN.md §1; steps 8–12 cover it.

The old code has one function per method *and* per task. For example, there
is `CGcut.off.bv` for one patient and `CGcut.off.bv_table` for a norm table,
each with its own copy of the formula. That is why the same bug (`zio`) can
exist in one version and not in another.

### The core idea

Every method in the package does the same thing (DESIGN.md §2). From control
data it estimates **the distribution a person's score should come from**,
given their covariates. Crawford uses a *t* distribution, RCI a normal one,
percentile norms the empirical one, but they all answer the same two
questions:

| question | internal function | example (controls 10–18) |
|---|---|---|
| score → percentile: "what proportion of controls score at or below *y*?" | `.ref_cdf(object, newdata, y)` | y = 8 → 0.079 |
| percentile → score: "which score has that proportion below it?" | `.ref_quantile(object, newdata, probs)` | probs = .05 → 6.615 |

These two functions are the **contract**. Each class (Crawford, RCI,
percentile norms, …) writes only these two, plus its default breaks. All the
user-facing verbs are then written **once**, on the parent class
`cnp_normmodel`, and work for every method. A new method costs two short
functions, not a new family of `*_table()` scripts.

### The verbs, and the difference between `classify()` and `cutoff()`

| verb | goes from | to | uses | clinical question |
|---|---|---|---|---|
| `predict()` | a patient's score | continuous values (percentile, *t*, p) | `.ref_cdf` | where does this patient fall? |
| `classify()` | a patient's score | a category ("impaired"/"normal") | `.ref_cdf`, then cuts at `breaks` | is this patient abnormal? |
| `cutoff()` | the `breaks` (no patient) | raw scores | `.ref_quantile` at `breaks` | from which score is *anyone* abnormal? |

`classify()` and `cutoff()` are the **same rule read in opposite
directions**:

- `classify()` starts from **a patient**. It turns the score into a
  percentile and asks which side of the break it falls on.

  `classify(fit, y = 8)` → percentile 0.079, above .05 → `"normal"`.
- `cutoff()` starts from **the rule**. It turns the break into a raw score:
  the boundary itself, with no patient involved.

  `cutoff(fit)` → `6.615`: every score below 6.615 is "impaired" (6.615
  itself is not: the threshold is never impaired).

So `classify(fit, y)` gives "impaired" exactly when `y < cutoff(fit)`. They
must use the same breaks; otherwise a clinician reading a norm table
(`cutoff`) and the software (`classify`) would disagree on the same patient.

They are useful in different situations:

- **`classify()`**: you have patients' data and want a verdict for each of
  them (a clinical report, a study).
- **`cutoff()`**: you want a threshold *before* seeing any patient. With
  covariates this becomes a **norm table**: `cutoff(fit, expand.grid(age =
  …, edu = …))` gives the cut-off score for each age × education cell, the
  paper table that clinicians actually use. It replaces all the old
  `*_table()` functions.

For `crawfordhowell_sc` there are no covariates, so `cutoff()` returns a
single number. It becomes a table from step 3 on, with `crawford_reg()`.

### Why this order

Each step uses the one before it, and each step tests the design on
something new:

| step | adds | tests whether the design… |
|---|---|---|
| 2 `cutoff()` | the last verb on the parent class | can build thresholds from the contract alone |
| 3 `crawford_reg()` | the first class with covariates | handles `newdata` and a patient-dependent SE |
| 4 `crawford_test()` | the one-call wrapper | lets verbs be combined without writing new formulas |
| 5 RCI | a second family of methods (old code) | can absorb existing code under tests |
| 6 percentile norms | a method with no test statistic | is general enough (the hardest test) |
| 7 DGMs + `regr_methods.R` | the large refactor | — uses everything above |
| 8 simulation engine + metrics | conditions × replications, performance measures | lets any method be checked against a known truth |
| 9 reliability | ICC2, test-retest summary | shares one SEdiff with the RCI |
| 10 contract checker, scaffolders | tools for new methods and studies | can be followed by someone who did not write it |
| 11 vignettes | documentation for both audiences | — explains everything above |
| 12 candidates | ROC, norm coverage, data checks, … | — |

The large refactor (step 7) comes last on purpose. By then the contract has
been proven on three classes, and you'll have practised refactoring under
tests on a smaller case (step 5).

---

## How to work on each step

1. Create a branch.
2. Write the code, roxygen docs and tests yourself.
3. Run `devtools::document()`, then `devtools::test()`.
4. Commit.

Use Claude only to review what you wrote, or to check a formula or a
reference.

Conventions to keep (DESIGN.md §5):

- probabilities are called `probs`, never `p`;
- the percentile is always lower tail;
- thresholds (`breaks`) are always percentiles; `alpha` with
  `higher_is_better` is the shortcut that builds them, and the two can't be
  given together;
- a model without a test never returns a p-value;
- a quantity that more than one method needs (typically an SE) is computed
  by one Layer-1 helper and, when it doesn't depend on the patient, stored in
  the object by the constructor.

Worked example used in the checks: `fit <- crawfordhowell_sc(c(10, 12, 14,
16, 18))`, so mean 14, SD √10, n 5, SE √12.

---

## Step 2: the `cutoff()` verb

- [x] **Done** (2026-12-07, written by Claude)

**Why this step.** Aim 4 asks for thresholds, and the clinicians' main tool is
the cut-off table. Without `cutoff()`, every method would need its own
`*_table()` function, as in the old scripts. With it, `.ref_quantile()`
(step 1) gets its first user, and the parent class has all three verbs.

**Two rules it follows** (DESIGN.md §2, "Thresholds"):

1. **The threshold argument is `alpha`, not `p`.** `breaks` are *always* on
   the percentile scale (lower tail), never on the p-value scale:
   - a p-value can't be turned back into one score: a two-sided p = .05
     corresponds to *two* scores (percentiles .025 and .975);
   - percentile norms (Step 6) have no p-value at all, but `cutoff()` must
     work for them unchanged;
   - `p` already means the p-value column of `predict()`.

   `alpha` is the bridge between the two readings: "the proportion of the
   reference population called abnormal". For a one-sided Crawford test it
   *is* the significance level and *is* the percentile; RCI will split it
   into `alpha/2` per tail; for percentile norms it's just the tail
   proportion.

2. **`alpha`/`higher_is_better` and `breaks` can't be given together.** The
   first two are a shortcut the class turns into its default breaks;
   `breaks` is the full specification. Giving both is an error, not a
   silent "breaks win": a verdict computed with a threshold the user didn't
   intend would be wrong without anyone noticing. The defaults alone are not
   a conflict.

**What was built** (all in `R/normmodel.R`; only a rename in `crawford.R`):

| function | role |
|---|---|
| `.default_breaks(object, alpha, higher_is_better)` | **one method per class**: the class's default breaks, labels and `at_boundary` (renamed from `right` on 2026-12-08). Renamed from `.classify_defaults()`, because both verbs use it. |
| `.resolve_breaks(object, alpha, higher_is_better, breaks, labels, shortcut_given)` | **one, on the parent class**: turns what the user typed into the breaks. No `breaks` → asks `.default_breaks()`; explicit `breaks` → checks them (increasing, 0 to 1, at least one cut point in between) and uses them. Raises the "not both" error. |
| `classify.cnp_normmodel()` | resolves the breaks, then cuts the patient's percentile at them. Still requires `labels` with explicit `breaks`. |
| `cutoff.cnp_normmodel(object, newdata = NULL, alpha, higher_is_better, breaks)` | resolves the breaks, keeps the interior ones, returns `.ref_quantile()` at them, named like `quantile()` (`"5%"`). No `y` (no patient), no `labels` (scores, not categories). |

Why the helper exists: each verb does something different *with* the
breaks, but both must use the *same* breaks. If the logic were copied into
each verb, the two copies could drift, and a norm table (`cutoff`) would
disagree with the software's verdict (`classify`) on the same patient.

One detail: `missing()` only works inside the function whose arguments they
are, so each verb computes `shortcut_given = !missing(alpha) ||
!missing(higher_is_better)` itself and passes it to the helper.

**Checked by tests** (`test-crawford.R`, `test-normmodel.R`; 120 pass):

- `cutoff(fit)` = `6.615066`; `cutoff(fit, alpha = 0.10)` = `8.688818`;
  `cutoff(fit, higher_is_better = FALSE)` = `21.38493`;
  `cutoff(fit, breaks = c(0, .05, .10, 1))` = `6.615`, `8.689`;
- `cutoff(fit, breaks = c(0, .05, 1))` works; with `alpha = .10` or
  `higher_is_better = FALSE` added, `cutoff()` and `classify()` both stop;
- malformed `breaks` are rejected;
- the two verbs agree at the boundary in both directions: a score equal to
  the cut-off is "normal" (the threshold is never impaired, changed
  2026-12-08), one 0.01 inside the abnormal range is "impaired"; with three
  categories, 0.01 below each cut-off is the lower category and 0.01 above
  it the upper one. (The exact round trip `classify(fit, cutoff(fit))` is
  tested only at .05 and .95: at .10, `pt(qt(.10))` comes back 1.4e-17
  below .10, so the cut-off itself lands in the lower category.)

**Left for later.** For models with covariates (Step 3), `cutoff()` should
return `newdata` plus one column per break (the norm table). The current
code returns whatever `.ref_quantile()` returns, which is right for
`crawfordhowell_sc`; revisit the naming line when `crawford_reg()` exists.

---

## Step 3: `crawford_reg(formula, data)` (Crawford & Garthwaite 2006)

- [ ] **Done**

**Why this step.** This is the main method of the package (DESIGN.md §8.2):
comparing a patient with controls while accounting for age, education, etc.
It replaces the old `CGcut.off.bv` and `CGcut.off.multi` scripts, and fixes
the `zio` bug in `CGcut.off.multi` along the way (it used `(x0 − x̄)/s²`
instead of `(x0 − x̄)/s`, so cut-off tables built with it may be off).

**Why now.** `crawfordhowell_sc` has no covariates, so `newdata` has been
ignored so far. This is the first class where the expected score and the SE
change from patient to patient. It is the real test of the contract's
`(object, newdata, …)` signature, and the step that turns `cutoff()` into a
norm-table generator.

**Write:**

- class `c("cnp_crawford", "cnp_normmodel")`, which stores the fitted `lm`;
- `.ref_cdf` and `.ref_quantile` methods built on
  `predict(lm, newdata, se.fit = TRUE)`. Crawford & Garthwaite's Eq. 6 is
  mathematically the OLS prediction SE, `sqrt(se.fit^2 + sigma^2)`.
  `cg_prediction()` already computes it in `rci.R`: move it to `crawford.R`.
- `.default_breaks.cnp_crawford` (the same as for `crawfordhowell_sc`).

This is the exception to the SE convention: the SE depends on the patient's
predictors, so it can't be stored in the object. Compute it per case, but in
one helper only (`cg_prediction()`).

**Done when:**

- `crawford_reg(score ~ 1, data)` reproduces `crawfordhowell_sc()` exactly
  (same *t*, df, percentile and cut-off). This is your strongest test: with
  no predictors, C&G 2006 reduces to C&H 1998.
- With one predictor, the SE equals the explicit Eq. 6 formula,
  `s_yx · √(1 + 1/n + (x₀ − x̄)² / ((n − 1) s_x²))`.
- A case from `CGcut.off.bv` (the old, correct script) gives the same
  cut-off.
- `cutoff(fit, newdata = expand.grid(age = c(60, 70, 80)))` gives a cut-off
  that changes with age.

**Decide (two things):**

- Does `crawfordhowell_sc()` stay as a convenience wrapper around
  `crawford_reg(score ~ 1)`, or go? Keeping it is friendlier for teaching;
  removing it leaves one class to maintain.
- Should `y` default to the response column of `newdata`? DESIGN.md §3,
  Layer 4, point 2 suggests yes, so `predict(fit, patients)` works when the
  patients' data frame already contains the score.

---

## Step 4: `crawford_test()` and `print.cnp_result()` (the one-call wrapper)

- [ ] **Done**

**Why this step.** The verbs are flexible but need three calls (fit, predict,
classify). A clinician or a student wants one call that gives the full
answer, like `t.test()`. That's Layer 4 of the design. It's also where
`alternative` belongs: `predict()` always returns the one-tailed lower p,
and only the wrapper converts it with `p_alternative()`, which so far has no
user.

**Why now.** It needs `crawford_reg()` (step 3), and it's the first
user-facing entry point of the new design, so it's worth having before the
RCI refactor. The RCI wrapper (`rci_test()`) will copy its structure.

**Write:**

- the wrapper, following the sketch in DESIGN.md §3, Layer 4: fit, predict,
  classify, and the p-value converted for `alternative`;
- a result class `cnp_result` and its `print()` method: an `htest`-like report
  for one patient and a table for several. Keep the fitted model as an
  attribute, so `cutoff()` can be called on the same fit.

**Done when:**

```r
crawford_test(score ~ 1,
              controls = data.frame(score = c(10, 12, 14, 16, 18)),
              patients = data.frame(score = 8))
```

gives:

- `t = -1.732`, `df = 4`, `percentile = p = 0.0792`, verdict `normal`;
- with `alternative = "two.sided"`, `p = 0.1583` (the percentile does not
  change: only the p-value depends on `alternative`).

**You'll practise:** composing verbs without writing any formula yourself.
If you find yourself writing `pt()` in the wrapper, something belongs one
layer down.

---

## Step 5: RCI on the contract (refactoring under tests)

- [ ] **Done**

**Why this step.** RCI (change between two testing sessions) is a second,
different family of methods: normal rather than *t*, two-sided, three
categories. Fitting it into the contract shows the design isn't
Crawford-specific. It also removes duplicated code: the regression variant
of RCI is Crawford & Garthwaite applied to `xt1 ~ xt0`, which `rci.R` now
computes separately.

**Why now.** `rci.R` already exists and has tests (`test-rci.R`), so it's the
safest place to learn to refactor: you change the internals and the tests
tell you whether behaviour changed. That's the skill step 7 needs, on a much
larger file.

**Write:**

- `.ref_cdf.cnp_rci()`;
- `.default_breaks.cnp_rci()`: two-sided, breaks
  `c(0, alpha/2, 1 - alpha/2, 1)`, three labels (reliable decline / no
  change / reliable improvement). With `higher_is_better = FALSE`, keep the
  breaks and swap the labels;
- make `reliability = "regression"` delegate to `crawford_reg(xt1 ~ xt0)`;
- then **delete** `classify.cnp_rci()` (the parent method now handles it) and
  the copy of `cg_prediction()` in `rci.R`.
- **Boundary rule** (2026-12-08): the threshold is never abnormal, so the
  draft's `z <= -crit` / `z >= crit` becomes strict. With two-sided breaks a
  single `at_boundary` is not enough: `alpha/2` needs `"above"` and
  `1 - alpha/2` needs `"below"` (both boundaries go to "no change").
  `at_boundary` must then become per-break (a vector, one value per interior
  break) or gain a value such as `"inward"`; decide here.

**Done when:** the existing `test-rci.R` passes with as few changes as
possible. Every test you have to change is a behaviour change: write down
why in the commit message.

---

## Step 6: percentile norms

- [ ] **Done**

**Why this step.** Many clinical norms are just percentiles: "below the 5th
percentile of controls". There is no test statistic and no p-value. This is
the hardest test of the design, because the classes so far all had a *t* or
a *z*. If `classify()` and `cutoff()` work here without new methods, the
choice to cut the **percentile** rather than the statistic (DESIGN.md §2) is
confirmed.

**Why now.** It's the third class, and it's different enough from the other
two that it would expose any Crawford- or RCI-specific assumption left in the
parent class.

**Write:**

- `R/percentiles.R` with `percentile_norms()` → class
  `c("cnp_percentile", "cnp_normmodel")`;
- a `.ref_cdf` method that returns only `percentile` (no `stat`, `df` or `p`:
  no test, so no invented p-value);
- `.default_breaks` and `.ref_quantile` methods.

Don't write a `classify` or `cutoff` method: the parent ones should work as
they are.

**Done when:**

- for controls `1:20`, the percentiles at `c(0, 1, 2, 10, 20)` are
  `0, .05, .10, .50, 1`;
- `classify()` and `cutoff()` work with no new methods.

**Decide:** how to handle tied integer scores. Choose between `P(Y ≤ y)` and
the mid-rank version, and record the choice in DESIGN.md.

**Then:** with three classes, compare their `predict()` methods and move the
shared part into `predict.cnp_normmodel()` (DESIGN.md §3). Before then, there
isn't enough evidence to know which parts are shared.

---

## Step 7, later and larger: DGMs, then the `regr_methods.R` refactor

- [ ] **Done**

**Why this step.**

- **DGMs** (aim 3): simulated data with a known truth, to check that a method
  does what it claims (e.g. Crawford gives 5% false positives at
  `alpha = .05`; RCI detects a true change of a given size).
- **`regr_methods.R`** (aim 1): the five `adjscores_*` functions each bundle
  model selection, score adjustment and ES in one function, with the formula
  built as a string. The refactor splits them into separate steps that plug
  into the same contract (DESIGN.md §8.3).

These are projects, not exercises: split them into smaller steps once steps
2–6 are done. By then two things the refactor depends on will exist: a
contract proven on three classes, and practice refactoring under tests
(step 5).

Run the golden-master check (`Rscript dev/golden-master/compare_adjscores.R`)
after each chunk of the `regr_methods.R` refactor.

**Extra covariates.** The refactor also generalises Arcara (2024) to more
predictors than age, education and sex (the Biundo project uses a third one).
With any other predictor the function warns that the method was validated only
with age, education and sex (DESIGN.md §8.3). Write a test for the warning.

---

## Step 8: simulation engine and performance metrics

- [ ] **Done**

**Why this step.** Aim 3 and the new simulation aim: check any method against
a known truth, with performance measures that say how precise they are.

**Why now.** It needs the DGMs (first half of step 7), and nothing else. It
can start as soon as `dgm_testretest()` exists.

**Write** (DESIGN.md §8.6):

- `sim_design()`, `sim_run()`, `sim_check()`, `sim_nsim()`;
- the `perf_*()` metrics, each returning the estimate and its MCSE, and
  `sim_summarise()` taking metrics as a list of functions;
- `plot_perf()`, `plot_type1()`, `plot_power()`;
- port the Oliva SimulationRC DGMs and methods into this structure. Do not
  copy its layout: methods are applied to the same data, raw results are
  stored, seeds are set and recorded, and the MCSE is fixed (§8.6 lists the
  issues).

**Done when:**

- each `perf_*()` returns known values on hand-made vectors (e.g.
  `perf_coverage()` on 3 CIs out of 4 containing the truth gives .75);
- re-running Oliva's sanity check (normal data, norm n = 1000, no change)
  gives a Type I error within ±2 MCSE of .05 for RCI and CG2006;
- two runs with the same master seed give identical results, also in
  parallel.

---

## Step 9: reliability and agreement

- [ ] **Done**

**Why this step.** ICC and test-retest statistics are needed by every test
developer, and by the RCI (SEdiff).

**Why now.** Independent of steps 3–8; it can be done any time after step 5,
when `sediff_icc()` has its final place.

**Write** (DESIGN.md §8.7): `icc_agreement()` with ICC2 as default;
`retest_reliability()` returning a `cnp_retest` object with `print(verbose =
TRUE)` and `summary()`. Move `psych` to `Imports`. Settle open question 15
(`lmer`) first.

**Done when:** the numbers match the GEMS-Albanian test-retest table and the
Ziccardi `rci_icc.R` results; the verbose print reads well to a clinician (ask
one).

---

## Step 10: contract checker, then scaffolders

- [ ] **Done**

**Why this step.** Developers of new methods (one of the two audiences) need
to know whether their method fits the package, and a quick way to start.

**Why now.** `check_cnp_method()` can be written right after step 4 and used
in every later step. The scaffolders wait until steps 3–6 are done, so the
templates do not change with every contract revision.

**Write** (DESIGN.md §8.8): `check_cnp_method()` + `expect_cnp_contract()`;
then `use_cnp_method()` and `use_cnp_simulation()` with templates in
`inst/templates/`. Settle open question 16 (exported or internal).

**Done when:** `expect_cnp_contract()` passes on the Crawford, RCI and
percentile classes; a method scaffolded with `use_cnp_method("dummy")`,
filled in minimally, passes it and `devtools::check()`; a study scaffolded
with `use_cnp_simulation()` runs end to end.

---

## Step 11: vignettes

- [ ] **Done**

**Why this step.** The package is for two audiences; vignettes are how both
learn it.

**Write** (DESIGN.md §8.9), in this order, each from an existing source where
there is one: getting started; regression norms and ES; single case; reliable
change; reliability (ICC, SEM, MDC); cut-offs and reliability; normative vs
ROC cut-offs; developing a neuropsychological test; developing a new method in
cnp; designing a simulation study.

Write each vignette when the functions it shows exist, not all at the end.
Long simulations use precomputed results so `R CMD check` stays fast.

**Done when:** `devtools::check()` builds all vignettes without notes.

---

## Step 12, later: candidates from other projects

- [ ] **Done**

Material found in `~/Documents/Projects` (details in PROJECT-PLAN-cnp.md):

- **Diagnostic accuracy** (`2026 - Random Matrices/.../roc_utils.R`):
  `roc_cutoff()` (Youden, or specificity ≥ x, with leave-one-out), AUC with
  bootstrap CI, Wilson CIs, PPV/NPV across base rates. Bayesian ROC (Scandola)
  later.
- **Regression-based change** (Ziccardi): decline/stable/improvement,
  diagnostics (Breusch–Pagan, VIF, influence), z-profile plot. Port its
  testthat tests.
- **Norm coverage** (Biundo `count_similar.R`, Mahalanobis distance): how many
  normative participants resemble this patient; partial-effect and diagnostic
  plots for regression norms.
- **`check_norm_data()`**, on the dataguard design (issue table, codebook
  ranges, S3 report).
- **Not started anywhere:** base rates of low scores across a battery
  (simulated from the DGMs); Bayesian single-case tests (`singcar` as test
  oracle).

Turn each into its own step when it becomes a priority.

---

## Small things to do along the way

- [ ] Add a `call` line to `print.cnp_crawfordhowell_sc()`.
- [ ] Add `predict` to the `@importFrom stats` line in `cnp-package.R`. This
      clears an `R CMD check` NOTE.
- [ ] Add `^CLAUDE\.md$` to `.Rbuildignore`. This clears another NOTE.
- [ ] Decide whether to export `classify()` and `cutoff()`. Then remove
      `cnp:::` from the examples.
