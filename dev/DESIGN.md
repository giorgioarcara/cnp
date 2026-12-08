# Design note — architecture of `cnp`

Status: **draft for discussion**, partly implemented. Implemented so far: the
parent class and verbs in `R/normmodel.R` (`classify()`, `cutoff()`, breaks
resolution), the Crawford–Howell class in `R/crawford.R`, and the RCI scaffold
in `R/rci.R` (`@keywords internal`, not exported). Progress is tracked in
[ROADMAP.md](ROADMAP.md).

Revised 2026-12-08: added simulation studies and performance metrics (§8.6),
reliability and agreement (§8.7), developer tooling (§8.8), vignettes (§8.9);
`psych` moves to Imports (§10).

This note started as the design for the change-detection (RCI) methods and was
then generalized to the whole package. The RCI-specific material is now §8.1.

Revised 2026-12-07: statistic, percentile, p-value and verdict are now separate
quantities (§2), `classify()` cuts the percentile scale, and `predict()` has one
required column, `percentile` (§3, §5). Open questions 1–4 and 8 are updated
accordingly (§12).

Revised again 2026-12-07: `cutoff()` is implemented. Thresholds are always
percentiles, `alpha`/`higher_is_better` and `breaks` can't be given together,
and both verbs resolve breaks through one helper, `.resolve_breaks()`, built
on each class's `.default_breaks()` (renamed from `.classify_defaults()`; §2,
"Thresholds").

Source material being folded in:

- `2026-ICC-RCI/R_functions/change_functions.R`: `RCI`, `mRCI`, `RCI_ICC`,
  `mRCI_ICC`, `CG2006reg`, and the `change_func()` wrapper.
- `2026 - Crawford update/Crawford_and_Garthwaite_2006_R_code/`:
  `CGcut.off.bv`, `CGcut.off.multi`, `CGcut.off.bv_table`,
  `CGcut.off.multi_table` (+ `unchecked_AI_code/CGcut_off_multi_v2.R`).

---

## 1. Goals

Package aims (from `PROJECT-PLAN-cnp.md`):

1. Bring existing functions scattered across projects together into one
   **coherent** package.
2. Use **best practices** (classes, methods) so that new functions fit
   naturally.
3. Provide several **DGMs** (data-generating models) to test methods.
4. Provide functions for **thresholds** (e.g. percentiles, cut-off tables)
   and for **inference** (e.g. Crawford t-tests).
5. Serve **two audiences**: people applying existing methods, and people
   developing new methods or tests (added 2026-12-08). This brings in
   simulation studies with performance metrics (§8.6), reliability and
   agreement (§8.7), developer tooling (§8.8) and vignettes (§8.9).

Design priorities, in order:

1. A **flexible** method layer that others can read, modify, and extend, with
   **transparent** computational code.
2. **Best-practice** R package design (idiomatic S3, `testthat`, roxygen, no
   `eval(parse(text=))`).

## 2. The core idea: every method is a *conditional reference distribution*

Every method in `cnp` does the same thing. From normative (control) data it
estimates, for a person with covariates `x` (age, education, sex, baseline
score…), the distribution their score *should* come from:

| method | location | scale / shape | distribution |
|---|---|---|---|
| Regression adjustment (A2024, C1987) | ŷ(x) | residual SD | normal / empirical |
| Equivalent Scores | adjusted score | tolerance limits | non-parametric (order statistics) |
| Crawford & Howell 1998 (single case vs controls) | mean | s·√(1+1/n) | t, n−1 df |
| Crawford & Garthwaite 2006 (regression) | ŷ(x) | s_yx·√(1 + 1/n + …) (Eq. 6) | t, n−k−1 df |
| RCI / mRCI / RCI-ICC | baseline + practice | SE_diff | normal |
| Percentile norms | — | empirical quantiles (overall / by stratum) | empirical |

Once a model can answer two internal questions, **"what is P(Y ≤ y | x)?"**
(cdf: the patient's estimated **percentile**) and **"which y has
P(Y ≤ y | x) = probs?"** (quantile), the user-facing verbs follow from them.
Every method can answer both. Only some methods can also run a **test** and
give a p-value (see "Four quantities" below).

### The verbs: *estimate* → *apply* → *interpret* (+ *cut-off*, *simulate*)

| verb | R form | question | RCI example | regression-adjustment example |
|------|--------|----------|-------------|-------------------------------|
| **estimate** from normative data | constructor `rci()` / `crawford_reg()` / `adjscores()` | — | SEdiff, reliability, practice effect `k` | transformations, `lm` coefficients, `dep.range` |
| **apply** to a new case (continuous) | `predict()` | where does this score fall? (percentile, + statistic and p where the method has a test) | `Z` (or `t`), its percentile, one-tailed p | adjusted score and its percentile |
| **interpret** as a verdict (categorical) | `classify()` | is it abnormal? (percentile cut at `breaks`) | reliable decline / no change / reliable improvement | Equivalent Score class 0–4 |
| **cut-off** for a covariate profile | `cutoff()` | which raw score is the boundary? (quantile at the same `breaks`) | critical change for a given baseline | norm table by age × education |
| **simulate** synthetic norms | `simulate(dgm)` | — | test–retest data with known reliability | `sim.norm.data()` with known coefficients |

The first two are exactly the `fit()` / `predict()` split. R's idiomatic
expression of it is an **S3 "model object" + a `predict()` method**, the same as
`lm()`, `glm()`, `prcomp()`. Adopt that and keep it consistent across the
package.

This covers aim 4 directly. **Thresholds** (percentiles, cut-off tables) use
the cdf and the quantile, which every method has. **Inference** (Crawford
tests, RCI) adds a p-value on top, only for the methods that have a test. Both
come from the same fitted object.

### Four quantities: statistic, percentile, p-value, verdict

Going from a patient's score to a clinical conclusion involves four different
quantities. They are easy to conflate because for some methods two of them
have the same value.

| quantity | question | exists for | decision it adds |
|---|---|---|---|
| **statistic** (`stat`, `df`) | how far from expected, in SE units? | methods with a sampling model (z, t) | none |
| **percentile** (`percentile`) | what proportion of the reference population scores at or below this patient? | **every method** | none |
| **p-value** (`p`) | could this score come from the control population? | methods with a test only | `alternative` |
| **verdict** | which clinical category? | every method | `breaks` (`alpha`), labels, `higher_is_better` |

Which methods have which:

| method | percentile | p-value |
|---|---|---|
| empirical percentile norms | ecdf | none |
| z-score norms (mean/SD treated as known) | `pnorm(z)` | none (sampling error ignored) |
| Crawford & Howell 1998, C&G 2006 | `pt(t, df)` | t-test |
| RCI family | `pnorm(z)` (or `pt()` for regression) | z-test of no change |
| Equivalent Scores | a band, via tolerance limits | none |

The percentile is a **descriptive estimate** of a population quantity. The
p-value is the **result of a test** and needs a sampling model. They coincide
for the Crawford methods: Crawford & Garthwaite showed that the one-tailed p of
their t-test is also the point estimate of abnormality (the percentage of the
population expected to score lower). That is a property of those methods, not
of the package. Percentile norms and ES have a percentile but no p-value, and
the package must not invent one.

Consequences for the design:

- **The percentile is the scale shared by all methods.** The statistic depends
  on the method (z, t with different df, none for percentiles); the percentile
  is always a proportion between 0 and 1. It is what `.ref_cdf` returns.
- **`predict()` makes no decisions.** It returns `percentile` for every method,
  and `stat`, `df` and `p` only for methods with a test. The `p` column is
  always the **one-tailed lower** p (a fixed convention, like the percentile),
  so it depends on no argument.
- **`alternative` belongs where a p-value is reported**: the `*_test()`
  wrappers (§3, Layer 4) turn the lower p into the requested one ("greater" =
  `1 - p`, "two.sided" = `2 * min(p, 1 - p)`) with the internal helper
  `p_alternative()`. Methods without a test have no `p` to convert.
- **`classify()` cuts the percentile**, not the statistic and not the p-value
  (next subsection).

### Why `classify()` is a separate verb, and what it cuts

`predict()` returns **continuous** values, which is what you need for plotting,
meta-analysis, or a non-standard cut-off, so `predict()` must always hand them
back unmodified.

`classify()` turns the percentile into a **categorical clinical verdict** with
`cut()`:

```r
classify(fit, newdata, breaks = c(0, .05, 1), labels = c("impaired", "normal"))
```

This is the same relationship as `predict(glm, type = "response")` (a
probability) versus thresholding it to a 0/1 label, or as the existing `ES()`
turning a continuous adjusted score into an ES class.

Cutting the percentile rather than comparing the statistic with a critical
value (±1.96, ±*t*(df)) gives the same verdict for z and t methods, but it is
written **once**, on the parent class `cnp_normmodel`, and works unchanged for
methods with no statistic (percentile norms). Each class only supplies default
`breaks` and `labels`, built from `alpha` and `higher_is_better`:

| model | default `breaks` (higher is better) | default labels |
|---|---|---|
| `cnp_crawford` | `c(0, alpha, 1)` | impaired / normal |
| `cnp_rci` | `c(0, alpha/2, 1 - alpha/2, 1)` | reliable decline / no change / reliable improvement |
| `cnp_percentile` | `c(0, .05, 1)` (or e.g. `c(0, .05, .10, 1)`) | impaired / normal (/ borderline) |
| `cnp_adjscores` | ES boundaries, see §8.3 and Q8 | ES 0–4 |

With `higher_is_better = FALSE` (error counts, reaction times, …) a one-sided
default moves to the upper tail (`c(0, 1 - alpha, 1)`, normal / impaired) and a
two-sided default keeps its breaks and swaps the labels.

Keeping `classify()` separate rather than adding a `type =` argument to
`predict()` is a transparency/flexibility choice (priority 1): classification
bundles in decisions that deserve their own explicit arguments —

- `alpha` (or explicit `breaks`) — where the boundaries are; several
  boundaries (e.g. a borderline band) are no harder than one;
- `labels` — the names of the categories;
- `higher_is_better` — does an *increase* mean the patient improved, or got
  *worse*? This picks the tail for one-sided defaults and the order of labels
  for two-sided ones.

`classify()` is **one generic across the whole package**, declared once
(`classify <- function(object, ...) UseMethod("classify")`). It is **optional**:
a user who only wants the continuous values never calls it. The returned factor
carries the percentile as attribute `"percentile"`.

### Why `cutoff()` is its own verb

`cutoff()` is the inverse of `classify()`: instead of "is this score
abnormal?", it asks "below which raw score is a person with these covariates
abnormal?". It takes the **same `breaks`** as `classify()` and returns the raw
score at each break (via `.ref_quantile`), so the two verbs can never disagree. Called on a covariate grid (`expand.grid(age = …, edu = …)`) it
produces a **norm table**, which is what clinicians actually use. It replaces
the per-method `*_table()` loops (e.g. `CGcut.off.multi_table`) with a single
generic.

`cutoff()` takes no `y` (there is no patient) and no `labels` (it returns
scores, not categories). It returns the score at each **interior** break; a
score equal to the cut-off is never abnormal, as in `classify()`.

### Thresholds: `breaks` are percentiles, `alpha` is the shortcut

Decided 2026-12-07; applies to both `classify()` and `cutoff()`.

- **`breaks` are always on the percentile scale** (lower tail), never on the
  p-value scale, and the verbs have no `p` argument. A p-value can't be
  inverted into one score (a two-sided p = .05 corresponds to percentiles
  .025 *and* .975); percentile norms have no p-value at all; and `p` already
  names the p-value column of `predict()`.
- **`alpha` is the bridge**: the proportion of the reference population
  called abnormal. With `higher_is_better`, the class default turns it into
  percentile breaks (Crawford `c(0, alpha, 1)` or `c(0, 1 - alpha, 1)`, RCI
  `c(0, alpha/2, 1 - alpha/2, 1)`). For a one-sided Crawford test, `alpha` is
  both the significance level and the percentile.
- **`alpha`/`higher_is_better` and `breaks` are two ways to say the same
  thing: giving `breaks` together with an explicit `alpha` or
  `higher_is_better` is an error**, not a silent precedence rule. The
  defaults alone are not a conflict (checked with `missing()` in the verb).
- Both verbs resolve breaks through **one internal helper**
  (`.resolve_breaks()`, built on each class's `.default_breaks()`), so a score is
  "impaired" exactly when it is on the abnormal side of `cutoff()`.
- Explicit `breaks` must increase from 0 to 1 with at least one cut point in
  between (`c(0, .05, 1)`); `cutoff()` returns the score at each interior
  break. **A score equal to a cut-off is never abnormal**, in both
  directions: each class's breaks carry `at_boundary`, which says which
  interval a percentile exactly at a break goes in (`"above"` in the lower
  tail, `"below"` in the upper one, i.e. always the normal side).
  `classify()` maps it onto `cut()`'s `right` argument
  (`right = at_boundary == "below"`). Explicit user `breaks` get `"above"`
  by default (values strictly below a break belong to the previous class);
  `classify(..., at_boundary = "below")` sets the other side, e.g. for
  upper-tail categories. `at_boundary` is a user argument only with
  `breaks`; with `alpha`/`higher_is_better` the class sets it. `cutoff()`
  has no `at_boundary`: the cut-off score is the same either way. (Renamed
  2026-12-08 from `right`, which mirrored `cut()` but did not say what it
  decides.)
- *Changed 2026-12-08* (it was: the threshold counts as abnormal). The new
  rule is "p < alpha", "below the 5th percentile", and agrees with the
  clinical labels: AACN (Guilmette et al., 2020: SS < 70 is "exceptionally
  low", 70 is "below average"), Wechsler ("69 and below"), Heaton (impaired is
  T < 40), and the Equivalent Scores (ES 0 is "below the outer tolerance
  limit"). It matters only where ties at the cut-off are possible: integer
  scores, empirical percentile norms (step 6), ES.

## 3. Four layers

```
Layer 4  One-call wrappers     crawford_test(), rci_test(), … = estimate + apply + interpret
Layer 3  DGMs + evaluation     dgm_*() → simulate() → fit methods → compare to truth
Layer 2  S3 objects            cnp_normmodel (parent) ← cnp_crawford, cnp_rci,
                               cnp_adjscores, cnp_percentile, …
                               generics: predict / classify / cutoff / print / summary / plot
Layer 1  Pure core functions   one formula each, plain numbers in → numbers out
```

### Layer 1 — computational core (pure functions)

Small exported functions, each doing **one** calculation: plain numbers/vectors
in, plain values out. No objects, no side effects. These functions *are* the
readable specification of each method (one equation of one paper) and are the
natural unit for `testthat`, tested against **published worked examples**.

```
sediff_pearson(xt0, xt1)          -> numeric(1)
sediff_icc(xt0, xt1)              -> numeric(1)      # psych in Suggests
practice_mean(xt0, xt1)           -> numeric(1)
rci_z(xt0_test, xt1_test, sediff, practice = 0) -> numeric
crawfordhowell_se(sd, n)          -> numeric(1)      # Crawford & Howell 1998
cg_prediction(model, newdata)     -> list(fit, se, df)  # Crawford & Garthwaite 2006
cg_abnormality_ci(...)            -> numeric(2)          # C&G 2006 Study 2 (phase 2)
```

### Layer 2 — object + methods (S3), a thin wrapper

Each subclass implements only a small **internal contract**:

```
.ref_cdf(object, newdata, y)          -> estimated percentile P(Y <= y | x)
                                         (+ stat, df, p for methods with a test)
.ref_quantile(object, newdata, probs) -> y such that P(Y <= y | x) = probs
```

The quantile argument is called `probs`, as in `stats::quantile()`, and never
`p`, so it cannot be confused with a p-value. `.ref_cdf` returns an **estimate**: the percentile of the reference
population, not a test result (see §2, "Four quantities").

Each subclass also supplies its constructor, `print()`, and its default
`breaks` / `labels`, through
`.default_breaks(object, alpha, higher_is_better) -> list(breaks, labels, at_boundary)`.
Both `classify()` and `cutoff()` read them through the parent helper
`.resolve_breaks()`, so a class states its defaults once. The parent class `cnp_normmodel` implements
`predict()`, `classify()` and `cutoff()` **once** on top of the contract, plus
the internal helper `p_alternative(p, alternative)` used by the `*_test()`
wrappers. A subclass overrides a method only when it genuinely has to
(possibly ES, see Q8); a three-way RCI verdict is just different default
breaks, not an override.

```
rci(xt0, xt1, reliability = c("pearson","icc","regression"),
              practice    = c("none","mean"))   -> c("cnp_rci","cnp_normmodel")
crawford_reg(formula, data)                     -> c("cnp_crawford","cnp_normmodel")

predict(object, newdata, y)        -> data.frame: percentile (always)
                                      + expected, se, stat, df, p (where the method has them)
classify(object, newdata, y, alpha = 0.05, higher_is_better = TRUE,
         breaks = NULL, labels = NULL)
                                   -> factor verdict (percentile as attribute)
cutoff(object, newdata, alpha = 0.05, higher_is_better = TRUE,
       breaks = NULL)              -> raw score at each interior break, named "5%", …
                                      (no covariates: numeric vector; with
                                      covariates, planned: newdata + one column
                                      per break)
                                   # breaks: percentile scale; alpha and
                                   # higher_is_better only build default
                                   # breaks; giving both is an error (§2)
print(object) / summary(object) / plot(object)
```

### Layer 3 — DGMs and evaluation

DGMs become objects (class `cnp_dgm`) built by constructors such as
`dgm_linear(coefs, transf, demo = sample.demo.unif)` or
`dgm_testretest(reliability, practice)`, and are drawn from with the existing
generic `stats::simulate(dgm, nsim, seed)`. The returned data.frame carries the
true parameters as an attribute. They wrap the existing `sim.norm.data()` /
`sample.*()` helpers. Uses:

- simulation-based tests: false-positive rate ≈ α under H0, CI coverage;
- method comparison (e.g. A2024 vs C1987 under known truth);
- the teaching companion package (see `PROJECT-PLAN-teaching-tools.md`).

### Layer 4 — one-call wrappers (convenience)

Estimate → apply → interpret is the right internal structure, but for most
users it is **a single question**: "is this patient's score abnormal?". They
should be able to answer it in **one call**. Base R has the same split:
`t.test()` answers a question in one call, while `lm()` + `predict()` gives a
reusable model. `cnp` offers both: the verbs for power users, a thin wrapper
for everyone else.

**The pattern.** One wrapper per method family, named `*_test()`, that does
no computation of its own and only chains the verbs:

```r
crawford_test <- function(formula, controls, patients, alpha = 0.05,
                          higher_is_better = TRUE,
                          alternative = if (higher_is_better) "less" else "greater") {
  fit <- crawford_reg(formula, data = controls)                     # estimate
  res <- predict(fit, newdata = patients)                           # apply
  res$p <- p_alternative(res$p, alternative)                        # test
  res$verdict <- classify(fit, newdata = patients, alpha = alpha,   # interpret
                          higher_is_better = higher_is_better)
  structure(res, model = fit, class = c("cnp_result", class(res)))
}
```

`higher_is_better` sets the direction of the verdict, and by default also the
direction of the test, so the two agree; `alternative` can still be set
explicitly (e.g. `"two.sided"`). A wrapper for a method without a test (e.g.
percentile norms) has no `alternative` and reports no `p`.

A typical user writes:

```r
crawford_test(score ~ age + edu, controls = norms,
              patients = data.frame(age = 72, edu = 8, score = 11))
#>   expected   se      t  df  percentile      p  verdict
#> 1    16.40 2.31  -2.34  37       0.012  0.012  impaired
```

For the Crawford methods `percentile` and the one-tailed `p` are equal (§2);
both are shown because they answer different questions, and the docs should
say so once, with the reference.

The RCI equivalent:
`rci_test(xt0, xt1, baseline = 12, followup = 8, reliability = "pearson")`.

**Design choices that make it work:**

1. **No formulas in the wrapper.** Because it only chains the verbs, the maths
   lives in one place (Layer 1). A bug fix in a core function reaches both
   routes, and the two can never disagree.
2. **The patient's score is read from `patients`.** The formula's left-hand
   side (`score`) names the column, so there is no separate `y` argument to
   get wrong. Several patients means several rows, with no loop.
3. **The result is a table with the fitted model attached.** One row per
   patient (`expected`, `se`, statistic, `df`, `percentile`, `p`, `verdict`;
   columns a method does not have are absent), with the fitted
   object stored as attribute `"model"`, so nothing is lost:
   `cutoff(attr(res, "model"), grid)` builds the norm table from the same fit.
4. **`print()` adapts to the number of patients** (`print.cnp_result`). For
   one patient it prints a readable report, like `t.test()` does. For many it
   prints the table.

**Trade-offs:**

- **Pro:** the simplest possible entry point, which suits clinicians and
  teaching. Help pages can open with the wrapper and point to the verbs.
- **Con:** each call refits the model on the controls. With small normative
  samples that costs nothing. When the same norms are reused (building
  tables, many patients over time), fit once with the constructor and reuse
  the object. The docs should say so.
- **Con:** each method family needs its own wrapper, because constructor
  arguments differ (covariates vs baseline/follow-up). That is a handful of
  short functions, which is acceptable.

The result is three entry levels for three kinds of user:

| level | for | example |
|---|---|---|
| `*_test()` | one-off clinical / teaching use | `crawford_test(score ~ age + edu, norms, pt)` |
| verbs | reuse, norm tables, many patients | `fit <- crawford_reg(...); cutoff(fit, grid)` |
| core functions | checking the formulas, reuse in other code | `cg_prediction(model, newdata)` |

## 4. S3 mechanics (brief, for reference)

- A class is just a `class` attribute on a list:
  `structure(list(...), class = c("cnp_rci", "cnp_normmodel"))`.
- Constructor / validator / helper split (Wickham, *Advanced R* ch. 13):
  - `new_rci()` — internal, fast, just stamps the class. A constructor may
    fill a stored quantity through a helper used as a default argument, e.g.
    `new_crawfordhowell_sc(mean, sd, n, se = crawfordhowell_se(sd, n))`, so a
    directly built object cannot have an SE inconsistent with its `sd` and `n`
    (see §5, "SEs are computed in helpers").
  - `validate_rci()` — optional, checks invariants.
  - `rci()` — user-facing, does `match.arg()`, calls core fns, then `new_rci()`.
- `predict`, `print`, `summary`, `plot`, `simulate` are **existing generics**;
  define `predict.cnp_rci` etc. and mark each with `#' @export` — roxygen writes
  `S3method(predict, cnp_rci)` into `NAMESPACE`.
- `classify()` and `cutoff()` are **new generics owned by this package** —
  declare each once and give subclasses methods. Put shared behaviour on the
  parent class `cnp_normmodel` (reached via inheritance / `NextMethod()`).
- **Do not** use S4 (ceremony, no payoff here) or R6 (mutable reference
  semantics — wrong for an immutable fitted model). Every base-R model object is
  S3; `broom`/`marginaleffects`/`predict` all expect S3. See §7.

## 5. Conventions

- **Formula + data interface everywhere**:
  `crawford_reg(score ~ age + edu + I(edu^2) + sex, data = controls)`.
  New patients are passed as `newdata` (a data.frame), so one patient or many
  is the same call. Factors, `poly()` and `I()` work through `lm`, which
  removes the `controls_data` / `poly_list` / "polynomials last" constraints of
  the old Crawford scripts, as well as `eval(parse())` in `regr_methods.R`.
- **One return shape**: `predict()` always returns a data.frame, one row per
  row of `newdata`, with **one required column, `percentile`** (estimated
  proportion of the reference population at or below the score, 0–1).
  Optional columns, present only where the method has them: `expected`, `se`,
  `stat`, `df`, `p` (one-tailed lower). Plus method-specific extras.
- **Never a fake p-value**: a method without a test returns no `p` column; no
  code derives a p-value from a descriptive percentile.
- **Direction is explicit, with two names for two decisions**:
  `alternative = c("less", "greater", "two.sided")` for p-values (only in
  `*_test()` wrappers, only for methods with a test), and `higher_is_better`
  for verdicts (`classify()`, `cutoff()`). Same meaning across all methods.
  The wrappers default `alternative` from `higher_is_better`.
- **Thresholds are percentiles; `alpha` is the shortcut**: the verbs cut at
  `breaks` on the percentile scale and never take a `p` argument; `alpha` and
  `higher_is_better` only build a class's default breaks, and giving them
  together with `breaks` is an error (§2, "Thresholds").
- **SEs (and similar fitted quantities) are computed in helpers**: when a
  quantity, typically a standard error, is needed by more than one method of a
  class (`.ref_cdf`, `.ref_quantile`, `predict`, …), it gets **one** Layer-1
  helper named after the method (e.g. `crawfordhowell_se(sd, n)`), is computed
  **once** and stored in the fitted object by the constructor, and methods read
  it from the object (`object$se`) instead of re-deriving it. One place to fix,
  one place to test against the paper's formula, and methods that cannot
  disagree.
  - When the SE depends on the patient (Crawford & Garthwaite regression, RCI
    regression), it cannot be stored: it is computed per case, but still by a
    single helper (e.g. `cg_prediction()`).
  - A quantity used by only one method stays inline.
- **Naming**: new code uses `snake_case`. Legacy `dot.case` and `_v1/_v2`
  names stay as thin deprecated wrappers (checked by the golden master), so
  slides, papers and scripts keep working.
- **Dependencies**: base R + `stats`; anything optional goes in `Suggests`
  (see §10).

## 6. File layout (`R/`, by topic as now)

| file | content |
|---|---|
| `normmodel.R` | parent class `cnp_normmodel`, generics `classify()`, `cutoff()`, shared methods |
| `crawford.R` | single-case inference (C&G 2006, Crawford & Howell 1998) |
| `rci.R` | change detection (RCI family) |
| `reg_select.R` | regression model selection: transformation search + term pruning (from `regr_methods.R`) |
| `adjscores.R` | score adjustment + presets for the A2024 / C1987 methods (from `regr_methods.R`) |
| `equivalent_scores.R` | ES, tolerance limits |
| `percentiles.R` | percentile norms |
| `dgm.R` | DGM objects + `simulate()` methods (wrapping `simulation.R`) |
| `sim_engine.R` | `sim_design()`, `sim_run()`, `sim_check()`, `sim_nsim()` (§8.6) |
| `performance.R` | `perf_*()` metrics, `sim_summarise()`, `plot_perf()` (§8.6) |
| `reliability.R` | `icc_agreement()`, `retest_reliability()`, `cnp_retest` methods (§8.7) |
| `devtools.R` | `check_cnp_method()`, `use_cnp_method()`, `use_cnp_simulation()` (§8.8); templates in `inst/templates/` |
| `simulation.R`, `reliability_simulation.R`, `transformations.R`, `utils.R`, `plotting.R` | as now |

## 7. Alternatives considered (pros / cons)

**A. Flat function family (status quo, like the current Crawford scripts)**
- Pros: easy to read; no OOP knowledge needed; quickest way to add one more
  function.
- Cons: every method has its own interface and return shape; duplication
  (`bv` vs `multi`, `*_table` loops, five `adjscores_*` variants); a fitted
  norm cannot be applied to a new patient; cut-off tables need a separate
  wrapper per method. This is aim 1's problem, not its solution.

**B. S3 "conditional reference distribution" models — CHOSEN**
- Pros: idiomatic (`lm`/`glm` pattern, works with `predict`/`broom`); zero
  extra dependencies; `predict`/`classify`/`cutoff` written once for every
  method; cheap to add methods (core function + constructor + two small
  methods); Layer 1 stays transparent and testable against papers.
- Cons: more design work up front. Defining the parent contract carefully is
  the main risk. Using the percentile (not the statistic or the p-value) as the
  shared scale makes percentile norms fit naturally; ES may still need an
  override (Q8). S3 enforces no structure, so validators and tests have to.

**C. B with one universal constructor** (`normmodel(method = "crawford", …)`)
- Pros: a single entry point.
- Cons: arguments differ a lot (paired t0/t1 vs covariates) and the docs
  become a maze. Rejected: one constructor per family, shared generics.

**D. Formal OOP (S4 / S7 / R6)**
- S4: formal validity, but lots of ceremony and no payoff here.
- S7: modern, with validated properties, but adds a dependency and is still
  maturing. Its classes stay compatible with S3 dispatch, so a later migration
  remains possible.
- R6: mutable reference semantics, which is wrong for an immutable fitted
  model.

## 8. Method families

### 8.1 Change detection (RCI family)

The five source functions are a 2-D grid:

| method (old name) | `reliability` | `practice` | notes |
|-------------------|---------------|------------|-------|
| `RCI`             | `"pearson"`   | `"none"`   | Jacobson & Truax 1991 |
| `mRCI`            | `"pearson"`   | `"mean"`   | Chelune et al. 1993 |
| `RCI_ICC`         | `"icc"`       | `"none"`   | ICC(2) instead of Pearson r |
| `mRCI_ICC`        | `"icc"`       | `"mean"`   | |
| `CG2006reg`       | `"regression"`| implied by the regression | Crawford & Garthwaite 2006 — expected follow-up **and** SE depend on `xt0_test` |

Four functions → two orthogonal arguments. One genuine special case
(regression).

**Why `reliability = "regression"` cannot be flattened into the same code
path.** For Pearson/ICC, `SEdiff` is a single scalar estimated from the norms
and reused for every patient. For the Crawford–Garthwaite regression method,
both the expected follow-up score and its standard error are functions of the
patient's own baseline `xt0_test`:

```
y_hat  = b0 + b1 * xt0_test
se_pred = s_e * sqrt(1 + 1/n + (xt0_test - mean(xt0))^2 / Sxx)
t_obs  = (xt1_test - y_hat) / se_pred        # df = n - 2, t-distributed
```

This is exactly the k = 1 case of §8.2, so `rci(reliability = "regression")`
should delegate to `crawford_reg(xt1 ~ xt0)` rather than keep its own
`cg_prediction()` branch. `change_func()` can stay as a thin back-compat shim
mapping old names onto `rci()` calls.

### 8.2 Single-case inference (Crawford tests)

- **Core**: C&G 2006 Eq. 6 (SE for a new case) is mathematically identical to
  the OLS prediction SE, `sqrt(se.fit^2 + sigma^2)` from
  `predict(lm, se.fit = TRUE)` (verified numerically). The core function can
  therefore use `lm`, and it is tested against the explicit Eq. 6 formula and
  against `CGcut.off.bv`. With z_i0 = (x_i0 − x̄_i)/s_i:
  `s_{n+1} = s_yx·√(1 + 1/n + z′R⁻¹z/(n−1))`.
- `crawford_reg(formula, data)` → `c("cnp_crawford", "cnp_normmodel")`;
  df = n − k − 1.
- `crawford_reg(score ~ 1, data)` is exactly **Crawford & Howell (1998)**
  (t = (x − x̄)/(s·√(1+1/n)), df = n − 1), so the single-case t-test comes for
  free.
- `predict.cnp_crawford()` returns `expected, se, stat, df, percentile, p`.
  Here `percentile = pt(stat, df)` is the point estimate of abnormality and
  equals the one-tailed lower `p` (§2). First test: controls
  `c(10, 12, 14, 16, 18)`, patient score 8 → `stat = -sqrt(3)`, `df = 4`,
  `percentile = p = pt(-sqrt(3), 4)`.
- `cutoff()` + `expand.grid()` replaces both `*_table` functions.
- **Phase 2**: noncentral-t CI on the abnormality estimate (C&G 2006 Study 2)
  as a separate core function, validated against the paper's worked example
  (p. 268: 2.8 %, CI 0.29–9.18). The point estimate is already the
  `percentile` column; the CI adds columns such as `percentile_lwr` /
  `percentile_upr`.

**Problems found in the current scripts (fix, do not port):**

1. `CGcut.off.multi` (v0.5) computes `zio = (n-1)(x0-mean)/SS`, i.e.
   (x0 − x̄)/s² instead of (x0 − x̄)/s. The SE therefore depends on the scale of
   the predictors. Example (n = 40, two predictors): cut-off 17.42 vs the
   correct 17.23. Cut-off tables built with v0.5 may be off.
   `CGcut.off.bv` is correct.
2. `CGcut.off.multi` with a single predictor crashes (`apply()` on a dropped
   dimension).
3. `unchecked_AI_code/CGcut_off_multi_v2.R`: the abnormality CI returned
   [100 %, 100 %] for a clear deficit. The noncentrality parameter is not
   rescaled (should be Φ(λ·δ), not Φ(λ)).

### 8.3 Regression model selection, score adjustment, Equivalent Scores (refactor)

#### The problem: each `adjscores_*()` bundles separate steps

Each of the five `adjscores_*()` functions in `regr_methods.R` is really a
**pipeline of independent steps**, hard-wired together and copy-pasted five
times:

1. **Model selection**
   - (a) *transformation search*: which transformation of age and education
     (from `identity`, `quadr`, `log10`, `logm100`, `log`, `log10m100`, `inv`,
     `sqrt`, `cube`);
   - (b) *term pruning*: which terms stay in the model.
2. **Fitting** the final `lm`.
3. **Score adjustment**: `adj = y − Σ b_j·(f_j(x_j) − mean f_j(x_j)) − b_sex·(sex − 0.5)`.
4. **Range clipping** of adjusted scores to `dep.range` (floor/ceiling).
5. (Downstream, in `equivalent_scores.R`) **ES classification** of the
   adjusted scores via tolerance limits.

The five variants differ **only** in the choices made at steps 1 and 4:

| variant | 1a transformation search | 1b term pruning | 4 clipping |
|---|---|---|---|
| `A2024_v1` | joint grid over age × edu, min AIC of the full model | none | yes |
| `A2024_v2` | joint grid, min AIC after `step()` on each candidate | `step()` (AIC) | yes |
| `A2024_v3` | as v2 | `step()` + iterative Bonferroni drop (α = .05 / n. terms, Type III F) | yes |
| `C1987_v1` | each predictor separately, max univariate R² | Bonferroni drop **all at once** (α = .05/3) | **no** |
| `C1987_v2` | each predictor separately, max univariate R² | Bonferroni drop **iteratively** (α = .05/3) | **no** |

Steps 1 and 3 are also **optional and independent of each other**:

- **Model selection is optional.** A user who already knows the model (from a
  published norm, from theory, or from their own analysis) should be able to
  give it directly and skip the search.
- **Score adjustment is used only by some methodologies.** The Equivalent
  Scores pipeline (Capitani 1987, Arcara 2024) needs adjusted scores.
  Crawford & Garthwaite (§8.2) does **not**: it compares the observed score
  directly with the regression prediction and its SE. The same selected model
  can therefore feed either route.

#### The refactor: separate steps, then compose them

```
                        ┌──> adjscores(model, data, range)  ──> ES / classify / cutoff     (ES route)
reg_select(...) ──> lm ─┤
   (optional)           └──> crawford_reg(model)            ──> t-test / classify / cutoff (inference route)
user-specified lm ──────┘
```

**Layer 1 — core steps (pure functions, each testable alone):**

```
select_transf(data, dep, predictors, candidates,
              strategy = c("joint_aic", "marginal_r2"))     -> named transformations
prune_terms(model, strategy = c("none", "step_aic",
            "bonferroni_once", "bonferroni_iter"), alpha)   -> lm
adjust_scores(model, data, centers)                         -> numeric (adjusted scores)
clip_range(scores, raw, range)                              -> numeric
```

**Layer 2 — objects:**

- `reg_select(dep ~ age + edu + sex, data, transf = "joint_aic",
  prune = "step_aic")` → a plain `lm` with the formula written as
  `y ~ log10m100(age) + quadr(edu) + sex`, using the shared functions in
  `transformations.R`. The selection path (candidate AICs/R², dropped terms)
  is attached as an attribute for transparency and teaching. Returning a real
  `lm` means it works with everything else: `summary()`, `crawford_reg()`,
  `adjscores()`.
- `adjscores(model, data, range = c(0, 30))` →
  `c("cnp_adjscores", "cnp_normmodel")`. Accepts **any** `lm`, whether
  selected or user-specified. It stores the coefficients and the control-sample
  centers (mean f(x), sex midpoint) so it can be applied to new patients:
  - `predict.cnp_adjscores(object, newdata)` → adjusted scores for new rows
    (currently impossible: you have to re-run on the whole sample);
  - `classify.cnp_adjscores(object, newdata)` → ES class, via the tolerance
    limits. Hypothesis to check at roadmap step 5: the tolerance limits are a
    confidence statement on a percentile (ES 0 = "with 95 % confidence, below
    the 5th percentile"), so ES may be the default `classify()` applied to a
    CI bound of the percentile rather than to its point estimate (e.g.
    `classify(fit, newdata, on = "upper")`). If so, no override is needed
    (Q8);
  - `cutoff.cnp_adjscores(object, newdata)` → raw-score ES boundaries per
    profile (norm table).

**Named methods become presets**, just like the RCI grid (§8.1). A literature
method is a named combination of step choices:

| preset | `transf` | `prune` | `clip` |
|---|---|---|---|
| `"A2024_v1"` | `"joint_aic"` | `"none"` | `TRUE` |
| `"A2024_v2"` | `"joint_aic"` | `"step_aic"` | `TRUE` |
| `"A2024_v3"` | `"joint_aic"` | `"step_aic"` + `"bonferroni_iter"` | `TRUE` |
| `"C1987_v1"` | `"marginal_r2"` | `"bonferroni_once"` | `FALSE` |
| `"C1987_v2"` | `"marginal_r2"` | `"bonferroni_iter"` | `FALSE` |

The one-call wrapper (Layer 4) for this route is
`es_test(dep ~ age + edu + sex, controls, patients, method = "A2024_v2")`,
which runs reg_select → adjscores → classify. The legacy
`adjscores_A2024_v1()` … `adjscores_C1987_v2()` names stay as thin deprecated
wrappers around the presets, returning the old list shape.

**Benefits:**

- Removes five copies of the same code (and their local copies of the
  transformation functions; see CLAUDE.md). A fix to one step reaches every
  method.
- Removes `eval(parse(text = ...))`: formulas are built with `reformulate()`
  or `bquote()`.
- New combinations come for free, e.g. joint-AIC search + one-shot Bonferroni
  pruning, so methods can be compared step by step in DGM simulations (§8.5).
  This is the kind of question the Arcara (2024) paper asks.
- Selection becomes reusable outside ES: `crawford_reg(reg_select(...))`.

**Safeguards:**

- Do it behind `dev/golden-master/compare_adjscores.R`: each preset must
  reproduce its legacy function exactly. The same RNG seed is needed because
  AIC/R² ties are broken with `sample()`.
- The sex-encoding convention (first level → 1, adjustment uses `sex − 0.5`)
  is load-bearing (see CLAUDE.md). `adjust_scores()` must keep it, and
  `reg_select()` must record the encoding it used.

**Extra covariates (decided 2026-12-08).** The refactor generalises the Arcara
(2024) method to more predictors than age, education and sex (the Biundo
project already uses a third covariate: `adjscores_A2024_v3_thirdcenafter`).
The method was validated only with age, education and sex, so when any other
predictor is used the function warns:

> Arcara (2024) was validated only with age, education and sex as predictors;
> results with other predictors (`<names>`) have not been tested.

A testthat test checks that the warning appears with a third covariate and
does not appear with age/education/sex only. The roxygen `@details` states the
same limitation. DGM simulations (§8.6) are the way to test the extension
before the warning is relaxed.

### 8.4 Percentile norms

`percentile_norms(formula or strata, data)` → `cnp_percentile`. The cdf is the
empirical cdf (overall or within strata, or via quantile regression later), and
`cutoff()` gives the 5th percentile (or any other) per profile. This is the
non-parametric counterpart of §8.2 and the main test of whether the
cdf/quantile contract is general enough.

`predict()` returns only `percentile` (plus `expected` = the conditional
median, if useful): there is no statistic and **no p-value**, because no test
is involved. `classify()` with `breaks = c(0, .05, 1)` means "below the 5th
percentile", which is how clinicians use these norms. A one-call wrapper, if
any, reports the percentile and the verdict only. The percentile is still an
estimate, so a beta/binomial CI (`percentile_lwr` / `percentile_upr`) is a
natural later addition, parallel to Crawford's phase 2.

### 8.5 DGMs

See Layer 3 (§3). The first DGMs to write: `dgm_linear()` (wrapping
`sim.norm.data()`), `dgm_testretest()` (for RCI), and `dgm_singlecase()`
(controls + a patient with a known deficit, for Crawford power and
false-positive checks).

Further DGMs to port: the test-retest generators of `2026 - Oliva SimulationRC`
(normal via `MASS::mvrnorm`, skew-normal and t via `sn`, with the t variance
rescaled to 1), and the true + error generator of `2025 - Cutoffs-Reliability`
(σ_E = σ_T·√((1−ρ)/ρ)). `MASS` and `sn` go in `Suggests`.

### 8.6 Simulation studies and performance metrics

Simulations are a central part of the package: to check that a method does
what it claims, to compare methods, to size a normative sample, and to teach.
This section describes how a simulation study is planned, run, summarised,
checked and plotted. It is a layer on top of the DGMs (§8.5).

#### ADEMP: how a simulation study is planned

ADEMP is a checklist for planning and reporting a simulation study, from
Morris, White & Crowther (2019), "Using simulation studies to evaluate
statistical methods", *Statistics in Medicine*. Each letter is one decision,
written down before any code is run:

- **A – Aims**: what question the simulation answers. *Example:* does the RCI
  keep Type I error at .05 when the normative sample is small or the data are
  skewed?
- **D – Data-generating mechanisms**: how the data are simulated, and which
  factors vary across conditions. *Example:* bivariate test-retest scores;
  normative n ∈ {5, …, 500}, r ∈ {.5, .7, .9}, practice effect, distribution.
- **E – Estimands (or targets)**: the true quantity each method tries to
  recover or test. *Example:* whether the patient truly changed (effect = 0
  vs ≠ 0), or the true cut-off score.
- **M – Methods**: the procedures being compared. *Example:* RCI, mRCI,
  RCI-ICC, Crawford–Garthwaite regression.
- **P – Performance measures**: how methods are judged, each reported with its
  Monte Carlo SE. *Example:* Type I error, power, bias, empirical SE, RMSE,
  coverage, sensitivity/specificity.

In cnp, ADEMP appears in three places: `use_cnp_simulation()` writes an
`ADEMP.md` template with these five headings (§8.8); the engine's parts map
onto the letters (DGMs = D, `analyse` = M, `perf_*()` = P); and the "Designing
a simulation study" vignette follows the five steps. For a longer template
(planning, preregistration, reporting) see Siepe et al. (2024, *Psychological
Methods*).

#### Structure (and how it differs from Oliva SimulationRC)

`2026 - Oliva SimulationRC` is the starting point. It works, but cnp uses a
different structure, following ADEMP and the generate → analyse → summarise
split used by SimDesign (Chalmers & Adkins 2020). The engine is written
in-house in base R (decided 2026-12-08); `future` / `future.apply` are
optional, for parallel runs.

1. **Methods are applied to the same data, not crossed in the grid.** Oliva
   puts `method` in the parameter grid, so each method sees different simulated
   data. In cnp each replication generates one dataset and runs every method on
   it. Comparisons between methods are then paired (lower Monte Carlo error),
   and data are generated once instead of once per method.
2. **Generate, analyse, summarise are three separate functions** written by the
   user: `generate(cond)` returns a dataset (usually via a `cnp_dgm`);
   `analyse(data, cond)` returns one row per method. The engine only loops,
   seeds and catches errors.
3. **Raw results are stored; metrics are computed afterwards.** Each
   replication stores a long table: condition id, rep, method, statistic, p,
   decision, estimate, SE, CI. A new metric then needs no re-run. One file is
   saved per condition, so a crashed run resumes where it stopped.
4. **Seeds.** One master seed; a seed per condition derived from it
   (L'Ecuyer-CMRG streams when parallel); each seed is stored with the results;
   `future.seed = TRUE` in parallel runs.
5. **Two kinds of variability, labelled separately.**
   - *Monte Carlo uncertainty*: the MCSE of a performance measure. It shrinks
     as `nsim` grows and says how precise the simulation is.
   - *Between-normative-sample variability*: when each replication draws one
     normative sample and many patients (as in Oliva), the rate within one
     replication is the error rate *of that normative sample*. Its quantiles
     answer a clinical question ("with n = 10 norms, the Type I error of a
     given normative sample ranges from 2% to 15%") and do not shrink with
     `nsim`.
6. **`nsim` is chosen from a target MCSE** (`sim_nsim()`), not hard-coded.
   For a proportion p with one test per replication, nsim = p(1−p)/MCSE²
   (p = .05, MCSE = .005 → 1,900). With many patients per replication, use
   the SD of the per-replication rate from a pilot run: nsim = SD²/MCSE².
7. **Checks are part of the run**: DGM recovery (the simulated correlation and
   mean shift are recovered, as Oliva's tests already do, moved to testthat);
   a sanity condition (large n, normal data) where every valid method gives
   ≈ α; failure and NA rates by condition.
8. **Plots**: rate against normative n, faceted by the other factors, with
   error bars at ±1.96 MCSE and reference lines (α, .80); a nested-loop plot
   (Rücker & Schwarzer 2014) to show many conditions (e.g. Oliva's 8,064) in
   one figure.

Issues in the Oliva code that must not be ported:

- its MCSE is `sqrt(p(1−p)/n_sim)`, but each replication is a proportion over
  `pat_n` patients sharing one normative sample, so the correct MCSE is
  `sd(x)/sqrt(n_sim)`;
- no seed, and `future_lapply()` without `future.seed`;
- no NA handling or failure tracking;
- `get()` inside `aes()` (use `.data[[ ]]`);
- `alpha` hard-coded inside `prop_below()`.

#### Functions

**Engine** (`sim_engine.R`):

- `sim_design(..., .filter = NULL)`: the condition grid (`expand.grid` + a
  filter for impossible combinations), with a condition id.
- `sim_run(design, generate, analyse, nsim, seed, parallel = FALSE,
  save_dir = NULL)`: runs every condition; wraps each replication in
  `tryCatch`, recording errors and warnings; returns raw results in long
  format with the condition columns (class `cnp_simres`).
- `sim_check(results, target_mcse = NULL)`: failure/NA rate by condition,
  replications reached, and whether each MCSE is below the target.
- `sim_nsim(target_mcse, p = NULL, sd = NULL)`: replications needed.

**Metrics** (`performance.R`), Layer 1: pure functions; each returns the
estimate and its MCSE (formulas from Morris et al. 2019, Table 6):

| function | measure | MCSE |
|---|---|---|
| `perf_rejection(x, crit)` | rejection rate: Type I error when the true effect is 0, power otherwise | `sqrt(p(1−p)/nsim)` for one test per rep; `sd/sqrt(nsim)` for a rate per rep |
| `perf_bias(est, true)` | mean(est) − true | empSE/√nsim |
| `perf_empse(est)` | SD of the estimates | empSE/√(2(nsim−1)) |
| `perf_mse(est, true)` | MSE and RMSE | Morris et al. formula |
| `perf_coverage(lo, hi, true)` | share of CIs containing the true value | `sqrt(c(1−c)/nsim)` |
| `perf_relerror_se(se, est)` | mean model SE vs empirical SE | Morris et al. formula |
| `perf_sens_spec(flag, truth)` | sensitivity, specificity, PPV, NPV | binomial |
| `perf_spread(x, probs)` | between-replication variability: quantiles, SD, min/max | — |

- `sim_summarise(results, by, metrics = list(...))`: metrics are a named list
  of functions, so users add their own without touching the package. Presets
  such as `metrics_test()` (rejection + spread) and `metrics_estimate()` (bias,
  empSE, RMSE, coverage).

**Plots**: `plot_perf(summary, x, y, colour, facets, ref)`, with presets
`plot_type1()` (ref .05) and `plot_power()` (ref .80) ported from Oliva's
`figure_functions.R`; `plot_nested_loop()` later. `ggplot2` in `Suggests`, with
a base-graphics fallback.

### 8.7 Reliability and agreement

Two functions; `psych` moves to `Imports` (§10).

**`icc_agreement(ratings, type = "ICC2", conf = .95)`** wraps `psych::ICC()`.
The default is **ICC2**: two-way random effects, absolute agreement, single
rater (Shrout & Fleiss ICC(2,1); McGraw & Wong ICC(A,1)). It is the right
choice when raters are a sample of possible raters and scores are used as
absolute values, which is the usual case in clinical neuropsychology. Making
it the default avoids the common mistake of reporting ICC3 (consistency),
which ignores systematic differences between raters and so looks better. Any
other type needs an explicit argument, and the output always names the type.
The `lmer` setting of `psych::ICC()` is fixed explicitly (open question 15).

**`retest_reliability(xt0, xt1, conf = .95)`** is the high-level test-retest
function. It returns a `cnp_retest` object with:

- ICC2 with CI (sessions play the role of raters), Pearson r and Spearman ρ;
- practice effect: mean difference, paired test, d_z;
- SEM = SD·√(1 − ICC), SEdiff = √(SEM₀² + SEM₁²), MDC90 and MDC95;
- Bland–Altman bias and limits of agreement.

`print(x, verbose = TRUE)` explains each number in plain words and how to use
it, e.g. "ICC2 = .82: 82% of the score variance reflects stable differences
between people", "MDC95 = 4.2: a change smaller than 4.2 points cannot be
told apart from measurement error", or "Pearson r is higher than ICC2: scores
rise on retest (practice effect); r ignores this, ICC2 does not".
`verbose = FALSE` prints the table only; `summary()` returns it as a
data.frame. The text can draw on the book note
`2025-Book-Psychometrics/.../ICC_details.qmd`.

`sediff_icc()` and `sediff_pearson()` (`rci.R`) become internal helpers shared
by `rci()` and `retest_reliability()`, so the SEdiff is computed in one place.

### 8.8 Developer tooling

For people who add a method to cnp, or who run a simulation study with it.

- **`check_cnp_method(obj)`**: checks that a fitted object follows the
  contract: the class chain ends in `cnp_normmodel`; `.ref_cdf()`,
  `.ref_quantile()` and `.default_breaks()` exist and return the right shapes;
  `.ref_quantile()` inverts `.ref_cdf()`; and the round trip
  `classify(fit, y = cutoff(fit))` puts each cut-off on the abnormal side. A
  testthat wrapper `expect_cnp_contract()` makes it a one-line test. **Build
  this first**: it is useful now, and the scaffolders rely on it.
- **`use_cnp_method("name")`**: writes `R/<name>.R` (constructor + contract
  methods + `print()`, with roxygen), `tests/testthat/test-<name>.R`
  (`expect_cnp_contract()` + a placeholder for published reference values) and
  a checklist of what to fill in. Templates live in `inst/templates/`; files
  are written with base `writeLines()` (no `usethis` dependency). **Build it
  after roadmap steps 3–6**, when the contract has been proven on three
  classes; before then the templates would need rewriting after each change.
- **`use_cnp_simulation("name", path)`**: creates a study folder with
  `ADEMP.md` (the five headings, §8.6), `dgm.R`, `methods.R`, `run.R` (master
  seed, `sim_design()`, `sim_run()`), `checks.R` (`sim_check()`, DGM recovery,
  sanity condition) and `plots.R`.

### 8.9 Vignettes

For people applying methods:

1. *Getting started*: one patient, from raw score to verdict.
2. *Regression norms and Equivalent Scores*: from
   `2024 - Improving ES/.../Tutorial/Tutorial.Rmd`.
3. *Single-case comparison* (Crawford–Howell, Crawford–Garthwaite).
4. *Reliable change*: the RCI family, with results from the Oliva/ICC-RCI
   simulations.
5. *Reliability: choosing an ICC, SEM, MDC*: from the book note
   `ICC_details.qmd`.
6. *Cut-offs and reliability*: from the `2025 - Cutoffs-Reliability` README.
7. *Normative vs ROC cut-offs*: from the book note
   `cutoff_normativi_e_roc.qmd`.

For people developing:

8. *Developing a neuropsychological test: best practices*: normative sample
   (size, coverage of age/education), reliability, choosing and reporting
   cut-offs, what to publish so others can use the norms.
9. *Developing a new method in cnp*: the contract, `use_cnp_method()`, tests
   against published values, the golden master.
10. *Designing a simulation study*: ADEMP, DGMs, metrics and MCSE,
    `use_cnp_simulation()`.

Vignettes that run long simulations use precomputed results stored in the
package, so `R CMD check` stays fast.

## 9. Extensibility for third parties

Preferred: `match.arg()` + good docs. Adding a method = one core function + one
`switch` branch (or one constructor + contract methods) + one doc paragraph.
Fully greppable.

Only if out-of-package method registration is genuinely needed later:

```r
.rci_methods <- new.env(parent = emptyenv())
register_rci_method <- function(name, fit_fun) assign(name, fit_fun, .rci_methods)
```

Defer this until someone asks for it — indirection costs transparency.

## 10. Dependencies

- `psych` → **`Imports`** (changed 2026-12-08; was `Suggests`). ICC is now
  core (inter-rater agreement and test-retest, §8.7), so the
  `requireNamespace()` guard in `sediff_icc()` goes.
- `Suggests`: `future` + `future.apply` (parallel simulations), `ggplot2`
  (performance plots, with a base-graphics fallback), `MASS` and `sn` (DGMs,
  §8.5), `knitr` + `rmarkdown` (`VignetteBuilder: knitr`).
- Crawford–Garthwaite: **implement in-house**. Thanks to the `lm` equivalence
  (§8.2) it is a few lines, so vendoring the old scripts or depending on
  `singcar` is unnecessary. `singcar` (Rittmo & McIntosh) may go in
  `Suggests` purely as a **test oracle** where it overlaps (e.g. the
  Crawford–Howell test).

## 11. Roadmap

0. `normmodel.R`: parent class, generics, the `.ref_cdf` / `.ref_quantile`
   contract.
1. Crawford (`crawford.R`) + tests against Eq. 6, `CGcut.off.bv`, published
   examples; `crawford_test()` wrapper + `print.cnp_result()`.
2. RCI on the contract (finish the `rci.R` scaffold; regression → Crawford);
   `rci_test()` wrapper.
3. Percentile norms + `cutoff()` tables.
4. `dgm.R`: DGM objects + `simulate()`; simulation-based tests
   (false-positive rate, coverage).
5. Split `regr_methods.R` into `reg_select()` (selection) + `adjscores()`
   (adjustment) + ES on the contract, behind the golden master; presets for
   the five legacy methods; deprecated wrappers for `adjscores_*_v*`;
   `es_test()` wrapper.
6. Simulation engine and performance metrics (§8.6).
7. Reliability and agreement (§8.7).
8. Contract checker, then scaffolders (§8.8).
9. Vignettes (§8.9).

The detailed order is in ROADMAP.md (steps 8–12).

## 12. Open questions

1. `classify()` output — *provisional answer:* an ordered factor, with the
   percentile as attribute `"percentile"` (§2). Still open: also attach the
   statistic and `p` where they exist?
2. `predict()` return — *provisional answer:* a data.frame with one required
   column `percentile` and optional `expected`, `se`, `stat`, `df`, `p` (§5).
3. Directionality — *provisional answer:* two names for two decisions:
   `alternative` for p-values (wrappers only), `higher_is_better` for verdicts
   (§5). Still open: the ES code's `lower_tail` must be mapped onto these when
   ES moves to the contract.
4. One-sided vs two-sided thresholds — *provisional answer:* no longer a
   global choice; it is each class's default `breaks` (one-sided for Crawford
   and percentiles, two-sided for RCI; §2). Default `alpha = 0.05`.
   Giving both `alpha` and `breaks` is an error (decided 2026-12-07, §2).
5. Keep `change_func(method = "mRCI")` as a thin back-compat shim?
6. Constructor and class names: `crawford_reg()` / `cg2006()` /
   `single_case()`.
7. Name of the inverse verb: `cutoff()` vs `threshold()`.
8. Does ES fit the cdf/quantile contract, or does it override `classify()`
   and `cutoff()`? Narrower now: ES classes are cut points on a percentile-like
   scale, but they come from tolerance limits, not plain quantiles. Test the
   hypothesis in §8.3 (classify on a CI bound of the percentile) before
   deciding.
9. One-call wrappers (§3, Layer 4): `*_test()` naming (`crawford_test`,
   `rci_test`, …)? Should `cnp_result` inherit from `data.frame` (easy to
   export) and also offer an `htest`-like print for a single patient?
10. Regression refactor (§8.3): names (`reg_select()` / `select_regmodel()`;
    `es_test()`).
11. `dep.range` is documented for the C1987 variants but **never applied**
    (only A2024 clips). Is that intended (Capitani's original method), or a
    bug to fix? Decide before the golden-master baseline is moved.
12. Post-selection inference: when `crawford_reg()` gets a model chosen by
    `reg_select()`, its SE ignores the selection uncertainty. Document this,
    or check its size with DGM simulations?
13. Percentile scale and name: 0–1 (like `quantile()`, and directly
    comparable with `alpha`) or 0–100 (what clinicians read)? A 0–1 column
    named `percentile` may surprise; alternatives: `prop_below`, or keep
    0–1 internally and show 0–100 in `print()`.
14. For every current test method the `p` column equals `percentile`. Keep
    both (different meaning, and future tests may differ) or drop `p` from
    `predict()` and compute it only in the wrappers?
15. `psych::ICC(lmer = )`: the Ziccardi code uses the default `TRUE`, the
    ICC-RCI code uses `FALSE`. They agree on complete data and differ with
    missing data (`lmer = TRUE` needs `lme4`). Pick one, set it explicitly in
    `icc_agreement()` and `retest_reliability()`, and document why.
16. Are the scaffolders (`use_cnp_method()`, `use_cnp_simulation()`) exported
    for any user, or internal tools for package maintainers?
17. Store simulation results per condition as `.rds` (base R) or in one
    table at the end? Per-condition files allow resuming; decide the format.

## 13. References

### Simulation studies and reliability

- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
  studies to evaluate statistical methods. *Statistics in Medicine*, 38,
  2074–2102. (ADEMP; performance measures and their MCSE.)
- Siepe, B. S., et al. (2024). Simulation studies for methodological research
  in psychology: A standardized template for planning, preregistration, and
  reporting. *Psychological Methods*.
- Chalmers, R. P., & Adkins, M. C. (2020). Writing effective and reliable
  Monte Carlo simulations with the SimDesign package. *The Quantitative
  Methods for Psychology*, 16, 248–280. (Generate/analyse/summarise.)
- Rücker, G., & Schwarzer, G. (2014). Presenting simulation results in a
  nested loop plot. *BMC Medical Research Methodology*, 14, 129.
- Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: Uses in
  assessing rater reliability. *Psychological Bulletin*, 86, 420–428.
- Koo, T. K., & Li, M. Y. (2016). A guideline of selecting and reporting
  intraclass correlation coefficients for reliability research. *Journal of
  Chiropractic Medicine*, 15, 155–163.

### S3 design

- Wickham, *Advanced R* (2nd ed.), ch. 13 "S3" — https://adv-r.hadley.nz/s3.html
  and ch. 16 "Trade-offs" — https://adv-r.hadley.nz/oo-tradeoffs.html
- *R Language Definition*, §5 "Object-oriented programming" —
  https://cran.r-project.org/doc/manuals/r-release/R-lang.html#Object_002doriented-programming
- tidymodels, *Conventions for R Modeling Packages* —
  https://tidymodels.github.io/model-implementation-principles/
- roxygen2, "Managing imports and exports" (S3 method registration) —
  https://roxygen2.r-lib.org/articles/namespace.html
- Read real code: `methods(class = "lm")`, `getS3method("predict", "lm")`,
  `stats:::print.summary.lm`; trace dispatch with `sloop::s3_dispatch()`.
