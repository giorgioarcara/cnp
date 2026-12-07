# Design note — architecture of `cnp`

Status: **draft for discussion**. Nothing here is implemented in the package yet
except the RCI scaffold in `R/rci.R` (marked `@keywords internal`, not exported).

This note started as the design for the change-detection (RCI) methods and was
then generalized to the whole package. The RCI-specific material is now §8.1.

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
(cdf) and **"which y has P = α?"** (quantile), the user-facing verbs follow
from them.

### The verbs: *estimate* → *apply* → *interpret* (+ *cut-off*, *simulate*)

| verb | R form | question | RCI example | regression-adjustment example |
|------|--------|----------|-------------|-------------------------------|
| **estimate** from normative data | constructor `rci()` / `crawford_reg()` / `adjscores()` | — | SEdiff, reliability, practice effect `k` | transformations, `lm` coefficients, `dep.range` |
| **apply** to a new case (continuous) | `predict()` | how unusual is this score? (cdf) | standardized change score `Z` (or `t`) | adjusted score for a new patient |
| **interpret** as a verdict (categorical) | `classify()` | is it abnormal? (cdf + threshold) | reliable decline / no change / reliable improvement | Equivalent Score class 0–4 |
| **cut-off** for a covariate profile | `cutoff()` | which raw score is the boundary? (quantile) | critical change for a given baseline | norm table by age × education |
| **simulate** synthetic norms | `simulate(dgm)` | — | test–retest data with known reliability | `sim.norm.data()` with known coefficients |

The first two are exactly the `fit()` / `predict()` split. R's idiomatic
expression of it is an **S3 "model object" + a `predict()` method**, the same as
`lm()`, `glm()`, `prcomp()`. Adopt that and keep it consistent across the
package.

This covers aim 4 directly. **Inference** (Crawford tests) uses the cdf and
**thresholds** (percentiles, cut-off tables) use the quantile, both from the
same fitted object.

### Why `classify()` is a separate verb

`predict()` returns the **continuous statistic** — a `Z` for the Pearson/ICC
methods, a `t` for the regression methods. That number is what you need
for plotting, meta-analysis, or applying a non-standard cut-off, so `predict()`
must always hand it back unmodified.

`classify()` takes that number and turns it into a **categorical clinical
verdict** by comparing it to a critical value (±1.96 for α = .05 two-sided;
±*t*(df) for the regression methods). This is the same relationship as
`predict(glm, type = "response")` (a probability) versus thresholding it to a
0/1 label — or as the existing `ES()` turning a continuous adjusted score into an
ES class.

Keeping it separate rather than adding a `type =` argument to `predict()` is a
transparency/flexibility choice (priority 1): classification bundles in extra
decisions that deserve their own explicit arguments —

- `alpha` — significance level;
- one-sided vs two-sided threshold;
- `higher_is_better` — does an *increase* mean the patient improved, or (for
  error counts, reaction times, …) got *worse*? This flips which tail is
  "decline".

`classify()` is **one generic across the whole package**, declared once
(`classify <- function(object, ...) UseMethod("classify")`). It is **optional**:
a user who only wants the statistic never calls it.

### Why `cutoff()` is its own verb

`cutoff()` is the inverse of `classify()`: instead of "is this score
abnormal?", it asks "below which raw score is a person with these covariates
abnormal?". Called on a covariate grid (`expand.grid(age = …, edu = …)`) it
produces a **norm table**, which is what clinicians actually use. It replaces
the per-method `*_table()` loops (e.g. `CGcut.off.multi_table`) with a single
generic.

## 3. Three layers

```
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
cg_prediction(model, newdata)     -> list(fit, se, df)  # Crawford & Garthwaite 2006
cg_abnormality_ci(...)            -> numeric(2)          # C&G 2006 Study 2 (phase 2)
```

### Layer 2 — object + methods (S3), a thin wrapper

Each subclass implements only a small **internal contract**:

```
.ref_cdf(object, newdata, y)          -> P(Y <= y | x)  (+ the statistic and df)
.ref_quantile(object, newdata, p)     -> y such that P(Y <= y | x) = p
```

plus its constructor and `print()`. The parent class `cnp_normmodel`
implements `predict()`, `classify()` and `cutoff()` **once** on top of the
contract. A subclass overrides one of them only when it genuinely has to
(e.g. ES classes, three-way RCI verdicts).

```
rci(xt0, xt1, reliability = c("pearson","icc","regression"),
              practice    = c("none","mean"))   -> c("cnp_rci","cnp_normmodel")
crawford_reg(formula, data)                     -> c("cnp_crawford","cnp_normmodel")

predict(object, newdata, y)        -> data.frame: expected, se, stat, df, p, ...
classify(object, newdata, y, ...)  -> factor verdict (statistic as attribute)
cutoff(object, newdata, alpha)     -> data.frame: newdata + critical score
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

## 4. S3 mechanics (brief, for reference)

- A class is just a `class` attribute on a list:
  `structure(list(...), class = c("cnp_rci", "cnp_normmodel"))`.
- Constructor / validator / helper split (Wickham, *Advanced R* ch. 13):
  - `new_rci()` — internal, fast, just stamps the class.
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
  row of `newdata`, with fixed core columns (`expected`, `se`, `stat`, `df`,
  `p`) plus method-specific extras.
- **Direction is explicit**: `alternative = c("less", "greater", "two.sided")`
  and/or `higher_is_better`, with the same meaning across all methods.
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
| `adjscores.R` | regression adjustment (refactor of `regr_methods.R`) |
| `equivalent_scores.R` | ES, tolerance limits |
| `percentiles.R` | percentile norms |
| `dgm.R` | DGM objects + `simulate()` methods (wrapping `simulation.R`) |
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
  the main risk: non-parametric methods (ES, percentiles) fit the cdf/quantile
  idea less neatly and may need overrides. S3 enforces no structure, so
  validators and tests have to.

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
- `cutoff()` + `expand.grid()` replaces both `*_table` functions.
- **Phase 2**: point estimate of abnormality + noncentral-t CI (C&G 2006
  Study 2) as a separate core function, validated against the paper's worked
  example (p. 268: 2.8 %, CI 0.29–9.18).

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

### 8.3 Regression adjustment + Equivalent Scores (back-port, later)

`adjscores_*()` currently returns a bare list and has **no `predict()`** — you
can fit a norm model but cannot apply it to a fresh patient without re-running on
the whole sample. The same object pattern fixes it:

- `adjscores(df, dep, age, edu, sex, method = "A2024", select = "aic")`
  → `c("cnp_adjscores", "cnp_normmodel")`; the `_v1/_v2/_v3` / `_C1987_v1/v2`
  suffixes become `method` + `select` arguments.
- `predict.cnp_adjscores(object, newdata)` → adjusted scores for new rows.
- `classify.cnp_adjscores(object, newdata)` → ES class, via `es_cutoffs(object)`.
- `cutoff.cnp_adjscores(object, newdata)` → raw-score ES boundaries per profile.

Do this behind `dev/golden-master/compare_adjscores.R`.

### 8.4 Percentile norms

`percentile_norms(formula or strata, data)` → `cnp_percentile`. The cdf is the
empirical cdf (overall or within strata, or via quantile regression later), and
`cutoff()` gives the 5th percentile (or any other) per profile. This is the
non-parametric counterpart of §8.2 and the main test of whether the
cdf/quantile contract is general enough.

### 8.5 DGMs

See Layer 3 (§3). The first DGMs to write: `dgm_linear()` (wrapping
`sim.norm.data()`), `dgm_testretest()` (for RCI), and `dgm_singlecase()`
(controls + a patient with a known deficit, for Crawford power and
false-positive checks).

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

- `psych` → `Suggests`. `sediff_icc()` guards with
  `if (!requireNamespace("psych", quietly = TRUE)) stop(...)`.
- Crawford–Garthwaite: **implement in-house**. Thanks to the `lm` equivalence
  (§8.2) it is a few lines, so vendoring the old scripts or depending on
  `singcar` is unnecessary. `singcar` (Rittmo & McIntosh) may go in
  `Suggests` purely as a **test oracle** where it overlaps (e.g. the
  Crawford–Howell test).

## 11. Roadmap

0. `normmodel.R`: parent class, generics, the `.ref_cdf` / `.ref_quantile`
   contract.
1. Crawford (`crawford.R`) + tests against Eq. 6, `CGcut.off.bv`, published
   examples.
2. RCI on the contract (finish the `rci.R` scaffold; regression → Crawford).
3. Percentile norms + `cutoff()` tables.
4. `dgm.R`: DGM objects + `simulate()`; simulation-based tests
   (false-positive rate, coverage).
5. `adjscores()` + ES refactor behind the golden master (deprecated wrappers
   for `_v1/_v2/_v3`).

## 12. Open questions

1. `classify()` output — factor with ordered levels? include the numeric
   statistic and a p-value as attributes?
2. `predict()` return — current proposal: always a data.frame with fixed core
   columns (§5). Confirm.
3. Directionality: ES code has `lower_tail`; RCI and Crawford need the same
   switch. Settle on one name (`alternative` vs `higher_is_better`) package-wide.
4. One-sided vs two-sided thresholds; default alpha (1.645 vs 1.96).
5. Keep `change_func(method = "mRCI")` as a thin back-compat shim?
6. Constructor and class names: `crawford_reg()` / `cg2006()` /
   `single_case()`.
7. Name of the inverse verb: `cutoff()` vs `threshold()`.
8. Does ES fit the cdf/quantile contract, or does it override `classify()`
   and `cutoff()`?

## 13. References for S3 design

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
