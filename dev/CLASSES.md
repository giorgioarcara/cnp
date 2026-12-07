---
title: "Classes in cnp — a study note"
date: 2026-12-07
---

> **Status:** design, not yet implemented. Only the `cnp_rci` scaffold exists
> (`R/rci.R`, internal). This note is a companion to `dev/DESIGN.md`, which
> holds the full architecture. The code below is an **illustrative sketch**
> of the planned design, not code that runs today.

## 1. Introduction: classes in R, and why cnp uses them

### What a class is in S3

R has several object systems (S3, S4, R6, S7). Base R's modelling functions
(`lm`, `glm`, `t.test`, …) all use **S3**, the simplest one. In S3 a class
is just two things:

1. **A text label** stored in an object's `class` attribute. Usually the
   object is an ordinary list:
   ```r
   x <- structure(list(a = 1), class = "myclass")
   class(x)
   #> [1] "myclass"
   ```
2. **Functions named `generic.class`**, called *methods*. When you call a
   *generic* such as `print(x)` or `predict(x)`, R reads the label and
   looks for `print.myclass`. This lookup is called *dispatch*.

There is no formal class definition, no declared fields, and no
enforcement. A class "exists" through the convention of its label plus the
methods written for it.

An object can carry **several labels**, from most to least specific:
`c("child", "parent")`. R tries the methods for `child` first and falls back
to `parent`. That is how inheritance works in S3.

### Why cnp uses classes

Every method in cnp, whether regression adjustment, Equivalent Scores,
Crawford tests, RCI or percentiles, follows the same three steps:

| step | what | R form |
|---|---|---|
| **estimate** | learn from the control (normative) sample | constructor, e.g. `crawford_reg()` |
| **apply** | compute a new patient's statistic (z / t / percentile, p) | `predict()` |
| **interpret** | turn it into a verdict (impaired, decline, ES class) | `classify()` |
| (inverse) | the critical raw score for a covariate profile (norm table) | `cutoff()` |

The result of the *estimate* step is a **fitted normative model**: an object
you keep and reuse on new patients and for building tables, exactly like an
`lm` object that you pass to `predict()`. Classes give every such model
the **same verbs** with the **same output shape**, whatever the method
inside.

### Why S3 (and not S4 / S7 / R6)

- **S3**: zero dependencies; same pattern as `lm`/`glm`; works with
  `predict()`, `broom`, etc. **Chosen.**
- **S4**: formal class definitions and validity checks, but a lot of
  ceremony for little gain here.
- **S7**: the modern formal system, but it adds a dependency and is still
  maturing. A later migration remains possible.
- **R6**: mutable objects (they change in place). That is wrong for a fitted
  model, which should never change after it is fitted.

(Details: `DESIGN.md` §7.)

## 2. The class map

```
cnp_normmodel                 (parent: never created directly)
 ├── cnp_crawford             crawford_reg()      single-case inference
 ├── cnp_rci                  rci()               change detection
 ├── cnp_adjscores            adjscores()         adjusted scores + Equivalent Scores
 └── cnp_percentile           percentile_norms()  percentile norms

cnp_dgm                       dgm_*()             data generators (not norm models)
cnp_result                    *_test()            output of the one-call wrappers
```

Three kinds of class:

- **fitted normative models** (`cnp_normmodel` and its children);
- **data generators** (`cnp_dgm`);
- **results** of the one-call wrappers (`cnp_result`).

## 3. `cnp_normmodel`, the parent: how it is handled

Short answer: it is a class **in the S3 sense only**, a shared label plus
a set of methods written for that label. No object will ever be *only* a
`cnp_normmodel`.

### 3.1 It is only a label

```r
fit <- crawford_reg(score ~ age + edu, data = controls)
class(fit)
#> [1] "cnp_crawford"  "cnp_normmodel"
```

There is no `setClass()` and no definition file. Each **subclass
constructor** adds the parent label:

```r
new_crawford <- function(model, n, call) {
  structure(list(model = model, n = n, call = call),
            class = c("cnp_crawford", "cnp_normmodel"))
}
```

**The order matters**: specific first, parent last. R tries methods in that
order.

### 3.2 It works through methods named after it

What makes `cnp_normmodel` *behave* like a class is the set of
`*.cnp_normmodel` functions, which will live in `R/normmodel.R`:

```r
predict.cnp_normmodel <- function(object, newdata, y = NULL, ...) {
  if (is.null(y)) y <- newdata[[response_name(object)]]
  r <- .ref_cdf(object, newdata, y)          # ask the subclass
  data.frame(expected = r$expected, se = r$se,
             stat = r$stat, df = r$df, p = r$p)
}

cutoff.cnp_normmodel <- function(object, newdata, alpha = 0.05, ...) {
  cbind(newdata, cutoff = .ref_quantile(object, newdata, alpha))   # ask the subclass
}
```

The parent methods hold the **shared logic**: the output shape, reading the
patient's score from `newdata`, and building tables. Wherever the maths
differs by method, they **hand over to the subclass**.

### 3.3 The contract: what each subclass must provide

The handover goes through two **internal generics**:

| internal generic | question it answers |
|---|---|
| `.ref_cdf(object, newdata, y)` | how unusual is score `y` for this person? (P(Y ≤ y \| x), plus the statistic, df, expected value, se) |
| `.ref_quantile(object, newdata, p)` | which score `y` has P(Y ≤ y \| x) = p? (used for cut-offs) |

Every subclass must implement both. A default method gives a clear error if
one is missing:

```r
.ref_cdf <- function(object, newdata, y, ...) UseMethod(".ref_cdf")

.ref_cdf.default <- function(object, ...)
  stop("No .ref_cdf() method for class '", class(object)[1], "'", call. = FALSE)

# in R/crawford.R: the only Crawford-specific code
.ref_cdf.cnp_crawford <- function(object, newdata, y, ...) {
  pr <- cg_prediction(object$model, newdata)   # core function (Layer 1)
  t  <- (y - pr$fit) / pr$se
  list(expected = pr$fit, se = pr$se, stat = t, df = pr$df,
       p = stats::pt(t, pr$df))
}
```

This is the **"template method" pattern**: the parent writes the overall
procedure, and the subclasses fill in the steps that differ.

### 3.4 What happens on a call

`predict(fit, newdata = patient)` with `fit` of class
`c("cnp_crawford", "cnp_normmodel")`:

1. R looks for `predict.cnp_crawford`. It doesn't exist.
2. R moves to the next label and finds `predict.cnp_normmodel`, which runs.
3. Inside it, `.ref_cdf(fit, ...)` dispatches again, this time to
   `.ref_cdf.cnp_crawford`.
4. The parent formats the result as the standard data.frame.

You can check this in the console:
`sloop::s3_dispatch(predict(fit, newdata = patient))`. The method R picked
at each step is marked.

### 3.5 Why have a parent label at all

- **Shared code.** `predict`, `classify`, `cutoff` (and helpers for
  `print`/`summary`) are written once. A new method such as `cnp_percentile`
  needs only its constructor plus `.ref_cdf` and `.ref_quantile`.
- **One check for "any normative model".** `inherits(x, "cnp_normmodel")`
  lets functions (wrappers, plotting) accept any fitted model with a single
  test.
- **Overriding stays possible.** When a method really differs, the subclass
  writes its own version, e.g. `classify.cnp_adjscores()` for ES classes.
  R finds it before the parent's.

### 3.6 Where things stand now

In the current `R/rci.R`, `new_rci()` already adds the `"cnp_normmodel"`
label, but **no `*.cnp_normmodel` functions exist yet**. For now it is only
a label. It starts doing work in roadmap step 0, when `R/normmodel.R` is
created (`DESIGN.md` §11).

### 3.7 Compared with formal OOP

In S4 or S7 you would declare `cnp_normmodel` as an **abstract (virtual)
class**: a formal definition that cannot be instantiated and that forces
subclasses to provide certain methods. S3 has neither the declaration nor
the enforcement. In this design they are replaced by:

- the **convention** that every subclass constructor adds the label;
- the **default method** (`.ref_cdf.default`) that errors clearly;
- **tests** checking both, for every subclass.

## 4. The subclasses (fitted normative models)

Each one is created by its own constructor from control data and stores what
it needs to judge new patients:

| class | created by | stores | reference distribution |
|---|---|---|---|
| `cnp_crawford` | `crawford_reg(score ~ age + edu, controls)` | the `lm`, n, df | t with n−k−1 df (Crawford & Garthwaite 2006; `score ~ 1` gives Crawford & Howell 1998) |
| `cnp_rci` | `rci(xt0, xt1, reliability, practice)` | SEdiff, practice effect, n | normal (Pearson/ICC methods) |
| `cnp_adjscores` | `adjscores(model, controls, range)` | the `lm`, control-sample means, range, tolerance limits | Equivalent Scores |
| `cnp_percentile` | `percentile_norms(...)` | empirical quantiles (overall or by group) | empirical |

## 5. The other two classes

### `cnp_dgm`: data generators

Not a normative model. It describes a known "true" population (coefficients,
transformations, reliability, a patient with a known deficit). You draw
synthetic samples from it with `simulate(dgm, n)` (`simulate()` is an
existing generic in `stats`), then check whether the methods recover the
truth: whether false positives stay near α, whether intervals cover. These
objects wrap the existing `sim.norm.data()` and `sample.*()` helpers.

### `cnp_result`: what one-call users get

Returned by `crawford_test()`, `rci_test()` and `es_test()`, which run
estimate → apply → interpret in one call. It is a data.frame with one row per
patient (`expected`, `se`, statistic, `df`, `p`, `verdict`), with the fitted
model attached as attribute `"model"`, so you can still build norm tables
from it: `cutoff(attr(res, "model"), grid)`. Its `print()` shows a readable
report for one patient and a table for many.

## 6. Deliberately *not* classes

- **`reg_select()` returns a plain `lm`.** The selection history (candidate
  AICs, dropped terms) is attached as an attribute. Staying a normal `lm`
  means `summary()`, `crawford_reg()` and `adjscores()` all accept it with
  no extra code.
- **Core formula functions** (`sediff_pearson()`, `cg_prediction()`, …)
  return plain numbers. They are the readable specification of each method,
  not objects.

Rule of thumb: **create a class only when an object needs its own
behaviour** (its own `print`, `predict`, …). Otherwise, return a base type.

## 7. Cheat sheet: exploring S3 in the console

| command | what it tells you |
|---|---|
| `class(x)` | the labels, most specific first |
| `inherits(x, "cnp_normmodel")` | does `x` carry this label anywhere? |
| `unclass(x)` | the bare list underneath (see what is stored) |
| `methods(class = "lm")` | every method available for a class |
| `methods("predict")` | every class that has a `predict` method |
| `getS3method("predict", "lm")` | the source code of one method |
| `stats:::print.summary.lm` | read a non-exported method directly |
| `sloop::s3_dispatch(predict(fit))` | which method R picks, and the fallback chain |
| `sloop::s3_class(x)` | the full class chain, including implicit classes |

A good pattern to study in base R: `summary.lm()` returns an object of class
`summary.lm`, which has its own `print.summary.lm()`. That's the model for
a future `summary.cnp_crawford()`.

## 8. Further reading, and where to look in DESIGN.md

**Reading (free):**

- Wickham, *Advanced R* (2nd ed.), ch. 13 "S3":
  <https://adv-r.hadley.nz/s3.html>. Constructor / validator / helper,
  generics, inheritance, `NextMethod()`.
- *Advanced R* ch. 16 "Trade-offs" (S3 vs S4 vs R6):
  <https://adv-r.hadley.nz/oo-tradeoffs.html>
- *R Language Definition*, §5 "Object-oriented programming":
  <https://cran.r-project.org/doc/manuals/r-release/R-lang.html#Object_002doriented-programming>
- tidymodels, *Conventions for R Modeling Packages*:
  <https://tidymodels.github.io/model-implementation-principles/>
- roxygen2, "Managing imports and exports" (registering S3 methods):
  <https://roxygen2.r-lib.org/articles/namespace.html>

**In `dev/DESIGN.md`:**

- §2: the core idea (conditional reference distribution) and the verbs;
- §3: the four layers, the contract, and the one-call wrappers;
- §4: S3 mechanics (constructor / validator / helper, registering methods);
- §8: each method family (RCI, Crawford, regression + ES, percentiles,
  DGMs).
