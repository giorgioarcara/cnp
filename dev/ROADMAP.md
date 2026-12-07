# cnp roadmap: steps 2–7, written as exercises

Written 2026-12-07 on branch `v0.2`. Step 1 (`.ref_quantile()`) is done:
commit `12ce665`.

Each step adds code the package keeps; nothing here is practice only. The
steps are in dependency order, so each one uses the one before. The design
behind them is in [DESIGN.md](DESIGN.md).

## How to work on each step

1. Create a branch.
2. Write the code, roxygen docs and tests yourself.
3. Run `devtools::document()`, then `devtools::test()`.
4. Commit.

Use Claude only to review what you wrote, or to check a formula or a
reference.

Conventions to keep while working (DESIGN.md §5):

- probabilities are called `probs`, never `p`;
- the percentile is always lower tail;
- a model without a test never returns a p-value;
- a quantity that more than one method needs (typically an SE) is computed
  by one Layer-1 helper and, when it doesn't depend on the patient, stored in
  the object by the constructor.

Worked example used in the checks: controls `c(10, 12, 14, 16, 18)`, so
mean 14, SD √10, n 5, SE √12.

---

## Step 2: the `cutoff()` verb

- [ ] **Done**

**Why:** the package's aim 4, threshold and norm tables.

**Write:**

- the `cutoff()` generic;
- `cutoff.cnp_normmodel()` in `normmodel.R`. It gets the breaks the same way
  `classify()` does, then returns the raw score at each interior break,
  using `.ref_quantile(object, newdata, probs = <interior breaks>)`.

Nothing goes in `crawford.R`.

**Done when:**

- `cutoff(fit)` gives `6.615066`;
- `cutoff(fit, higher_is_better = FALSE)` gives `21.38493`;
- `classify(fit, y = cutoff(fit))` gives `"impaired"` (the boundary counts as
  impaired).

**Decide:** `classify()` and `cutoff()` now resolve breaks the same way.
Move that logic (the `if (is.null(breaks)) … else …` block in
`classify.cnp_normmodel()`) into one internal helper, so the two verbs can
never disagree.

---

## Step 3: `crawford_reg(formula, data)` (Crawford & Garthwaite 2006)

- [ ] **Done**

**Why:** the main method of the package (DESIGN.md §8.2). It replaces the old
`CGcut.off.*` scripts, including the `zio` bug.

**Write:**

- class `cnp_crawford`, which stores the `lm`;
- `.ref_cdf` and `.ref_quantile` methods built on
  `predict(lm, newdata, se.fit = TRUE)`. `cg_prediction()` already does this
  in `rci.R`: move it to `crawford.R`.

This is the first class where `newdata` is actually used. It is also the
exception to the SE convention: the SE depends on the patient's predictors,
so it can't be stored in the object. Compute it per case, but in one helper
only (`cg_prediction()`).

**Done when:**

- `crawford_reg(score ~ 1, data)` reproduces `crawfordhowell_sc()` exactly.
  This is your strongest test.
- With one predictor, the SE equals the explicit Eq. 6 formula,
  `s_yx · √(1 + 1/n + (x₀ − x̄)² / ((n − 1) s_x²))`.
- A case from `CGcut.off.bv` (the old, correct script) gives the same
  cut-off.

**Decide (two things):**

- Does `crawfordhowell_sc()` stay as a convenience wrapper around
  `crawford_reg(score ~ 1)`, or go?
- Should `y` default to the response column of `newdata`? DESIGN.md §3,
  Layer 4, point 2 suggests yes.

---

## Step 4: `crawford_test()` and `print.cnp_result()` (the one-call wrapper)

- [ ] **Done**

**Why:** the entry point clinicians and students will use. It is also the
first real use of `p_alternative()`.

**Write:**

- the wrapper, following the sketch in DESIGN.md §3, Layer 4;
- a `print()` method that shows an `htest`-like report for one patient and a
  table for several.

**Done when:**

```r
crawford_test(score ~ 1,
              controls = data.frame(score = c(10, 12, 14, 16, 18)),
              patients = data.frame(score = 8))
```

gives:

- `t = -1.732`, `df = 4`, `percentile = p = 0.0792`, verdict `normal`;
- with `alternative = "two.sided"`, `p = 0.1583`.

**You'll practise:** composing verbs without writing any formula yourself.

---

## Step 5: RCI on the contract (refactoring under tests)

- [ ] **Done**

**Why:** this proves the contract works for a second family of methods, and
removes the duplicated regression code.

**Write:**

- `.ref_cdf.cnp_rci()`;
- `.classify_defaults.cnp_rci()`: two-sided, three labels;
- make `reliability = "regression"` delegate to `crawford_reg(xt1 ~ xt0)`;
- then **delete** `classify.cnp_rci()` and `cg_prediction()`'s copy in
  `rci.R`.

**Done when:** the existing `test-rci.R` passes with as few changes as
possible. Every test you have to change is a behaviour change: write down
why in the commit message.

**You'll practise:** changing internals while the tests stay green, the
skill you'll need for step 7.

---

## Step 6: percentile norms

- [ ] **Done**

**Why:** the real test of whether the contract also fits methods without a
test statistic.

**Write:**

- `R/percentiles.R` with `percentile_norms()`;
- a `.ref_cdf` method that returns only `percentile` (no `stat`, `df` or `p`);
- `.classify_defaults` and `.ref_quantile` methods.

Don't write a `classify` or `cutoff` method: the parent ones should work as
they are.

**Done when:**

- for controls `1:20`, the percentiles at `c(0, 1, 2, 10, 20)` are
  `0, .05, .10, .50, 1`;
- `classify()` and `cutoff()` work with no new methods.

**Decide:** how to handle tied integer scores. Choose between `P(Y ≤ y)` and
the mid-rank version, and record the choice in DESIGN.md.

**Then:** you'll have three classes. Compare their `predict()` methods and
move the shared part into `predict.cnp_normmodel()` (DESIGN.md §3). Before
then, there isn't enough evidence to know which parts are shared.

---

## Step 7, later and larger: DGMs, then the `regr_methods.R` refactor

- [ ] **Done**

These are projects, not exercises: split them into smaller steps once
steps 2–6 are done. By then two things the refactor depends on will exist: a
contract proven on three classes, and practice refactoring under tests
(step 5).

Remember the golden-master check (`Rscript dev/golden-master/compare_adjscores.R`)
after each refactoring chunk of `regr_methods.R`.

---

## Small things to do along the way

- [ ] Add a `call` line to `print.cnp_crawfordhowell_sc()`.
- [ ] Add `predict` to the `@importFrom stats` line in `cnp-package.R`. This
      clears the `R CMD check` NOTE.
- [ ] Add `^CLAUDE\.md$` to `.Rbuildignore`. This clears another NOTE.
- [ ] Decide whether to export `classify()` (and `cutoff()`). Then remove
      `cnp:::` from the examples.
