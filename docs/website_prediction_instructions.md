# Instructions: replace the ML prediction on ystr.erasmusmc.nl by the exact meiotic distance

Status: written 2026-12-03 for the Claude instance that maintains the website. These instructions are based on
Male Pedigree Toolbox (MPT) v2.0.0 (GitHub `genid/MalePedigreeToolbox`, master). The goal is that the website and
MPT give **identical** predictions for the same input.

## 1. Background

The website still predicts the distance between two men with the old method: a simulation plus
machine-learning models (`.joblib` files loaded with joblib/pickle). MPT 2.0 removed that method completely. It now
calculates the distribution **exactly**:
- it is faster and needs no model files;
- it handles missing markers;
- any maximum number of generations works;
- loading pickled models was also flagged in a security audit.

## 2. What to do on the website

1. **Look at the website code first.** Find:
   - where the prediction is computed (look for `joblib`, `pickle`, `.joblib`, `predict_proba`, `classifier`, `sklearn`);
   - which inputs it takes (two haplotypes or mutation counts per marker; which kit);
   - what it shows (probability table, ranges, plots).
2. **Recommended: use MPT itself as a library**, so both run the same code. Install a pinned commit:
   `pip install "git+https://github.com/genid/MalePedigreeToolbox@<commit>"` (Python >= 3.11). Then call:
   ```python
   from MalePedigreeToolbox.generational_distance_prediction import exact_predict as ep
   rates = ep.read_rates(Path("RMplex.csv"))          # a panel file, see section 3
   probabilities, markers_used = ep.predict(df, rates, max_generations)   # df: rows = pairs, columns = markers
   r99, r95, r85 = ep.calculate_likelihood_intervals(probabilities.copy())  # strings like "8-20(95.89)"
   # (the old name caclulate_probability_ranges still works)
   ```
   `df` holds the number of mutations per marker (a whole number >= 0). An **empty cell (NaN)** means the marker
   is missing for that pair. If the website starts from two haplotypes, compute the counts with MPT's
   `MalePedigreeToolbox.mutation_diff` (that is what `mpt pairwise_mutation -pf` does). Do not write your own
   allele comparison: MPT pairs the copies of multi-copy markers optimally and handles duplications and
   intermediate (decimal) alleles in a specific way.
3. If importing MPT is impossible, reimplement exactly section 4 and check against section 5.
4. **Remove** the ML code, the `.joblib` model files and the joblib dependency. Do not keep a fallback to the
   old models.
5. **Show the same outputs, with the same words,** as MPT:
   - the **relative likelihood** of each **meiotic distance** k = 1..G (number of meioses separating the two men:
     father–son 1, brothers 2, uncle–nephew 3, first cousins 4);
   - **highest likelihood at** k meioses;
   - the **85/95/99% likelihood intervals** (MPT columns `85 likelihood interval`, `95 likelihood interval`,
     `99 likelihood interval`);
   - the number of markers used;
   - the sentence "Relative likelihoods under a uniform prior over 1–G, not population-specific probabilities."
   Let the user choose the **maximum number of meioses** G (MPT default: 50). Say that missing markers are left
   out.
6. Keep the kits (panels) the same as MPT: copy the CSV files from `MalePedigreeToolbox/default_panels/` (see
   section 3). When MPT's panels change, the website must change with them.

## 3. Mutation rates: panel files

One CSV per kit, with columns `Marker,Copies,Rate,Two_step_percent`. The shipped kits are in MPT
`MalePedigreeToolbox/default_panels/`: RMplex, PPY23, YFP, YForGen, PPY23 + RMplex, YFP + RMplex,
YForGen + RMplex.
- `Rate`: total mutation rate of the whole marker (all copies together) per generation (meiosis).
- `Copies`: number of copies of the marker (e.g. DYF387S1 = 2, DYF1000 = 4). Empty means 1.
- `Two_step_percent`: share of mutations that are two-step mutations, in %. **Empty means 3** (as in MatchY).

Conversion, done per marker by `read_rates`:
1. Whole marker: `P0 = 1 − Rate`, `P1 = Rate × (1 − s)`, `P2 = Rate × s`, with `s = Two_step_percent / 100`.
2. Per copy (MatchY formula), with `c` = Copies and `µ = P1 + P2`:
   - `µ_copy = 1 − (1 − µ)^(1/c)`;
   - per copy: `p0 = 1 − µ_copy`, `p1 = µ_copy × (1 − s)`, `p2 = µ_copy × s`.
   The two-step share stays the same. Every copy gets the same `(p0, p1, p2)`.

Errors to reject:
- a rate outside 0–1;
- a percentage outside 0–100;
- copies that are not a whole number of at least 1;
- a duplicated marker.

## 4. The calculation (reimplement only if MPT cannot be imported)

Model: in each meiosis, each copy changes by 0, +1/−1 or +2/−2 repeats with probabilities `p0`, `p1`, `p2`
(+ and − equally likely). Markers and copies are independent. The observed count of a marker is the **sum over
its copies of |difference|**.

For each marker and each g = 1..G:
1. **One copy after g meioses.** Convolve the step distribution `[p2/2, p1/2, p0, p1/2, p2/2]` (steps −2..+2)
   with itself g times. This gives the signed difference −2g..+2g. Fold it to |difference|: P(|d| = 0) = P(0),
   and for k > 0, P(|d| = k) = P(+k) + P(−k).
2. **Marker with c copies.** Convolve the c folded copy distributions. This gives P(count = k | g).

For each pair:
1. Start with log-likelihood 0 for every g.
2. For every marker with a rate and a value:
   - a missing (empty) value: skip the marker;
   - a value that is not a whole number >= 0: skip the marker (MPT logs a warning);
   - otherwise add `log P(count | g)`. Use log 0 = −∞ when the count is larger than possible.

   Markers without a rate are ignored (MPT logs a warning). "markers used" = the number of markers added.
3. Rescale to sum 1 over 1..G (= a uniform prior): value(g) = exp(LL(g) − max LL) normalised to sum 1. If every g is −∞, there
   is no prediction (all NaN).

**Likelihood intervals** (`get_accumulated_prob_ranges`, thresholds 0.85, 0.95, 0.99). Indexes run 0..G−1.
1. For window width n = 1, 2, …, G:
   - for every start i = 0..G−1, sum the probabilities `prob[i : i+n]` (windows near the end are cut off);
   - take the window with the largest sum; on a tie, take the first (lowest i).
2. Each threshold gets the first (narrowest) n whose best window sum is >= the threshold. Check the thresholds
   from low to high within one n.
3. Report each range as `"{i+1}-{min(i+n, G)}({round(sum×100, 2)})"`, e.g. `8-20(95.89)`. Both ends are
   generations and inclusive.

"Highest likelihood at" is the g with the highest value (the first one on a tie).

## 5. Check: reference test vectors

`docs/prediction_test_vectors.json` in the MPT repository was made by `docs/make_prediction_test_vectors.py` from
the real MPT code. It uses the RMplex panel and G = 50, and has 4 cases:
- no mutations;
- some mutations;
- missing markers (empty values);
- a marker that is not in the panel.

It also holds the per-copy rates that were used and a one-meiosis check. The website must reproduce, for every
case:
- every probability, to within 1e-9;
- "markers used";
- the most likely value;
- the three range strings, exactly.

Add this check as an automated test on the website.

## 6. Report back

Tell the MPT maintainer:
- which website files changed;
- which MPT commit is pinned;
- whether all test vectors matched.

If the website shows something MPT does not (or the other way round), list it rather than changing the
calculation.
