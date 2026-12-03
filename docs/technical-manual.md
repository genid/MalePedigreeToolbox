# Technical manual

How MPT 2.0 counts mutations and calculates the meiotic distance.

## Meiotic distance between men in a pedigree

The pedigree (TGF) is a tree of father–son links. The distance between two men is the number of father–son links on
the path between them: father–son 1, brothers 2, uncle–nephew 3, first cousins 4.

## Mutations between two men (pairwise_mutation)

A single-copy marker counts |a − b| repeat steps. For multi-copy markers, the copies of the two men are paired so
that the total number of steps is as small as possible (an assignment problem). The method also handles:
- a different number of observed copies, through duplicated copies;
- intermediate alleles (e.g. 16.2): copies with a matching decimal part are paired first.

## Minimum mutations in a pedigree (pedigree_mutation)

For each pedigree and marker, MPT finds the genotypes of the untyped men that give the **smallest total number of
mutations** over all father–son links. This uses dynamic programming over the tree (Sankoff's algorithm):
- **Upward pass.** For every man and every candidate genotype, it computes the fewest mutations in his branch.
- **Candidate genotypes for an untyped man:**
  - single-copy markers: every repeat number between the lowest and highest observed value, for each observed
    decimal part. This includes values that no typed man carries;
  - multi-copy markers: every combination of observed copy values. If there are too many combinations, the
    observed genotypes are used and the log says so.
- **Drawn genotype.** Each untyped man is drawn with a genotype from an optimal solution. On a tie he keeps his
  father's genotype, so mutations are placed as high in the tree as possible.
- **Possible genotypes.** A downward pass computes, for every untyped man, all genotypes he can have in **some**
  minimum-mutation solution. These are drawn as split colours.
- **Counting meioses.** Only meioses that lead to a typed man are counted. Untyped men without typed descendants
  carry no information.
- **Mutation rate.** The rate per marker is mutations / meioses, with a Clopper-Pearson 95% interval.

A man whose alleles are all empty for a marker counts as untyped for that marker.

## Meiotic distance from mutations (prediction)

**Mutation model.** For each copy and each meiosis, the repeat number changes by:
- 0, with probability p0;
- ±1, with probability p1 (+ and − equally likely);
- ±2, with probability p2 (+ and − equally likely).

Copies and markers change independently. The observed count of a marker is the sum over its copies of the absolute
difference between the two men.

**Rates per copy.** A panel gives the total rate µ of a marker (all copies together) and the two-step share s
(default 3%). As in MatchY, the rate per copy is µ_copy = 1 − (1 − µ)^(1/c) for c copies. Then:
- p1 = µ_copy·(1 − s);
- p2 = µ_copy·s;
- p0 = 1 − µ_copy.

**Likelihood.** For each k = 1 … G:
1. **One copy.** Convolve the step distribution [p2/2, p1/2, p0, p1/2, p2/2] with itself k times, then fold it to
   absolute differences.
2. **Marker.** Convolve the distributions of its copies. This gives P(count | k).
3. **Profile.** Multiply over the markers.

Markers with an empty count (not typed in one of the men) are left out, which is the exact way to handle missing
data. This is an exact calculation, without simulation.

**Result.** The likelihoods are rescaled to sum to 1 over k = 1 … G. This is the same as a uniform prior over 1 … G.
- **Highest likelihood at** is the k with the largest value.
- **The 85/95/99% likelihood intervals** are the narrowest runs of consecutive k whose values add up to at least
  that share.

Reference results to check other implementations against are in
[`prediction_test_vectors.json`](prediction_test_vectors.json).

### How to read the result

The model gives the likelihood of the observed mutation counts for each meiotic distance k = 1 … G. The values shown
are these likelihoods rescaled to sum to 1. That is the same as assuming beforehand that every distance from 1 to G
is equally likely (a uniform prior), so they are not population-specific probabilities.

How likely two men are to be related at a given distance also depends on the population history (growth, size),
which this tool does not model. For example, for two men with identical profiles the value at 1 meiosis is about the
probability that the profile mutates in one meiosis, whatever the population. In a growing population the true
distance tends to be larger than these values suggest, and typing additional markers will then often move the
estimate upwards.

Report the result as likelihoods under a uniform prior, not as the probability that the men are related at a given
distance.

## Implementation

- Python 3.11+, with pandas, NumPy, SciPy, statsmodels, scikit-learn (clustering), matplotlib, and Graphviz
  (pedigree pictures).
- **Desktop app**: NiceGUI, in its own window through pywebview.
- **Parallel work**: pedigrees are analysed in separate processes (`concurrent.futures`, spawn), and the results are
  combined in a fixed order.
- **Release builds**: PyInstaller, built on GitHub Actions for Windows, macOS and Linux
  ([`.github/workflows/release.yml`](../.github/workflows/release.yml)), with Graphviz from conda-forge included.
