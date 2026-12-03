# Mutation rate files

One row per marker: `Marker`, `Copies`, `Prob_0`, `Prob_1`, `Prob_2`. The `Prob_*` columns are the probabilities per
meiosis of no mutation, a one-step mutation and a two-step mutation of the marker as a whole (all copies together).
`mpt prediction` converts the rate to a per-copy rate with `1 - (1 - rate) ^ (1 / copies)`, as MatchY does.

## Where the numbers come from (converted 2026-12-03)

- **Total mutation rate** (`1 - Prob_0`): MatchY `python/data/mutation_rates.csv` (identical to the MatchY and
  MatchY-ES `matchy-io/assets/mutation_rates.csv`), for every marker that MatchY lists.
- **Markers not in MatchY** (DYS388, DYS426, DYS447, DYS454, DYS455, DYS459, DYS464, DYS607, YCAII; YForGen sets): the
  previous MPT rate times the number of copies, because the previous per-copy files were made by dividing the total by
  the number of copies.
- **Copies** and **share of two-step mutations** (`Prob_2 / (Prob_1 + Prob_2)`): unchanged from the previous MPT files.

The previous files (one row per copy, `<marker>_a`, `<marker>_b`, ...) held the total rate divided by the number of
copies. For all MatchY markers that is within 0.5 % of the MatchY total, except:

| Marker | Copies | Previous total | MatchY total | Status |
|---|---|---|---|---|
| DYF403S1b | 1 | 0.009076 | 0.018151 | confirmed 2026-12-03: single copy with the MatchY rate (previous file used half of it) |
| DYS526b | 1 | 0.012324 | 0.024647 | confirmed 2026-12-03: single copy with the MatchY rate (previous file used half of it) |
