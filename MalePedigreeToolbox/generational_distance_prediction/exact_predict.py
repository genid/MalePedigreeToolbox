"""
Exact prediction of the generational distance between two men from their per-marker mutation counts.

Uses the same mutation model as simulate_mutations.py (per copy and per meiosis: 0, +-1 or +-2 steps with
probabilities Prob_0/Prob_1/Prob_2; the absolute difference is recorded and copies of a multi-copy marker are
summed; markers are independent), but computes P(counts | g) exactly instead of simulating and training a classifier.
With a uniform prior over 1..G the posterior is P(g | counts) = prod_m P(count_m | g) / sum over g.
Missing (empty) cells are left out of the product, which is the exact way to marginalise them.
"""

from typing import Dict, List, Tuple
import logging
import math
from pathlib import Path

import numpy as np
import pandas as pd

from MalePedigreeToolbox import utility
from MalePedigreeToolbox import thread_termination
from MalePedigreeToolbox.generational_distance_prediction.classifier_predict import read_input_file, write_predictions

LOG = logging.getLogger("mpt")
OUT_FILE = "exact_predictions.csv"


@thread_termination.ThreadTerminable
def main(name_space):
    LOG.info("Started with exact prediction of generational distance")
    max_generations = int(name_space.generations)
    if max_generations < 1:
        raise utility.MalePedigreeToolboxError("The number of generations has to be at least 1.")
    df = read_input_file(name_space.input)
    rates = read_rates(Path(name_space.rates))
    probabilities, markers_used = predict(df, rates, max_generations)
    write_predictions(probabilities, df.index, Path(name_space.outdir), OUT_FILE, name_space.plots,
                      extra_columns={"markers used": markers_used})
    LOG.info("Finished with exact prediction")


def read_rates(path: Path) -> Dict[str, List[Tuple[float, float, float]]]:
    """Read a mutation rate file (same format as for simulate) into {marker: [(p0, p1, p2) per copy]}."""
    if path.suffix in (".xlsx", ".xls"):
        df = pd.read_excel(path)
    elif path.suffix == ".csv":
        df = pd.read_csv(path)
    else:
        raise utility.MalePedigreeToolboxError("Mutation rate file has to be .xlsx/.xls or .csv")
    missing = {"Marker", "Prob_0", "Prob_1", "Prob_2"} - set(df.columns)
    if missing:
        raise utility.MalePedigreeToolboxError(f"Mutation rate file misses the column(s) {', '.join(sorted(missing))}")
    rates = {}
    for row in df.itertuples():
        probs = (float(row.Prob_0), float(row.Prob_1), float(row.Prob_2))
        if min(probs) < 0 or not math.isclose(sum(probs), 1, abs_tol=1e-6):
            raise utility.MalePedigreeToolboxError(f"Probabilities of marker {row.Marker} must be >= 0 and sum to 1")
        # copies of one marker are named <marker>_a, <marker>_b, ... (same convention as simulate)
        rates.setdefault(str(row.Marker).split("_")[0], []).append(probs)
    return rates


def copy_distribution(p0: float, p1: float, p2: float, generations: int) -> np.ndarray:
    """P(|allele difference| = k), k = 0..2*generations, for one copy after the given number of meioses."""
    step = np.array([p2 / 2, p1 / 2, p0, p1 / 2, p2 / 2])
    signed = np.array([1.0])
    for _ in range(generations):
        signed = np.convolve(signed, step)
    centre = len(signed) // 2
    folded = signed[centre:].copy()
    folded[1:] += signed[:centre][::-1]
    return folded


def marker_likelihoods(copies: List[Tuple[float, float, float]], max_generations: int) -> List[np.ndarray]:
    """For g = 1..max_generations: P(summed count over all copies = k)."""
    tables = []
    for g in range(1, max_generations + 1):
        table = np.array([1.0])
        for probs in copies:
            table = np.convolve(table, copy_distribution(*probs, g))
        tables.append(table)
    return tables


def predict(
    df: pd.DataFrame,
    rates: Dict[str, List[Tuple[float, float, float]]],
    max_generations: int
) -> Tuple[pd.DataFrame, List[int]]:
    unknown = [m for m in df.columns if m not in rates]
    if unknown:
        LOG.warning(f"No mutation rate for marker(s) {', '.join(map(str, unknown))}; they are ignored.")
    markers = [m for m in df.columns if m in rates]
    if not markers:
        raise utility.MalePedigreeToolboxError("None of the markers in the input file have a mutation rate.")
    tables = {m: marker_likelihoods(rates[m], max_generations) for m in markers}

    rows, markers_used = [], []
    for sample, row in df[markers].iterrows():
        log_lik = np.zeros(max_generations)
        used = 0
        for marker, value in row.items():
            if pd.isna(value):
                continue  # missing data: marginalised by leaving the marker out
            count = float(value)
            if count < 0 or not count.is_integer():
                LOG.warning(f"Sample {sample}, marker {marker}: '{value}' is not a whole number >= 0; marker ignored.")
                continue
            count = int(count)
            with np.errstate(divide="ignore"):
                log_lik += np.log([t[count] if count < len(t) else 0.0 for t in tables[marker]])
            used += 1
        if np.isneginf(log_lik).all():
            LOG.warning(f"Sample {sample}: observed mutations are impossible within {max_generations} generations; "
                        f"no prediction made.")
            rows.append(np.full(max_generations, np.nan))
        else:
            posterior = np.exp(log_lik - log_lik.max())
            rows.append(posterior / posterior.sum())
        markers_used.append(used)
    probabilities = pd.DataFrame(rows, columns=range(1, max_generations + 1))
    return probabilities, markers_used
