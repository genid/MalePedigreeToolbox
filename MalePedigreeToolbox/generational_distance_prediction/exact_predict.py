"""
Exact meiotic distance (number of meioses separating two men) from their per-marker mutation counts.

Mutation model (the one the former simulate command used; per copy and per meiosis: 0, +-1 or +-2 steps with
per-copy probabilities derived from the marker rates, see read_rates; the absolute difference is recorded and copies of a multi-copy marker are
summed; markers are independent), P(counts | g) is computed exactly.
The output is the likelihood P(counts | g), rescaled to sum to 1 over g = 1..G (equivalent to a uniform prior over
1..G): relative likelihoods, not population-specific probabilities (the population history is not modelled).
Meiotic distance: father-son 1, brothers 2, uncle-nephew 3, first cousins 4.
Missing (empty) cells are left out of the product, which is the exact way to marginalise them.
"""

from typing import Dict, List, Tuple, Union
import logging
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from MalePedigreeToolbox import utility
from MalePedigreeToolbox import thread_termination

LOG = logging.getLogger("mpt")
OUT_SUFFIX = "_meiotic_distance.csv"  # <run name>_meiotic_distance.csv in the meiotic_distance folder
INTERVAL_COLUMNS = ["85 likelihood interval", "95 likelihood interval", "99 likelihood interval"]
CAVEAT = "Relative likelihoods under a uniform prior over 1–G, not population-specific probabilities."

matplotlib.use('Agg')

# speeds up calculation of prediction ranges a lot, since a lot of the same results are present
PREDICTION_RANGE_CACHE = {}


@thread_termination.ThreadTerminable
def main(name_space):
    LOG.info("Started with the exact meiotic distance calculation")
    max_generations = int(name_space.generations)
    if max_generations < 1:
        raise utility.MalePedigreeToolboxError("The maximum number of meioses has to be at least 1.")
    df = read_input_file(name_space.input)
    rates = read_rates(Path(name_space.rates))
    probabilities, markers_used = predict(df, rates, max_generations)
    write_predictions(probabilities, df.index, utility.module_dir(name_space.outdir, utility.PREDICTION_FOLDER),
                      utility.run_name(name_space) + OUT_SUFFIX,
                      name_space.plots,
                      extra_columns={"markers used": markers_used})
    LOG.info(f"Finished with the meiotic distance calculation. {CAVEAT}")


def read_rates(path: Path) -> Dict[str, List[Tuple[float, float, float]]]:
    """Read a mutation rate file into {marker: [(p0, p1, p2) per copy]}.

    Current layout: one row per marker with columns Marker, Copies (optional, default 1) and Prob_0/Prob_1/Prob_2, the
    probabilities of no, a one-step and a two-step mutation of the whole marker per meiosis. As in MatchY, the
    all-copy rate mu is converted to a per-copy rate 1 - (1 - mu) ** (1 / copies); the two-step share is kept.
    Old layout: one row per copy (<marker>_a, <marker>_b, ...) holding per-copy probabilities; read as is.
    Panel layout: columns Marker, Copies, Rate (total rate of the marker) and optionally Two_step_percent (share of
    mutations that are two-step, default DEFAULT_TWO_STEP_PERCENT); converted to Prob_0/1/2 first.
    """
    if path.suffix in (".xlsx", ".xls"):
        df = pd.read_excel(path)
    elif path.suffix == ".csv":
        df = pd.read_csv(path)
    else:
        raise utility.MalePedigreeToolboxError("Mutation rate file has to be .xlsx/.xls or .csv")
    if "Rate" in df.columns and "Prob_0" not in df.columns:
        df = panel_to_probabilities(df)
    missing = {"Marker", "Prob_0", "Prob_1", "Prob_2"} - set(df.columns)
    if missing:
        raise utility.MalePedigreeToolboxError(f"Mutation rate file misses the column(s) {', '.join(sorted(missing))}")
    old_layout = df.Marker.astype(str).str.contains("_").any()
    if old_layout and "Copies" in df.columns:
        raise utility.MalePedigreeToolboxError("Mutation rate file mixes a Copies column with per-copy rows "
                                               "(<marker>_a, ...). Use one row per marker with a Copies column.")
    if old_layout:
        LOG.warning("Mutation rate file has one row per copy (<marker>_a, ...). This layout is outdated: give one row "
                    "per marker with its all-copy rates and a Copies column. Rows are used as per-copy rates.")
    rates = {}
    for row in df.itertuples():
        probs = (float(row.Prob_0), float(row.Prob_1), float(row.Prob_2))
        if min(probs) < 0 or not math.isclose(sum(probs), 1, abs_tol=1e-6):
            raise utility.MalePedigreeToolboxError(f"Probabilities of marker {row.Marker} must be >= 0 and sum to 1")
        if old_layout:
            rates.setdefault(str(row.Marker).split("_")[0], []).append(probs)
            continue
        copies = 1 if "Copies" not in df.columns or pd.isna(row.Copies) else row.Copies
        if float(copies) < 1 or not float(copies).is_integer():
            raise utility.MalePedigreeToolboxError(f"Copies of marker {row.Marker} must be a whole number >= 1")
        if str(row.Marker) in rates:
            raise utility.MalePedigreeToolboxError(f"Marker {row.Marker} is listed more than once")
        rates[str(row.Marker)] = [per_copy_probabilities(*probs, int(copies))] * int(copies)
    return rates


DEFAULT_TWO_STEP_PERCENT = 3.0  # as in MatchY


def panel_to_probabilities(df: pd.DataFrame) -> pd.DataFrame:
    """Panel layout (Marker, Copies, Rate, Two_step_percent) -> Prob_0/1/2 of the whole marker."""
    percent = df["Two_step_percent"] if "Two_step_percent" in df.columns else pd.Series(np.nan, index=df.index)
    share = percent.fillna(DEFAULT_TWO_STEP_PERCENT).astype(float) / 100
    rate = df["Rate"].astype(float)
    if ((rate < 0) | (rate > 1)).any() or ((share < 0) | (share > 1)).any():
        raise utility.MalePedigreeToolboxError("Panel rates must be between 0 and 1 and two-step percentages between "
                                               "0 and 100")
    return df.assign(Prob_0=1 - rate, Prob_1=rate * (1 - share), Prob_2=rate * share)


def per_copy_probabilities(p0: float, p1: float, p2: float, copies: int) -> Tuple[float, float, float]:
    """Per-copy (p0, p1, p2) from all-copy probabilities, as in MatchY: mu_copy = 1 - (1 - mu_all) ** (1 / copies)."""
    mu_all = p1 + p2
    if mu_all == 0:
        return 1.0, 0.0, 0.0
    mu_copy = 1 - (1 - mu_all) ** (1 / copies)
    two_step_share = p2 / mu_all
    return 1 - mu_copy, mu_copy * (1 - two_step_share), mu_copy * two_step_share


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


@thread_termination.ThreadTerminable
def read_input_file(input_file: Path) -> pd.DataFrame:
    ext = os.path.splitext(input_file)[1]
    if "csv" in ext:
        return pd.read_csv(input_file, index_col=0)
    elif "tsv" in ext:
        return pd.read_csv(input_file, index_col=0, sep="\t")
    else:
        raise utility.MalePedigreeToolboxError("Either supply a .csv or .tsv file.")


def write_predictions(
    pred_df: pd.DataFrame,
    samples,
    output_dir: Path,
    file_name: str,
    user_wants_plots: bool,
    extra_columns: Union[dict, None] = None
):
    """Write a table of relative likelihoods per meiotic distance (columns 1..G) with likelihood intervals and optional
    plots."""
    if user_wants_plots:
        LOG.info("Started with generating plots")
        create_plots(output_dir / file_name.replace(".csv", "_plots.pdf"), pred_df, list(samples))

    LOG.info("Estimating likelihood intervals")
    _99_age_ranges, _95_age_ranges, _85_age_ranges = calculate_likelihood_intervals(pred_df)

    pred_df[INTERVAL_COLUMNS[0]] = _85_age_ranges
    pred_df[INTERVAL_COLUMNS[1]] = _95_age_ranges
    pred_df[INTERVAL_COLUMNS[2]] = _99_age_ranges
    for name, values in (extra_columns or {}).items():
        pred_df[name] = values
    pred_df.insert(loc=0, column="sample", value=list(samples))

    LOG.info("Started writing the result table.")
    pred_df.to_csv((output_dir / file_name))


@thread_termination.ThreadTerminable
def calculate_likelihood_intervals(pred_df):
    """85/95/99% likelihood intervals per row, as strings 'first-last(percentage)'."""
    _99_age_ranges = []
    _95_age_ranges = []
    _85_age_ranges = []
    prev_total = 0

    for index, (_, prediction) in enumerate(pred_df.iterrows()):
        _85_indexes, _85_total, _95_indexes, _95_total, _99_indexes, _99_total = \
            get_ranges(prediction, len(pred_df.columns))
        _99_age_ranges.append(f"{_99_indexes[0] + 1}-{_99_indexes[1]}({_99_total})")
        _95_age_ranges.append(f"{_95_indexes[0] + 1}-{_95_indexes[1]}({_95_total})")
        _85_age_ranges.append(f"{_85_indexes[0] + 1}-{_85_indexes[1]}({_85_total})")

        # update user periodicall
        total, remainder = divmod(index / len(pred_df.index), 0.05)
        if total != prev_total:
            LOG.info(f"Calculation progress: {round(5 * total)}%...")
            prev_total = total
    return _99_age_ranges, _95_age_ranges, _85_age_ranges


caclulate_probability_ranges = calculate_likelihood_intervals  # old name, imported by the website


@thread_termination.ThreadTerminable
def create_plots(plot_file: Path, pred_df: pd.DataFrame, samples: List[str]):
    x_values = list(range(1, len(pred_df.columns) + 1))

    prev_total = 0
    with PdfPages(plot_file) as pdf:
        for index, (_, prediction) in enumerate(pred_df.iterrows()):

            _85_indexes, _85_total, _95_indexes, _95_total, _99_indexes, _99_total = \
                get_ranges(prediction, x_values[-1])
            fig = plt.figure(num=1, clear=True)
            plt.plot(x_values, prediction)

            try:
                pedigree, name1, name2 = samples[index].split("_")
            except ValueError:
                # in case the name is in a different format
                pedigree = samples[index]
                name1 = "name1"
                name2 = "name2"

            # (start, end): 0-based start and exclusive end, so the generations are start+1 .. end as in the table
            for (start, end), total in ((_99_indexes, _99_total), (_95_indexes, _95_total), (_85_indexes, _85_total)):
                plt.fill([start + 1, *range(start + 1, end + 1), end], [0, *prediction[start:end], 0],
                         label=f"{total}% likelihood interval ({start + 1}-{end})")

            plt.title(f"Relative likelihood of meiotic distance between {name1} and {name2}\nfor pedigree {pedigree}")
            plt.xlabel("Number of meioses separating the two men")
            plt.ylabel(f"Relative likelihood (uniform prior over 1–{len(x_values)})")
            plt.legend()
            plt.tight_layout()
            pdf.savefig()

            # update user periodically
            total, remainder = divmod(index / len(pred_df.index), 0.01)
            if total != prev_total:
                LOG.info(f"Plotting progress: {round(1 * total)}%...")
                prev_total = total


@thread_termination.ThreadTerminable
def get_ranges(predictions, max_x):
    (_85_indexes, _85_total), (_95_indexes, _95_total), (_99_indexes, _99_total) = \
        get_accumulated_prob_ranges(predictions, [0.99, 0.95, 0.85])
    _85_indexes = (_85_indexes[0], min(_85_indexes[1], max_x))
    _95_indexes = (_95_indexes[0], min(_95_indexes[1], max_x))
    _99_indexes = (_99_indexes[0], min(_99_indexes[1], max_x))
    return _85_indexes, _85_total, _95_indexes, _95_total, _99_indexes, _99_total


@thread_termination.ThreadTerminable
def get_accumulated_prob_ranges(predictions, tresholds):
    key = tuple(predictions)
    if key in PREDICTION_RANGE_CACHE:
        return PREDICTION_RANGE_CACHE[key]
    final_data = []
    for n in range(1, len(predictions) + 1, 1):
        dict_ = {}
        for i in range(0, len(predictions), 1):
            dict_[(i, n+i)] = sum(predictions[i:i + n])
        max_key = max(dict_, key=dict_.get)  # get key with max value
        for index in range(len(tresholds) - 1, -1, -1):
            treshold = tresholds[index]
            if dict_[max_key] >= treshold:
                final_data.append((max_key, round(dict_[max_key] * 100, 2)))
                del tresholds[index]
                if len(tresholds) == 0:
                    PREDICTION_RANGE_CACHE[key] = final_data
                    return final_data
    PREDICTION_RANGE_CACHE[key] = final_data
    return final_data
