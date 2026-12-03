"""Write docs/prediction_test_vectors.json: reference results of the exact generational distance prediction.

Run from the repository root: PYTHONPATH=. python docs/make_prediction_test_vectors.py
Another implementation (e.g. the website) must reproduce these numbers (absolute difference < 1e-9).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from MalePedigreeToolbox.generational_distance_prediction import exact_predict as ep

PANEL = Path("MalePedigreeToolbox/default_panels/RMplex.csv")
rates = ep.read_rates(PANEL)
cases = {
    "no_mutations": {"DYF1000": 0, "DYS1010": 0, "DYS626": 0, "DYF387S1": 0},
    "some_mutations": {"DYF1000": 1, "DYS1010": 0, "DYS626": 2, "DYF387S1": 0, "DYF399S1": 1},
    "missing_markers": {"DYF1000": 1, "DYS1010": None, "DYS626": 2, "DYF387S1": None, "DYF399S1": 1},
    "unknown_marker_ignored": {"DYF1000": 1, "DYS626": 2, "NOT_IN_PANEL": 5},
}
max_generations = 50
df = pd.DataFrame.from_dict(cases, orient="index").astype(float)
probabilities, used = ep.predict(df, rates, max_generations)
r99, r95, r85 = ep.calculate_likelihood_intervals(probabilities.copy())
out = {"panel_file": str(PANEL), "max_generations": max_generations,
       "per_copy_rates_used": {m: rates[m] for m in sorted({k for c in cases.values() for k in c if k in rates})},
       "single_copy_one_meiosis_check": {"input": [0.9, 0.08, 0.02, 1],
                                         "copy_distribution": ep.copy_distribution(0.9, 0.08, 0.02, 1).tolist()},
       "cases": []}
for i, (name, counts) in enumerate(cases.items()):
    out["cases"].append({"name": name, "mutation_counts": counts, "markers_used": used[i],
                         "probabilities_g1_to_gmax": probabilities.iloc[i].tolist(),
                         "most_likely": int(np.nanargmax(probabilities.iloc[i].values) + 1),
                         "range_85": r85[i], "range_95": r95[i], "range_99": r99[i]})
Path("docs/prediction_test_vectors.json").write_text(json.dumps(out, indent=1))
print("written", [(c["name"], c["most_likely"], c["range_95"]) for c in out["cases"]])
