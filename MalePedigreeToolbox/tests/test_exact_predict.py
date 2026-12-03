from unittest import TestCase

import numpy as np
import pandas as pd

from MalePedigreeToolbox.generational_distance_prediction import exact_predict
from MalePedigreeToolbox.generational_distance_prediction.simulate_mutations import simulate_marker_mutation


class TestExactPredict(TestCase):

    def test_one_meiosis_by_hand(self):
        # one copy, one meiosis: |diff| = 0, 1, 2 with probability Prob_0, Prob_1, Prob_2
        np.testing.assert_allclose(exact_predict.copy_distribution(0.9, 0.08, 0.02, 1), [0.9, 0.08, 0.02])

    def test_matches_simulation(self):
        # the exact distribution must agree with the simulation code it replaces
        np.random.seed(1)
        rates = pd.DataFrame({"Marker": ["M1", "M2_a", "M2_b"], "Prob_0": [0.7, 0.8, 0.8],
                              "Prob_1": [0.25, 0.18, 0.18], "Prob_2": [0.05, 0.02, 0.02]})
        n, generations = 20000, 4
        simulated = simulate_marker_mutation(generations, n, rates)
        exact = {"M1": exact_predict.marker_likelihoods([(0.7, 0.25, 0.05)], generations),
                 "M2": exact_predict.marker_likelihoods([(0.8, 0.18, 0.02)] * 2, generations)}
        for g in range(generations):
            observed = {"M1": np.array(simulated[g]["M1"]),
                        "M2": np.array(simulated[g]["M2_a"]) + np.array(simulated[g]["M2_b"])}
            for marker, values in observed.items():
                frequencies = np.bincount(values, minlength=len(exact[marker][g])) / n
                np.testing.assert_allclose(frequencies[:len(exact[marker][g])], exact[marker][g], atol=0.015)

    def test_missing_marker_is_left_out(self):
        rates = {"M1": [(0.9, 0.08, 0.02)], "M2": [(0.9, 0.08, 0.02)]}
        df = pd.DataFrame({"M1": [1, 1], "M2": [np.nan, 0]}, index=["missing", "complete"])
        probabilities, used = exact_predict.predict(df, rates, 10)
        only_m1, _ = exact_predict.predict(df[["M1"]].iloc[:1], {"M1": rates["M1"]}, 10)
        self.assertEqual(used, [1, 2])
        np.testing.assert_allclose(probabilities.iloc[0], only_m1.iloc[0])
        np.testing.assert_allclose(probabilities.sum(axis=1), 1)
