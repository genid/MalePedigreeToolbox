from unittest import TestCase

import numpy as np
import pandas as pd

from MalePedigreeToolbox.generational_distance_prediction import exact_predict


class TestExactPredict(TestCase):

    def test_one_meiosis_by_hand(self):
        # one copy, one meiosis: |diff| = 0, 1, 2 with probability Prob_0, Prob_1, Prob_2
        np.testing.assert_allclose(exact_predict.copy_distribution(0.9, 0.08, 0.02, 1), [0.9, 0.08, 0.02])

    @staticmethod
    def simulate(probs, copies, generations, n, rng):
        """Monte-Carlo of the mutation model: per copy and meiosis 0/+-1/+-2 steps, |difference| summed over copies."""
        steps = rng.choice([0, 1, 2], size=(n, copies, generations), p=probs) * rng.choice([-1, 1], size=(n, copies,
                                                                                                         generations))
        return np.abs(steps.sum(axis=2)).sum(axis=1)

    def test_matches_simulation(self):
        # the exact distribution must agree with a direct simulation of the same model
        rng = np.random.default_rng(1)
        n, generations = 20000, 4
        exact = {"M1": exact_predict.marker_likelihoods([(0.7, 0.25, 0.05)], generations),
                 "M2": exact_predict.marker_likelihoods([(0.8, 0.18, 0.02)] * 2, generations)}
        for g in range(generations):
            observed = {"M1": self.simulate([0.7, 0.25, 0.05], 1, g + 1, n, rng),
                        "M2": self.simulate([0.8, 0.18, 0.02], 2, g + 1, n, rng)}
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
