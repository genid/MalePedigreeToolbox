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


class TestReadRates(TestCase):

    def read(self, df):
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "rates.csv"
            df.to_csv(path, index=False)
            return exact_predict.read_rates(path)

    def test_multi_copy_conversion_matches_matchy(self):
        # MatchY: DYF1000 all-copy rate 0.0359 with 4 copies -> per-copy 1 - (1 - 0.0359) ** 0.25 = 0.009098
        rates = self.read(pd.DataFrame({"Marker": ["DYF1000", "DYS19"], "Copies": [4, 1],
                                        "Prob_0": [1 - 0.0359, 0.99], "Prob_1": [0.0359 * 0.94, 0.0097],
                                        "Prob_2": [0.0359 * 0.06, 0.0003]}))
        self.assertEqual(len(rates["DYF1000"]), 4)
        p0, p1, p2 = rates["DYF1000"][0]
        self.assertAlmostEqual(1 - p0, 0.0090984, places=6)
        self.assertAlmostEqual(p2 / (p1 + p2), 0.06)  # two-step share kept
        np.testing.assert_allclose(rates["DYS19"], [(0.99, 0.0097, 0.0003)])  # single copy unchanged

    def test_panel_layout_matches_probability_layout(self):
        # a panel (total rate + two-step percent) of the shipped RMplex kit gives the same per-copy rates
        from pathlib import Path
        kit = Path(__file__).parents[2] / "examples" / "Mutation_rates_for_simulations" / "rates_RMplex_2stepmodel.xlsx"
        probs = pd.read_excel(kit)
        rate = 1 - probs.Prob_0
        panel = pd.DataFrame({"Marker": probs.Marker, "Copies": probs.Copies, "Rate": rate,
                              "Two_step_percent": probs.Prob_2 / rate * 100})
        expected, got = exact_predict.read_rates(kit), self.read(panel)
        self.assertEqual(expected.keys(), got.keys())
        for marker in expected:
            np.testing.assert_allclose(got[marker], expected[marker], rtol=1e-6)

    def test_panel_default_two_step_percent(self):
        rates = self.read(pd.DataFrame({"Marker": ["M1", "M2"], "Copies": [1, 1], "Rate": [0.01, 0.01],
                                        "Two_step_percent": [np.nan, 10]}))
        np.testing.assert_allclose(rates["M1"], [(0.99, 0.0097, 0.0003)])
        np.testing.assert_allclose(rates["M2"], [(0.99, 0.009, 0.001)])

    def test_old_per_copy_layout_is_used_as_is(self):
        rates = self.read(pd.DataFrame({"Marker": ["M_a", "M_b"], "Prob_0": [0.99, 0.99], "Prob_1": [0.01, 0.01],
                                        "Prob_2": [0.0, 0.0]}))
        np.testing.assert_allclose(rates["M"], [(0.99, 0.01, 0.0)] * 2)
