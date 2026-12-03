from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import pandas as pd

from MalePedigreeToolbox.gui.prediction_viewer import parse_range, read_predictions


class TestPredictionViewer(TestCase):

    def test_read_predictions(self):
        df = pd.DataFrame({"sample": ["A_B", "C_D"], "1": [0.1, 0.6], "2": [0.7, 0.3], "3": [0.2, 0.1],
                           "85 likelihood interval": ["2-3(90.0)", "1-2(90.0)"], "95 likelihood interval": ["1-3(100)", "1-3(100)"],
                           "99 likelihood interval": ["1-3(100)", "1-3(100)"], "markers used": [9, 8]})
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "exact_predictions.csv"
            df.to_csv(path)  # with the unnamed index column, as written by the prediction command
            table, probabilities = read_predictions(path)
        self.assertEqual(table["highest likelihood"].tolist(), [2, 1])
        self.assertEqual(list(probabilities.columns), [1, 2, 3])
        self.assertEqual(probabilities.loc["C_D", 1], 0.6)
        self.assertNotIn("Unnamed: 0", table.columns)

    def test_parse_range(self):
        self.assertEqual(parse_range("11-20(87.27)"), (11, 20))
        self.assertIsNone(parse_range(""))
