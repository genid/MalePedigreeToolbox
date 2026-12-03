from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import pandas as pd

from MalePedigreeToolbox.predict_pedigrees import read_marker_rate_file


class TestMarkerRateFile(TestCase):

    def test_panel_file_gives_same_rates_as_two_column_file(self):
        two_column = Path(__file__).parents[2] / "examples" / "Mutation_rates_for_dendrograms" / \
            "rates_RMplex_v2_forddg.csv"
        expected = read_marker_rate_file(two_column)
        with TemporaryDirectory() as tmp:
            panel = Path(tmp) / "panel.csv"
            pd.DataFrame({"Marker": list(expected), "Copies": 1, "Rate": list(expected.values()),
                          "Two_step_percent": 3}).to_csv(panel, index=False)
            self.assertEqual(read_marker_rate_file(panel), expected)
