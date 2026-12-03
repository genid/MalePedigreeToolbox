from unittest import TestCase

import pandas as pd

from MalePedigreeToolbox.gui import panels


class TestPastePanel(TestCase):

    def test_dutch_excel_without_header(self):
        # Excel copies tab separated; Dutch Excel uses decimal commas; Copies and two-step % optional
        rows = panels.parse_pasted("DYS19\t0,0029\nDYF387S1\t0,0102\t2\t6\n")
        panel, problems = panels.clean_panel(rows)
        self.assertEqual(problems, [])
        self.assertEqual(panel.Marker.tolist(), ["DYS19", "DYF387S1"])
        self.assertEqual(panel.Rate.tolist(), [0.0029, 0.0102])
        self.assertEqual(panel.Copies.tolist(), [1, 2])
        self.assertTrue(pd.isna(panel.Two_step_percent[0]))
        self.assertEqual(panel.Two_step_percent[1], 6)

    def test_header_in_any_order(self):
        rows = panels.parse_pasted("Copies\tMarker\tMutation rate\n2\tDYF387S1\t0.0102\n")
        panel, problems = panels.clean_panel(rows)
        self.assertEqual(problems, [])
        self.assertEqual((panel.Marker[0], panel.Copies[0], panel.Rate[0]), ("DYF387S1", 2, 0.0102))

    def test_invalid_values_are_reported(self):
        rows = panels.parse_pasted("A\t1.5\nB\tx\nC\t0.01\t1.5\nC\t0.01\n")
        _, problems = panels.clean_panel(rows)
        text = " ".join(problems)
        for expected in ["Rate is not a number for: B", "between 0 and 1 for: A", "whole number", "more than once: C"]:
            self.assertIn(expected, text)

    def test_default_panels_are_valid(self):
        for file in panels.DEFAULT_PANELS.glob("*.csv"):
            self.assertEqual(panels.clean_panel(pd.read_csv(file))[1], [], file.name)
