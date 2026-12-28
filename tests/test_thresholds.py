# This file is part of cp_verify.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import unittest

import numpy as np
from astropy.table import Table

import lsst.utils.tests
from lsst.cp.verify.thresholds import combine, evaluate, loadThresholds, summarizeTests

THRESHOLDS = {
    "low": {"calib": "ptc", "level": "amp", "requirement": {"min": 10.0}},
    "high": {"calib": "bias", "level": "amp", "requirement": {"max": 0.05}},
    "abs": {"calib": "ptc", "level": "amp", "requirement": {"absMax": 5.0}},
    "info": {"calib": "defects", "level": "amp"},
    "missing": {"calib": "cti", "level": "amp", "requirement": {"max": 1.0}},
}


class ThresholdsTestCase(lsst.utils.tests.TestCase):

    def setUp(self):
        self.table = Table(rows=[
            ("low", 1, "C00", 12.0, ""),
            ("low", 1, "C01", 8.0, ""),
            ("high", 1, "C00", 0.01, ""),
            ("high", 1, "C01", np.nan, ""),
            ("abs", 1, "C00", -6.0, ""),
            ("abs", 1, "C01", 3.0, "NOT_APPLICABLE"),
            ("info", 1, "C00", 0.2, ""),
        ], names=["test", "detector", "amplifier", "value", "status"])

    def testEvaluate(self):
        table = evaluate(self.table, THRESHOLDS)
        self.assertEqual(list(table["status"]),
                         ["PASS", "FAIL", "PASS", "NOT_RUN", "FAIL", "NOT_APPLICABLE", "INFO"])
        self.assertEqual(list(table["comparison"][:2]), ["min", "min"])
        self.assertEqual(table["threshold"][2], 0.05)
        self.assertTrue(np.isnan(table["threshold"][6]))

    def testSummarize(self):
        table = evaluate(self.table, THRESHOLDS)
        summary = summarizeTests(table, THRESHOLDS)
        rows = {row["test"]: row for row in summary}
        self.assertEqual(rows["low"]["status"], "FAIL")
        self.assertEqual((rows["low"]["nFail"], rows["low"]["nTotal"]), (1, 2))
        self.assertEqual(rows["low"]["worst"], 8.0)
        self.assertEqual(rows["abs"]["worst"], -6.0)
        self.assertEqual(rows["abs"]["nTotal"], 1)
        self.assertEqual(rows["high"]["status"], "PASS")
        self.assertEqual(rows["info"]["status"], "INFO")
        self.assertEqual(rows["missing"]["status"], "NOT_RUN")

        combined = combine(table, summary)
        self.assertEqual(len(combined), len(table) + len(THRESHOLDS))
        self.assertEqual(combined["nTotal"][0], -1)

    def testThresholdsFile(self):
        thresholds, digest = loadThresholds()
        self.assertEqual(len(digest), 40)
        ids = [spec["id"] for spec in thresholds.values()]
        self.assertEqual(len(ids), len(set(ids)))
        for spec in thresholds.values():
            self.assertIn(spec["level"], ("amp", "detector", "focalPlane"))
            self.assertIn(spec["input"], ("summary", "calibratedPtc", "residuals", "none"))
            self.assertIn("source", spec)
            if "requirement" in spec:
                self.assertEqual(len(spec["requirement"]), 1)
                self.assertIn(next(iter(spec["requirement"])), ("min", "max", "absMax"))


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
