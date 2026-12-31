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

import json
import os
import tempfile
import unittest

import numpy as np
from astropy.table import Table

import lsst.utils.tests
from lsst.cp.verify.calibReportData import (writeEpochData, writeEpochIndex, writeExplorer,
                                            writeGeometry)


def readJs(path, call):
    with open(path) as f:
        text = f.read()
    prefix = f"CPV.{call}("
    return json.loads(text[len(prefix):text.rindex(")")])


def makeSummary(gain, calibDate):
    summary = Table({
        "detector": np.array([1, 1], dtype=np.int16),
        "amplifier": ["C00", "C01"],
        "ptc_gain": [gain, np.nan],
        "ptc_turnoff": [8e4, 8e4],
        "ptc_aMatrix": np.zeros((2, 4)),
    })
    summary.meta["calibs"] = {"ptc": {"run": "run", "calibDate": calibDate}}
    return summary


class CalibReportDataTestCase(lsst.utils.tests.TestCase):

    def testWriteEpochs(self):
        nan = np.nan
        stats = Table(rows=[
            ("ptc_turnoff", "ptc", "amp", 1, "C01", 1.2e5, "PASS", "min", 9e4, nan, nan, nan, -1, -1),
            ("ptc_turnoff", "ptc", "focalPlane", -1, "", nan, "PASS", "min", 9e4, 1.2e5, 0.0, 1.2e5, 0, 1),
        ], names=["test", "calib", "level", "detector", "amplifier", "value", "status", "comparison",
                  "threshold", "median", "scatter", "worst", "nFail", "nTotal"])
        with tempfile.TemporaryDirectory() as outputDir:
            amps = [(1, "C00", 0, 0, 1, 2), (1, "C01", 1, 0, 2, 2)]
            writeGeometry(outputDir, amps, {1: ("R22_S11", "E2V")})
            detail = os.path.join(outputDir, "data", "late_epoch", "detail", "ptc_curve")
            os.makedirs(detail)
            open(os.path.join(detail, "R22_S11.png"), "w").close()
            writeEpochData(outputDir, "late/epoch", "u/late", makeSummary(1.5, "2026-01-21"), stats)
            writeEpochData(outputDir, "early", "u/early", makeSummary(1.4, "2025-07-03"))
            epochs = writeEpochIndex(outputDir)
            writeExplorer(outputDir, "u/late")

            self.assertEqual([e["label"] for e in epochs], ["early", "late/epoch"])
            data = readJs(os.path.join(outputDir, "data", "late_epoch", "data.js"), "addEpoch")
            self.assertEqual(data["statistics"]["ptc_gain"]["values"], [1.5, None])
            self.assertNotIn("ptc_aMatrix", data["statistics"])
            turnoffLabel = "ptc.ptcTurnoff \u00b7 ptc.gain (e\u207b)"
            self.assertEqual(data["statistics"]["ptc_turnoff"]["label"], turnoffLabel)
            self.assertEqual(data["statistics"]["ptc_gain"]["group"], "ptc")
            self.assertEqual(data["tests"]["ptc_turnoff"]["status"], ["", "PASS"])
            self.assertEqual(data["table"][0]["nTotal"], 1)
            self.assertEqual(data["detailPlots"], {"ptc_curve": ["R22_S11"]})
            early = readJs(os.path.join(outputDir, "data", "early", "data.js"), "addEpoch")
            self.assertEqual(early["detailPlots"], {})
            geometry = readJs(os.path.join(outputDir, "data", "geometry.js"), "setGeometry")
            self.assertEqual(geometry["detectors"]["1"], ["R22_S11", "E2V"])
            for name in ("explore.html", "detector.html", "explore.js", "report.css",
                         "data/late_epoch/verifyCalibStats.parq",
                         "data/early/verifyCalibSummaryScalars.parq"):
                self.assertTrue(os.path.exists(os.path.join(outputDir, name)), msg=name)
            missing = os.path.join(outputDir, "data", "early", "verifyCalibStats.parq")
            self.assertFalse(os.path.exists(missing))


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
