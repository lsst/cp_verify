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

import os
import sys
import unittest
from types import SimpleNamespace

import numpy as np
from astropy.table import Table

import lsst.utils.tests
from lsst.afw.cameraGeom.testUtils import DetectorWrapper

from lsst.cp.verify import (CpVerifyCalibStatsMergeTask, CpVerifyCalibStatsTask, CpVerifyCalibSummaryTask,
                            calibratedPtcValues, residualValues)

sys.path.append(os.path.dirname(__file__))
from test_calibSummary import makePtc  # noqa: E402


class CalibStatsTestCase(lsst.utils.tests.TestCase):

    def setUp(self):
        self.detector = DetectorWrapper(numAmps=4).detector
        self.amps = [amp.getName() for amp in self.detector]
        self.summary = CpVerifyCalibSummaryTask().run(self.detector, ptc=makePtc(self.amps)).outputTable

    def testCalibratedPtc(self):
        ptc = makePtc(self.amps)
        amp = self.amps[0]
        ptc.gain[amp] = 1.02
        ptc.gainList[amp] = np.full(len(ptc.rawMeans[amp]), 1.0)
        ptc.gainList[amp][1] = 0.96
        values = calibratedPtcValues(ptc, self.summary[0], 1e4)
        self.assertFloatsAlmostEqual(values["ptcCalibrated_gain"], 0.02)
        self.assertFloatsAlmostEqual(values["ptcCalibrated_gainPair"], -0.04)
        self.assertFloatsAlmostEqual(values["ptcCalibrated_noise"], 0.0)

    def testResiduals(self):
        amp = self.amps[0]
        residuals = Table(rows=[
            (1, "bias", amp, 0.1, 5.1, 5.1*1.01, 3.4, 1),
            (2, "bias", amp, -0.1, 5.1, 5.1*1.01, 3.4, 1),
            (3, "dark", amp, 0.2, 5.2, 5.2, np.nan, 1),
            (4, "dark", amp, 0.0, 5.2, 5.2, np.nan, 1),
            (-1, "darkEvenOdd", amp, 0.0, 5.2, np.nan, np.nan, 4),
        ], names=["exposure", "observationType", "amplifier", "mean", "noise", "crNoise", "overscanNoise",
                  "nExposures"])
        values = residualValues(residuals, {amp: 5.0}, {amp: 1.5})[amp]
        self.assertFloatsAlmostEqual(values["bias_mean"], 0.0, atol=1e-12)
        self.assertFloatsAlmostEqual(values["bias_noise"], 0.02)
        self.assertFloatsAlmostEqual(values["bias_crNoise"], 0.01)
        self.assertFloatsAlmostEqual(values["bias_overscanNoise"], 3.4*1.5/5.0 - 1)
        self.assertFloatsAlmostEqual(values["dark_evenOddNoise"], 0.0)

    def testTaskAndMerge(self):
        table = CpVerifyCalibStatsTask().run(self.summary, self.detector).outputTable
        tests = set(table["test"])
        self.assertIn("ptc_turnoff", tests)
        self.assertNotIn("ptcCalibrated_gain", tests)
        bad = table[table["amplifier"] == self.amps[-1]]
        self.assertTrue(np.all(bad["status"] == "NOT_APPLICABLE"))

        camera = {self.detector.getId(): SimpleNamespace(getPhysicalType=lambda: "E2V")}
        stats = CpVerifyCalibStatsMergeTask().run([table], camera).outputTable
        summary = stats[stats["level"] == "focalPlane"]
        status = dict(zip(summary["test"], summary["status"]))
        self.assertEqual(status["ptcCalibrated_gainPair"], "NOT_RUN")
        self.assertEqual(status["ptc_turnoff"], "PASS")
        self.assertEqual(status["ptc_noise"], "PASS")
        self.assertEqual(status["cti_global"], "NOT_RUN")
        self.assertIn("thresholdsSha1", stats.meta)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
