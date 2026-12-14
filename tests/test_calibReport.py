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
import tempfile
import unittest

import lsst.utils.tests
from lsst.cp.verify.calibReport import gridPosition, writeReport

CORNER_RAFTS = ["R00", "R04", "R40", "R44"]
DET_NAMES = [f"R{r}{c}_S{i}{j}" for r in range(5) for c in range(5) if f"R{r}{c}" not in CORNER_RAFTS
             for i in range(3) for j in range(3)] \
    + [f"{raft}_{sensor}" for raft in CORNER_RAFTS for sensor in ["SG0", "SG1", "SW0", "SW1"]]


class CalibReportTestCase(lsst.utils.tests.TestCase):

    def testGridPositionsAreUnique(self):
        positions = [gridPosition(name) for name in DET_NAMES]
        self.assertEqual(len(DET_NAMES), 205)
        self.assertEqual(len(set(positions)), 205)
        self.assertTrue(all(0 <= p < 15 for position in positions for p in position))
        self.assertEqual(gridPosition("R22_S11"), (7, 7))
        self.assertEqual(gridPosition("R01_S00"), (0, 3))

    def testWriteReport(self):
        with tempfile.TemporaryDirectory() as outputDir:
            for path in ["images/summary/ptc_gain.png", "images/ptc_curve/R22_S11.png"]:
                os.makedirs(os.path.join(outputDir, os.path.dirname(path)), exist_ok=True)
                open(os.path.join(outputDir, path), "w").close()
            writeReport(outputDir, "LSSTCam/calib/DM-00000")
            with open(os.path.join(outputDir, "index.html")) as f:
                self.assertIn("images/summary/ptc_gain.png", f.read())
            with open(os.path.join(outputDir, "ptc_curve.html")) as f:
                self.assertIn("images/ptc_curve/R22_S11.png", f.read())
            self.assertTrue(os.path.exists(os.path.join(outputDir, "report.css")))


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
