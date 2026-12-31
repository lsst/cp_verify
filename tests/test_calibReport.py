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
from lsst.cp.verify.calibReport import writeReport


class CalibReportTestCase(lsst.utils.tests.TestCase):

    def testWriteReport(self):
        with tempfile.TemporaryDirectory() as outputDir:
            for path in ["images/summary/ptc_gain.png", "images/ptc_curve/R22_S11.png"]:
                os.makedirs(os.path.join(outputDir, os.path.dirname(path)), exist_ok=True)
                open(os.path.join(outputDir, path), "w").close()
            detectors = {"R22_S11": (94, "E2V", (-20.0, -20.0, 20.0, 20.0)),
                         "R00_SW0": (191, "ITL_WF", (-234.6, -212.6, -193.9, -192.6))}
            writeReport(outputDir, "LSSTCam/calib/DM-00000", detectors)
            with open(os.path.join(outputDir, "index.html")) as f:
                self.assertIn("images/summary/ptc_gain.png", f.read())
            with open(os.path.join(outputDir, "ptc_curve.html")) as f:
                html = f.read()
            self.assertIn("images/ptc_curve/R22_S11.png", html)
            self.assertIn("left: 46.92%; top: 46.92%; width: 6.15%; height: 6.15%", html)
            self.assertNotIn("R00_SW0.png", html)
            self.assertEqual(html.count('class="det"'), 2)
            self.assertIn("R22-S11 (94)", html)
            self.assertIn('class="raft e2v"', html)
            self.assertIn('class="raft itl"', html)

    def testWriteReportDetailDir(self):
        with tempfile.TemporaryDirectory() as outputDir:
            path = os.path.join(outputDir, "data", "DM-1", "detail", "ptc_curve", "R22_S11.png")
            os.makedirs(os.path.dirname(path))
            open(path, "w").close()
            detectors = {"R22_S11": (94, "E2V", (-20.0, -20.0, 20.0, 20.0))}
            writeReport(outputDir, "LSSTCam/calib/DM-1", detectors, detailDir="data/DM-1/detail")
            with open(os.path.join(outputDir, "ptc_curve.html")) as f:
                self.assertIn("data/DM-1/detail/ptc_curve/R22_S11.png", f.read())
            with open(os.path.join(outputDir, "index.html")) as f:
                self.assertIn('href="ptc_curve.html', f.read())
            self.assertTrue(os.path.exists(os.path.join(outputDir, "report.css")))


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
