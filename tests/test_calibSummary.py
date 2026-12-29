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

import lsst.afw.image as afwImage
import lsst.geom as geom
import lsst.utils.tests
from lsst.ip.isr import CrosstalkCalib, Defects, Linearizer, PhotonTransferCurveDataset
from lsst.pipe.base import InMemoryDatasetHandle

from lsst.cp.verify import CpVerifyCalibSummaryMergeTask, CpVerifyCalibSummaryTask, stackTables
from lsst.cp.verify.summarize import COV_LAGS, noiseAdded, summarizeDefects, summarizeImage, summarizePtc

try:
    from lsst.obs.lsst import LsstCam
    has_obs_lsst = True
except ImportError:
    has_obs_lsst = False

N_PAIRS = 7
SIDE = 3


def makePtc(ampNames, nPairs=N_PAIRS):
    ptc = PhotonTransferCurveDataset(ampNames=ampNames, ptcFitType="FULLCOVARIANCE", covMatrixSide=SIDE,
                                     covMatrixSideFullCovFit=SIDE)
    for i, amp in enumerate(ampNames):
        means = np.linspace(1e3, 9e4, nPairs)
        ptc.gain[amp] = 1.5 + 0.01*i
        ptc.gainUnadjusted[amp] = 1.5
        ptc.noise[amp] = 5.0
        ptc.ptcTurnoff[amp] = 8e4
        ptc.ptcRolloff[amp] = 9e4
        ptc.ptcRolloffTau[amp] = 1e3
        ptc.rawMeans[amp] = means
        ptc.expIdMask[amp] = means < 8e4
        ptc.gainList[amp] = np.full(nPairs, ptc.gain[amp])
        ptc.noiseList[amp] = np.full(nPairs, 3.3)
        ptc.covariances[amp] = np.arange(nPairs*SIDE*SIDE, dtype=float).reshape(nPairs, SIDE, SIDE)
        ptc.aMatrix[amp] = np.full((SIDE, SIDE), -2e-6)
        ptc.bMatrix[amp] = np.zeros((SIDE, SIDE))
        ptc.noiseMatrix[amp] = np.full((SIDE, SIDE), 25.0)
    ptc.badAmps = [ampNames[-1]]
    return ptc


def makeImage(detector, kind, sigma, seed=1):
    exposure = afwImage.ExposureF(detector.getBBox())
    exposure.setDetector(detector)
    exposure.image.array[:] = np.random.default_rng(seed).normal(0.0, sigma, exposure.image.array.shape)
    metadata = exposure.getMetadata()
    for amp in detector:
        for q, value in [("0.0", -5*sigma), ("5.0", -1.6*sigma), ("16.0", -sigma), ("50.0", 0.0),
                         ("84.0", sigma), ("95.0", 1.6*sigma), ("100.0", 5*sigma)]:
            metadata[f"LSST CALIB {kind} {amp.getName()} DISTRIBUTION {q}-PCT"] = value
    return exposure


@unittest.skipIf(not has_obs_lsst, reason="Needs the LSSTCam amplifier layout from obs_lsst")
class CalibSummaryTestCase(lsst.utils.tests.TestCase):

    def setUp(self):
        self.detector = LsstCam.getCamera()[94]
        self.amps = [amp.getName() for amp in self.detector]

    def testSummarizePtc(self):
        ptc = makePtc(self.amps)
        summary = summarizePtc(ptc)
        row = summary[self.amps[0]]
        self.assertEqual(row["ptc_covariances"].shape, (N_PAIRS, len(COV_LAGS)))
        cov = np.asarray(ptc.covariances[self.amps[0]])
        for k, (i, j) in enumerate(COV_LAGS):
            np.testing.assert_array_equal(row["ptc_covariances"][:, k], cov[:, i, j])
        self.assertEqual(row["ptc_aMatrix"].shape, (SIDE*SIDE,))
        self.assertTrue(summary[self.amps[-1]]["ptc_isBad"])
        self.assertFalse(row["ptc_isBad"])

    def testSummarizeImage(self):
        sigma = 0.25
        exposure = makeImage(self.detector, "BIAS", sigma)
        readNoise = {amp: 5.0 for amp in self.amps}
        summary = summarizeImage(exposure, self.detector, "bias", "BIAS", readNoise)
        row = summary[self.amps[0]]
        self.assertFloatsAlmostEqual(row["bias_sigma"], sigma)
        self.assertFloatsAlmostEqual(row["bias_noiseAdded"], noiseAdded(sigma, 5.0))
        ampPixels = self.detector[0].getBBox().getArea()
        self.assertEqual(row["bias_hist"].sum(), ampPixels)

    def testSummarizeDefects(self):
        ampBox = self.detector[0].getBBox()
        box = geom.Box2I(ampBox.getMin(), geom.Extent2I(2, 3))
        summary = summarizeDefects(Defects([box]), self.detector)
        first = summary[self.amps[0]]
        self.assertFloatsAlmostEqual(first["defects_frac"], 6/ampBox.getArea())
        self.assertEqual(list(first["defects_boxes"][0]), [box.getMinX(), box.getMinY(), 2, 3])
        self.assertEqual(summary[self.amps[1]]["defects_frac"], 0.0)
        self.assertEqual(list(summary[self.amps[1]]["defects_boxes"][0]), [-1, -1, -1, -1])

    def testTaskAndMerge(self):
        task = CpVerifyCalibSummaryTask()
        crosstalk = CrosstalkCalib(nAmp=len(self.amps))
        crosstalk.coeffs[0, 1] = 1e-4
        result = task.run(self.detector, ptc=makePtc(self.amps),
                          bias=InMemoryDatasetHandle(makeImage(self.detector, "BIAS", 0.3), copy=True),
                          crosstalk=crosstalk)
        table = result.outputTable
        self.assertEqual(len(table), len(self.amps))
        self.assertIn("bias_noiseAdded", table.colnames)
        self.assertEqual(table["crosstalk_coeffs"][0][1], 1e-4)
        self.assertEqual(table.meta["calibs"]["ptc"]["fitType"], "FULLCOVARIANCE")

        other = Table(table)
        other["detector"] = 2
        other.remove_column("bias_median")
        other.meta["provenance"] = {"ptc": {"run": "run2", "id": "b"}}
        table.meta["provenance"] = {"ptc": {"run": "run1", "id": "a"}}
        merged = CpVerifyCalibSummaryMergeTask().run([other, table]).outputTable
        self.assertEqual(list(np.unique(merged["detector"])), sorted([self.detector.getId(), 2]))
        self.assertTrue(np.isnan(merged["bias_median"][merged["detector"] == 2]).all())
        self.assertEqual(merged.meta["ids"]["ptc"], {self.detector.getId(): "a", 2: "b"})

    def testLinearizerCoefficientLengths(self):
        linearizer = Linearizer()
        for i, amp in enumerate(self.amps):
            linearizer.linearityCoeffs[amp] = np.ones(140 + 2*i)
            linearizer.inputAbscissa[amp] = np.arange(10.0)
            linearizer.inputOrdinate[amp] = np.arange(10.0)
            linearizer.fitResiduals[amp] = np.zeros(10)
            linearizer.inputMask[amp] = np.ones(10, dtype=bool)
            linearizer.linearityTurnoff[amp] = 9e4
            linearizer.linearityMaxSignal[amp] = 1e5
        table = CpVerifyCalibSummaryTask().run(self.detector, linearizer=linearizer).outputTable
        longest = 140 + 2*(len(self.amps) - 1)
        self.assertEqual(table["linearizer_coeffs"].shape, (len(self.amps), longest))
        self.assertTrue(np.isnan(table["linearizer_coeffs"][0, -1]))

    def testStackPadding(self):
        a = Table({"x": [np.arange(3.0)], "flag": [np.ones(3, dtype=bool)]})
        b = Table({"x": [np.arange(5.0)]})
        stacked = stackTables([a, b])
        self.assertEqual(stacked["x"].shape, (2, 5))
        self.assertTrue(np.isnan(stacked["x"][0, 3]))
        self.assertEqual(list(stacked["flag"][1]), [False]*3)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
