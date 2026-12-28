# This file is part of cp_verify.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (http://www.lsst.org).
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
"""Residual statistics of bias and dark frames corrected with the
candidate calibrations."""

__all__ = ["CpVerifyResidualStatsConfig", "CpVerifyResidualStatsTask"]

import numpy as np
from astropy.table import Table

import lsst.afw.math as afwMath
import lsst.meas.algorithms as measAlg
import lsst.pex.config as pexConfig
import lsst.pex.exceptions as pexExceptions
import lsst.pipe.base as pipeBase
import lsst.pipe.base.connectionTypes as cT
from lsst.pipe.tasks.repair import RepairTask


class CpVerifyResidualStatsConnections(pipeBase.PipelineTaskConnections,
                                       dimensions=("instrument", "detector")):
    exposures = cT.Input(
        name="verifyResidualIsrExp",
        doc="Bias and dark frames processed with the candidate calibrations.",
        storageClass="Exposure",
        dimensions=("instrument", "exposure", "detector"),
        multiple=True,
        deferLoad=True,
    )
    outputTable = cT.Output(
        name="verifyResidualStats",
        doc="Per-exposure, per-amplifier residual statistics.",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "detector"),
    )


class CpVerifyResidualStatsConfig(pipeBase.PipelineTaskConfig,
                                  pipelineConnections=CpVerifyResidualStatsConnections):
    maskNameList = pexConfig.ListField(
        dtype=str,
        doc="Mask planes excluded from the statistics.",
        default=["DETECTED", "BAD", "NO_DATA"],
    )
    numSigmaClip = pexConfig.Field(dtype=float, doc="Clipping threshold (sigma).", default=5.0)
    clipMaxIter = pexConfig.Field(dtype=int, doc="Maximum clipping iterations.", default=3)
    psfFwhm = pexConfig.Field(dtype=float, doc="PSF FWHM (pixel) for cosmic-ray repair.", default=3.0)
    psfSize = pexConfig.Field(dtype=int, doc="PSF size (pixel) for cosmic-ray repair.", default=21)
    repair = pexConfig.ConfigurableField(target=RepairTask, doc="Cosmic-ray repair task.")


class CpVerifyResidualStatsTask(pipeBase.PipelineTask):
    """Measure bias and dark residuals for DMTN-101 tests 4.2-4.4 and
    5.2-5.4, and the RTN-117 even/odd half-dark comparison.

    For every exposure and amplifier the table holds the mean, the
    clipped stdev, the stdev after cosmic-ray rejection and the serial
    overscan residual stdev (adu). Rows with ``observationType ==
    "darkEvenOdd"`` hold the mean and stdev of the difference between
    the averages of the even and odd darks, ordered by exposure ID.
    """

    ConfigClass = CpVerifyResidualStatsConfig
    _DefaultName = "cpVerifyResidualStats"

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.makeSubtask("repair")

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        handles = sorted(butlerQC.get(inputRefs.exposures), key=lambda h: h.dataId["exposure"])
        outputs = self.run(handles)
        butlerQC.put(outputs, outputRefs)

    def run(self, handles):
        """Measure the residual statistics of one detector.

        Parameters
        ----------
        handles : `list` [`lsst.daf.butler.DeferredDatasetHandle`]
            Processed bias and dark frames, sorted by exposure ID.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            ``outputTable``: the residual statistics
            (`astropy.table.Table`).
        """
        rows = []
        sums = None
        nDark = 0
        for handle in handles:
            exposure = handle.get()
            obsType = exposure.visitInfo.observationType.lower()
            rows += self.measure(exposure, handle.dataId["exposure"], obsType)
            if obsType == "dark":
                image = exposure.image.array.astype(float)
                maskVal = exposure.mask.getPlaneBitMask(self.config.maskNameList)
                image[exposure.mask.array & maskVal > 0] = np.nan
                if sums is None:
                    sums = np.zeros((2,) + image.shape)
                    counts = np.zeros((2,) + image.shape)
                good = np.isfinite(image)
                sums[nDark % 2][good] += image[good]
                counts[nDark % 2][good] += 1
                nDark += 1
            detector = exposure.getDetector()

        if nDark > 1:
            with np.errstate(invalid="ignore", divide="ignore"):
                difference = sums[0]/counts[0] - sums[1]/counts[1]
            for amp in detector:
                values = difference[amp.getBBox().getSlices()]
                rows.append({"exposure": -1, "observationType": "darkEvenOdd", "amplifier": amp.getName(),
                             "mean": np.nanmean(values), "noise": np.nanstd(values), "crNoise": np.nan,
                             "overscanNoise": np.nan, "nExposures": nDark})
        return pipeBase.Struct(outputTable=Table(rows=rows))

    def measure(self, exposure, exposureId, obsType):
        """Measure the statistics of one processed frame.

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            Processed frame.
        exposureId : `int`
            Exposure ID.
        obsType : `str`
            Observation type, ``"bias"`` or ``"dark"``.

        Returns
        -------
        rows : `list` [`dict`]
            One row per amplifier.
        """
        maskVal = exposure.mask.getPlaneBitMask(self.config.maskNameList)
        control = afwMath.StatisticsControl(self.config.numSigmaClip, self.config.clipMaxIter, maskVal)
        repaired = exposure.clone()
        sigma = self.config.psfFwhm/(2*np.sqrt(2*np.log(2)))
        repaired.setPsf(measAlg.SingleGaussianPsf(self.config.psfSize, self.config.psfSize, sigma))
        try:
            self.repair.run(repaired, keepCRs=False)
        except pexExceptions.LengthError:
            self.log.warning("Too many cosmic rays in exposure %d; skipping the CR statistic.", exposureId)
            repaired = None

        metadata = exposure.getMetadata()
        rows = []
        for amp in exposure.getDetector():
            stats = afwMath.makeStatistics(exposure[amp.getBBox()].maskedImage,
                                           afwMath.MEAN | afwMath.STDEVCLIP, control)
            crNoise = np.nan
            if repaired is not None:
                crNoise = afwMath.makeStatistics(repaired[amp.getBBox()].maskedImage, afwMath.STDEV,
                                                 control).getValue()
            rows.append({
                "exposure": exposureId,
                "observationType": obsType,
                "amplifier": amp.getName(),
                "mean": stats.getValue(afwMath.MEAN),
                "noise": stats.getValue(afwMath.STDEVCLIP),
                "crNoise": crNoise,
                "overscanNoise": metadata.get(f"LSST ISR OVERSCAN RESIDUAL SERIAL STDEV {amp.getName()}",
                                              np.nan),
                "nExposures": 1,
            })
        return rows
