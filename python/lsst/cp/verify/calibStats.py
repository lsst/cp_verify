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
"""Calibration verification statistics from DMTN-101 and RTN-117.

`CpVerifyCalibStatsTask` measures one value per test, amplifier and
detector from whatever inputs exist; `CpVerifyCalibStatsMergeTask`
adds the population tests, applies ``verifyThresholds.yaml`` and adds
one focal-plane summary row per test. Tests whose inputs are missing
are ``NOT_RUN``.
"""

__all__ = [
    "CpVerifyCalibStatsConfig",
    "CpVerifyCalibStatsTask",
    "CpVerifyCalibStatsMergeConfig",
    "CpVerifyCalibStatsMergeTask",
    "calibratedPtcValues",
    "eperValues",
    "residualNonlinearity",
    "residualValues",
    "summaryValues",
]

import numpy as np
from astropy.table import Table, vstack

import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
import lsst.pipe.base.connectionTypes as cT

from .thresholds import THRESHOLDS_URI, combine, evaluate, loadThresholds, summarizeTests


def _maxFracResidual(ordinate, residuals, mask, turnoff):
    good = mask & (ordinate > 0) & (ordinate < turnoff)
    return np.nanmax(np.abs(residuals[good]/ordinate[good])) if good.any() else np.nan


def summaryValues(row):
    """Return the tests measured from one ``verifyCalibSummary`` row.

    Parameters
    ----------
    row : `astropy.table.Row`
        One amplifier of the summary table.

    Returns
    -------
    values : `dict` [`str`, `float`]
        Values keyed by test name; tests whose columns are missing are
        left out. ``ptc_a00`` is the raw a00, turned into a population
        z-score by the merge task.
    """
    names = row.colnames
    values = {}
    for test in ("bias_noiseAdded", "dark_noiseAdded", "defects_frac", "cti_global"):
        if test in names:
            values[test] = row[test]
    if "ptc_gain" in names:
        mask = np.asarray(row["ptc_expIdMask"], dtype=bool)
        values["ptc_turnoff"] = row["ptc_turnoff"]*row["ptc_gain"]
        values["ptc_a00"] = row["ptc_aMatrix"][0]
        values["ptc_noiseIndependence"] = np.std(np.asarray(row["ptc_noiseList"])[mask])
    if "linearizer_turnoff" in names:
        values["linearizer_fitResidual"] = _maxFracResidual(
            np.asarray(row["linearizer_ordinate"]), np.asarray(row["linearizer_fitResiduals"]),
            np.asarray(row["linearizer_mask"], dtype=bool), row["linearizer_turnoff"])
    return values


def calibratedPtcValues(ptc, row, fluxLevel, inElectrons=True):
    """Return the tests measured from the calibrated PTC of one amp.

    Parameters
    ----------
    ptc : `lsst.ip.isr.PhotonTransferCurveDataset`
        Calibrated PTC.
    row : `astropy.table.Row`
        Summary row of the same amplifier (candidate PTC).
    fluxLevel : `float`
        Signal (electron) at which the flat noise is compared with
        shot and read noise.
    inElectrons : `bool`, optional
        Whether the calibrated flats were converted to electron, in
        which case the calibrated gains should be 1.

    Returns
    -------
    values : `dict` [`str`, `float`]
        Values keyed by test name.
    """
    amp = row["amplifier"]
    gain = 1.0 if inElectrons else row["ptc_gain"]
    noise = row["ptc_noise"]
    mask = np.asarray(ptc.expIdMask[amp], dtype=bool)
    means = np.asarray(ptc.rawMeans[amp])[mask]
    gainRatio = np.asarray(ptc.gainList[amp])[mask]/gain - 1
    covariances = np.asarray(ptc.covariances[amp])[mask]

    values = {
        "ptcCalibrated_gain": ptc.gain[amp]/gain - 1,
        "ptcCalibrated_noise": ptc.noise[amp]/noise - 1,
    }
    if len(means):
        expected = means/gain + (noise/gain)**2
        closest = np.argmin(np.abs(means*gain - fluxLevel))
        slopes = [np.polyfit(means, covariances[:, i, j]/means, 1)[0] for i, j in [(0, 1), (1, 0)]]
        values |= {
            "ptcCalibrated_gainPair": gainRatio[np.nanargmax(np.abs(gainRatio))],
            "defects_flatNoise": np.sqrt(covariances[closest, 0, 0]/expected[closest]) - 1,
            "bf_covarianceSlope": slopes[np.argmax(np.abs(slopes))],
        }
    return values


def residualNonlinearity(linearizer, amp):
    """Return the worst fractional residual of a refit linearizer.

    Parameters
    ----------
    linearizer : `lsst.ip.isr.Linearizer`
        Linearizer refit to calibrated flats.
    amp : `str`
        Amplifier name.

    Returns
    -------
    residual : `float`
        Worst ``|residual / signal|`` below the linearity turnoff.
    """
    return _maxFracResidual(np.asarray(linearizer.inputOrdinate[amp]),
                            np.asarray(linearizer.fitResiduals[amp]),
                            np.asarray(linearizer.inputMask[amp], dtype=bool),
                            linearizer.linearityTurnoff[amp])


def eperValues(isrStatistics, detector, turnoffs):
    """Return the worst serial EPER of each amplifier.

    The EPER of one exposure follows ``CtiSolveTask.calcEper``: the
    first two serial overscan columns divided by the number of serial
    transfers times the signal.

    Parameters
    ----------
    isrStatistics : `list` [`dict`]
        ISR statistics of the calibrated flats, with ``CTI`` entries.
    detector : `lsst.afw.cameraGeom.Detector`
        Detector geometry.
    turnoffs : `dict` [`str`, `float`]
        Candidate PTC turnoff per amplifier, in the units of the
        statistics; brighter exposures are ignored.

    Returns
    -------
    eper : `dict` [`str`, `float`]
        Worst serial EPER keyed by amplifier name.
    """
    eper = {}
    for amp in detector:
        name = amp.getName()
        nShifts = amp.getRawDataBBox().getWidth() + amp.getRawSerialPrescanBBox().getWidth()
        values = []
        for stats in isrStatistics:
            cti = stats["CTI"][name]
            signal = cti["IMAGE_MEAN"]
            if 0 < signal < turnoffs[name]:
                overscan = cti["SERIAL_OVERSCAN_VALUES"]
                values.append((overscan[0] + overscan[1])/(nShifts*signal))
        eper[name] = np.nanmax(values) if values else np.nan
    return eper


def residualValues(residuals, readNoise, gain):
    """Return the bias and dark residual tests of one detector.

    Per-exposure values are reduced with the median over exposures.

    Parameters
    ----------
    residuals : `astropy.table.Table`
        Output of `CpVerifyResidualStatsTask`.
    readNoise, gain : `dict` [`str`, `float`]
        Candidate PTC read noise (electron) and gain per amplifier.

    Returns
    -------
    values : `dict` [`str`, `dict` [`str`, `float`]]
        Values keyed by amplifier, then test name.
    """
    values = {}
    for amp in np.unique(residuals["amplifier"]):
        rn = readNoise[amp]
        values[amp] = {}
        for obsType in ("bias", "dark"):
            rows = residuals[(residuals["amplifier"] == amp) & (residuals["observationType"] == obsType)]
            if len(rows) == 0:
                continue
            noise = np.asarray(rows["noise"])
            values[amp] |= {
                f"{obsType}_mean": np.median(rows["mean"]/noise),
                f"{obsType}_noise": np.median((noise - rn)/rn),
                f"{obsType}_crNoise": np.median(rows["crNoise"]/noise - 1),
            }
            if obsType == "bias":
                values[amp]["bias_overscanNoise"] = np.median((rows["overscanNoise"]*gain[amp] - rn)/rn)
        evenOdd = residuals[(residuals["amplifier"] == amp) & (residuals["observationType"] == "darkEvenOdd")]
        if len(evenOdd) and "dark_noise" in values[amp]:
            darkNoise = np.median(residuals[(residuals["amplifier"] == amp)
                                            & (residuals["observationType"] == "dark")]["noise"])
            expected = 2*darkNoise/np.sqrt(evenOdd["nExposures"][0])
            values[amp] |= {
                "dark_evenOddMean": evenOdd["mean"][0]/evenOdd["noise"][0],
                "dark_evenOddNoise": evenOdd["noise"][0]/expected - 1,
            }
    return values


class CpVerifyCalibStatsConnections(pipeBase.PipelineTaskConnections,
                                    dimensions=("instrument", "detector")):
    summary = cT.Input(
        name="verifyCalibSummaryDet",
        doc="Per-amplifier calibration summary of this detector.",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "detector"),
    )
    camera = cT.PrerequisiteInput(
        name="camera",
        doc="Camera geometry.",
        storageClass="Camera",
        dimensions=("instrument",),
        isCalibration=True,
    )
    ptcCalibrated = cT.Input(
        name="verifyPtcCalibrated",
        doc="PTC of flat pairs processed with the candidate calibrations.",
        storageClass="PhotonTransferCurveDataset",
        dimensions=("instrument", "detector"),
        isCalibration=True,
        minimum=0,
    )
    ptcCalibratedStats = cT.Input(
        name="verifyPtcCalibratedIsrStatistics",
        doc="ISR statistics of the calibrated flat pairs.",
        storageClass="StructuredDataDict",
        dimensions=("instrument", "exposure", "detector"),
        multiple=True,
        minimum=0,
    )
    linearizerResidual = cT.Input(
        name="verifyLinearizerResidual",
        doc="Linearizer refit to the calibrated flat pairs.",
        storageClass="Linearizer",
        dimensions=("instrument", "detector"),
        isCalibration=True,
        minimum=0,
    )
    residuals = cT.Input(
        name="verifyResidualStats",
        doc="Bias and dark residual statistics.",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "detector"),
        minimum=0,
    )
    outputTable = cT.Output(
        name="verifyCalibStatsDet",
        doc="Verification values of this detector.",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "detector"),
    )


class CpVerifyCalibStatsConfig(pipeBase.PipelineTaskConfig,
                               pipelineConnections=CpVerifyCalibStatsConnections):
    ptcCalibratedInElectrons = pexConfig.Field(
        dtype=bool,
        doc="Were the calibrated flat pairs converted to electron (gains applied)?",
        default=True,
    )
    flatNoiseLevel = pexConfig.Field(
        dtype=float,
        doc="Signal (electron) at which calibrated flat noise is compared with the expectation.",
        default=10200.0,
    )


class CpVerifyCalibStatsTask(pipeBase.PipelineTask):
    """Measure the verification values of one detector.

    Bad PTC amplifiers are marked ``NOT_APPLICABLE``.
    """

    ConfigClass = CpVerifyCalibStatsConfig
    _DefaultName = "cpVerifyCalibStats"

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        inputs = butlerQC.get(inputRefs)
        detectorId = outputRefs.outputTable.dataId["detector"]
        inputs["detector"] = inputs.pop("camera")[detectorId]
        outputs = self.run(**inputs)
        butlerQC.put(outputs, outputRefs)

    def run(self, summary, detector, ptcCalibrated=None, ptcCalibratedStats=None, linearizerResidual=None,
            residuals=None):
        """Measure the verification values of one detector.

        Parameters
        ----------
        summary : `astropy.table.Table`
            ``verifyCalibSummaryDet`` of this detector.
        detector : `lsst.afw.cameraGeom.Detector`
            Detector geometry.
        ptcCalibrated : `lsst.ip.isr.PhotonTransferCurveDataset`, optional
            Calibrated PTC.
        ptcCalibratedStats : `list` [`dict`], optional
            ISR statistics of the calibrated flats.
        linearizerResidual : `lsst.ip.isr.Linearizer`, optional
            Linearizer refit to the calibrated flats.
        residuals : `astropy.table.Table`, optional
            Bias and dark residual statistics.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            ``outputTable``: rows of ``test``, ``detector``,
            ``amplifier``, ``value`` and ``status``
            (`astropy.table.Table`).
        """
        hasPtc = "ptc_gain" in summary.colnames
        values = {row["amplifier"]: summaryValues(row) for row in summary}
        if hasPtc and ptcCalibrated is not None:
            for row in summary:
                values[row["amplifier"]] |= calibratedPtcValues(
                    ptcCalibrated, row, self.config.flatNoiseLevel, self.config.ptcCalibratedInElectrons)
        if linearizerResidual is not None:
            for amp in values:
                values[amp]["linearizer_residual"] = residualNonlinearity(linearizerResidual, amp)
        if hasPtc and ptcCalibratedStats:
            scale = summary["ptc_gain"] if self.config.ptcCalibratedInElectrons else 1.0
            turnoffs = dict(zip(summary["amplifier"], summary["ptc_turnoff"]*scale))
            for amp, eper in eperValues(ptcCalibratedStats, detector, turnoffs).items():
                values[amp]["cti_serialEper"] = eper
        if hasPtc and residuals is not None:
            readNoise = dict(zip(summary["amplifier"], summary["ptc_noise"]))
            gain = dict(zip(summary["amplifier"], summary["ptc_gain"]))
            for amp, ampValues in residualValues(residuals, readNoise, gain).items():
                values[amp] |= ampValues

        bad = set(summary["amplifier"][summary["ptc_isBad"]]) if hasPtc else set()
        rows = [{"test": test, "detector": detector.getId(), "amplifier": amp, "value": float(value),
                 "status": "NOT_APPLICABLE" if amp in bad else ""}
                for amp, ampValues in values.items() for test, value in ampValues.items()]
        return pipeBase.Struct(outputTable=Table(rows=rows))


class CpVerifyCalibStatsMergeConnections(pipeBase.PipelineTaskConnections,
                                         dimensions=("instrument",)):
    inputTables = cT.Input(
        name="verifyCalibStatsDet",
        doc="Per-detector verification values.",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "detector"),
        multiple=True,
    )
    camera = cT.PrerequisiteInput(
        name="camera",
        doc="Camera geometry.",
        storageClass="Camera",
        dimensions=("instrument",),
        isCalibration=True,
    )
    outputTable = cT.Output(
        name="verifyCalibStats",
        doc="Verification statistics for every amplifier, detector and the focal plane.",
        storageClass="ArrowAstropy",
        dimensions=("instrument",),
    )


class CpVerifyCalibStatsMergeConfig(pipeBase.PipelineTaskConfig,
                                    pipelineConnections=CpVerifyCalibStatsMergeConnections):
    thresholdsFile = pexConfig.Field(
        dtype=str,
        doc="Location of the verification thresholds file.",
        default=THRESHOLDS_URI,
    )


class CpVerifyCalibStatsMergeTask(pipeBase.PipelineTask):
    """Build ``verifyCalibStats`` from the per-detector values.

    Adds the a00 population test, applies the thresholds and appends
    one focal-plane summary row per test.
    """

    ConfigClass = CpVerifyCalibStatsMergeConfig
    _DefaultName = "cpVerifyCalibStatsMerge"

    def run(self, inputTables, camera):
        """Merge, evaluate and summarize the verification values.

        Parameters
        ----------
        inputTables : `list` [`astropy.table.Table`]
            Per-detector values.
        camera : `lsst.afw.cameraGeom.Camera`
            Camera geometry, for detector types.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            ``outputTable``: the verification statistics
            (`astropy.table.Table`).
        """
        thresholds, digest = loadThresholds(self.config.thresholdsFile)
        table = vstack([t for t in inputTables if len(t)])
        table["status"] = np.asarray(table["status"]).astype("U14")

        a00 = (table["test"] == "ptc_a00") & (table["status"] == "")
        types = np.array([camera[d].getPhysicalType() for d in table["detector"]])
        for detType in np.unique(types[a00]):
            group = a00 & (types == detType)
            values = np.asarray(table["value"][group])
            table["value"][group] = (values - np.nanmean(values))/np.nanstd(values)

        table = evaluate(table, thresholds)
        output = combine(table, summarizeTests(table, thresholds))
        output.meta = {"thresholdsFile": self.config.thresholdsFile, "thresholdsSha1": digest}
        return pipeBase.Struct(outputTable=output)
