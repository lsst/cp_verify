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
"""Pipeline tasks that write the calibration verification figures."""

__all__ = [
    "CpVerifyFocalPlanePlotConfig",
    "CpVerifyFocalPlanePlotTask",
    "CpVerifyDetectorPlotConfig",
    "CpVerifyDetectorPlotTask",
]

import numpy as np

import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
import lsst.pipe.base.connectionTypes as cT

from .calibSummary import KEEP_META
from .plots import DETAIL_PLOTS, FOCAL_PLANE_STATS, detailFigure, focalPlaneFigure
from .thresholds import loadThresholds


class CpVerifyFocalPlanePlotConnections(pipeBase.PipelineTaskConnections, dimensions=("instrument",)):
    summary = cT.Input(
        name="verifyCalibSummary",
        doc="Per-amplifier calibration summary.",
        storageClass="ArrowAstropy",
        dimensions=("instrument",),
    )
    stats = cT.Input(
        name="verifyCalibStats",
        doc="Verification statistics.",
        storageClass="ArrowAstropy",
        dimensions=("instrument",),
        minimum=0,
    )
    camera = cT.PrerequisiteInput(
        name="camera",
        doc="Camera geometry.",
        storageClass="Camera",
        dimensions=("instrument",),
        isCalibration=True,
    )

    def __init__(self, *, config=None):
        super().__init__(config=config)
        # Test maps are prefixed with "test_" since some tests share a name
        # with a summary statistic (e.g. ptc_turnoff).
        names = list(config.summaryPlots) + [f"test_{test}" for test in config.statsPlots]
        for name in names:
            setattr(self, name, cT.Output(
                name=f"verifyCalibFocalPlane_{name}",
                doc=f"Focal-plane map and histogram of {name}.",
                storageClass="Plot",
                dimensions=("instrument",),
            ))
        if not config.statsPlots:
            self.inputs.remove("stats")


class CpVerifyFocalPlanePlotConfig(pipeBase.PipelineTaskConfig,
                                   pipelineConnections=CpVerifyFocalPlanePlotConnections):
    summaryPlots = pexConfig.ListField(
        dtype=str,
        doc="Summary statistics to map: keys of plots.FOCAL_PLANE_STATS or any scalar summary column.",
        default=list(FOCAL_PLANE_STATS),
    )
    statsPlots = pexConfig.ListField(
        dtype=str,
        doc="Amplifier-level verification tests to map, with failures outlined.",
        default=["bias_noiseAdded", "dark_noiseAdded", "ptc_turnoff", "ptc_noise", "ptc_a00", "cti_global",
                 "ptcCalibrated_gainPair", "linearizer_residual", "cti_serialEper"],
    )


class CpVerifyFocalPlanePlotTask(pipeBase.PipelineTask):
    """Write a focal-plane map and histogram per statistic and test."""

    ConfigClass = CpVerifyFocalPlanePlotConfig
    _DefaultName = "cpVerifyFocalPlanePlot"

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        inputs = butlerQC.get(inputRefs)
        figures = self.run(**inputs).figures
        for name, fig in figures.items():
            butlerQC.put(fig, getattr(outputRefs, name))

    def run(self, summary, camera, stats=None):
        """Make the focal-plane figures.

        Parameters
        ----------
        summary : `astropy.table.Table`
            ``verifyCalibSummary``.
        camera : `lsst.afw.cameraGeom.Camera`
            Camera geometry.
        stats : `astropy.table.Table`, optional
            ``verifyCalibStats``.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            ``figures``: figures keyed by output name, ``<statistic>``
            or ``test_<test>`` (`dict` [`str`,
            `matplotlib.figure.Figure`]); statistics with no data are
            left out.
        """
        thresholds, _ = loadThresholds()
        figures = {}
        for name in self.config.summaryPlots:
            if name in FOCAL_PLANE_STATS:
                label, vRange, cmap, values = FOCAL_PLANE_STATS[name]
                try:
                    values = values(summary)
                except KeyError:
                    continue
            elif name in summary.colnames:
                label, vRange, cmap, values = name, None, "viridis", summary[name]
            else:
                continue
            figures[name] = focalPlaneFigure(camera, summary["detector"], summary["amplifier"], values, label,
                                             vRange, cmap)
        for test in self.config.statsPlots:
            rows = stats[(stats["test"] == test) & (stats["level"] == "amp")] if stats is not None else []
            if len(rows) == 0 or not np.isfinite(rows["value"]).any():
                continue
            label = thresholds.get(test, {}).get("description", test)
            figures[f"test_{test}"] = focalPlaneFigure(camera, rows["detector"], rows["amplifier"],
                                                       rows["value"], label,
                                                       failed=np.asarray(rows["status"] == "FAIL"))
        return pipeBase.Struct(figures=figures)


class CpVerifyDetectorPlotConnections(pipeBase.PipelineTaskConnections,
                                      dimensions=("instrument", "detector")):
    summary = cT.Input(
        name="verifyCalibSummaryDet",
        doc="Per-amplifier calibration summary of this detector.",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "detector"),
        deferLoad=True,
    )
    camera = cT.PrerequisiteInput(
        name="camera",
        doc="Camera geometry.",
        storageClass="Camera",
        dimensions=("instrument",),
        isCalibration=True,
    )

    def __init__(self, *, config=None):
        super().__init__(config=config)
        for name in config.plots:
            setattr(self, name, cT.Output(
                name=f"verifyCalibDetail_{name}",
                doc=f"Per-amplifier {name} figure.",
                storageClass="Plot",
                dimensions=("instrument", "detector"),
            ))


class CpVerifyDetectorPlotConfig(pipeBase.PipelineTaskConfig,
                                 pipelineConnections=CpVerifyDetectorPlotConnections):
    plots = pexConfig.ListField(
        dtype=str,
        doc="Detail figures to make: keys of plots.DETAIL_PLOTS.",
        default=list(DETAIL_PLOTS),
    )


class CpVerifyDetectorPlotTask(pipeBase.PipelineTask):
    """Write the per-amplifier detail figures of one detector."""

    ConfigClass = CpVerifyDetectorPlotConfig
    _DefaultName = "cpVerifyDetectorPlot"

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        inputs = butlerQC.get(inputRefs)
        detectorId = inputRefs.summary.dataId["detector"]
        summary = inputs["summary"].get(parameters=KEEP_META)
        figures = self.run(summary, inputs["camera"][detectorId]).figures
        for name, fig in figures.items():
            butlerQC.put(fig, getattr(outputRefs, name))

    def run(self, summary, detector):
        """Make the detail figures.

        Parameters
        ----------
        summary : `astropy.table.Table`
            ``verifyCalibSummaryDet`` of this detector.
        detector : `lsst.afw.cameraGeom.Detector`
            Detector geometry.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            ``figures``: figures keyed by name
            (`dict` [`str`, `matplotlib.figure.Figure`]); figures whose
            calibration is missing are left out.
        """
        fitType = summary.meta.get("calibs", {}).get("ptc", {}).get("fitType")
        figures = {}
        for name in self.config.plots:
            fig = detailFigure(name, summary, detector, fitType)
            if fig is not None:
                figures[name] = fig
        return pipeBase.Struct(figures=figures)
