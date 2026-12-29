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
"""Combine every calibration of a run into one per-amplifier table."""

__all__ = [
    "CpVerifyCalibSummaryConfig",
    "CpVerifyCalibSummaryTask",
    "CpVerifyCalibSummaryMergeConfig",
    "CpVerifyCalibSummaryMergeTask",
    "KEEP_META",
    "stackTables",
]

import numpy as np
from astropy.table import Table

import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
import lsst.pipe.base.connectionTypes as cT

from .summarize import (summarizeCrosstalk, summarizeCti, summarizeDefects, summarizeElectroBf,
                        summarizeImage, summarizeLinearizer, summarizePtc)

SCHEMA_VERSION = 1
BANDS = "ugrizy"
# Read parameters that keep the table metadata, which the butler strips
# from ArrowAstropy datasets by default.
KEEP_META = {"strip_astropy_meta_yaml": False}


def _calib(name, storageClass, doc, dimensions=("instrument", "detector"), **kwargs):
    return cT.PrerequisiteInput(name=name, doc=doc, storageClass=storageClass, dimensions=dimensions,
                                isCalibration=True, minimum=0, **kwargs)


def _fill(column, length):
    """Return a missing-value array matching ``column`` for ``length`` rows.
    """
    dtype = column.dtype
    fill = False if dtype.kind == "b" else -1 if dtype.kind in "iu" else "" if dtype.kind in "US" else np.nan
    return np.full((length,) + column.shape[1:], fill, dtype=dtype)


def _pad(values, shape):
    """Pad trailing axes of ``values`` to ``shape`` with missing values."""
    padding = [(0, 0)] + [(0, s - v) for s, v in zip(shape, values.shape[1:])]
    if all(after == 0 for _, after in padding):
        return values
    fill = False if values.dtype.kind == "b" else -1 if values.dtype.kind in "iu" else np.nan
    return np.pad(values, padding, constant_values=fill)


def stackTables(tables):
    """Stack per-detector tables that may differ in columns and shapes.

    Missing columns are filled with NaN, -1 or False, and array columns
    are padded to the longest length found in any table.

    Parameters
    ----------
    tables : `list` [`astropy.table.Table`]
        Tables to stack.

    Returns
    -------
    stacked : `astropy.table.Table`
        Stacked table; the metadata of the first table is kept.
    """
    names = list(dict.fromkeys(name for table in tables for name in table.colnames))
    examples = {name: next(t[name] for t in tables if name in t.colnames) for name in names}
    shapes = {name: tuple(np.max([t[name].shape[1:] for t in tables if name in t.colnames], axis=0))
              if examples[name].ndim > 1 else () for name in names}
    columns = {}
    for name in names:
        parts = [_pad(np.asarray(t[name]), shapes[name]) if name in t.colnames
                 else _pad(_fill(examples[name], len(t)), shapes[name]) for t in tables]
        columns[name] = np.concatenate(parts)
    stacked = Table(columns)
    stacked.meta.update(tables[0].meta)
    return stacked


class CpVerifyCalibSummaryConnections(pipeBase.PipelineTaskConnections,
                                      dimensions=("instrument", "detector")):
    exposure = cT.Input(
        name="raw",
        doc="Exposures that anchor the calibration lookup in time.",
        storageClass="Exposure",
        dimensions=("instrument", "exposure", "detector"),
        multiple=True,
        deferLoad=True,
    )
    camera = cT.PrerequisiteInput(
        name="camera",
        doc="Camera geometry.",
        storageClass="Camera",
        dimensions=("instrument",),
        isCalibration=True,
    )
    ptc = _calib("ptc", "PhotonTransferCurveDataset", "Photon transfer curve.")
    bias = _calib("bias", "ExposureF", "Combined bias.", deferLoad=True)
    dark = _calib("dark", "ExposureF", "Combined dark.", deferLoad=True)
    flats = _calib("flat", "ExposureF", "Combined flats.",
                   dimensions=("instrument", "detector", "physical_filter"), multiple=True, deferLoad=True)
    linearizer = _calib("linearizer", "Linearizer", "Linearizer.")
    cti = _calib("cti", "IsrCalib", "Deferred charge calibration.")
    crosstalk = _calib("crosstalk", "CrosstalkCalib", "Crosstalk coefficients.")
    defects = _calib("defects", "Defects", "Defect list.")
    electroBf = _calib("electroBfDistortionMatrix", "IsrCalib", "Electrostatic BF distortion matrix.")

    outputTable = cT.Output(
        name="verifyCalibSummaryDet",
        doc="Per-amplifier calibration summary for one detector.",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "detector"),
    )


class CpVerifyCalibSummaryConfig(pipeBase.PipelineTaskConfig,
                                 pipelineConnections=CpVerifyCalibSummaryConnections):
    darkTime = pexConfig.Field(
        dtype=float,
        doc="Dark time (s) used for the noise a dark adds to an image.",
        default=31.0,
    )


class CpVerifyCalibSummaryTask(pipeBase.PipelineTask):
    """Summarize every calibration of one detector, one row per amp.

    The columns are described in ``lsst.cp.verify.summarize``. Inputs
    that are missing are left out of the table.
    """

    ConfigClass = CpVerifyCalibSummaryConfig
    _DefaultName = "cpVerifyCalibSummary"

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        inputs = butlerQC.get(inputRefs)
        inputs.pop("exposure")
        provenance = {}
        for name in ("ptc", "bias", "dark", "linearizer", "cti", "crosstalk", "defects", "electroBf"):
            ref = getattr(inputRefs, name, None)
            if ref:
                provenance[ref.datasetType.name] = {"run": ref.run, "id": str(ref.id)}
        flats = {}
        for ref, handle in zip(inputRefs.flats, inputs.pop("flats")):
            band = ref.dataId["physical_filter"].split("_")[0]
            if band in BANDS:
                flats[band] = handle
                provenance[f"flat_{band}"] = {"run": ref.run, "id": str(ref.id)}

        detectorId = outputRefs.outputTable.dataId["detector"]
        outputs = self.run(detector=inputs.pop("camera")[detectorId], flats=flats, **inputs)
        outputs.outputTable.meta["provenance"] = provenance
        butlerQC.put(outputs, outputRefs)

    def run(self, detector, ptc=None, bias=None, dark=None, flats=None, linearizer=None, cti=None,
            crosstalk=None, defects=None, electroBf=None):
        """Summarize the calibrations of one detector.

        Parameters
        ----------
        detector : `lsst.afw.cameraGeom.Detector`
            Detector geometry.
        ptc : `lsst.ip.isr.PhotonTransferCurveDataset`, optional
            Photon transfer curve; its read noise is needed for the
            bias and dark ``noiseAdded`` columns.
        bias, dark : `lsst.daf.butler.DeferredDatasetHandle`, optional
            Combined bias and dark.
        flats : `dict` [`str`, `lsst.daf.butler.DeferredDatasetHandle`], \
                optional
            Combined flats keyed by band.
        linearizer : `lsst.ip.isr.Linearizer`, optional
            Linearizer.
        cti : `lsst.ip.isr.DeferredChargeCalib`, optional
            Deferred charge calibration.
        crosstalk : `lsst.ip.isr.CrosstalkCalib`, optional
            Crosstalk coefficients.
        defects : `lsst.ip.isr.Defects`, optional
            Defect list.
        electroBf : \
                `lsst.ip.isr.ElectrostaticBrighterFatterDistortionMatrix`, \
                optional
            Electrostatic BF distortion matrix.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            ``outputTable``: one row per amplifier
            (`astropy.table.Table`).
        """
        amps = [amp.getName() for amp in detector]
        rows = {amp: {"detector": detector.getId(), "amplifier": amp} for amp in amps}
        calibMeta = {}

        def add(summary):
            for amp in amps:
                rows[amp].update(summary[amp])

        readNoise = None
        if ptc is not None:
            add(summarizePtc(ptc))
            readNoise = ptc.noise
            calibMeta["ptc"] = self._calibMeta(ptc.getMetadata()) | {"fitType": ptc.ptcFitType}
        for handle, prefix, kind, scale in [(bias, "bias", "BIAS", 1.0),
                                            (dark, "dark", "DARK", self.config.darkTime)]:
            if handle is not None:
                exposure = handle.get()
                add(summarizeImage(exposure, detector, prefix, kind, readNoise, scale))
                calibMeta[prefix] = self._calibMeta(exposure.getMetadata())
        for band, handle in (flats or {}).items():
            exposure = handle.get()
            add(summarizeImage(exposure, detector, f"flat_{band}", "FLAT"))
            calibMeta[f"flat_{band}"] = self._calibMeta(exposure.getMetadata())
        for calib, prefix, summarize in [(linearizer, "linearizer", summarizeLinearizer),
                                         (cti, "cti", summarizeCti)]:
            if calib is not None:
                add(summarize(calib))
                calibMeta[prefix] = self._calibMeta(calib.getMetadata())
        for calib, prefix, summarize in [(crosstalk, "crosstalk", summarizeCrosstalk),
                                         (defects, "defects", summarizeDefects),
                                         (electroBf, "electroBfDistortionMatrix", summarizeElectroBf)]:
            if calib is not None:
                add(summarize(calib, detector))
                calibMeta[prefix] = self._calibMeta(calib.getMetadata())

        # Arrays can differ in length between amplifiers (e.g. linearizer
        # coefficients), so each row is padded by stackTables.
        table = stackTables([Table(rows=[row]) for row in rows.values()])
        table.meta["calibs"] = calibMeta
        return pipeBase.Struct(outputTable=table)

    @staticmethod
    def _calibMeta(metadata):
        return {
            "calibDate": metadata.get("CALIBDATE", metadata.get("CALIB_CREATION_DATETIME")),
            "seqfile": metadata.get("SEQFILE"),
            "nInputs": metadata.get("LSST BUTLER N_INPUTS"),
        }


class CpVerifyCalibSummaryMergeConnections(pipeBase.PipelineTaskConnections,
                                           dimensions=("instrument",)):
    inputTables = cT.Input(
        name="verifyCalibSummaryDet",
        doc="Per-detector calibration summaries.",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "detector"),
        multiple=True,
        deferLoad=True,
    )
    outputTable = cT.Output(
        name="verifyCalibSummary",
        doc="Per-amplifier calibration summary for every detector.",
        storageClass="ArrowAstropy",
        dimensions=("instrument",),
    )


class CpVerifyCalibSummaryMergeConfig(pipeBase.PipelineTaskConfig,
                                      pipelineConnections=CpVerifyCalibSummaryMergeConnections):
    pass


class CpVerifyCalibSummaryMergeTask(pipeBase.PipelineTask):
    """Stack the per-detector summaries into ``verifyCalibSummary``.

    The metadata holds, per calibration type, the run, calibration date,
    sequencer file and number of inputs, plus the dataset ID used for
    every detector.
    """

    ConfigClass = CpVerifyCalibSummaryMergeConfig
    _DefaultName = "cpVerifyCalibSummaryMerge"

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        handles = butlerQC.get(inputRefs.inputTables)
        outputs = self.run([handle.get(parameters=KEEP_META) for handle in handles])
        butlerQC.put(outputs, outputRefs)

    def run(self, inputTables):
        """Stack the per-detector summaries.

        Parameters
        ----------
        inputTables : `list` [`astropy.table.Table`]
            Per-detector summaries.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            ``outputTable``: the stacked summary
            (`astropy.table.Table`).
        """
        inputTables = sorted(inputTables, key=lambda t: t["detector"][0])
        calibs = {}
        ids = {}
        for table in inputTables:
            detector = int(table["detector"][0])
            for name, info in table.meta["provenance"].items():
                calibs.setdefault(name, {"run": info["run"]} | table.meta["calibs"].get(name, {}))
                ids.setdefault(name, {})[detector] = info["id"]
        stacked = stackTables(inputTables)
        stacked.meta = {"schemaVersion": SCHEMA_VERSION, "calibs": calibs, "ids": ids}
        return pipeBase.Struct(outputTable=stacked)
