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
"""Per-amplifier summaries of calibration products.

Each ``summarize*`` function takes one calibration and returns a
dictionary keyed by amplifier name, holding the ``<calib>_<stat>``
columns of the ``verifyCalibSummary`` table for that calibration.
"""

__all__ = [
    "COV_LAGS",
    "HIST_BINS",
    "HIST_RANGES",
    "LINEARIZER_COEFFS",
    "noiseAdded",
    "summarizeCrosstalk",
    "summarizeCti",
    "summarizeDefects",
    "summarizeElectroBf",
    "summarizeImage",
    "summarizeLinearizer",
    "summarizePtc",
]

import numpy as np

# Covariance lags (i, j) with i + j <= 2, enough for every PTC plot and
# the covariance tests; the full set stays in the ptc dataset.
COV_LAGS = [(0, 0), (0, 1), (1, 0), (1, 1), (0, 2), (2, 0)]
# Linearizer coefficient arrays are padded to this length.
LINEARIZER_COEFFS = 160
HIST_BINS = 100
HIST_RANGES = {"bias": (-5.0, 5.0), "dark": (-0.25, 0.25), "flat": (0.8, 1.2)}
PERCENTILES = {"min": "0.0", "p05": "5.0", "p16": "16.0", "median": "50.0",
               "p84": "84.0", "p95": "95.0", "max": "100.0"}


def noiseAdded(sigma, readNoise, scale=1.0):
    """Return the fractional noise increase from subtracting a calib.

    Parameters
    ----------
    sigma : `float`
        Pixel scatter of the calibration.
    readNoise : `float`
        Read noise, in the same units as ``scale*sigma``.
    scale : `float`, optional
        Factor applied to ``sigma``, e.g. the dark time for a dark.

    Returns
    -------
    added : `float`
        ``sqrt(1 + (scale*sigma/readNoise)**2) - 1``.
    """
    return np.sqrt(1 + (scale*sigma/readNoise)**2) - 1


def summarizePtc(ptc):
    """Summarize a photon transfer curve.

    Parameters
    ----------
    ptc : `lsst.ip.isr.PhotonTransferCurveDataset`
        PTC to summarize.

    Returns
    -------
    summary : `dict` [`str`, `dict`]
        Columns keyed by amplifier name.
    """
    lagI = [i for i, _ in COV_LAGS]
    lagJ = [j for _, j in COV_LAGS]
    summary = {}
    for amp in ptc.ampNames:
        covariances = np.asarray(ptc.covariances[amp])
        summary[amp] = {
            "ptc_gain": ptc.gain[amp],
            "ptc_gainUnadjusted": ptc.gainUnadjusted[amp],
            "ptc_noise": ptc.noise[amp],
            "ptc_turnoff": ptc.ptcTurnoff[amp],
            "ptc_rolloff": ptc.ptcRolloff[amp],
            "ptc_rolloffTau": ptc.ptcRolloffTau[amp],
            "ptc_isBad": amp in ptc.badAmps,
            "ptc_aMatrix": np.ravel(ptc.aMatrix[amp]),
            "ptc_bMatrix": np.ravel(ptc.bMatrix[amp]),
            "ptc_noiseMatrix": np.ravel(ptc.noiseMatrix[amp]),
            "ptc_rawMeans": np.asarray(ptc.rawMeans[amp], dtype=float),
            "ptc_expIdMask": np.asarray(ptc.expIdMask[amp], dtype=bool),
            "ptc_gainList": np.asarray(ptc.gainList[amp], dtype=float),
            "ptc_noiseList": np.asarray(ptc.noiseList[amp], dtype=float),
            "ptc_covariances": covariances[:, lagI, lagJ],
        }
    return summary


def summarizeLinearizer(linearizer):
    """Summarize a linearizer.

    Parameters
    ----------
    linearizer : `lsst.ip.isr.Linearizer`
        Linearizer to summarize.

    Returns
    -------
    summary : `dict` [`str`, `dict`]
        Columns keyed by amplifier name.
    """
    summary = {}
    for amp, coeffs in linearizer.linearityCoeffs.items():
        padded = np.full(LINEARIZER_COEFFS, np.nan)
        padded[:len(coeffs)] = coeffs
        summary[amp] = {
            "linearizer_abscissa": np.asarray(linearizer.inputAbscissa[amp], dtype=float),
            "linearizer_ordinate": np.asarray(linearizer.inputOrdinate[amp], dtype=float),
            "linearizer_fitResiduals": np.asarray(linearizer.fitResiduals[amp], dtype=float),
            "linearizer_mask": np.asarray(linearizer.inputMask[amp], dtype=bool),
            "linearizer_coeffs": padded,
            "linearizer_turnoff": linearizer.linearityTurnoff[amp],
            "linearizer_maxSignal": linearizer.linearityMaxSignal[amp],
            "linearizer_isAbsRefAmp": amp == linearizer.absoluteReferenceAmplifier,
        }
    return summary


def summarizeCti(cti):
    """Summarize a deferred charge calibration.

    Parameters
    ----------
    cti : `lsst.ip.isr.DeferredChargeCalib`
        Calibration to summarize.

    Returns
    -------
    summary : `dict` [`str`, `dict`]
        Columns keyed by amplifier name.
    """
    return {
        amp: {
            "cti_global": cti.globalCti[amp],
            "cti_serialTurnoff": cti.serialCtiTurnoff[amp],
            "cti_signals": np.asarray(cti.signals[amp], dtype=float),
            "cti_serialEper": np.asarray(cti.serialEper[amp], dtype=float),
        }
        for amp in cti.globalCti
    }


def summarizeImage(exposure, detector, prefix, kind, readNoise=None, scale=1.0):
    """Summarize a combined bias, dark or flat.

    The distribution statistics come from the ``LSST CALIB <KIND> <amp>
    DISTRIBUTION`` header keys written by cp_pipe; only the histogram
    reads pixels.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        Combined calibration.
    detector : `lsst.afw.cameraGeom.Detector`
        Detector geometry.
    prefix : `str`
        Column prefix, e.g. ``"bias"`` or ``"flat_r"``.
    kind : `str`
        Header calibration type: ``"BIAS"``, ``"DARK"`` or ``"FLAT"``.
    readNoise : `dict` [`str`, `float`], optional
        Read noise per amplifier; adds the ``noiseAdded`` column.
    scale : `float`, optional
        Factor applied to the scatter for ``noiseAdded``.

    Returns
    -------
    summary : `dict` [`str`, `dict`]
        Columns keyed by amplifier name.
    """
    metadata = exposure.getMetadata()
    histRange = HIST_RANGES[kind.lower()]
    summary = {}
    for amp in detector:
        name = amp.getName()
        pct = {k: metadata.get(f"LSST CALIB {kind} {name} DISTRIBUTION {q}-PCT", np.nan)
               for k, q in PERCENTILES.items()}
        sigma = 0.5*(pct["p84"] - pct["p16"])
        values = exposure.image[amp.getBBox()].array
        counts, _ = np.histogram(values[np.isfinite(values)], bins=HIST_BINS, range=histRange)
        summary[name] = {
            f"{prefix}_median": pct["median"],
            f"{prefix}_sigma": sigma,
            f"{prefix}_p05": pct["p05"],
            f"{prefix}_p95": pct["p95"],
            f"{prefix}_min": pct["min"],
            f"{prefix}_max": pct["max"],
            f"{prefix}_hist": counts.astype(np.int32),
        }
        if readNoise is not None:
            summary[name][f"{prefix}_noiseAdded"] = noiseAdded(sigma, readNoise[name], scale)
    return summary


def summarizeElectroBf(matrix, detector):
    """Repeat the electrostatic BF fit parameters on every amplifier.

    Parameters
    ----------
    matrix : `lsst.ip.isr.ElectrostaticBrighterFatterDistortionMatrix`
        Calibration to summarize.
    detector : `lsst.afw.cameraGeom.Detector`
        Detector geometry.

    Returns
    -------
    summary : `dict` [`str`, `dict`]
        Columns keyed by amplifier name.
    """
    params = {f"ebf_{name}": float(value) for name, value in matrix.fitParams.items()}
    return {amp.getName(): dict(params) for amp in detector}


def summarizeCrosstalk(crosstalk, detector):
    """Store each amplifier's row of the crosstalk matrices.

    Parameters
    ----------
    crosstalk : `lsst.ip.isr.CrosstalkCalib`
        Calibration to summarize.
    detector : `lsst.afw.cameraGeom.Detector`
        Detector geometry.

    Returns
    -------
    summary : `dict` [`str`, `dict`]
        Columns keyed by amplifier name; invalid coefficients are NaN.
    """
    valid = np.asarray(crosstalk.coeffValid, dtype=bool)
    coeffs = np.where(valid, crosstalk.coeffs, np.nan)
    coeffsSqr = np.where(valid, crosstalk.coeffsSqr, np.nan)
    return {
        amp.getName(): {"crosstalk_coeffs": coeffs[i], "crosstalk_coeffsSqr": coeffsSqr[i]}
        for i, amp in enumerate(detector)
    }


def summarizeDefects(defects, detector):
    """Summarize a defect list per amplifier.

    Parameters
    ----------
    defects : `lsst.ip.isr.Defects`
        Defects to summarize.
    detector : `lsst.afw.cameraGeom.Detector`
        Detector geometry.

    Returns
    -------
    summary : `dict` [`str`, `dict`]
        Columns keyed by amplifier name: the masked fraction and the
        ``(x0, y0, width, height)`` of each overlapping defect, padded
        with -1 to the same number of boxes on every amplifier.
    """
    boxes = [defect.getBBox() for defect in defects]
    ampBoxes = {}
    fractions = {}
    for amp in detector:
        ampBox = amp.getBBox()
        mask = np.zeros((ampBox.getHeight(), ampBox.getWidth()), dtype=bool)
        overlapping = []
        for box in boxes:
            if not box.overlaps(ampBox):
                continue
            overlapping.append((box.getMinX(), box.getMinY(), box.getWidth(), box.getHeight()))
            clipped = box.clippedTo(ampBox)
            mask[clipped.getMinY() - ampBox.getMinY():clipped.getMaxY() - ampBox.getMinY() + 1,
                 clipped.getMinX() - ampBox.getMinX():clipped.getMaxX() - ampBox.getMinX() + 1] = True
        ampBoxes[amp.getName()] = overlapping
        fractions[amp.getName()] = mask.mean()

    nBoxes = max([len(b) for b in ampBoxes.values()] + [1])
    summary = {}
    for name, overlapping in ampBoxes.items():
        padded = np.full((nBoxes, 4), -1, dtype=np.int32)
        if overlapping:
            padded[:len(overlapping)] = overlapping
        summary[name] = {"defects_frac": fractions[name], "defects_boxes": padded}
    return summary
