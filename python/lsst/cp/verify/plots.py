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
"""Figures made from ``verifyCalibSummary`` and ``verifyCalibStats``.

Focal-plane figures take one value per amplifier; detail figures take
the summary rows of one detector. Every figure of a given kind uses
the same axis limits so detectors can be compared by eye.
"""

__all__ = [
    "DETAIL_PLOTS",
    "FOCAL_PLANE_STATS",
    "focalPlaneFigure",
    "detailFigure",
    "focalPlaneExtent",
]

import warnings

import matplotlib
import numpy as np
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm, Normalize, SymLogNorm
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullFormatter

import lsst.geom
from lsst.afw.cameraGeom import FOCAL_PLANE, PIXELS
from lsst.ip.isr import PhotonTransferCurveDataset

from .summarize import COV_LAGS, HIST_RANGES

BAD_COLOR = "#fcd4d4"
TURNOFF = dict(color="tab:green", linestyle="--", alpha=0.6)
ZERO = dict(color="k", linestyle="--", alpha=0.4)
FP_HALF_WIDTH = 325  # mm

matplotlib.rcParams.update({
    "font.family": "serif",
    "font.serif": ["cmr10"],
    "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True,
    "axes.formatter.limits": (-3, 4),
    "axes.unicode_minus": False,
    "font.size": 14,
    "axes.labelsize": 16,
    "figure.labelsize": 20,
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 12,
    "lines.linewidth": 1.5,
})


def _noiseResidual(t):
    mask = np.asarray(t["ptc_expIdMask"], dtype=bool)
    noiseList = np.where(mask, t["ptc_noiseList"], np.nan)
    with warnings.catch_warnings():
        # Bad amplifiers have no used pairs; their value is NaN.
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(noiseList, axis=1)*t["ptc_gain"]/t["ptc_noise"] - 1


# Focal-plane statistics: label, color range (None for the 1-99
# percentile range), color map, and the per-amp values from the summary.
FOCAL_PLANE_STATS = {
    "bias_median": ("Bias median (electron)", (-1, 1), "RdBu_r", lambda t: t["bias_median"]),
    "bias_sigma": ("Bias robust sigma (electron)", None, "viridis", lambda t: t["bias_sigma"]),
    "dark_median": ("Dark median (electron/s)", None, "viridis", lambda t: t["dark_median"]),
    "defects_percent": ("Defect pixels (%)", None, "viridis", lambda t: 100*t["defects_frac"]),
    "ptc_gain": ("Gain (electron/adu)", None, "viridis", lambda t: t["ptc_gain"]),
    "ptc_gain_residual": ("Gain unadjusted / gain - 1", (-0.01, 0.01), "RdBu_r",
                          lambda t: t["ptc_gainUnadjusted"]/t["ptc_gain"] - 1),
    "ptc_noise": (r"$n_{00}$ (electron)", (4, 15), "viridis", lambda t: t["ptc_noise"]),
    "ptc_noise_residual": ("Overscan residual sigma / noise - 1", (-0.15, 0.15), "RdBu_r", _noiseResidual),
    "ptc_n01": (r"$n_{01}$ (electron$^2$)", (0, 10), "viridis", lambda t: t["ptc_noiseMatrix"][:, 1]),
    "ptc_n10": (r"$n_{10}$ (electron$^2$)", (0, 60), "viridis",
                lambda t: t["ptc_noiseMatrix"][:, int(np.sqrt(t["ptc_noiseMatrix"].shape[1]))]),
    "ptc_a00": (r"$a_{00}$ (1/electron)", None, "viridis", lambda t: t["ptc_aMatrix"][:, 0]),
    "ptc_turnoff": ("PTC turnoff (electron)", None, "viridis", lambda t: t["ptc_turnoff"]*t["ptc_gain"]),
    "linearizer_turnoff": ("Linearity turnoff (adu)", None, "viridis", lambda t: t["linearizer_turnoff"]),
    "cti_global": ("Global serial CTI", (0, 1e-5), "viridis", lambda t: t["cti_global"]),
    "cti_turnoff": ("Serial CTI turnoff (electron)", None, "viridis", lambda t: t["cti_serialTurnoff"]),
}


def _addColorbar(fig, mappable, label, **kwargs):
    """Add a colorbar with five ticks evenly spaced in color."""
    colorbar = fig.colorbar(mappable, label=label, **kwargs)
    ticks = mappable.norm.inverse(np.linspace(0, 1, 5))
    colorbar.set_ticks(ticks)
    if not isinstance(mappable.norm, LogNorm):
        colorbar.set_ticklabels([f"{t:.3g}" for t in ticks])
    colorbar.minorticks_off()
    return colorbar


def focalPlaneExtent(detector, box):
    """Return the focal plane ``(x0, y0, x1, y1)`` (mm) of a pixel box.

    Parameters
    ----------
    detector : `lsst.afw.cameraGeom.Detector`
        Detector the box belongs to.
    box : `lsst.geom.Box2I`
        Pixel box.

    Returns
    -------
    extent : `tuple` [`float`]
        Lower-left and upper-right corners in mm.
    """
    corners = detector.getTransform(PIXELS, FOCAL_PLANE).applyForward(lsst.geom.Box2D(box).getCorners())
    xs, ys = [c.getX() for c in corners], [c.getY() for c in corners]
    return min(xs), min(ys), max(xs), max(ys)


def focalPlaneFigure(camera, detectors, amplifiers, values, label, vRange=None, cmapName="viridis",
                     failed=None):
    """Plot a focal-plane map and a per-detector-type histogram.

    Parameters
    ----------
    camera : `lsst.afw.cameraGeom.Camera`
        Camera geometry.
    detectors : `numpy.ndarray` [`int`]
        Detector ID of each value.
    amplifiers : `numpy.ndarray` [`str`]
        Amplifier name of each value.
    values : `numpy.ndarray` [`float`]
        One value per amplifier.
    label : `str`
        Axis and colorbar label, with units.
    vRange : `tuple` [`float`], optional
        Color range; the 1-99 percentile range if not given. Ranges that
        span zero are made symmetric.
    cmapName : `str`, optional
        Matplotlib color map.
    failed : `numpy.ndarray` [`bool`], optional
        Amplifiers outlined in red.

    Returns
    -------
    fig : `matplotlib.figure.Figure`
        The figure.
    """
    values = np.asarray(values, dtype=float)
    vMin, vMax = vRange or np.nanpercentile(values, [1, 99])
    if vMin < 0 < vMax:
        vMax = max(-vMin, vMax)
        vMin = -vMax

    fig = Figure(figsize=(18, 8), layout="constrained")
    fig.get_layout_engine().set(wspace=0.12)
    fpAx, histAx = fig.subplots(1, 2, width_ratios=(1.1, 1))

    for det in camera:
        boxes = [focalPlaneExtent(det, amp.getBBox()) for amp in det]
        fpAx.add_collection(PatchCollection(
            [Rectangle((x0, y0), x1 - x0, y1 - y0) for x0, y0, x1, y1 in boxes],
            facecolor="#f2f2f2", edgecolor="#cccccc", linewidth=0.3))
    patches = []
    for det, amp in zip(detectors, amplifiers):
        x0, y0, x1, y1 = focalPlaneExtent(camera[int(det)], camera[int(det)][str(amp)].getBBox())
        patches.append(Rectangle((x0, y0), x1 - x0, y1 - y0))
    cmap = matplotlib.colormaps[cmapName].with_extremes(bad="#999999")
    collection = PatchCollection(patches, cmap=cmap, norm=Normalize(vMin, vMax))
    collection.set_array(values)
    fpAx.add_collection(collection)
    if failed is not None and np.any(failed):
        fpAx.add_collection(PatchCollection([p for p, f in zip(patches, failed) if f], facecolor="none",
                                            edgecolor="tab:red", linewidth=1.0))
    _addColorbar(fig, collection, label, cax=fpAx.inset_axes([1.03, 0, 0.04, 1]))
    fpAx.set(xlim=(-FP_HALF_WIDTH, FP_HALF_WIDTH), ylim=(-FP_HALF_WIDTH, FP_HALF_WIDTH), aspect="equal",
             xlabel="x (mm)", ylabel="y (mm)")

    types = np.array([camera[int(d)].getPhysicalType() for d in detectors])
    bins = np.linspace(vMin, vMax, 61)
    centers = 0.5*(bins[1:] + bins[:-1])
    for i, detType in enumerate(np.unique(types)):
        typeValues = values[(types == detType) & np.isfinite(values)]
        if len(typeValues) == 0:
            continue
        counts, _ = np.histogram(np.clip(typeValues, vMin, vMax), bins=bins)
        mean, mode = typeValues.mean(), centers[np.argmax(counts)]
        histAx.stairs(counts, bins, color=f"C{i}",
                      label=f"{detType} (N={len(typeValues)}): mean {mean:.3g}, mode {mode:.3g}")
        histAx.axvline(mean, color=f"C{i}", linestyle="-", alpha=0.7)
        histAx.axvline(mode, color=f"C{i}", linestyle=":", alpha=0.9)
    histAx.plot([], [], color="gray", linestyle="-", label="mean")
    histAx.plot([], [], color="gray", linestyle=":", label="mode")
    histAx.set(yscale="log", xlim=(vMin, vMax), xlabel=label, ylabel="Amplifiers")
    histAx.set_ylim(0.8, max(10, 2*histAx.get_ylim()[1]))
    histAx.yaxis.set_minor_formatter(NullFormatter())
    histAx.legend(loc="upper right")
    return fig


def _ampFigure(rows, xlabel, ylabel):
    """Make a 4x4 grid of axes, one per amplifier, with shared axes."""
    fig = Figure(figsize=(12, 12), layout="constrained")
    axes = fig.subplots(4, 4, sharex=True, sharey=True).ravel()
    fig.supxlabel(xlabel)
    fig.supylabel(ylabel)
    for ax in axes[len(rows):]:
        ax.set_visible(False)
    for row, ax in zip(rows, axes):
        ax.text(0.96, 0.96, row["amplifier"], transform=ax.transAxes, ha="right", va="top",
                fontweight="bold")
        if "ptc_isBad" in row.colnames and row["ptc_isBad"]:
            ax.set_facecolor(BAD_COLOR)
    return fig, axes


def _histFigure(rows, prefix, xlabel):
    histRange = HIST_RANGES[prefix.split("_")[0]]
    counts = np.asarray(rows[f"{prefix}_hist"])
    bins = np.linspace(*histRange, counts.shape[1] + 1)
    fig = Figure(figsize=(10, 8), layout="constrained")
    ax = fig.subplots()
    colors = matplotlib.colormaps["tab20"](np.linspace(0, 1, len(rows)))
    for row, ampCounts, color in zip(rows, counts, colors):
        ax.stairs(ampCounts, bins, color=color, label=f"{row['amplifier']}: {row[f'{prefix}_median']:+.2e}")
    ax.axvline(0 if prefix in ("bias", "dark") else 1, **ZERO)
    ax.set(yscale="log", xlim=histRange, ylim=(0.8, 1e10), xlabel=xlabel, ylabel="Pixels")
    ax.legend(title="Median", loc="upper center", ncol=2, fontsize=11, framealpha=1, edgecolor="none")
    return fig


def _ptcModel(row, fitType, means):
    side = int(np.sqrt(len(row["ptc_aMatrix"])))
    amp = row["amplifier"]
    ptc = PhotonTransferCurveDataset(ampNames=[amp], ptcFitType=fitType, covMatrixSide=side,
                                     covMatrixSideFullCovFit=side)
    ptc.gain[amp] = row["ptc_gain"]
    ptc.aMatrix[amp] = np.reshape(row["ptc_aMatrix"], (side, side))
    ptc.bMatrix[amp] = np.reshape(row["ptc_bMatrix"], (side, side))
    ptc.noiseMatrix[amp] = np.reshape(row["ptc_noiseMatrix"], (side, side))
    return ptc.evalPtcModel(means)[amp]


def _ptcPanels(rows, fitType, ylabel, ylim, quantity, xlim=(0, 1e5)):
    """Plot one PTC quantity against signal for every amplifier.

    ``quantity(means, cov, model)`` returns the data and model curves
    for pairs sorted by signal; ``model`` is None when it cannot be
    evaluated.
    """
    fig, axes = _ampFigure(rows, "Signal (adu)", ylabel)
    for row, ax in zip(rows, axes):
        means = np.asarray(row["ptc_rawMeans"])
        order = np.argsort(means)[np.isfinite(np.sort(means))]
        means = means[order]
        mask = np.asarray(row["ptc_expIdMask"], dtype=bool)[order]
        cov = np.asarray(row["ptc_covariances"])[order]
        model = _ptcModel(row, fitType, means) if fitType == "FULLCOVARIANCE" else None
        data, modelCurve = quantity(means, cov, model)
        ax.scatter(means[mask], data[mask], s=4)
        ax.scatter(means[~mask], data[~mask], s=4, color="0.7")
        if modelCurve is not None:
            ax.plot(means, modelCurve, color="tab:orange")
        ax.axvline(row["ptc_turnoff"], **TURNOFF)
        ax.axhline(0, **ZERO)
    axes[0].set(xlim=xlim, ylim=ylim)
    return fig


def _lag(i, j):
    return COV_LAGS.index((i, j))


def _residual(i, j):
    def quantity(means, cov, model):
        if model is None:
            return np.full(len(means), np.nan), None
        return cov[:, _lag(i, j)]/model[:, i, j] - 1, None
    return quantity


def _overMean(i, j):
    def quantity(means, cov, model):
        return cov[:, _lag(i, j)]/means, None if model is None else model[:, i, j]/means
    return quantity


def _ptcCurve(means, cov, model):
    return cov[:, _lag(0, 0)], None if model is None else model[:, 0, 0]


def _noiseMatrixFigure(rows):
    fig, axes = _ampFigure(rows, "Serial lag (pixel)", "Parallel lag (pixel)")
    side = int(np.sqrt(len(rows["ptc_noiseMatrix"][0])))
    for row, ax in zip(rows, axes):
        image = ax.imshow(np.reshape(row["ptc_noiseMatrix"], (side, side)), origin="lower",
                          norm=SymLogNorm(1, vmin=0, vmax=225))
    _addColorbar(fig, image, r"$n_{ij}$ (electron$^2$)", ax=list(axes[:len(rows)]))
    return fig


def _linearizerCurve(rows):
    fig, axes = _ampFigure(rows, "Input abscissa", "Input ordinate (adu)")
    for row, ax in zip(rows, axes):
        mask = np.asarray(row["linearizer_mask"], dtype=bool)
        ax.scatter(np.asarray(row["linearizer_abscissa"])[mask], np.asarray(row["linearizer_ordinate"])[mask],
                   s=4)
        ax.axhline(row["linearizer_turnoff"], **TURNOFF)
        if row["linearizer_isAbsRefAmp"]:
            ax.text(0.96, 0.86, "reference", transform=ax.transAxes, ha="right", va="top")
    axes[0].set(xlim=(0, 1.2e5), ylim=(0, 1.2e5))
    return fig


def _linearizerResidual(rows):
    fig, axes = _ampFigure(rows, "Input ordinate (adu)", "Fit residual / input ordinate")
    for row, ax in zip(rows, axes):
        mask = np.asarray(row["linearizer_mask"], dtype=bool)
        ordinate = np.asarray(row["linearizer_ordinate"])[mask]
        ax.scatter(ordinate, np.asarray(row["linearizer_fitResiduals"])[mask]/ordinate, s=4)
        ax.axhline(0, **ZERO)
        ax.axvline(row["linearizer_turnoff"], **TURNOFF)
    axes[0].set(xlim=(0, 1.2e5), ylim=(-3e-4, 3e-4))
    return fig


def _ctiFigure(rows):
    fig, axes = _ampFigure(rows, "Signal (electron)", "Serial EPER")
    for row, ax in zip(rows, axes):
        ax.scatter(row["cti_signals"], row["cti_serialEper"], s=4)
        ax.axhline(row["cti_global"], color="tab:orange", linestyle="--")
        ax.axhline(5e-6, color="tab:red", alpha=0.4)
        ax.axvline(row["cti_serialTurnoff"], **TURNOFF)
    axes[0].set(yscale="log", xlim=(0, 2e5), ylim=(1e-7, 1e-5))
    return fig


def _defectsFigure(rows, detector):
    fig = Figure(figsize=(8, 8), layout="constrained")
    ax = fig.subplots()
    boxes = {tuple(b) for row in rows for b in np.asarray(row["defects_boxes"]) if b[2] > 0}
    for amp in detector:
        box = amp.getBBox()
        ax.add_patch(Rectangle((box.getMinX(), box.getMinY()), box.getWidth(), box.getHeight(),
                               fill=False, edgecolor="gray"))
        ax.text(box.getCenterX(), box.getCenterY(), amp.getName(), ha="center", va="center", color="gray")
    ax.add_collection(PatchCollection([Rectangle((x0, y0), w, h) for x0, y0, w, h in boxes],
                                      facecolor="tab:red", edgecolor="tab:red", linewidth=0.5))
    detBox = detector.getBBox()
    ax.set(xlim=(0, detBox.getWidth()), ylim=(0, detBox.getHeight()), aspect="equal",
           xlabel="x (pixel)", ylabel="y (pixel)")
    ax.text(0.02, 1.01, f"{len(boxes)} defects", transform=ax.transAxes)
    return fig


DETAIL_PLOTS = {
    "ptc_curve": ("ptc_gain", lambda r, d, f: _ptcPanels(r, f, r"$C_{00}$ (adu$^2$)", (0, 6e4), _ptcCurve,
                                                         xlim=(0, 1.5e5))),
    "ptc_c00_residual": ("ptc_gain", lambda r, d, f: _ptcPanels(r, f, r"$C_{00} / C_{00}^{model} - 1$",
                                                                (-0.025, 0.025), _residual(0, 0))),
    "ptc_c01_residual": ("ptc_gain", lambda r, d, f: _ptcPanels(r, f, r"$C_{01} / C_{01}^{model} - 1$",
                                                                (-1, 1), _residual(0, 1))),
    "ptc_c10_residual": ("ptc_gain", lambda r, d, f: _ptcPanels(r, f, r"$C_{10} / C_{10}^{model} - 1$",
                                                                (-2, 2), _residual(1, 0))),
    "ptc_c00_over_mean": ("ptc_gain", lambda r, d, f: _ptcPanels(r, f, r"$C_{00} / \mu$", (0.4, 0.8),
                                                                 _overMean(0, 0))),
    "ptc_c01_over_mean": ("ptc_gain", lambda r, d, f: _ptcPanels(r, f, r"$C_{01} / \mu$", (-0.01, 0.05),
                                                                 _overMean(0, 1))),
    "ptc_c10_over_mean": ("ptc_gain", lambda r, d, f: _ptcPanels(r, f, r"$C_{10} / \mu$", (-0.01, 0.02),
                                                                 _overMean(1, 0))),
    "ptc_noise_matrix": ("ptc_gain", lambda r, d, f: _noiseMatrixFigure(r)),
    "linearizer_curve": ("linearizer_turnoff", lambda r, d, f: _linearizerCurve(r)),
    "linearizer_residual": ("linearizer_turnoff", lambda r, d, f: _linearizerResidual(r)),
    "cti_serial_eper": ("cti_global", lambda r, d, f: _ctiFigure(r)),
    "defects_map": ("defects_frac", lambda r, d, f: _defectsFigure(r, d)),
    "bias_hist": ("bias_hist", lambda r, d, f: _histFigure(r, "bias", "Bias (electron)")),
    "dark_hist": ("dark_hist", lambda r, d, f: _histFigure(r, "dark", "Dark current (electron/s)")),
    **{f"flat_{b}_hist": (f"flat_{b}_hist",
                          lambda r, d, f, b=b: _histFigure(r, f"flat_{b}", f"Flat value ({b})"))
       for b in "ugrizy"},
}


def detailFigure(name, rows, detector, fitType=None):
    """Make one detail figure for a detector.

    Parameters
    ----------
    name : `str`
        Figure name, a key of `DETAIL_PLOTS`.
    rows : `astropy.table.Table`
        Summary rows of the detector.
    detector : `lsst.afw.cameraGeom.Detector`
        Detector geometry.
    fitType : `str`, optional
        PTC fit type, needed for the covariance model curves.

    Returns
    -------
    fig : `matplotlib.figure.Figure` or `None`
        The figure, or `None` if the needed columns are missing.
    """
    column, make = DETAIL_PLOTS[name]
    if column not in rows.colnames:
        return None
    return make(rows, detector, fitType)
