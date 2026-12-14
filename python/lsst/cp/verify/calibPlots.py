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
"""Plot the calibrations in a collection and write an HTML report.

Detailed plots (one per detector) are written to
``images/{plotName}/{detectorName}.png`` and summary plots (focal plane
and histogram of a per-amplifier statistic) to
``images/summary/{statistic}.png``.  Every plot of a given type uses
the same axis limits so that detectors can be compared by eye.
"""

__all__ = ["main", "plotDetector", "plotSummary", "queryRefs"]

import argparse
import logging
import os
from collections import defaultdict
import multiprocessing

import matplotlib
import numpy as np
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm, Normalize, SymLogNorm
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullFormatter

import lsst.geom
from lsst.afw.cameraGeom import FOCAL_PLANE, PIXELS
from lsst.daf.butler import Butler

from .calibReport import writeReport

log = logging.getLogger(__name__)

DATASET_TYPES = ["bias", "dark", "flat", "defects", "ptc", "linearizer", "cti", "bfk"]
DPI = 100
BAD_COLOR = "#fcd4d4"
TURNOFF = dict(color="tab:green", linestyle="--", alpha=0.6)
ZERO = dict(color="k", linestyle="--", alpha=0.4)
# Detector edge (x, y) in pixels that cp_pipe marks as defects
# (cpMergeDefects nPixBorderLeftRight and nPixBorderUpDown for LSSTCam).
EDGE_BORDER = (8, 7)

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

# Summary statistics: label, color range (None for the 1-99 percentile
# range) and color map.  Ranges that span zero are made symmetric.
SUMMARY_STATS = {
    "bias_median": ("Bias median (electron)", (-1, 1), "RdBu_r"),
    "bias_noise": ("Bias robust sigma (electron)", None, "viridis"),
    "dark_median": ("Dark median (electron/s)", None, "viridis"),
    "defects_percent": ("Defect pixels excluding detector edge (%)", None, "viridis"),
    "ptc_gain": ("Gain (electron/adu)", None, "viridis"),
    "ptc_gain_residual": ("Gain unadjusted / gain - 1", (-0.01, 0.01), "RdBu_r"),
    "ptc_noise": (r"$n_{00}$ (electron)", (4, 15), "viridis"),
    "ptc_noise_residual": ("Overscan residual sigma / noise - 1", (-0.15, 0.15), "RdBu_r"),
    "ptc_n01": (r"$n_{01}$ (electron$^2$)", (0, 10), "viridis"),
    "ptc_n10": (r"$n_{10}$ (electron$^2$)", (0, 60), "viridis"),
    "ptc_a00": (r"$a_{00}$ (1/electron)", None, "viridis"),
    "ptc_turnoff": ("PTC turnoff (electron)", None, "viridis"),
    "linearizer_turnoff": ("Linearity turnoff (adu)", None, "viridis"),
    "cti_global": ("Global serial CTI", (0, 1e-5), "viridis"),
    "cti_turnoff": ("Serial CTI turnoff (electron)", None, "viridis"),
}

# Set by initWorker in each process.
butler = None
camera = None
outputDir = None


def initWorker(repo, instrument, output):
    global butler, camera, outputDir
    butler = Butler(repo)
    camera = butler.get("camera", instrument=instrument, collections=f"{instrument}/calib/unbounded")
    outputDir = output


def saveFigure(fig, name, det):
    path = os.path.join(outputDir, "images", name, f"{det.getName()}.png")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=DPI)


def ampFigure(det, xlabel, ylabel):
    """Make a 4x4 grid of axes, one per amplifier, with shared axes."""
    fig = Figure(figsize=(12, 12), layout="constrained")
    axes = fig.subplots(4, 4, sharex=True, sharey=True).ravel()
    fig.supxlabel(xlabel)
    fig.supylabel(ylabel)
    for ax in axes[len(det):]:
        ax.set_visible(False)
    ampAxes = {amp.getName(): ax for amp, ax in zip(det, axes)}
    for name, ax in ampAxes.items():
        ax.text(0.96, 0.96, name, transform=ax.transAxes, ha="right", va="top", fontweight="bold")
    return fig, ampAxes


def markBad(ax, text="bad"):
    ax.set_facecolor(BAD_COLOR)
    ax.text(0.96, 0.86, text, transform=ax.transAxes, ha="right", va="top", color="tab:red")


def addColorbar(fig, mappable, label, **kwargs):
    """Add a colorbar with five ticks evenly spaced in color."""
    colorbar = fig.colorbar(mappable, label=label, **kwargs)
    ticks = mappable.norm.inverse(np.linspace(0, 1, 5))
    colorbar.set_ticks(ticks)
    if not isinstance(mappable.norm, LogNorm):
        colorbar.set_ticklabels([f"{t:.3g}" for t in ticks])
    colorbar.minorticks_off()
    return colorbar


def histFigure(image, det, xlim, xlabel):
    """Plot per-amplifier pixel histograms on a single axis.

    The legend gives the mean and error on the mean of all finite
    pixels in each amplifier.
    """
    fig = Figure(figsize=(10, 8), layout="constrained")
    ax = fig.subplots()
    colors = matplotlib.colormaps["tab20"](np.linspace(0, 1, len(det)))
    for amp, color in zip(det, colors):
        values = image[amp.getBBox()].array
        values = values[np.isfinite(values)]
        error = values.std()/np.sqrt(values.size)
        counts, bins = np.histogram(values, bins=100, range=xlim)
        label = rf"{amp.getName()}: {values.mean():+.2e} $\pm$ {error:.1e}"
        ax.stairs(counts, bins, color=color, label=label)
    ax.axvline(0, **ZERO)
    ax.set(yscale="log", xlim=xlim, ylim=(0.8, 1e10), xlabel=xlabel, ylabel="Pixels")
    ax.legend(title=r"Mean $\pm$ error", loc="upper center", ncol=2, fontsize=11,
              framealpha=1, edgecolor="none")
    return fig


def robustStats(image, det):
    medians, sigmas = {}, {}
    for amp in det:
        values = image[amp.getBBox()].array
        q25, q50, q75 = np.nanpercentile(values, [25, 50, 75])
        medians[amp.getName()] = q50
        sigmas[amp.getName()] = 0.741*(q75 - q25)
    return medians, sigmas


def plotBias(bias, det):
    image = bias.image
    saveFigure(histFigure(image, det, (-5, 5), "Bias (electron)"), "bias_hist", det)
    medians, sigmas = robustStats(image, det)
    return {"bias_median": medians, "bias_noise": sigmas}


def plotDark(dark, det):
    image = dark.image
    saveFigure(histFigure(image, det, (-0.25, 0.25), "Dark current (electron/s)"), "dark_hist", det)
    medians, _ = robustStats(image, det)
    return {"dark_median": medians}


def plotBiasVsDark(bias, dark, det):
    fig, axes = ampFigure(det, "Bias (electron)", "Dark current x 30 s (electron)")
    xBins, yBins = np.linspace(-15, 15, 101), np.linspace(-30, 30, 101)
    for amp in det:
        box = amp.getBBox()
        counts, _, _ = np.histogram2d(bias.image[box].array.ravel(), 30*dark.image[box].array.ravel(),
                                      bins=(xBins, yBins))
        mesh = axes[amp.getName()].pcolormesh(xBins, yBins, counts.T, norm=LogNorm(1, 1e4), rasterized=True)
    addColorbar(fig, mesh, "Pixels", ax=list(axes.values()))
    saveFigure(fig, "bias_vs_dark", det)


def plotFlat(flat, det, physicalFilter):
    saveFigure(histFigure(flat.image, det, (0.8, 1.2), f"Flat value ({physicalFilter})"),
               f"flat_hist_{physicalFilter}", det)


def plotDefects(defects, det):
    fig = Figure(figsize=(8, 8), layout="constrained")
    ax = fig.subplots()
    boxes = [d.getBBox() for d in defects]
    detBox = det.getBBox()
    masked = np.zeros((detBox.getHeight(), detBox.getWidth()), dtype=bool)
    for b in boxes:
        masked[b.getMinY():b.getMaxY() + 1, b.getMinX():b.getMaxX() + 1] = True
    interior = np.zeros_like(masked)
    interior[EDGE_BORDER[1]:-EDGE_BORDER[1], EDGE_BORDER[0]:-EDGE_BORDER[0]] = True

    percents = {}
    for amp in det:
        box = amp.getBBox()
        ax.add_patch(Rectangle((box.getMinX(), box.getMinY()), box.getWidth(), box.getHeight(),
                               fill=False, edgecolor="gray"))
        ax.text(box.getCenterX(), box.getCenterY(), amp.getName(), ha="center", va="center", color="gray")
        region = box.getSlices()
        percents[amp.getName()] = 100*masked[region][interior[region]].mean()
    ax.add_collection(PatchCollection(
        [Rectangle((b.getMinX(), b.getMinY()), b.getWidth(), b.getHeight()) for b in boxes],
        facecolor="tab:red", edgecolor="tab:red", linewidth=0.5,
    ))
    ax.set(xlim=(0, detBox.getWidth()), ylim=(0, detBox.getHeight()), aspect="equal",
           xlabel="x (pixel)", ylabel="y (pixel)")
    ax.text(0.02, 1.01, f"{len(boxes)} defects", transform=ax.transAxes)
    saveFigure(fig, "defects_map", det)
    return {"defects_percent": percents}


def plotPtcPanels(ptc, det, name, ylabel, ylim, data, model=None, text=None, xlim=(0, 1e5)):
    """Plot one PTC quantity versus signal for every amplifier.

    ``data`` and ``model`` are functions of (ptc, ampName) returning
    (x, y) arrays; ``text`` returns an annotation string.
    """
    fig, axes = ampFigure(det, "Signal (adu)", ylabel)
    for amp, ax in axes.items():
        ax.scatter(*data(ptc, amp), s=4)
        if model:
            ax.plot(*model(ptc, amp), color="tab:orange")
        if text:
            ax.text(0.04, 0.96, text(ptc, amp), transform=ax.transAxes, va="top", fontsize=11)
        ax.axvline(ptc.ptcTurnoff[amp], **TURNOFF)
        ax.axhline(0, **ZERO)
        if amp in ptc.badAmps:
            markBad(ax)
    ax.set(xlim=xlim, ylim=ylim)
    saveFigure(fig, name, det)


def plotPtc(ptc, det):
    def cov(i, j):
        return lambda p, a: (p.finalMeans[a], p.covariances[a][:, i, j]/p.covariancesModel[a][:, i, j] - 1)

    def covOverMean(i, j):
        return lambda p, a: (p.rawMeans[a], p.covariances[a][:, i, j]/p.rawMeans[a])

    def modelOverMean(i, j):
        return lambda p, a: (p.finalMeans[a], p.covariancesModel[a][:, i, j]/p.finalMeans[a])

    def summary(p, a):
        return (f"gain: {p.gain[a]:.3f}\n" + rf"$n_{{00}}$: {p.noise[a]:.2f} el" + "\n"
                + rf"$a_{{00}}$: {p.aMatrix[a][0][0]*1e6:.2f}$\times10^{{-6}}$")

    plotPtcPanels(ptc, det, "ptc_curve", r"$C_{00}$ (adu$^2$)", (0, 6e4),
                  lambda p, a: (p.rawMeans[a], p.rawVars[a]),
                  lambda p, a: (p.finalMeans[a], p.finalModelVars[a]), summary, xlim=(0, 1.5e5))
    plotPtcPanels(ptc, det, "ptc_c00_residual", r"$C_{00} / C_{00}^{model} - 1$", (-0.025, 0.025), cov(0, 0))
    plotPtcPanels(ptc, det, "ptc_c01_residual", r"$C_{01} / C_{01}^{model} - 1$", (-1, 1), cov(0, 1))
    plotPtcPanels(ptc, det, "ptc_c10_residual", r"$C_{10} / C_{10}^{model} - 1$", (-2, 2), cov(1, 0))
    plotPtcPanels(ptc, det, "ptc_c00_over_mean", r"$C_{00} / \mu$", (0.4, 0.8),
                  covOverMean(0, 0), modelOverMean(0, 0))
    plotPtcPanels(ptc, det, "ptc_c01_over_mean", r"$C_{01} / \mu$", (-0.01, 0.05),
                  covOverMean(0, 1), modelOverMean(0, 1))
    plotPtcPanels(ptc, det, "ptc_c10_over_mean", r"$C_{10} / \mu$", (-0.01, 0.02),
                  covOverMean(1, 0), modelOverMean(1, 0))

    fig, axes = ampFigure(det, "Serial lag (pixel)", "Parallel lag (pixel)")
    for amp, ax in axes.items():
        image = ax.imshow(ptc.noiseMatrix[amp], origin="lower", norm=SymLogNorm(1, vmin=0, vmax=225))
    addColorbar(fig, image, r"$n_{ij}$ (electron$^2$)", ax=list(axes.values()))
    saveFigure(fig, "ptc_noise_matrix", det)

    amps = [amp.getName() for amp in det]
    return {
        "ptc_gain": {a: ptc.gain[a] for a in amps},
        "ptc_gain_residual": {a: ptc.gainUnadjusted[a]/ptc.gain[a] - 1 for a in amps},
        "ptc_noise": {a: ptc.noise[a] for a in amps},
        "ptc_noise_residual": {a: np.nanmedian(ptc.noiseList[a])*ptc.gain[a]/ptc.noise[a] - 1 for a in amps},
        "ptc_n01": {a: ptc.noiseMatrix[a][0][1] for a in amps},
        "ptc_n10": {a: ptc.noiseMatrix[a][1][0] for a in amps},
        "ptc_a00": {a: ptc.aMatrix[a][0][0] for a in amps},
        "ptc_turnoff": {a: ptc.ptcTurnoff[a]*ptc.gain[a] for a in amps},
    }


def plotLinearizer(lin, det):
    fig, axes = ampFigure(det, "Input abscissa", "Input ordinate (adu)")
    for amp, ax in axes.items():
        ax.scatter(lin.inputAbscissa[amp], lin.inputOrdinate[amp], s=4)
        ax.axhline(lin.linearityTurnoff[amp], **TURNOFF)
        if amp == lin.absoluteReferenceAmplifier:
            ax.text(0.96, 0.86, "reference", transform=ax.transAxes, ha="right", va="top")
    ax.set(xlim=(0, 1.2e5), ylim=(0, 1.2e5))
    saveFigure(fig, "linearizer_curve", det)

    fig, axes = ampFigure(det, "Input ordinate (adu)", "Fit residual / input ordinate")
    for amp, ax in axes.items():
        ax.scatter(lin.inputOrdinate[amp], lin.fitResiduals[amp]/lin.inputOrdinate[amp], s=4)
        ax.axhline(0, **ZERO)
        ax.axvline(lin.linearityTurnoff[amp], **TURNOFF)
    ax.set(xlim=(0, 1.2e5), ylim=(-3e-4, 3e-4))
    saveFigure(fig, "linearizer_residual", det)

    return {"linearizer_turnoff": {amp.getName(): float(lin.linearityTurnoff[amp.getName()]) for amp in det}}


def plotCti(cti, det):
    fig, axes = ampFigure(det, "Signal (electron)", "Serial EPER")
    for amp, ax in axes.items():
        ax.scatter(cti.signals[amp], cti.serialEper[amp], s=4)
        ax.axhline(cti.globalCti[amp], color="tab:orange", linestyle="--")
        ax.axhline(5e-6, color="tab:red", alpha=0.4)
        ax.axvline(cti.serialCtiTurnoff[amp], **TURNOFF)
        ax.text(0.04, 0.96, f"global CTI: {cti.globalCti[amp]:.2e}\nturnoff: {cti.serialCtiTurnoff[amp]:.0f}",
                transform=ax.transAxes, va="top", fontsize=11)
    ax.set(yscale="log", xlim=(0, 2e5), ylim=(1e-7, 1e-5))
    saveFigure(fig, "cti_serial_eper", det)

    amps = [amp.getName() for amp in det]
    return {
        "cti_global": {a: cti.globalCti[a] for a in amps},
        "cti_turnoff": {a: cti.serialCtiTurnoff[a] for a in amps},
    }


def plotBfk(bfk, det):
    fig, axes = ampFigure(det, "Offset (pixel)", "Kernel value")
    for amp, ax in axes.items():
        kernel = bfk.ampKernels[amp]
        center = kernel.shape[0]//2
        offsets = np.arange(kernel.shape[0]) - center
        ax.plot(offsets, kernel[center, :], drawstyle="steps-mid", label="serial")
        ax.plot(offsets, kernel[:, center], drawstyle="steps-mid", label="parallel")
        ax.axhline(0, **ZERO)
        if not bfk.valid[amp]:
            markBad(ax, "invalid")
    ax.set(ylim=(-2.5e-6, 0.25e-6))
    ax.legend(loc="lower left", fontsize=11)
    saveFigure(fig, "bfk_profile", det)


def plotDetector(detId, refs):
    """Make every detailed plot for one detector.

    Parameters
    ----------
    detId : `int`
        Detector id.
    refs : `list` [`lsst.daf.butler.DatasetRef`]
        Calibration datasets for this detector.

    Returns
    -------
    detId : `int`
        Detector id.
    stats : `dict` [`str`, `dict` [`str`, `float`]]
        Per-amplifier summary statistics, keyed by statistic name.
    """
    det = camera[detId]
    calibs = {}
    stats = {}
    for ref in refs:
        name = ref.datasetType.name
        calib = butler.get(ref)
        match name:
            case "bias":
                stats |= plotBias(calib, det)
            case "dark":
                stats |= plotDark(calib, det)
            case "flat":
                plotFlat(calib, det, ref.dataId["physical_filter"])
            case "defects":
                stats |= plotDefects(calib, det)
            case "ptc":
                stats |= plotPtc(calib, det)
            case "linearizer":
                stats |= plotLinearizer(calib, det)
            case "cti":
                stats |= plotCti(calib, det)
            case "bfk":
                plotBfk(calib, det)
        calibs[name] = calib
    if "bias" in calibs and "dark" in calibs:
        plotBiasVsDark(calibs["bias"], calibs["dark"], det)
    return detId, stats


def focalPlaneExtent(det, box):
    """Return the focal plane (x0, y0, x1, y1) in mm of a pixel box."""
    corners = det.getTransform(PIXELS, FOCAL_PLANE).applyForward(lsst.geom.Box2D(box).getCorners())
    xs, ys = [c.getX() for c in corners], [c.getY() for c in corners]
    return min(xs), min(ys), max(xs), max(ys)


def ampPatches(det):
    patches = {}
    for amp in det:
        x0, y0, x1, y1 = focalPlaneExtent(det, amp.getBBox())
        patches[amp.getName()] = Rectangle((x0, y0), x1 - x0, y1 - y0)
    return patches


def plotSummary(name, values, detTypes):
    """Plot a focal plane map and a histogram of one statistic.

    Parameters
    ----------
    name : `str`
        Statistic name, a key of ``SUMMARY_STATS``.
    values : `dict` [`int`, `dict` [`str`, `float`]]
        Statistic values keyed by detector id and amplifier name.
    detTypes : `dict` [`int`, `str`]
        Physical type of each detector.
    """
    label, vRange, cmapName = SUMMARY_STATS[name]
    flat = np.array([v for amps in values.values() for v in amps.values()], dtype=float)
    vMin, vMax = vRange or np.nanpercentile(flat, [1, 99])
    if vMin < 0 < vMax:
        vMax = max(-vMin, vMax)
        vMin = -vMax

    fig = Figure(figsize=(18, 8), layout="constrained")
    fig.get_layout_engine().set(wspace=0.12)
    fpAx, histAx = fig.subplots(1, 2, width_ratios=(1.1, 1))

    patches, colors = [], []
    for det in camera:
        detPatches = ampPatches(det)
        fpAx.add_collection(PatchCollection(detPatches.values(), facecolor="#f2f2f2", edgecolor="#cccccc",
                                            linewidth=0.3))
        for amp, value in values.get(det.getId(), {}).items():
            patches.append(detPatches[amp])
            colors.append(value)
    cmap = matplotlib.colormaps[cmapName].with_extremes(bad="#999999")
    collection = PatchCollection(patches, cmap=cmap, norm=Normalize(vMin, vMax))
    collection.set_array(np.array(colors, dtype=float))
    fpAx.add_collection(collection)
    addColorbar(fig, collection, label, cax=fpAx.inset_axes([1.03, 0, 0.04, 1]))
    fpAx.set(xlim=(-325, 325), ylim=(-325, 325), aspect="equal", xlabel="x (mm)", ylabel="y (mm)")

    bins = np.linspace(vMin, vMax, 61)
    centers = 0.5*(bins[1:] + bins[:-1])
    for i, detType in enumerate(sorted(set(detTypes[d] for d in values))):
        typeValues = np.array([v for d, amps in values.items() if detTypes[d] == detType
                               for v in amps.values()], dtype=float)
        typeValues = typeValues[np.isfinite(typeValues)]
        if len(typeValues) == 0:
            continue
        counts, _ = np.histogram(np.clip(typeValues, vMin, vMax), bins=bins)
        mean, mode = typeValues.mean(), centers[np.argmax(counts)]
        color = f"C{i}"
        histAx.stairs(counts, bins, color=color, linewidth=1.5,
                      label=f"{detType} (N={len(typeValues)}): mean {mean:.3g}, mode {mode:.3g}")
        histAx.axvline(mean, color=color, linestyle="-", alpha=0.7)
        histAx.axvline(mode, color=color, linestyle=":", alpha=0.9)
    histAx.plot([], [], color="gray", linestyle="-", label="mean")
    histAx.plot([], [], color="gray", linestyle=":", label="mode")
    histAx.set(yscale="log", xlim=(vMin, vMax), xlabel=label, ylabel="Amplifiers")
    histAx.set_ylim(0.8, max(10, 2*histAx.get_ylim()[1]))
    histAx.yaxis.set_minor_formatter(NullFormatter())
    histAx.legend(loc="upper right")

    path = os.path.join(outputDir, "images", "summary", f"{name}.png")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=DPI, bbox_inches="tight")


def queryRefs(butler, collection, detectors=None):
    """Find the calibration datasets in a collection, grouped by detector.

    The collection may be a run, chained or calibration collection, or
    a ticket prefix such as ``LSSTCam/calib/DM-12345`` whose runs are
    nested below it.  If a dataset appears more than once the one from
    the last run (sorted by name) is used.

    Parameters
    ----------
    butler : `lsst.daf.butler.Butler`
        Butler to query.
    collection : `str`
        Collection name or prefix, starting with the instrument name.
    detectors : `list` [`int`], optional
        Restrict to these detector ids.

    Returns
    -------
    refs : `dict` [`int`, `list` [`lsst.daf.butler.DatasetRef`]]
        Datasets keyed by detector id.
    """
    collections = butler.collections.query([collection, f"{collection}/*"])
    if not collections:
        raise RuntimeError(f"No collections match {collection}.")
    instrument = collection.split("/")[0]
    where = f"detector IN ({','.join(str(d) for d in detectors)})" if detectors else ""
    latest = {}
    for datasetType in DATASET_TYPES:
        found = butler.query_datasets(datasetType, collections=collections, instrument=instrument,
                                      where=where, find_first=False, explain=False, limit=None)
        for ref in sorted(found, key=lambda r: r.run):
            latest[(datasetType, ref.dataId)] = ref
        log.info("Found %d %s datasets.", len(found), datasetType)

    refs = defaultdict(list)
    for ref in latest.values():
        refs[ref.dataId["detector"]].append(ref)
    return dict(sorted(refs.items()))


def main():
    parser = argparse.ArgumentParser(
        description="Plot the calibrations in a collection and write an HTML report.")
    parser.add_argument("repo", help="Butler repository.")
    parser.add_argument("collection", help="Calibration collection or ticket prefix, "
                                           "e.g. LSSTCam/calib/DM-12345.")
    parser.add_argument("output", help="Output directory, e.g. ~/public_html/DM-12345.")
    parser.add_argument("-j", "--jobs", type=int, default=1, help="Number of parallel processes.")
    parser.add_argument("-d", "--detectors", type=int, nargs="+", help="Detector ids (default: all).")
    parser.add_argument("--report-only", action="store_true", help="Only rewrite the HTML pages.")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    output = os.path.expanduser(args.output)

    instrument = args.collection.split("/")[0]
    initWorker(args.repo, instrument, output)

    if not args.report_only:
        refs = queryRefs(butler, args.collection, args.detectors)

        stats = defaultdict(dict)
        with multiprocessing.get_context("spawn").Pool(
                args.jobs, initializer=initWorker, initargs=(args.repo, instrument, output)) as pool:
            results = pool.starmap(plotDetector, refs.items(), chunksize=1)
        for detId, detStats in results:
            for name, values in detStats.items():
                stats[name][detId] = values
        log.info("Made detailed plots for %d detectors.", len(results))

        detTypes = {det.getId(): det.getPhysicalType() for det in camera}
        for name in SUMMARY_STATS:
            if name in stats:
                plotSummary(name, stats[name], detTypes)
        log.info("Made %d summary plots.", len(stats))

    detectors = {det.getName(): (det.getId(), det.getPhysicalType(), focalPlaneExtent(det, det.getBBox()))
                 for det in camera}
    writeReport(output, args.collection, detectors)
    log.info("Wrote report to %s/index.html", output)
