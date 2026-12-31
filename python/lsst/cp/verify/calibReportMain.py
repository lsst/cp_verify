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
"""Write the HTML report of one or more verifyCalibs runs.

Each collection given is a verifyCalibs output collection, and is
labelled by the first input collection of the run that produced it: the
calibration collection that was verified.

The first collection is the reference: its plots are copied from the
butler and its verification table heads the report. Every further
collection adds difference maps and a list of changed test statuses;
three or more add trend plots.

Every collection's statistics are also copied into ``data/`` and drawn
by ``explore.html``, which compares any two of them and plots trends
across all of them. ``--data-only`` adds collections to an existing
report without touching the other pages.
"""

__all__ = ["main"]

import argparse
import html
import logging
import os
import re

from lsst.daf.butler import Butler, CollectionType, DatasetNotFoundError, MissingCollectionError
from lsst.resources import ResourcePath

from .calibReport import writeReport
from .calibReportData import writeEpochData, writeEpochIndex, writeExplorer, writeGeometry
from .calibSummary import KEEP_META
from .compare import comparisonFigure, statsTableHtml, statusBadge, statusChanges, trendFigure
from .plots import FOCAL_PLANE_STATS, focalPlaneExtent
from .thresholds import loadThresholds

log = logging.getLogger(__name__)
PLOT_TYPES = re.compile(r"verifyCalib(FocalPlane|Detail)_(.+)")


def copyPlots(butler, collection, camera, outputDir):
    """Copy every verifyCalibs figure of a collection into the report.

    Focal-plane figures go to ``images/summary/{name}.png`` and detail
    figures to ``images/{name}/{detectorName}.png``.
    """
    for datasetType in butler.registry.queryDatasetTypes():
        match = PLOT_TYPES.fullmatch(datasetType.name)
        if match is None:
            continue
        kind, name = match.groups()
        refs = butler.query_datasets(datasetType, collections=collection, find_first=True,
                                     explain=False, limit=None)
        for ref in refs:
            if kind == "FocalPlane":
                path = os.path.join(outputDir, "images", "summary", f"{name}.png")
            else:
                detectorName = camera[ref.dataId["detector"]].getName()
                path = os.path.join(outputDir, "images", name, f"{detectorName}.png")
            ResourcePath(path).transfer_from(butler.getURI(ref), transfer="copy", overwrite=True)
        log.info("Copied %d %s figures.", len(refs), name)


def makePublic(outputDir):
    """Make every directory and file of the report world-readable."""
    os.chmod(outputDir, os.stat(outputDir).st_mode | 0o755)
    for root, dirs, files in os.walk(outputDir):
        for name, mode in [(d, 0o755) for d in dirs] + [(f, 0o644) for f in files]:
            path = os.path.join(root, name)
            os.chmod(path, os.stat(path).st_mode | mode)


def inputCollection(butler, collection):
    """Return the calibration collection a verifyCalibs run verified.

    pipetask flattens chained inputs when it makes the output chain, so
    its first input is a run inside the collection that was passed with
    ``-i``, e.g. ``LSSTCam/calib/DM-57454/3s_40v/flat-y.20261216a``. The
    label is the shortest parent path of that run that is a chained
    collection containing it, e.g. ``LSSTCam/calib/DM-57454``.

    Parameters
    ----------
    butler : `lsst.daf.butler.Butler`
        Butler to query.
    collection : `str`
        verifyCalibs output collection.

    Returns
    -------
    input : `str`
        Verified calibration collection, or ``collection`` itself if it
        is not a chained collection with inputs.
    """
    info = butler.collections.get_info(collection)
    if info.type != CollectionType.CHAINED:
        return collection
    inputs = [child for child in info.children if not child.startswith(f"{collection}/")]
    if not inputs:
        return collection
    first = inputs[0]
    parts = first.split("/")
    for n in range(1, len(parts)):
        parent = "/".join(parts[:n])
        try:
            if first in butler.collections.query(parent, flatten_chains=True):
                return parent
        except MissingCollectionError:
            continue
    return first


def getOptional(butler, datasetType, instrument, collection):
    try:
        return butler.get(datasetType, instrument=instrument, collections=collection)
    except DatasetNotFoundError:
        return None


def main():
    parser = argparse.ArgumentParser(description="Write the HTML report of verifyCalibs runs.")
    parser.add_argument("repo", help="Butler repository.")
    parser.add_argument("output", help="Output directory, e.g. ~/public_html/DM-12345.")
    parser.add_argument("collections", nargs="+",
                        help="verifyCalibs output collections; the first is the reference.")
    parser.add_argument("--instrument", default="LSSTCam", help="Instrument name.")
    parser.add_argument("--data-only", action="store_true",
                        help="Only add the collections' statistics to explore.html, leaving the other pages.")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

    output = os.path.expanduser(args.output)
    summaryDir = os.path.join(output, "images", "summary")
    os.makedirs(summaryDir, exist_ok=True)

    butler = Butler(args.repo)
    runs = [(inputCollection(butler, c), c) for c in args.collections]
    labelA, collectionA = runs[0]
    instrument = args.instrument
    camera = butler.get("camera", instrument=instrument, collections=f"{instrument}/calib/unbounded")

    # Copy every run's statistics next to the pages, since the static
    # pages cannot query the butler.
    thresholds, _ = loadThresholds()
    amplifiers = [(det.getId(), amp.getName(), *focalPlaneExtent(det, amp.getBBox()))
                  for det in camera for amp in det]
    writeGeometry(output, amplifiers, {det.getId(): (det.getName(), det.getPhysicalType()) for det in camera})
    summaries = []
    statsList = []
    for label, collection in runs:
        summary = butler.get("verifyCalibSummary", instrument=instrument, collections=collection,
                             parameters=KEEP_META)
        stats = getOptional(butler, "verifyCalibStats", instrument, collection)
        writeEpochData(output, label, collection, summary, stats, thresholds)
        summaries.append(summary)
        statsList.append(stats)
    epochs = writeEpochIndex(output)
    writeExplorer(output, collectionA)
    log.info("Wrote %d epochs to %s/explore.html", len(epochs), output)
    if args.data_only:
        makePublic(output)
        return

    summaryA, statsA = summaries[0], statsList[0]
    copyPlots(butler, collectionA, camera, output)

    preamble = (f'<p class="lede">Reference collection <strong>{html.escape(labelA)}</strong>, '
                f'verified in {html.escape(collectionA)}. The interactive explore page compares any '
                f'two collections in this report.</p>')
    if statsA is not None:
        preamble += "<h3>Verification tests</h3>" + statsTableHtml(statsA, thresholds)
    for (labelB, _), summaryB, statsB in zip(runs[1:], summaries[1:], statsList[1:]):
        tag = re.sub(r"\W", "_", labelB)
        for name in FOCAL_PLANE_STATS:
            try:
                fig = comparisonFigure(camera, summaryA, summaryB, name, labelA, labelB)
            except KeyError:
                continue
            fig.savefig(os.path.join(summaryDir, f"{name}_minus_{tag}.png"), dpi=100, bbox_inches="tight")
        if statsA is not None and statsB is not None:
            changes = statusChanges(statsA, statsB)
            rows = "".join(f'<tr><td class="code">{html.escape(r["test"])}</td>'
                           f'<td>{camera[int(r["detector"])].getName()} ({r["detector"]})</td>'
                           f'<td>{r["amplifier"]}</td><td>{statusBadge(r["status_A"])}</td>'
                           f'<td>{statusBadge(r["status_B"])}</td></tr>'
                           for r in changes)
            preamble += (f"<h3>Status changes, {html.escape(labelA)} to {html.escape(labelB)}</h3>"
                         '<div class="table-wrap"><table class="stats"><thead><tr><th>Test</th>'
                         f"<th>Detector</th><th>Amplifier</th><th>{html.escape(labelA)}</th>"
                         f"<th>{html.escape(labelB)}</th></tr></thead><tbody>{rows}</tbody></table></div>")

    if len(runs) > 2:
        for name in FOCAL_PLANE_STATS:
            try:
                fig = trendFigure(summaries, [label for label, _ in runs], name)
            except KeyError:
                continue
            fig.savefig(os.path.join(summaryDir, f"{name}_trend.png"), dpi=100, bbox_inches="tight")

    detectors = {det.getName(): (det.getId(), det.getPhysicalType(), focalPlaneExtent(det, det.getBBox()))
                 for det in camera}
    writeReport(output, collectionA, detectors, preamble)
    makePublic(output)
    log.info("Wrote report to %s/index.html", output)
