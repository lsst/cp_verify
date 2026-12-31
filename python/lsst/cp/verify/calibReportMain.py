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
collection adds difference maps and a list of changed test statuses.

Every collection's statistics are also copied into ``data/`` and drawn
by ``explore.html``, which compares any two of them. ``--data-only``
adds collections to an existing report without touching the other
pages.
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
from .calibReportData import epochDirectory, writeEpochData, writeEpochIndex, writeExplorer, writeGeometry
from .calibSummary import KEEP_META
from .compare import comparisonFigure, statsTableHtml, statusBadge, statusChanges
from .plots import FOCAL_PLANE_STATS, focalPlaneExtent
from .thresholds import loadThresholds

log = logging.getLogger(__name__)
PLOT_TYPES = re.compile(r"verifyCalib(FocalPlane|Detail)_(.+)")


def copyPlots(butler, collection, kind, destination):
    """Copy the verifyCalibs figures of one kind from a collection.

    Parameters
    ----------
    butler : `lsst.daf.butler.Butler`
        Butler to read from.
    collection : `str`
        verifyCalibs output collection.
    kind : `str`
        ``FocalPlane`` or ``Detail``.
    destination : `callable`
        Returns the file path for a figure, given its plot name and
        `lsst.daf.butler.DatasetRef`.
    """
    for datasetType in butler.registry.queryDatasetTypes():
        match = PLOT_TYPES.fullmatch(datasetType.name)
        if match is None or match.group(1) != kind:
            continue
        name = match.group(2)
        refs = butler.query_datasets(datasetType, collections=collection, find_first=True,
                                     explain=False, limit=None)
        for ref in refs:
            path = destination(name, ref)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            ResourcePath(path).transfer_from(butler.getURI(ref), transfer="copy", overwrite=True)
        log.info("Copied %d %s figures from %s.", len(refs), name, collection)


def makePublic(outputDir):
    """Make every directory and file of the report world-readable."""
    os.chmod(outputDir, os.stat(outputDir).st_mode | 0o755)
    for root, dirs, files in os.walk(outputDir):
        for name, mode in [(d, 0o755) for d in dirs] + [(f, 0o644) for f in files]:
            path = os.path.join(root, name)
            os.chmod(path, os.stat(path).st_mode | mode)


def inputCollection(butler, collection):
    """Return the ticket collection a verifyCalibs run verified.

    Following DMTN-101, the generation runs are chained into a ticket
    collection (e.g. ``LSSTCam/calib/DM-57454``), which is verified and
    later chained into ``LSSTCam/calib``. pipetask flattens chained
    inputs when it makes the output chain, so the ticket collection is
    found as the collection whose runs best match the inputs: not the
    much larger ``LSSTCam/calib``, nor a sub-chain holding only some of
    the calibrations.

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
    inputSet = set(butler.collections.query(inputs, flatten_chains=True))
    parents = dict.fromkeys("/".join(name.split("/")[:n]) for name in inputs
                            for n in range(1, len(name.split("/")) + 1))
    best, bestScore = inputs[0], 0.0
    for parent in parents:
        try:
            members = set(butler.collections.query(parent, flatten_chains=True))
        except MissingCollectionError:
            continue
        score = len(members & inputSet)/len(members | inputSet)
        if score > bestScore:
            best, bestScore = parent, score
    return best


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
    # Detail figures go next to each collection's statistics, for
    # detector.html and the per-plot focal-plane pages.
    summaries = []
    statsList = []
    for label, collection in runs:
        detailDir = os.path.join(output, "data", epochDirectory(label), "detail")
        copyPlots(butler, collection, "Detail", lambda name, ref, d=detailDir:
                  os.path.join(d, name, f"{camera[ref.dataId['detector']].getName()}.png"))
        summary = butler.get("verifyCalibSummary", instrument=instrument, collections=collection,
                             parameters=KEEP_META)
        stats = getOptional(butler, "verifyCalibStats", instrument, collection)
        writeEpochData(output, label, collection, summary, stats, thresholds)
        summaries.append(summary)
        statsList.append(stats)
    epochs = writeEpochIndex(output)
    if args.data_only:
        writeExplorer(output, collectionA)
        makePublic(output)
        log.info("Wrote %d epochs to %s/explore.html", len(epochs), output)
        return

    summaryA, statsA = summaries[0], statsList[0]
    copyPlots(butler, collectionA, "FocalPlane",
              lambda name, ref: os.path.join(summaryDir, f"{name}.png"))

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

    detectors = {det.getName(): (det.getId(), det.getPhysicalType(), focalPlaneExtent(det, det.getBBox()))
                 for det in camera}
    writeReport(output, collectionA, detectors, preamble, detailDir=f"data/{epochDirectory(labelA)}/detail")
    writeExplorer(output, collectionA)
    makePublic(output)
    log.info("Wrote report for %d epochs to %s/index.html", len(epochs), output)
