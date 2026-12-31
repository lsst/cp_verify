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
"""Write calibration statistics into a report directory for explore.html.

Static web pages cannot query the butler, so the statistics of every
verified calibration collection (an "epoch") are copied next to the
pages, into ``data/<collection>/`` with ``/`` replaced by ``_``.
``data.js`` holds what the explorer draws, and the parquet files hold
the same tables for download. ``data/geometry.js`` holds the amplifier
positions and ``data/epochs.js`` lists the epochs in the directory.
"""

__all__ = ["epochDirectory", "writeEpochData", "writeEpochIndex", "writeExplorer", "writeGeometry"]

import datetime
import json
import os
import re
import shutil
from string import Template

import numpy as np
from astropy.table import Table

from .calibReport import TEMPLATE_DIR, bustCache, cacheToken, navLinks
from .labels import columnLabel
from .plots import FOCAL_PLANE_STATS


def _group(name):
    """Return the calibration dataset type a statistic comes from."""
    calib = name.split("_")[0]
    return "electroBfDistortionMatrix" if calib == "ebf" else calib


def _values(array):
    """Return a JSON list with 6 significant digits and None for NaN."""
    return [None if not np.isfinite(v) else float(f"{v:.6g}") for v in np.asarray(array, dtype=float)]


def _writeJs(path, call, payload):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(f"CPV.{call}({json.dumps(payload, separators=(',', ':'))});\n")


def epochDirectory(label):
    """Return the directory name used for an epoch label."""
    return re.sub(r"[^\w.-]", "_", label)


def writeGeometry(outputDir, amplifiers, detectors):
    """Write the focal plane position of every amplifier.

    Parameters
    ----------
    outputDir : `str`
        Report directory.
    amplifiers : `list` [`tuple`]
        ``(detector, amplifier, x0, y0, x1, y1)`` in mm for every
        amplifier of the camera.
    detectors : `dict` [`int`, `tuple`]
        ``(name, physicalType)`` keyed by detector ID.
    """
    _writeJs(os.path.join(outputDir, "data", "geometry.js"), "setGeometry", {
        "amps": [[int(d), str(a)] + [round(float(v), 3) for v in box] for d, a, *box in amplifiers],
        "detectors": {str(d): list(info) for d, info in detectors.items()},
    })


def writeEpochData(outputDir, label, collection, summary, stats=None, thresholds=None):
    """Copy one epoch's statistics into the report directory.

    Parameters
    ----------
    outputDir : `str`
        Report directory.
    label : `str`
        Calibration collection that was verified, which labels the
        epoch in the explorer.
    collection : `str`
        verifyCalibs output collection the products were read from.
    summary : `astropy.table.Table`
        ``verifyCalibSummary``, read with its metadata.
    stats : `astropy.table.Table`, optional
        ``verifyCalibStats``.
    thresholds : `dict` [`str`, `dict`], optional
        Test definitions, for the test descriptions.

    Returns
    -------
    directory : `str`
        The epoch directory that was written.
    """
    directory = os.path.join(outputDir, "data", epochDirectory(label))
    os.makedirs(directory, exist_ok=True)

    scalars = [name for name in summary.colnames
               if summary[name].ndim == 1 and summary[name].dtype.kind in "fiub"
               and name not in ("detector",)]
    statistics = {name: {"label": columnLabel(name), "group": _group(name), "range": None,
                         "cmap": "viridis", "values": _values(summary[name])} for name in scalars}
    for name, (_, vRange, cmap, values) in FOCAL_PLANE_STATS.items():
        try:
            statistics[name] = {"label": columnLabel(name), "group": _group(name), "range": vRange,
                                "cmap": cmap, "values": _values(values(summary))}
        except KeyError:
            continue

    calibs = summary.meta.get("calibs", {})
    payload = {
        "label": label,
        "directory": epochDirectory(label),
        "collection": collection,
        "written": datetime.date.today().isoformat(),
        "calibDate": calibs.get("ptc", {}).get("calibDate"),
        "calibs": calibs,
        "detector": [int(d) for d in summary["detector"]],
        "amplifier": [str(a) for a in summary["amplifier"]],
        "statistics": statistics,
        "tests": {},
        "table": [],
        "detailPlots": _detailPlots(os.path.join(directory, "detail")),
    }
    Table({name: summary[name] for name in ["detector", "amplifier"] + scalars},
          meta={"collection": collection, "calibs": calibs}).write(
        os.path.join(directory, "verifyCalibSummaryScalars.parq"), overwrite=True)

    if stats is not None:
        index = {(d, a): i for i, (d, a) in enumerate(zip(payload["detector"], payload["amplifier"]))}
        amps = stats[stats["level"] == "amp"]
        for test in np.unique(amps["test"]):
            rows = amps[amps["test"] == test]
            values = np.full(len(index), np.nan)
            status = [""]*len(index)
            for row in rows:
                i = index.get((int(row["detector"]), str(row["amplifier"])))
                if i is not None:
                    values[i] = row["value"]
                    status[i] = str(row["status"])
            spec = (thresholds or {}).get(str(test), {})
            payload["tests"][str(test)] = {"label": spec.get("description", str(test)),
                                           "id": spec.get("id", ""), "values": _values(values),
                                           "status": status}
        for row in stats[stats["level"] == "focalPlane"]:
            test = str(row["test"])
            payload["table"].append({
                "test": test, "calib": str(row["calib"]), "status": str(row["status"]),
                "comparison": str(row["comparison"]),
                "threshold": _values([row["threshold"]])[0],
                "median": _values([row["median"]])[0], "scatter": _values([row["scatter"]])[0],
                "worst": _values([row["worst"]])[0], "nFail": int(row["nFail"]), "nTotal": int(row["nTotal"]),
                "description": (thresholds or {}).get(test, {}).get("description", ""),
                "id": (thresholds or {}).get(test, {}).get("id", ""),
            })
        statsPath = os.path.join(directory, "verifyCalibStats.parq")
        Table(stats, meta={"collection": collection}).write(statsPath, overwrite=True)

    _writeJs(os.path.join(directory, "data.js"), "addEpoch", payload)
    with open(os.path.join(directory, "epoch.json"), "w") as f:
        keys = ("label", "directory", "collection", "calibDate", "written")
        json.dump({key: payload[key] for key in keys}, f)
    return directory


def _detailPlots(detailDir):
    """Return the detector names with a figure, keyed by detail plot name."""
    if not os.path.isdir(detailDir):
        return {}
    return {name: sorted(f.removesuffix(".png") for f in os.listdir(os.path.join(detailDir, name))
                         if f.endswith(".png"))
            for name in sorted(os.listdir(detailDir)) if os.path.isdir(os.path.join(detailDir, name))}


def writeEpochIndex(outputDir):
    """List every epoch in ``data/``, ordered by PTC calibration date.

    Parameters
    ----------
    outputDir : `str`
        Report directory.

    Returns
    -------
    epochs : `list` [`dict`]
        The epoch descriptions written to ``data/epochs.js``.
    """
    dataDir = os.path.join(outputDir, "data")
    epochs = []
    for name in sorted(os.listdir(dataDir)):
        path = os.path.join(dataDir, name, "epoch.json")
        if os.path.isfile(path):
            with open(path) as f:
                epochs.append(json.load(f))
    epochs.sort(key=lambda e: (e["calibDate"] or "", e["label"]))
    _writeJs(os.path.join(dataDir, "epochs.js"), "setEpochs", epochs)
    return epochs


def writeExplorer(outputDir, title):
    """Write ``explore.html`` and ``detector.html``, which plot the
    statistics and detail figures in ``data/``.

    Parameters
    ----------
    outputDir : `str`
        Report directory.
    title : `str`
        Title shown on the pages.
    """
    pages = ("index.html", "explore.html", "detector.html")
    plotNames = sorted(f.removesuffix(".html") for f in os.listdir(outputDir)
                       if f.endswith(".html") and f not in pages)
    with open(os.path.join(TEMPLATE_DIR, "report.html")) as f:
        template = Template(f.read())
    for name in ("report.css", "explore.js"):
        shutil.copy(os.path.join(TEMPLATE_DIR, name), outputDir)
    token = cacheToken()
    for page, heading in [("explore.html", "explore"), ("detector.html", "detector")]:
        with open(os.path.join(TEMPLATE_DIR, page)) as f:
            content = f.read()
        html = template.substitute(title=title, heading=heading, date=datetime.date.today().isoformat(),
                                   nav=navLinks(plotNames, "explore"), content=content)
        with open(os.path.join(outputDir, page), "w") as f:
            f.write(bustCache(html, token))
