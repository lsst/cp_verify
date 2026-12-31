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
"""Compare calibration summaries and verification statistics between
collections."""

__all__ = ["comparisonFigure", "statusBadge", "statusChanges", "statsTableHtml", "trendFigure"]

import html

import numpy as np
from astropy.table import join
from matplotlib.figure import Figure

from .plots import FOCAL_PLANE_STATS, focalPlaneFigure


def comparisonFigure(camera, summaryA, summaryB, name, labelA, labelB):
    """Map the difference of one statistic between two summaries.

    Parameters
    ----------
    camera : `lsst.afw.cameraGeom.Camera`
        Camera geometry.
    summaryA, summaryB : `astropy.table.Table`
        ``verifyCalibSummary`` of the reference and compared runs.
    name : `str`
        Key of `lsst.cp.verify.plots.FOCAL_PLANE_STATS`.
    labelA, labelB : `str`
        Run labels.

    Returns
    -------
    fig : `matplotlib.figure.Figure`
        Map and histogram of ``B - A``.
    """
    label, _, _, values = FOCAL_PLANE_STATS[name]
    a = summaryA["detector", "amplifier"].copy()
    a["valueA"] = values(summaryA)
    b = summaryB["detector", "amplifier"].copy()
    b["valueB"] = values(summaryB)
    joined = join(a, b, keys=["detector", "amplifier"])
    return focalPlaneFigure(camera, joined["detector"], joined["amplifier"],
                            joined["valueB"] - joined["valueA"], f"{label}: {labelB} - {labelA}",
                            cmapName="RdBu_r")


def statusChanges(statsA, statsB):
    """List the amplifier-level tests whose status changed.

    Parameters
    ----------
    statsA, statsB : `astropy.table.Table`
        ``verifyCalibStats`` of the reference and compared runs.

    Returns
    -------
    changes : `astropy.table.Table`
        Rows with ``test``, ``detector``, ``amplifier``, ``status_A``,
        ``status_B``, ``value_A`` and ``value_B``.
    """
    keys = ["test", "detector", "amplifier"]
    columns = keys + ["status", "value"]
    a = statsA[statsA["level"] == "amp"][columns]
    b = statsB[statsB["level"] == "amp"][columns]
    joined = join(a, b, keys=keys, table_names=["A", "B"])
    return joined[joined["status_A"] != joined["status_B"]]


def trendFigure(summaries, labels, name):
    """Plot the median and 5-95% range of a statistic across runs.

    Parameters
    ----------
    summaries : `list` [`astropy.table.Table`]
        ``verifyCalibSummary`` of each run, in time order.
    labels : `list` [`str`]
        Run labels.
    name : `str`
        Key of `lsst.cp.verify.plots.FOCAL_PLANE_STATS`.

    Returns
    -------
    fig : `matplotlib.figure.Figure`
        The trend figure.
    """
    label, _, _, values = FOCAL_PLANE_STATS[name]
    percentiles = np.array([np.nanpercentile(values(s), [5, 50, 95]) for s in summaries])
    fig = Figure(figsize=(10, 6), layout="constrained")
    ax = fig.subplots()
    x = np.arange(len(labels))
    ax.fill_between(x, percentiles[:, 0], percentiles[:, 2], alpha=0.3, label="5-95%")
    ax.plot(x, percentiles[:, 1], marker="o", label="median")
    ax.set_xticks(x, labels, rotation=30, ha="right")
    ax.set(ylabel=label)
    ax.legend()
    return fig


def statusBadge(status):
    """Return a status as an HTML badge."""
    status = str(status)
    return f'<span class="badge {status.lower()}">{status.replace("_", " ")}</span>' if status else ""


def statsTableHtml(stats, thresholds=None):
    """Render the focal-plane rows of ``verifyCalibStats`` as HTML.

    Parameters
    ----------
    stats : `astropy.table.Table`
        ``verifyCalibStats``.
    thresholds : `dict` [`str`, `dict`], optional
        Test definitions, for the test IDs and descriptions.

    Returns
    -------
    text : `str`
        An HTML table in the layout of RTN-117
        ``tab:verification_tests``.
    """
    thresholds = thresholds or {}
    rows = stats[stats["level"] == "focalPlane"]
    rows = rows[np.isin(rows["status"], ["PASS", "FAIL", "INFO", "NOT_RUN"])]
    body = []
    for row in rows:
        spec = thresholds.get(str(row["test"]), {})
        if row["status"] == "NOT_RUN":
            measured = '<td class="num"></td><td class="num"></td><td class="num"></td>'
        else:
            measured = (f'<td class="num">{row["median"]:.4g} &plusmn; {row["scatter"]:.2g}</td>'
                        f'<td class="num">{row["worst"]:.4g}</td>'
                        f'<td class="num">{row["nFail"]} / {row["nTotal"]}</td>')
        requirement = "" if not row["comparison"] else f"{row['comparison']} {row['threshold']:.3g}"
        status = str(row["status"])
        cls = {"FAIL": "fail", "NOT_RUN": "not_run"}.get(status, "")
        body.append(f'<tr class="{cls}" title="{html.escape(spec.get("description", ""))}">'
                    f'<td>{spec.get("id", "")}</td><td>{html.escape(str(row["calib"]))}</td>'
                    f'<td class="code">{html.escape(str(row["test"]))}</td><td>{requirement}</td>'
                    f'{measured}<td>{statusBadge(status)}</td></tr>')
    header = ("<thead><tr><th>ID</th><th>Calibration</th><th>Test</th><th>Requirement</th>"
              "<th>Median &plusmn; scatter</th><th>Worst</th><th>Failing</th><th>Status</th></tr></thead>")
    table = f'<table class="stats">{header}<tbody>{"".join(body)}</tbody></table>'
    return f'<div class="table-wrap">{table}</div>'
