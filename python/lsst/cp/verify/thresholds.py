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
"""Load the verification thresholds and apply them to measured values."""

__all__ = ["THRESHOLDS_URI", "combine", "evaluate", "loadThresholds", "summarizeTests"]

import hashlib

import numpy as np
import yaml
from astropy.table import Table, vstack

from lsst.resources import ResourcePath

THRESHOLDS_URI = "resource://lsst.cp.verify/configs/verifyThresholds.yaml"


def loadThresholds(uri=THRESHOLDS_URI):
    """Read the thresholds file.

    Parameters
    ----------
    uri : `str`, optional
        Location of the thresholds file.

    Returns
    -------
    thresholds : `dict` [`str`, `dict`]
        Test definitions keyed by test name.
    digest : `str`
        SHA-1 of the file, recorded with the results.
    """
    text = ResourcePath(uri).read()
    return yaml.safe_load(text), hashlib.sha1(text).hexdigest()


def _passes(values, requirement):
    kind, threshold = next(iter(requirement.items()))
    match kind:
        case "min":
            return values >= threshold
        case "max":
            return values <= threshold
        case "absMax":
            return np.abs(values) <= threshold
    raise ValueError(f"Unknown requirement kind {kind}.")


def evaluate(table, thresholds):
    """Fill the ``calib``, ``level``, ``threshold``, ``comparison`` and
    ``status`` columns of a table of measured values.

    Rows that already have a status (e.g. ``NOT_APPLICABLE``) keep it.
    Rows with a non-finite value are ``NOT_RUN`` and tests without a
    requirement are ``INFO``.

    Parameters
    ----------
    table : `astropy.table.Table`
        Rows with ``test``, ``value`` and ``status`` columns.
    thresholds : `dict` [`str`, `dict`]
        Test definitions from `loadThresholds`.

    Returns
    -------
    table : `astropy.table.Table`
        The input table with the columns filled.
    """
    table["calib"] = [thresholds[t]["calib"] for t in table["test"]]
    table["level"] = [thresholds[t]["level"] for t in table["test"]]
    table["threshold"] = np.full(len(table), np.nan)
    table["comparison"] = np.full(len(table), "", dtype="U6")
    status = np.asarray(table["status"]).astype("U14")
    values = np.asarray(table["value"], dtype=float)

    for test in np.unique(table["test"]):
        rows = (table["test"] == test) & (status == "")
        requirement = thresholds[test].get("requirement")
        finite = rows & np.isfinite(values)
        status[rows & ~np.isfinite(values)] = "NOT_RUN"
        if requirement is None:
            status[finite] = "INFO"
            continue
        kind, threshold = next(iter(requirement.items()))
        table["threshold"][table["test"] == test] = threshold
        table["comparison"][table["test"] == test] = kind
        passes = _passes(values, requirement)
        status[finite & passes] = "PASS"
        status[finite & ~passes] = "FAIL"
    table["status"] = status
    return table


def summarizeTests(table, thresholds):
    """Build one focal-plane summary row per test.

    The summary rows hold the median and standard deviation of the
    evaluated values, the worst value, and the number of failing and
    evaluated rows: the "Measured" column of RTN-117
    ``tab:verification_tests``. Tests without any evaluated value are
    ``NOT_RUN``.

    Parameters
    ----------
    table : `astropy.table.Table`
        Evaluated rows from `evaluate`.
    thresholds : `dict` [`str`, `dict`]
        Test definitions from `loadThresholds`.

    Returns
    -------
    summary : `astropy.table.Table`
        One row per test in ``thresholds``.
    """
    rows = []
    for test, spec in thresholds.items():
        selected = table[(table["test"] == test) & np.isin(table["status"], ["PASS", "FAIL", "INFO"])]
        values = np.asarray(selected["value"], dtype=float)
        requirement = spec.get("requirement", {})
        kind, threshold = next(iter(requirement.items()), ("", np.nan))
        row = {"test": test, "calib": spec["calib"], "level": "focalPlane", "detector": -1,
               "amplifier": "", "value": np.nan, "threshold": threshold, "comparison": kind,
               "median": np.nan, "scatter": np.nan, "worst": np.nan,
               "nFail": int(np.sum(selected["status"] == "FAIL")), "nTotal": len(selected)}
        if len(values) == 0:
            row["status"] = "NOT_RUN"
        else:
            worst = values[np.argmin(values)] if kind == "min" else values[np.argmax(np.abs(values))]
            row |= {"median": np.median(values), "scatter": np.std(values), "worst": worst}
            row["status"] = "INFO" if not requirement else "FAIL" if row["nFail"] else "PASS"
        rows.append(row)
    return Table(rows=rows)


def combine(table, summary):
    """Stack evaluated rows and summary rows into one table.

    Parameters
    ----------
    table : `astropy.table.Table`
        Evaluated rows from `evaluate`.
    summary : `astropy.table.Table`
        Summary rows from `summarizeTests`.

    Returns
    -------
    combined : `astropy.table.Table`
        Rows followed by summary rows, with NaN or -1 summary columns on
        the per-row entries.
    """
    table = Table(table)
    for name in ("median", "scatter", "worst"):
        table[name] = np.full(len(table), np.nan)
    for name in ("nFail", "nTotal"):
        table[name] = np.full(len(table), -1, dtype=int)
    return vstack([table, summary[table.colnames]], metadata_conflicts="silent")
