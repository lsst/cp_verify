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
"""Write static HTML pages for the calibration plots."""

__all__ = ["gridPosition", "writeReport"]

import datetime
import os
import shutil
from string import Template

GRID_SIZE = 15
TEMPLATE_DIR = os.path.join(os.path.dirname(__file__), "templates")

# Raft-local (row, column) of the corner raft sensors.
CORNER_SENSORS = {
    "R00": {"SG0": (0, 2), "SG1": (2, 0), "SW0": (2, 2), "SW1": (1, 2)},
    "R04": {"SG0": (2, 2), "SG1": (0, 0), "SW0": (2, 0), "SW1": (2, 1)},
    "R40": {"SG0": (0, 0), "SG1": (2, 2), "SW0": (0, 2), "SW1": (0, 1)},
    "R44": {"SG0": (2, 0), "SG1": (0, 2), "SW0": (0, 0), "SW1": (1, 0)},
}


def gridPosition(detName):
    """Return the focal plane grid (row, column) of an LSSTCam detector.

    Row 0 is the bottom of the focal plane.

    Parameters
    ----------
    detName : `str`
        Detector name, e.g. ``R22_S11``.

    Returns
    -------
    position : `tuple` [`int`, `int`]
        Row and column in the 15x15 sensor grid.
    """
    raft, sensor = detName.split("_")
    if raft in CORNER_SENSORS:
        i, j = CORNER_SENSORS[raft][sensor]
    else:
        i, j = int(sensor[1]), int(sensor[2])
    return 3*int(raft[1]) + i, 3*int(raft[2]) + j


def label(name):
    return name.replace("_", " ")


def navLinks(plotNames, current):
    groups = {}
    for name in plotNames:
        groups.setdefault(name.split("_")[0], []).append(name)

    def link(href, text, name):
        cls = ' class="current"' if name == current else ""
        return f'<a href="{href}"{cls}>{text}</a>'

    html = [link("index.html", "summary", "index")]
    for group, names in groups.items():
        items = "".join(link(f"{n}.html", label(n.removeprefix(group + "_")), n) for n in names)
        html.append(f'<div class="group"><span>{group}</span>{items}</div>')
    return "\n".join(html)


def summaryContent(summaryImages):
    cards = "\n".join(
        f'<figure><figcaption>{label(name)}</figcaption>'
        f'<a href="{path}" target="_blank"><img src="{path}" alt="{label(name)}"></a></figure>'
        for name, path in summaryImages
    )
    return f'<div class="summary">{cards}</div>'


def focalPlaneContent(images):
    last = GRID_SIZE - 1
    cells = [['<div class="cell"></div>']*GRID_SIZE for _ in range(GRID_SIZE)]
    for detName, path in images.items():
        row, col = gridPosition(detName)
        origin = f"{100*col/last:.0f}% {100*(last - row)/last:.0f}%"
        cells[row][col] = (
            f'<div class="cell"><a href="{path}" target="_blank">'
            f'<img src="{path}" loading="lazy" alt="{detName}" title="{detName}" '
            f'style="transform-origin: {origin}"></a><span>{detName}</span></div>'
        )
    rafts = "\n".join(
        '<div class="raft">'
        + "".join(cells[3*r + i][3*c + j] for i in (2, 1, 0) for j in range(3))
        + "</div>"
        for r in reversed(range(5)) for c in range(5)
    )
    return f'<div class="focal-plane">{rafts}</div>'


def listImages(directory):
    return sorted(f.removesuffix(".png") for f in os.listdir(directory) if f.endswith(".png"))


def writeReport(outputDir, title):
    """Write ``index.html`` and one page per detailed plot type.

    The pages are built from the images found in ``outputDir/images``:
    ``summary/{statistic}.png`` and ``{plotName}/{detectorName}.png``.

    Parameters
    ----------
    outputDir : `str`
        Directory containing the ``images`` directory.
    title : `str`
        Title shown on every page, e.g. the calibration collection.
    """
    imageDir = os.path.join(outputDir, "images")
    plotNames = sorted(d for d in os.listdir(imageDir) if d != "summary")
    summaryDir = os.path.join(imageDir, "summary")
    summaryImages = [(name, f"images/summary/{name}.png") for name in listImages(summaryDir)] \
        if os.path.isdir(summaryDir) else []

    with open(os.path.join(TEMPLATE_DIR, "report.html")) as f:
        template = Template(f.read())
    shutil.copy(os.path.join(TEMPLATE_DIR, "report.css"), outputDir)
    date = datetime.date.today().isoformat()

    def write(fileName, heading, current, content):
        html = template.substitute(title=title, heading=heading, date=date,
                                   nav=navLinks(plotNames, current), content=content)
        with open(os.path.join(outputDir, fileName), "w") as f:
            f.write(html)

    write("index.html", "summary", "index", summaryContent(summaryImages))
    for name in plotNames:
        images = {det: f"images/{name}/{det}.png" for det in listImages(os.path.join(imageDir, name))}
        write(f"{name}.html", label(name), name, focalPlaneContent(images))
