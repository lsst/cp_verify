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

__all__ = ["writeReport"]

import datetime
import os
import shutil
from string import Template

TEMPLATE_DIR = os.path.join(os.path.dirname(__file__), "templates")
FP_HALF_WIDTH = 325  # mm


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


def focalPlaneContent(images, boxes):
    """Place each detector at its focal plane position.

    Detectors without an image are drawn as empty outlines.
    """
    width = 2*FP_HALF_WIDTH
    cells = []
    for detName, (x0, y0, x1, y1) in boxes.items():
        left, top = 100*(x0 + FP_HALF_WIDTH)/width, 100*(FP_HALF_WIDTH - y1)/width
        style = f"left: {left:.2f}%; top: {top:.2f}%; width: {100*(x1 - x0)/width:.2f}%; " \
                f"height: {100*(y1 - y0)/width:.2f}%"
        if detName not in images:
            cells.append(f'<div class="det" style="{style}"></div>')
            continue
        origin = f"{left + 50*(x1 - x0)/width:.0f}% {top + 50*(y1 - y0)/width:.0f}%"
        path = images[detName]
        cells.append(
            f'<div class="det" style="{style}"><a href="{path}" target="_blank">'
            f'<img src="{path}" loading="lazy" alt="{detName}" title="{detName}" '
            f'style="transform-origin: {origin}"></a><span>{detName}</span></div>'
        )
    return '<div class="focal-plane">' + "\n".join(cells) + "</div>"


def listImages(directory):
    return sorted(f.removesuffix(".png") for f in os.listdir(directory) if f.endswith(".png"))


def writeReport(outputDir, title, boxes):
    """Write ``index.html`` and one page per detailed plot type.

    The pages are built from the images found in ``outputDir/images``:
    ``summary/{statistic}.png`` and ``{plotName}/{detectorName}.png``.

    Parameters
    ----------
    outputDir : `str`
        Directory containing the ``images`` directory.
    title : `str`
        Title shown on every page, e.g. the calibration collection.
    boxes : `dict` [`str`, `tuple` [`float`, `float`, `float`, `float`]]
        Focal plane extent (x0, y0, x1, y1) in mm of every detector,
        keyed by detector name.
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
        write(f"{name}.html", label(name), name, focalPlaneContent(images, boxes))
