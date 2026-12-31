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
import re
import shutil
from string import Template

from .labels import figureCaption

TEMPLATE_DIR = os.path.join(os.path.dirname(__file__), "templates")
LOCAL_FILE = re.compile(r'((?:src|href)=")([^":?#]+\.(?:png|css|js))"')


def bustCache(html, token):
    """Add ``?v=token`` to the local images, stylesheets and scripts.

    Rewritten reports keep the same file names, so without this a browser
    can keep showing cached copies from an earlier run.

    Parameters
    ----------
    html : `str`
        Page to rewrite.
    token : `str`
        Value that changes on every run of the report.

    Returns
    -------
    html : `str`
        Page with the token appended to each local file reference.
    """
    return LOCAL_FILE.sub(rf'\1\2?v={token}"', html)


def cacheToken():
    """Return a token that changes on every run of the report."""
    return datetime.datetime.now().strftime("%Y%m%d%H%M%S")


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

    html = [link("index.html", "summary", "index"), link("explore.html", "explore", "explore")]
    for group, names in groups.items():
        items = "".join(link(f"{n}.html", label(n.removeprefix(group + "_")), n) for n in names)
        html.append(f'<div class="group"><span>{group}</span>{items}</div>')
    return "\n".join(html)


def summaryContent(summaryImages):
    if not summaryImages:
        return ""
    cards = "\n".join(
        f'<figure><figcaption>{figureCaption(name)}</figcaption>'
        f'<a href="{path}" target="_blank"><img src="{path}" alt="{figureCaption(name)}"></a></figure>'
        for name, path in summaryImages
    )
    return f'<h3>Focal-plane maps</h3><div class="summary">{cards}</div>'


def placement(x0, y0, x1, y1):
    """Return CSS left, top, width and height (%) of a focal plane box."""
    width = 2*FP_HALF_WIDTH
    return (100*(x0 + FP_HALF_WIDTH)/width, 100*(FP_HALF_WIDTH - y1)/width,
            100*(x1 - x0)/width, 100*(y1 - y0)/width)


def style(left, top, width, height):
    return f"left: {left:.2f}%; top: {top:.2f}%; width: {width:.2f}%; height: {height:.2f}%"


def focalPlaneContent(images, detectors):
    """Place each detector at its focal plane position.

    Rafts are outlined in a color set by their detector type, and
    detectors without an image are drawn as empty outlines.
    """
    rafts = {}
    for detName, (detId, detType, (x0, y0, x1, y1)) in detectors.items():
        raft = detName.split("_")[0]
        rx0, ry0, rx1, ry1 = rafts.get(raft, (x0, y0, x1, y1, None))[:4]
        rafts[raft] = (min(rx0, x0), min(ry0, y0), max(rx1, x1), max(ry1, y1), detType.split("_")[0])

    pad = 1.5  # mm
    html = [
        f'<div class="raft {detType.lower()}" '
        f'style="{style(*placement(x0 - pad, y0 - pad, x1 + pad, y1 + pad))}"></div>'
        for x0, y0, x1, y1, detType in rafts.values()
    ]
    for detName, (detId, detType, box) in detectors.items():
        left, top, width, height = placement(*box)
        text = f"{detName.replace('_', '-')} ({detId})"
        if detName not in images:
            html.append(f'<div class="det" style="{style(left, top, width, height)}" title="{text}"></div>')
            continue
        path = images[detName]
        origin = f"{left + width/2:.0f}% {top + height/2:.0f}%"
        html.append(
            f'<div class="det" style="{style(left, top, width, height)}"><a href="{path}" target="_blank">'
            f'<img src="{path}" loading="lazy" alt="{text}" title="{text}" '
            f'style="transform-origin: {origin}"></a><span>{text}</span></div>'
        )

    types = sorted({detType for *_, detType in rafts.values()})
    legend = "".join(f'<span class="{t.lower()}">{t}</span>' for t in types)
    return f'<div class="legend">{legend}</div><div class="focal-plane">' + "\n".join(html) + "</div>"


def listImages(directory):
    return sorted(f.removesuffix(".png") for f in os.listdir(directory) if f.endswith(".png"))


def writeReport(outputDir, title, detectors, preamble="", detailDir="images"):
    """Write ``index.html`` and one page per detailed plot type.

    The pages are built from the images found in ``outputDir``:
    ``images/summary/{statistic}.png`` and
    ``{detailDir}/{plotName}/{detectorName}.png``.

    Parameters
    ----------
    outputDir : `str`
        Directory containing the ``images`` directory.
    title : `str`
        Title shown on every page, e.g. the calibration collection.
    detectors : `dict` [`str`, `tuple`]
        Detector id, physical type and focal plane extent
        (x0, y0, x1, y1) in mm, keyed by detector name.
    preamble : `str`, optional
        HTML placed above the summary figures on ``index.html``.
    detailDir : `str`, optional
        Directory of the detail figures, relative to ``outputDir``.
    """
    imageDir = os.path.join(outputDir, "images")
    detailPath = os.path.join(outputDir, detailDir)
    plotNames = sorted(d for d in os.listdir(detailPath)
                       if d != "summary" and os.path.isdir(os.path.join(detailPath, d))) \
        if os.path.isdir(detailPath) else []
    summaryDir = os.path.join(imageDir, "summary")
    summaryImages = [(name, f"images/summary/{name}.png") for name in listImages(summaryDir)] \
        if os.path.isdir(summaryDir) else []

    with open(os.path.join(TEMPLATE_DIR, "report.html")) as f:
        template = Template(f.read())
    shutil.copy(os.path.join(TEMPLATE_DIR, "report.css"), outputDir)
    date = datetime.date.today().isoformat()
    token = cacheToken()

    def write(fileName, heading, current, content):
        html = template.substitute(title=title, heading=heading, date=date,
                                   nav=navLinks(plotNames, current), content=content)
        html = bustCache(html, token)
        with open(os.path.join(outputDir, fileName), "w") as f:
            f.write(html)

    write("index.html", "summary", "index", preamble + summaryContent(summaryImages))
    for name in plotNames:
        images = {det: f"{detailDir}/{name}/{det}.png" for det in listImages(os.path.join(detailPath, name))}
        write(f"{name}.html", label(name), name, focalPlaneContent(images, detectors))
