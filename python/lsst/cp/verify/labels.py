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
"""Display labels for the report pages.

Statistics are named after the calibration attribute they come from,
``<dataset type>.<attribute> (unit)``, e.g. ``ptc.gain (e-/ADU)``.
"""

__all__ = ["columnLabel", "figureCaption"]

ELECTRON = "e\u207b"
MINUS = "\u2212"
DOT = "\u00b7"

LABELS = {
    "ptc_gain": f"ptc.gain ({ELECTRON}/ADU)",
    "ptc_gainUnadjusted": f"ptc.gainUnadjusted ({ELECTRON}/ADU)",
    "ptc_gain_residual": f"ptc.gainUnadjusted / ptc.gain {MINUS} 1",
    "ptc_noise": f"ptc.noise ({ELECTRON})",
    "ptc_noise_residual": f"median(ptc.noiseList) {DOT} ptc.gain / ptc.noise {MINUS} 1",
    "ptc_turnoff": f"ptc.ptcTurnoff {DOT} ptc.gain ({ELECTRON})",
    "ptc_rolloff": "ptc.ptcRolloff (ADU)",
    "ptc_rolloffTau": "ptc.ptcRolloffTau (ADU)",
    "ptc_isBad": "ptc.badAmps (1 = bad)",
    "ptc_a00": f"ptc.aMatrix[0,0] (1/{ELECTRON})",
    "ptc_n01": f"ptc.noiseMatrix[0,1] ({ELECTRON}\u00b2)",
    "ptc_n10": f"ptc.noiseMatrix[1,0] ({ELECTRON}\u00b2)",
    "linearizer_turnoff": "linearizer.linearityTurnoff (ADU)",
    "linearizer_maxSignal": "linearizer.linearityMaxSignal (ADU)",
    "linearizer_isAbsRefAmp": "linearizer.absoluteReferenceAmplifier (1 = reference)",
    "cti_global": "cti.globalCti",
    "cti_serialTurnoff": f"cti.serialCtiTurnoff ({ELECTRON})",
    "cti_turnoff": f"cti.serialCtiTurnoff ({ELECTRON})",
    "defects_frac": "defects masked fraction",
    "defects_percent": "defects masked area (%)",
}
IMAGE_UNITS = {"bias": ELECTRON, "dark": f"{ELECTRON}/s"}


def columnLabel(name):
    """Return the display label of a summary column or statistic.

    Parameters
    ----------
    name : `str`
        Column name, ``<calib>_<stat>``.

    Returns
    -------
    label : `str`
        ``<dataset type>.<attribute>`` with units where known.
    """
    if name in LABELS:
        return LABELS[name]
    calib, _, stat = name.partition("_")
    if calib == "flat":
        band, _, stat = stat.partition("_")
        return f"flat[{band}].{stat}"
    if calib in IMAGE_UNITS:
        unit = "fraction" if stat == "noiseAdded" else IMAGE_UNITS[calib]
        return f"{calib}.{stat} ({unit})"
    if calib == "ebf":
        return f"electroBfDistortionMatrix.fitParams['{stat}']"
    return f"{calib}.{stat}"


def figureCaption(name):
    """Return the caption of a summary-page figure.

    Parameters
    ----------
    name : `str`
        Figure name: a statistic, ``test_<test>``,
        ``<statistic>_minus_<collection>`` or ``<statistic>_trend``.

    Returns
    -------
    caption : `str`
        Caption shown above the figure.
    """
    if name.startswith("test_"):
        return f"Verification test {name.removeprefix('test_')}"
    if name.endswith("_trend"):
        return f"{columnLabel(name.removesuffix('_trend'))}, across collections"
    if "_minus_" in name:
        base, other = name.split("_minus_", 1)
        return f"{columnLabel(base)}, {other} {MINUS} reference"
    return columnLabel(name)
