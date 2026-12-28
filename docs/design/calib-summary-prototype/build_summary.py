"""Prototype a per-amplifier calibration summary table from raw FITS files.

Reads the calibrations in LSSTCam/calib/current (no LSST stack needed),
builds one wide table (one row per detector x amplifier) plus a
provenance block, and writes parquet so its size can be measured.
"""
import json
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.table import Table

warnings.simplefilter("ignore")
REPO, WORK = sys.argv[1], sys.argv[2]
PCT = ["0.0", "5.0", "16.0", "50.0", "84.0", "95.0", "100.0"]
BANDS = {"u_24": "u", "g_6": "g", "r_57": "r", "i_39": "i", "z_20": "z", "y_10": "y"}


def s(x):
    return x.decode().strip() if isinstance(x, bytes) else str(x).strip()


def tableByAmp(path, ampCol, hdu=1):
    table = Table.read(path, hdu=hdu)
    return {s(a): row for a, row in zip(table[ampCol], table)}, fits.getheader(path, hdu)


def imageStats(path, prefix, kind, amps):
    """Per-amp stats from the LSST CALIB distribution header keys."""
    header = fits.getheader(path, 0)
    out = {}
    for amp in amps:
        p = {q: header.get(f"LSST CALIB {kind} {amp} DISTRIBUTION {q}-PCT", np.nan) for q in PCT}
        out[amp] = {
            f"{prefix}_median": p["50.0"],
            f"{prefix}_sigma": 0.5*(p["84.0"] - p["16.0"]),
            f"{prefix}_p05": p["5.0"],
            f"{prefix}_p95": p["95.0"],
            f"{prefix}_min": p["0.0"],
            f"{prefix}_max": p["100.0"],
            f"{prefix}_nBadPix": header.get(f"LSST CALIB {kind} {amp} BADPIX-NUM", -1),
        }
    return out, header


def provenance(header):
    return {
        "run": header.get("LSST BUTLER RUN"),
        "id": header.get("LSST BUTLER ID"),
        "calibDate": header.get("CALIBDATE", header.get("CALIB_CREATION_DATETIME")),
        "seqfile": header.get("SEQFILE"),
        "nInputs": header.get("LSST BUTLER N_INPUTS"),
    }


def summarizeDetector(paths, det):
    ptc, ptcHdr = tableByAmp(paths[("ptc", None)], "AMPLIFIER_NAME")
    amps = list(ptc)
    rows = {a: {} for a in amps}
    prov = {"ptc": provenance(ptcHdr)}
    detInfo = {"detectorName": ptcHdr["DET_NAME"], "detectorSerial": ptcHdr["DET_SER"],
               "detectorType": ptcHdr["DET_SER"].split("-")[0]}

    for a, r in ptc.items():
        aMat = np.asarray(r["A_MATRIX"]).reshape(10, 10)
        bMat = np.asarray(r["B_MATRIX"]).reshape(10, 10)
        nMat = np.asarray(r["NOISE_MATRIX"]).reshape(10, 10)
        mask = np.asarray(r["EXP_ID_MASK"], dtype=bool)
        rows[a] |= {
            "ptc_gain": r["GAIN"], "ptc_gainErr": r["GAIN_ERR"], "ptc_gainUnadjusted": r["GAIN_UNADJUSTED"],
            "ptc_noise": r["NOISE"], "ptc_noiseErr": r["NOISE_ERR"],
            "ptc_turnoff": r["PTC_TURNOFF"], "ptc_turnoffErr": r["PTC_TURNOFF_SAMPLING_ERROR"],
            "ptc_rolloff": r["PTC_ROLLOFF"], "ptc_rolloffTau": r["PTC_ROLLOFF_TAU"],
            "ptc_overscanMedian": r["OVERSCAN_MEDIAN"], "ptc_overscanMedianSigma": r["OVERSCAN_MEDIAN_SIGMA"],
            "ptc_fitChiSq": r["PTC_FIT_CHI_SQ"],
            "ptc_a00": aMat[0, 0], "ptc_a01": aMat[0, 1], "ptc_a10": aMat[1, 0], "ptc_b00": bMat[0, 0],
            "ptc_n00": nMat[0, 0], "ptc_n01": nMat[0, 1], "ptc_n10": nMat[1, 0],
            "ptc_nPairsUsed": int(mask.sum()), "ptc_maxRawMean": np.nanmax(r["RAW_MEANS"]),
            "ptc_isBad": a in [s(x) for x in np.ravel(r["BAD_AMPS"])],
        }
    gain = {a: rows[a]["ptc_gain"] for a in amps}

    for key, kind, prefix in [(("bias", None), "BIAS", "bias"), (("dark", None), "DARK", "dark")]:
        stats, header = imageStats(paths[key], prefix, kind, amps)
        for a in amps:
            rows[a] |= stats[a]
        prov[prefix] = provenance(header)
    for filt, band in BANDS.items():
        if ("flat", filt) not in paths:
            continue
        stats, header = imageStats(paths[("flat", filt)], f"flat_{band}", "FLAT", amps)
        for a in amps:
            rows[a] |= stats[a]
        prov[f"flat_{band}"] = provenance(header)

    lin, linHdr = tableByAmp(paths[("linearizer", None)], "AMPLIFIER_NAME")
    prov["linearizer"] = provenance(linHdr)
    for a, r in lin.items():
        ordinate = np.asarray(r["INP_ORDINATE"])
        good = np.asarray(r["INP_MASK"], dtype=bool) & (ordinate < r["LINEARITY_TURNOFF"]) & (ordinate > 0)
        fracRes = np.asarray(r["FIT_RES"])[good]/ordinate[good]
        rows[a] |= {
            "linearizer_turnoff": r["LINEARITY_TURNOFF"], "linearizer_maxSignal": r["LINEARITY_MAX_SIGNAL"],
            "linearizer_fitResSigmaD": r["FIT_RES_SIGMAD"], "linearizer_redChiSq": r["RED_CHI_SQ"],
            "linearizer_maxAbsFracResidual": np.nanmax(np.abs(fracRes)) if fracRes.size else np.nan,
            "linearizer_isAbsRefAmp": s(r["ABS_REF_AMP"]) == a,
            "linearizer_inputGainFracDiff": r["INPUT_GAIN"]/gain[a] - 1,
        }
    bbox = {a: (r["BBOX_X0"], r["BBOX_Y0"], r["BBOX_DX"], r["BBOX_DY"]) for a, r in lin.items()}

    cti, ctiHdr = tableByAmp(paths[("cti", None)], "AMPLIFIER")
    traps, _ = tableByAmp(paths[("cti", None)], "AMPLIFIER", hdu=2)
    prov["cti"] = provenance(ctiHdr)
    for a, r in cti.items():
        signal, eper = np.asarray(r["SIGNALS"]), np.asarray(r["SERIAL_EPER"])
        below = np.isfinite(eper) & (signal <= r["SERIAL_CTI_TURNOFF"])
        rows[a] |= {
            "cti_global": r["GLOBAL_CTI"],
            "cti_driftScale": r["DRIFT_SCALE"],
            "cti_decayTime": r["DECAY_TIME"],
            "cti_serialTurnoff": r["SERIAL_CTI_TURNOFF"],
            "cti_parallelTurnoff": r["PARALLEL_CTI_TURNOFF"],
            "cti_serialEperMax": np.nanmax(
                eper[below]) if below.any() else np.nan,
            "cti_trapSize": traps[a]["SIZE"],
            "cti_trapEmissionTime": traps[a]["EMISSION_TIME"],
            "cti_trapPixel": traps[a]["PIXEL"],
            "cti_inputGainFracDiff": r["INPUT_GAIN"]/gain[a] - 1,
        }

    bfk, bfkHdr = tableByAmp(paths[("bfk", None)], "AMPLIFIER")
    prov["bfk"] = provenance(bfkHdr)
    for a, r in bfk.items():
        kernel = np.asarray(r["KERNEL"])
        rows[a] |= {"bfk_valid": bool(r["VALID"]),
                    "bfk_kernelCenter": kernel[kernel.size//2],
                    "bfk_kernelSum": kernel.sum(),
                    "bfk_inputGainFracDiff": r["GAIN"]/gain[a] - 1,
                    }

    defects = Table.read(paths[("defects", None)], hdu=1)
    prov["defects"] = provenance(fits.getheader(paths[("defects", None)], 1))
    for a, (x0, y0, dx, dy) in bbox.items():
        mask = np.zeros((dy, dx), dtype=bool)
        n = 0
        for d in defects:
            xa, xb = max(d["x0"], x0), min(d["x0"] + d["width"], x0 + dx)
            ya, yb = max(d["y0"], y0), min(d["y0"] + d["height"], y0 + dy)
            if xa < xb and ya < yb:
                mask[ya - y0:yb - y0, xa - x0:xb - x0] = True
                n += 1
        rows[a] |= {"defects_n": n, "defects_frac": mask.mean()}

    ct = Table.read(paths[("crosstalk", None)], hdu=1)[0]
    prov["crosstalk"] = provenance(fits.getheader(paths[("crosstalk", None)], 1))
    coeffs = np.asarray(ct["CT_COEFFS"]).reshape(16, 16)
    valid = np.asarray(ct["CT_VALID"]).reshape(16, 16)
    for i, a in enumerate(amps):
        row = np.where(valid[i], np.abs(coeffs[i]), np.nan)
        rows[a] |= {"crosstalk_maxAbsCoeff": np.nanmax(row) if np.isfinite(row).any() else np.nan,
                    "crosstalk_nValid": int(valid[i].sum())}

    ebf = Table.read(paths[("electroBfDistortionMatrix", None)], hdu=1)[0]
    prov["electroBfDistortionMatrix"] = provenance(
        fits.getheader(paths[("electroBfDistortionMatrix", None)], 1))
    detLevel = {"ebf_aMatrixSum": ebf["A_MATRIX_SUM"], "ebf_fitReducedChi2": ebf["FIT_REDUCED_CHI2"]}
    for name, value in zip([s(x) for x in np.ravel(ebf["FIT_PARAM_NAMES"])], np.ravel(ebf["FIT_PARAMS"])):
        detLevel[f"ebf_{name}"] = value

    out = []
    for a in amps:
        out.append({"detector": det, "amplifier": a} | rows[a])
    return out, detInfo, detLevel, prov


def main():
    files = json.load(open(f"{WORK}/files.json"))
    rows, detectors, provs = [], {}, {}
    for det in sorted({f["det"] for f in files}):
        paths = {(f["type"], f["filt"]): f"{REPO}/{f['path']}" for f in files if f["det"] == det}
        detRows, detInfo, detLevel, prov = summarizeDetector(paths, det)
        rows += detRows
        detectors[det] = detInfo | detLevel
        provs[det] = prov
    table = Table(rows=rows)
    table.write(f"{WORK}/summary_2det_amp.parq", overwrite=True)
    json.dump({"detectors": detectors, "provenance": provs}, open(f"{WORK}/summary_2det_meta.json", "w"),
              indent=1, default=float)
    print(len(table), "rows", len(table.colnames), "columns")
    print(table.colnames)


main()
