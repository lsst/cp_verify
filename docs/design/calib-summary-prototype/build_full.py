"""Per-amplifier calibration table with the arrays needed for detailed plots.

Builds the real table for the detectors in LSSTCam/calib/current, then
streams a 205-detector synthetic version (real rows resampled with 0.1%
jitter) to parquet, for several precision / covariance-lag variants.
"""
import io
import json
import sys
import warnings

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from astropy.io import fits
from astropy.table import Table

warnings.simplefilter("ignore")
REPO, WORK = sys.argv[1], sys.argv[2]
N_DET = 205
DARK_TIME = 31.0  # s, survey visit dark time used for "noise added" (RTN-117 table)
PCT = ["0.0", "5.0", "16.0", "50.0", "84.0", "95.0", "100.0"]
BANDS = {"u_24": "u", "g_6": "g", "r_57": "r", "i_39": "i", "z_20": "z", "y_10": "y"}
LAGS = [(0, 0), (0, 1), (1, 0), (1, 1), (0, 2), (2, 0)]
EXTRAS = {"ptc_expIdMask", "ptc_gainUnadjusted", "ptc_gainList", "ptc_noiseList", "ptc_isBad",
          "linearizer_mask", "cti_global", "cti_serialTurnoff", "cti_signals", "cti_serialEper"}


def s(x):
    return x.decode().strip() if isinstance(x, bytes) else str(x).strip()


def byAmp(path, col, hdu=1):
    table = Table.read(path, hdu=hdu)
    return {s(a): row for a, row in zip(table[col], table)}


def imageStats(path, kind, prefix, amps, noise, scale):
    header = fits.getheader(path, 0)
    out = {}
    for a in amps:
        p = {q: header[f"LSST CALIB {kind} {a} DISTRIBUTION {q}-PCT"] for q in PCT}
        sigma = 0.5*(p["84.0"] - p["16.0"])
        out[a] = {f"{prefix}_median": p["50.0"], f"{prefix}_sigma": sigma, f"{prefix}_p05": p["5.0"],
                  f"{prefix}_p95": p["95.0"], f"{prefix}_min": p["0.0"], f"{prefix}_max": p["100.0"]}
        if noise is not None:
            # Fractional noise increase of an image from this calib.
            out[a][f"{prefix}_noiseAdded"] = np.sqrt(1 + (scale*sigma/noise[a])**2) - 1
    return out, header


def provenance(header):
    return {"run": header.get("LSST BUTLER RUN"), "id": header.get("LSST BUTLER ID"),
            "calibDate": header.get("CALIBDATE", header.get("CALIB_CREATION_DATETIME")),
            "seqfile": header.get("SEQFILE"), "nInputs": header.get("LSST BUTLER N_INPUTS")}


def detectorRows(paths, det):
    ptc = byAmp(paths[("ptc", None)], "AMPLIFIER_NAME")
    amps = list(ptc)
    rows = {a: {"detector": det, "amplifier": a} for a in amps}
    prov = {"ptc": provenance(fits.getheader(paths[("ptc", None)], 1))}
    for a, r in ptc.items():
        rows[a] |= {
            "ptc_gain": r["GAIN"], "ptc_noise": r["NOISE"], "ptc_turnoff": r["PTC_TURNOFF"],
            "ptc_rolloff": r["PTC_ROLLOFF"],
            "ptc_aMatrix": np.asarray(r["A_MATRIX"], float), "ptc_bMatrix": np.asarray(r["B_MATRIX"], float),
            "ptc_noiseMatrix": np.asarray(r["NOISE_MATRIX"], float),
            "ptc_rawMeans": np.asarray(r["RAW_MEANS"], float),
            "ptc_covariances": np.asarray(r["COVARIANCES"], float),  # (nPairs, 10, 10) flattened
            "ptc_expIdMask": np.asarray(r["EXP_ID_MASK"], bool),
            "ptc_gainUnadjusted": r["GAIN_UNADJUSTED"],
            "ptc_gainList": np.asarray(r["GAIN_LIST"], float),
            "ptc_noiseList": np.asarray(r["NOISE_LIST"], float),
            "ptc_isBad": a in [s(x) for x in np.ravel(r["BAD_AMPS"])],
        }
    noise = {a: rows[a]["ptc_noise"] for a in amps}

    for key, kind, prefix, scale in [(("bias", None), "BIAS", "bias", 1.0),
                                     (("dark", None), "DARK", "dark", DARK_TIME)]:
        stats, header = imageStats(paths[key], kind, prefix, amps, noise, scale)
        prov[prefix] = provenance(header)
        for a in amps:
            rows[a] |= stats[a]
    for filt, band in BANDS.items():
        stats, header = imageStats(paths[("flat", filt)], "FLAT", f"flat_{band}", amps, None, None)
        prov[f"flat_{band}"] = provenance(header)
        for a in amps:
            rows[a] |= stats[a]

    lin = byAmp(paths[("linearizer", None)], "AMPLIFIER_NAME")
    prov["linearizer"] = provenance(fits.getheader(paths[("linearizer", None)], 1))
    for a, r in lin.items():
        coeffs = np.full(160, np.nan)  # padded: DoubleSpline length differs by detector (132, 140)
        coeffs[:len(r["COEFFS"])] = r["COEFFS"]
        rows[a] |= {
            "linearizer_abscissa": np.asarray(r["INP_ABSCISSA"], float),
            "linearizer_ordinate": np.asarray(r["INP_ORDINATE"], float),
            "linearizer_fitResiduals": np.asarray(r["FIT_RES"], float),
            "linearizer_mask": np.asarray(r["INP_MASK"], bool),
            "linearizer_coeffs": coeffs,
            "linearizer_turnoff": r["LINEARITY_TURNOFF"], "linearizer_maxSignal": r["LINEARITY_MAX_SIGNAL"],
            "linearizer_isAbsRefAmp": s(r["ABS_REF_AMP"]) == a,
        }
    bbox = {a: (r["BBOX_X0"], r["BBOX_Y0"], r["BBOX_DX"], r["BBOX_DY"]) for a, r in lin.items()}

    cti = byAmp(paths[("cti", None)], "AMPLIFIER")
    prov["cti"] = provenance(fits.getheader(paths[("cti", None)], 1))
    for a, r in cti.items():
        rows[a] |= {
            "cti_global": r["GLOBAL_CTI"],
            "cti_serialTurnoff": r["SERIAL_CTI_TURNOFF"],
            "cti_signals": np.asarray(
                r["SIGNALS"],
                float),
            "cti_serialEper": np.asarray(
                r["SERIAL_EPER"],
                float)}

    ebf = Table.read(paths[("electroBfDistortionMatrix", None)], hdu=1)[0]
    prov["electroBfDistortionMatrix"] = provenance(
        fits.getheader(paths[("electroBfDistortionMatrix", None)], 1))
    names = [s(x) for x in np.ravel(ebf["FIT_PARAM_NAMES"])]
    for a in amps:
        rows[a] |= {f"ebf_{n}": float(v) for n, v in zip(names, np.ravel(ebf["FIT_PARAMS"]))}

    ct = Table.read(paths[("crosstalk", None)], hdu=1)[0]
    prov["crosstalk"] = provenance(fits.getheader(paths[("crosstalk", None)], 1))
    valid = np.asarray(ct["CT_VALID"], bool).reshape(16, 16)
    linear = np.where(valid, np.asarray(ct["CT_COEFFS"]).reshape(16, 16), np.nan)
    quad = np.where(valid, np.asarray(ct["CT_COEFFS_SQR"]).reshape(16, 16), np.nan)
    for i, a in enumerate(amps):
        rows[a] |= {"crosstalk_coeffs": linear[i], "crosstalk_coeffsSqr": quad[i]}

    defects = Table.read(paths[("defects", None)], hdu=1)
    prov["defects"] = provenance(fits.getheader(paths[("defects", None)], 1))
    for a, (x0, y0, dx, dy) in bbox.items():
        mask = np.zeros((dy, dx), bool)
        for d in defects:
            xa, xb = max(d["x0"], x0), min(d["x0"] + d["width"], x0 + dx)
            ya, yb = max(d["y0"], y0), min(d["y0"] + d["height"], y0 + dy)
            if xa < xb and ya < yb:
                mask[ya - y0:yb - y0, xa - x0:xb - x0] = True
        rows[a]["defects_frac"] = mask.mean()
    return [rows[a] for a in amps], prov


def toArrow(rows, float32=False, lags=None, extras=True):
    """Columns -> arrow, with fixed-size lists for array columns."""
    cols = {}
    for name in rows[0]:
        if not extras and name in EXTRAS:
            continue
        values = [r[name] for r in rows]
        if name == "ptc_covariances" and lags is not None:
            values = [v.reshape(-1, 10, 10)[:, [i for i, _ in lags],
                                            [j for _, j in lags]].ravel() for v in values]
        if isinstance(values[0], np.ndarray):
            flat = np.concatenate(values)
            if flat.dtype.kind == "f" and float32:
                flat = flat.astype(np.float32)
            cols[name] = pa.FixedSizeListArray.from_arrays(pa.array(flat), len(values[0]))
        elif name == "detector":
            cols[name] = pa.array(np.asarray(values, np.int16))
        else:
            cols[name] = pa.array(values)
    return pa.table(cols)


def jittered(rows, rng):
    out = []
    for r in rows:
        new = {}
        for k, v in r.items():
            if isinstance(v, np.ndarray) and v.dtype.kind == "f":
                v = v*(1 + 1e-3*rng.standard_normal(v.size))
            elif isinstance(v, float) and k != "detector":
                v = v*(1 + 1e-3*rng.standard_normal())
            new[k] = v
        out.append(new)
    return out


def main():
    files = json.load(open(f"{WORK}/files.json"))
    blocks, provs = {}, {}
    for det in sorted({f["det"] for f in files}):
        paths = {(f["type"], f["filt"]): f"{REPO}/{f['path']}" for f in files if f["det"] == det}
        blocks[det], provs[det] = detectorRows(paths, det)

    keys = ("run", "calibDate", "seqfile", "nInputs")
    meta = {"calibs": {c: {k: p[k] for k in keys} for c, p in provs[94].items()},
            "ids": {c: {d: f"019be330-d090-7b70-bbd1-{d:012d}" for d in range(N_DET)} for c in provs[94]}}
    metaJson = json.dumps(meta)
    real = toArrow(blocks[14] + blocks[94])
    pq.write_table(real, f"{WORK}/full_2det.parq")
    print(f"real table: {real.num_rows} rows, {real.num_columns} columns")
    for name in real.column_names:
        t = real.schema.field(name).type
        n = t.list_size if pa.types.is_fixed_size_list(t) else 1
        print(f"   {name:28s} {str(t)[:40]:40s} values/amp={n}")
    json.dump({"provenance": provs}, open(f"{WORK}/full_2det_meta.json", "w"), indent=1, default=str)

    variants = [("requested (your list), float64", dict(extras=False)),
                ("requested + extras, float64", dict()),
                ("requested + extras, float32 arrays", dict(float32=True)),
                ("requested + extras, 6 cov lags, float64", dict(lags=LAGS)),
                ("requested + extras, 6 cov lags, float32", dict(float32=True, lags=LAGS))]
    results = {}
    for label, kw in variants:
        rng = np.random.default_rng(1)
        schemaTable = toArrow(blocks[94], **kw).replace_schema_metadata({"cpv": metaJson})
        buf = io.BytesIO()
        memory = 0
        with pq.ParquetWriter(buf, schemaTable.schema, compression="snappy") as writer:
            for d in range(N_DET):
                block = jittered(blocks[[14, 94][d % 2]], rng)
                for r in block:
                    r["detector"] = d
                t = toArrow(block, **kw).replace_schema_metadata({"cpv": metaJson})
                memory += t.nbytes
                writer.write_table(t)
        results[label] = (memory, buf.tell())
        print(f"{label:44s} memory {memory/1e6:9.1f} MB   parquet {buf.tell()/1e6:9.1f} MB")

    # Per-column-group memory for the full requested + extras float64 table.
    perRow = {}
    for name in real.column_names:
        perRow[name] = real[name].nbytes/real.num_rows
    groups = {}
    for name, b in perRow.items():
        g = name.split("_")[0] if name not in ("ptc_covariances", "ptc_rawMeans") else name
        if name in EXTRAS:
            g = "extras (" + name.split("_")[0] + ")"
        groups[g] = groups.get(g, 0) + b
    print("\nmemory by group, full focal plane (3,280 rows, float64):")
    for g, b in sorted(groups.items(), key=lambda x: -x[1]):
        print(f"   {g:28s} {b:10.0f} B/amp   {b*N_DET*16/1e6:9.1f} MB")
    print(f"   provenance meta JSON         {len(metaJson)/1e6:.2f} MB")
    json.dump(results, open(f"{WORK}/full_results.json", "w"))


main()
