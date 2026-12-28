"""Scale the 2-detector prototype to a full focal plane and measure sizes."""
import io
import json
import sys
import warnings

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from astropy.table import Table

warnings.simplefilter("ignore")
REPO, WORK = sys.argv[1], sys.argv[2]
N_DET, N_AMP = 205, 16
rng = np.random.default_rng(42)


def parquetBytes(arrowTable, compression="snappy"):
    buf = io.BytesIO()
    pq.write_table(arrowTable, buf, compression=compression)
    return buf.tell()


def jitter(values):
    """Resample real per-amp values with jitter so compression is realistic."""
    idx = rng.integers(0, len(values), N_DET*N_AMP)
    out = np.asarray(values)[idx]
    if out.dtype.kind == "f":
        out = out*(1 + 1e-3*rng.standard_normal(out.size))
    return out


def mb(n):
    return f"{n/1e6:8.2f} MB"


real = Table.read(f"{WORK}/summary_2det_amp.parq")
meta = json.load(open(f"{WORK}/summary_2det_meta.json"))
dets = np.repeat(np.arange(N_DET), N_AMP)
amps = np.tile(list(real["amplifier"][:N_AMP]), N_DET)

# V1: wide amp table (keys + stats), provenance and detector info in meta.
cols = {"detector": dets.astype(np.int16), "amplifier": amps}
for name in real.colnames[2:]:
    cols[name] = jitter(real[name])
v1 = pa.table(cols)
detMeta = {int(d): meta["detectors"]["94"] for d in range(N_DET)}
provMeta = {int(d): meta["provenance"]["94"] for d in range(N_DET)}
metaBytes = len(json.dumps({"detectors": detMeta, "provenance": provMeta}).encode())
v1m = v1.replace_schema_metadata({"cpv": json.dumps({"detectors": detMeta, "provenance": provMeta})})

# V1b: denormalized - detector info and provenance repeated on every amp row.
den = dict(cols)
det94 = meta["detectors"]["94"]
for k, v in det94.items():
    den[k] = np.repeat([v]*N_DET, N_AMP)
for calib, p in meta["provenance"]["94"].items():
    for k, v in p.items():
        den[f"{calib}_{k}"] = np.repeat([("" if v is None else str(v)) + f"-{d}" if k == "id" else
                                         ("" if v is None else str(v)) for d in range(N_DET)], N_AMP)
v1b = pa.table(den)

# V2: long format (detector, amplifier, column, value).
numeric = [c for c in real.colnames[2:] if real[c].dtype.kind in "fiub"]
long = pa.table({
    "detector": np.repeat(dets, len(numeric)).astype(np.int16),
    "amplifier": np.repeat(amps, len(numeric)),
    "column": np.tile(numeric, len(dets)),
    "value": np.concatenate([np.asarray(cols[c], dtype=float)[:, None] for c in numeric], axis=1).ravel(),
})

# V3: V1 plus float32 curves per amp (PTC, linearizer residual, EPER).
files = json.load(open(f"{WORK}/files.json"))
P = {(f["type"], f["filt"]): f"{REPO}/{f['path']}" for f in files if f["det"] == 94}
ptc = Table.read(P[("ptc", None)], hdu=1)
lin = Table.read(P[("linearizer", None)], hdu=1)
cti = Table.read(P[("cti", None)], hdu=1)
curves = {
    "ptc_rawMeans": [np.asarray(r, np.float32) for r in ptc["RAW_MEANS"]],
    "ptc_rawVars": [np.asarray(r, np.float32) for r in ptc["RAW_VARS"]],
    "ptc_c01": [np.asarray(r, np.float32).reshape(-1, 10, 10)[:, 0, 1] for r in ptc["COVARIANCES"]],
    "ptc_c10": [np.asarray(r, np.float32).reshape(-1, 10, 10)[:, 1, 0] for r in ptc["COVARIANCES"]],
    "ptc_expIdMask": [np.asarray(r, bool) for r in ptc["EXP_ID_MASK"]],
    "linearizer_ordinate": [np.asarray(r, np.float32) for r in lin["INP_ORDINATE"]],
    "linearizer_fitRes": [np.asarray(r, np.float32) for r in lin["FIT_RES"]],
    "cti_signals": [np.asarray(r, np.float32) for r in cti["SIGNALS"]],
    "cti_serialEper": [np.asarray(r, np.float32) for r in cti["SERIAL_EPER"]],
}
v3cols = dict(cols)
for name, arrays in curves.items():
    idx = rng.integers(0, len(arrays), N_DET*N_AMP)
    sampled = [arrays[i] for i in idx]
    v3cols[name] = pa.array([a if a.dtype == bool
                             else (a*(1 + 1e-3*rng.standard_normal(a.size))).astype(np.float32)
                             for a in sampled])
v3 = pa.table(v3cols)

# V0: everything, from the datastore file sizes.
sizes = {}
for f in files:
    sizes.setdefault(f["type"], 0)
    sizes[f["type"]] += f["size"]
perDet = {k: v/2 for k, v in sizes.items()}
images = {"bias", "dark", "flat", "sky"}
allBytes = sum(perDet.values())*N_DET
nonImage = sum(v for k, v in perDet.items() if k not in images)*N_DET

print(f"rows={N_DET*N_AMP}  stat columns={len(real.colnames) - 2}  numeric={len(numeric)}")
print("V0  every calib file, full focal plane          ", mb(allBytes), f"({allBytes/1e9:.0f} GB)")
print("V0' non-image calibs only (ptc, bfk, lin, ...)  ", mb(nonImage), f"({nonImage/1e9:.1f} GB)")
for label, t in [("V1  wide scalars (normalized)", v1), ("V1+ wide scalars + meta block", v1m),
                 ("V1b wide, provenance repeated per amp", v1b), ("V2  long format", long),
                 ("V3  wide scalars + float32 curves", v3)]:
    print(f"{label:46s} memory {mb(t.nbytes)}  parquet/snappy {mb(parquetBytes(t))}  "
          f"parquet/zstd {mb(parquetBytes(t, 'zstd'))}")
print(f"meta block (detector info + provenance JSON)   {mb(metaBytes)}")
astro = Table(cols)
print(f"astropy Table in memory (V1)                   {mb(sum(astro[c].nbytes for c in astro.colnames))}")
print(f"pandas DataFrame in memory (V1)                {mb(v1.to_pandas().memory_usage(deep=True).sum())}")
print("V3 curve lengths:", {k: len(v[0]) for k, v in curves.items()})

# Compact provenance: run, calibDate and seqfile once per calib type, and a
# dataset UUID per (calib, detector).
provenance = meta["provenance"]["94"]
keys = ("run", "calibDate", "seqfile", "nInputs")
compact = {
    "calibs": {c: {k: p[k] for k in keys} for c, p in provenance.items()},
    "ids": {c: {d: f"019be330-d090-7b70-bbd1-{d:012d}" for d in range(N_DET)} for c in provenance},
}
v1c = v1.replace_schema_metadata({"cpv": json.dumps(compact)})
print(f"V1c wide scalars + compact provenance meta     memory {mb(v1c.nbytes)}  "
      f"parquet/snappy {mb(parquetBytes(v1c))}  (meta JSON {mb(len(json.dumps(compact)))})")
f32 = pa.table({k: (pa.array(np.asarray(v, np.float32)) if np.asarray(v).dtype.kind == "f" else v)
               for k, v in cols.items()})
print(f"V1f wide scalars, float32                      memory {mb(f32.nbytes)}  "
      f"parquet/snappy {mb(parquetBytes(f32))}")
dic = v1b
for name in v1b.column_names:
    if pa.types.is_string(v1b.schema.field(name).type):
        dic = dic.set_column(dic.schema.get_field_index(name), name, pa.compute.dictionary_encode(dic[name]))
print(f"V1b with dictionary-encoded strings            memory {mb(dic.nbytes)}  "
      f"parquet/snappy {mb(parquetBytes(dic))}")
