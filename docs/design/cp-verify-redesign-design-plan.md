# cp_verify redesign: combined calibrations, verification stats, calibrated PTC: Design Plan

| | |
|---|---|
| **Project** | `lsst/cp_verify` (surveyed on `main` @ `565c5a7`, plus prototype branch `u/abrought/plotting`) |
| **Author** | Alex Broughton |
| **Status** | Implemented on `u/abrought/verify-calibs` (untested on a butler; see Implementation status) |
| **Last updated** | 2026-12-28 · v0.5 (first implementation) |

## Implementation status

First pass on `u/abrought/verify-calibs`, covering Steps 1–8 and most of Step 9. The unit tests for thresholds and for the verification values were run against real rows from `LSSTCam/calib/current` with stubbed LSST modules. Nothing has yet been run in a stack or on a butler. Differences from the design below:

- `residuals` runs a standard `verifyResidualIsr` step and writes `verifyResidualIsrExp` to be pruned afterwards. The in-memory ISR variant is a follow-up.
- F1–F3 (flat residuals) and DF1 (calibrated-flat median) are in the thresholds file but not measured yet, so they are `NOT_RUN`.
- The calibrated PTC is processed in electron, because the electrostatic BF correction needs it, so P1 and P2 compare its gains with 1 rather than with the candidate gain.
- The bias-vs-dark 2D histogram is not ported.
- The prototype `calibPlots.py`, `cpv_calib_plots.py` and `slurm/cpv_calib_plots.sh` are still on the branch and can be removed.

## TL;DR

Add a new set of LSSTCam cp_verify pipelines, next to the existing ones, that write three products per calibration run:

1. **`verifyCalibSummary`**: every calibration for every amplifier in one table, about 0.35 GB for the full focal plane. It's read straight from the calibrations, with no ISR.
2. **`verifyCalibStats`**: one table of DMTN-101 and RTN-117 verification metrics with pass/fail, at amplifier, detector and focal-plane level.
3. **`verifyPtcCalibrated`**: the PTC rerun on fully calibrated flat pairs (the RTN-117 "calibrated PTC").

Plots are made from these products inside the pipeline. A small CLI turns one or more collections into an HTML report and run-to-run or epoch comparisons. Pass/fail comes from one thresholds file that cites DMTN-101 and RTN-117, replacing the obs_lsst nominal values and the hard-coded limits.

## Motivation

cp_verify is supposed to tell us whether a new calibration set is good, but in practice we don't run it:

1. **Slow and large.** Every residual-test pipeline reruns ISR on all verification exposures and writes full-frame post-ISR images plus two binned copies. Counting from `pipelines/_ingredients/verifyBiasLSST.yaml`: 20 bias exposures on 189 science detectors produce about **42,000 datasets** (11 per exposure × detector, including task metadata and logs), and storage is dominated by the full-frame `verifyBiasIsrExp`. *(Count from the YAML; storage and wall time still to be measured in Step 0.)*
2. **Redundant.** Each amplifier's statistics are stored four times: once in the detector-level `StructuredDataDict` (`verify*DetStats`), and again as rows in the `ArrowAstropy` results table at each of the detector, exposure and run levels, because `mergeTable` `vstack`s them upward. `CpVerifyStatsTask.run` also copies all of `isrStatistics` into its output dict, and the exposure- and run-level `*Stats` dicts are written even though they only hold pass/fail summaries. `CpVerifyPtcTask` puts the PTC's own per-flux arrays (`PTC_RAW_MEANS`, `PTC_COV_10`, …) into the results tables, which is why `CpVerifyExpMergeTask.mergeTable` needs its column-padding workaround.
3. **Plots are hard to change.** The focal-plane plots come from analysis_tools `cpCore` actions. Nobody uses them, and adding one plot of a different statistic means changing another package.
4. **Stale standards.** `CpVerifyPtcTask.verify` and `CpVerifyGainTask.verify` compare against `amp.getGain()` and `amp.getReadNoise()` from the obs_lsst camera, and `CpVerifyPtcConfig` hard-codes `a00` ranges from DM-30171. These numbers don't follow the calibration epochs. Some code defaults also disagree with the documents: `CpVerifyLinearityConfig.maxResidualThresholdSpline` is 1.0%, while RTN-117 requires 0.1%.
5. **Per-detector retrieval.** Every output has to be fetched per detector from the butler. `report.py` copies each dataset one by one, and `interactiveReportLSSTCam.py` only works if PNGs have already been made elsewhere with a specific filename pattern.
6. **Metric definitions are scattered** across DMTN-101, RTN-117 Table `tab:verification_tests`, code comments and config defaults.

The prototype on `u/abrought/plotting` (`calibPlots.py`, `calibReport.py`, `slurm/cpv_calib_plots.sh`) already shows the useful part: reading calibrations directly, computing per-amplifier statistics, and making focal-plane and per-detector plots with an HTML report. But it runs as a script on one SLURM node, writes straight to `public_html`, and keeps no data product, so comparing two runs means re-running both.

## Goals and non-goals

**Goals**
- G1: `verifyCalibSummary`, one `ArrowAstropy` table per run (`{instrument}`). It holds every calibration's per-amplifier statistics and the arrays needed for all detailed plots, at about 0.35 GB for 205 detectors.
- G2: `verifyCalibStats`, one table per run (`{instrument}`) holding every automatable DMTN-101 / RTN-117 metric, with a value and status for each amplifier, detector and the focal plane. Its focal-plane rows regenerate the "Measured" column of RTN-117 `tab:verification_tests`.
- G3: `verifyPtcCalibrated`, one `PhotonTransferCurveDataset` per detector, from flat pairs processed with the full candidate calibration set.
- G4: Plots (focal plane, histogram, per-detector detail) made inside the pipeline as butler `Plot` datasets. Adding a focal-plane plot of a new column takes one config entry.
- G5: An HTML report for a single collection, plus comparisons across N collections (difference or ratio maps, overlaid histograms). Each collection needs one `butler.get` per table and one bulk artifact retrieval, with no per-detector gets.
- G6: One thresholds file as the only source of pass/fail criteria. Each entry cites DMTN-101 or RTN-117, and nothing reads obs_lsst nominal values.
- G7: At least 10× fewer datasets and much less storage than the current LSSTCam verify pipelines for the same calibration run *(exact target set after Step 0)*.

**Non-goals**
- Changing analysis_tools or its plot style. The new pipelines won't use analysis_tools at all.
- Removing or changing behavior of the existing pipelines in this effort. They stay until the new ones are proven, then get deprecated (Step 13).
- On-sky tests that need science images: BF size–magnitude relation, crosstalk ghost residuals. They stay in `verifyScience` and similar, and are listed as `NOT_RUN` in `verifyCalibStats`.
- Sasquatch/Chronograf monitoring (RTN-117 §Data Monitoring). `verifyCalibStats` is shaped so a dispatcher could be added later, but that's not built here.
- Pipelines for other cameras. The code should be camera-agnostic where that's free, but only LSSTCam pipelines and tests get written.
- Changing how cp_pipe produces calibrations (DMTN-101 procedure stays as is).

## Current state

**Two kinds of verification are mixed together today:**

| Kind | Examples | What runs | Cost |
|---|---|---|---|
| *Calib-intrinsic*: look at the calibration itself | `verifyPtc`, `verifyCrosstalk` (`CpVerifyCalibTask` subclasses) | read calib → stats → `CpVerifyCalibMergeTask` | cheap |
| *Application*: apply calibs to exposures, test residuals | `verifyBias`, `verifyDark`, `verifyFlat`, `verifyDefects`, `verifyLinearizer` (`CpVerifyStatsTask` subclasses) | `IsrTaskLSST` on every exposure → per-(exposure, detector) stats → `CpVerifyExpMergeTask` → `CpVerifyRunMergeTask` → mosaics | expensive |

**Data flow for an application pipeline** (`verifyBiasLSST.yaml`):

`raw` → `verifyBiasIsr` → `verifyBiasIsrExp` (full frame) + `…Bin8` + `…Bin64` + `isrStatistics` → `verifyBiasDet` → `verifyBiasDet{Stats,Results,Matrix}` → `verifyBiasExp` → `verifyBiasExp{Stats,Results,Matrix}` → `verifyBias` → `verifyBias{Stats,Results,Matrix}`, plus `mosaicBiasExp8/64` and `analyzeBiasCore` (analysis_tools).

**Relevant code**
- `verifyStats.py`: `CpVerifyStatsTask`, with `outputStats` (a dict that includes a copy of ISR stats) and `outputResults` always written. There's no option to drop `outputStats` there, though the merge tasks have `doDropStats`. Its `amplifierStats()` and `crImageStats()` (clipped mean and stdev, CR-rejected stdev) are what the residual tests need.
- `verifyCalib.py`: `CpVerifyCalibTask`. Its connections use a deferred-load `raw` input as a time anchor for the calibration lookup. That trick matters for the new tasks (see Risks).
- `verifyPtc.py`: thresholds `gainThreshold`, `noiseThreshold`, `turnoffThreshold`, `a00{Min,Max}{ITL,E2V}`, compared against camera nominal values.
- `verifyLinearity.py`: `CpvLinearitySolveTask` refits a linearizer to already-linearized data, which is the RTN-117 residual-linearity test.
- `mergeResults.py`: seven merge task variants (by exposure, run, filter, visit, calib) that differ mostly in dimensions.
- `report.py` (`cpv_report.py`): copies datasets listed in `configs/report.yaml`. Its focal-plane SVG handling covers LATISS and ComCam only.
- `interactiveReportLSSTCam.py` (`interactive_report_lsst.py`): builds a 15×15 HTML grid from PNGs matching `step_NN-name_DDD.png`, and hard-codes `Butler("/repo/main")`.
- `pipelines/LSSTCam/verifyGainFromFlatPairs.yaml` declares `instrument: lsst.obs.lsst.LsstComCam`. This looks like a copy-paste bug and is unrelated, but worth fixing.
- `verifyBfkLSST.yaml` is marked as a draft that doesn't fully work (TODO DM-46445). bfk is no longer used.

**Prototype (`u/abrought/plotting`)**
- `calibPlots.py`: `queryRefs()` finds the calibrations under a ticket prefix. `plotDetector()` makes per-detector plots and returns per-amplifier stats. `plotSummary()` draws a focal-plane map plus a histogram by detector type, driven by the `SUMMARY_STATS` dict.
- `calibReport.py`: `writeReport()` lays out detectors at their real focal-plane positions, with raft outlines colored by vendor.
- Already decoupled from obs_lsst nominal values; uses camera geometry only.
- `docs/design/calib-summary-prototype/` builds the `verifyCalibSummary` schema from `LSSTCam/calib/current` (detectors 14 and 94) without the stack, and measures its size.

## Proposed design

Three products, built by four pipeline subsets. Only `summary` is needed for plots and comparisons. `ptcCalibrated` and `residuals` run ISR and are needed for the full verification table. `stats` can run with whatever is available, and reports anything missing as `NOT_RUN`.

```mermaid
flowchart LR
    CAL["Candidate calibs<br/>(ticket RUN collections)"]
    FP["PTC flat-pair raws"]
    BD["bias / dark / flat raws<br/>(N per type)"]

    subgraph S1["summary"]
        SD["CpVerifyCalibSummaryTask<br/>{instrument, detector}"] --> SDd[("verifyCalibSummaryDet")]
        SDd --> SM["CpVerifyCalibSummaryMergeTask<br/>{instrument}"] --> P1[("① verifyCalibSummary")]
    end
    subgraph S3["ptcCalibrated"]
        ISR["verifyPtcCalibratedIsr"] --> EXT["…ExtractPair"] --> SOL["…Solve"] --> P3[("③ verifyPtcCalibrated")]
        ISR --> IS[("verifyPtcCalibratedIsrStatistics")]
        P3 --> LIN["…ResidualLinearizer"] --> RL[("verifyLinearizerResidual")]
    end
    subgraph SR["residuals"]
        RES["CpVerifyResidualStatsTask<br/>{instrument, detector}<br/>ISR in memory"] --> RS[("verifyResidualStats")]
    end
    subgraph S2["stats"]
        VD["CpVerifyCalibStatsTask<br/>{instrument, detector}"] --> VDd[("verifyCalibStatsDet")]
        VDd --> VM["CpVerifyCalibStatsMergeTask<br/>{instrument} + thresholds"] --> P2[("② verifyCalibStats")]
    end

    CAL --> SD
    FP --> ISR
    CAL --> ISR
    BD --> RES
    CAL --> RES
    SDd --> VD
    P3 -. optional .-> VD
    IS -. optional .-> VD
    RL -. optional .-> VD
    RS -. optional .-> VD
    P1 --> PLOTS["plot tasks"] --> CLI["cpv_calib_report CLI → HTML"]
    P2 --> CLI
```

### 1. Combined calibrations: `verifyCalibSummary` (Feature 1)

`CpVerifyCalibSummaryTask` runs once per detector. It takes every calibration type as an optional input (`minimum=0`, `deferLoad=True`, loaded one at a time to keep memory down). It calls a pure function per type, e.g. `summarizePtc(ptc, detector) -> dict[amp, dict]`, and writes a small `verifyCalibSummaryDet` table. `CpVerifyCalibSummaryMergeTask` stacks all detectors and writes `verifyCalibSummary`. This product only holds measurements. Judgements go in `verifyCalibStats`, so thresholds can change without rebuilding this table.

The table holds scalars **plus the per-amplifier arrays the detailed plots need**: PTC means and low-lag covariances, linearizer curves, CTI EPER curves, crosstalk rows and pixel histograms. Everything is stored as float64 (histograms as int32). Only the 6 covariance lags with i + j ≤ 2 are stored; all 100 lags, weights and model covariances stay in the `ptc` dataset. That stops the duplication of pain point 2 without losing the plots.

The bias, dark and flat statistics come from the `LSST CALIB <TYPE> <amp> DISTRIBUTION <q>-PCT` header keys that cp_pipe already writes. For detector 94's bias, those header percentiles match percentiles computed from the pixels to within 1e-14, on all 16 amplifiers. So statistics need no pixel reads; only the pixel histograms do.

**Shared fields are stored once.** The calibrations repeat the same per-amplifier and per-detector information, and the copies don't always agree:

| Shared quantity | Where it appears (one detector) | What the table keeps |
|---|---|---|
| Gain | `ptc` `GAIN`; `LSST ISR GAIN <amp>` in the bias, dark and 6 flat headers; `electroBfDistortionMatrix` `GAIN`; `linearizer`, `cti` `INPUT_GAIN`; `crosstalk` `CT_FIT_GAINS` (all zero) | `ptc_gain` only. The PTC used by each calib is recorded in provenance. The u flat was built with a different PTC than the other bands, and the linearizer and CTI used the PTC made inside the linearizer run (−0.6% median on det 94, +0.2% on det 14) |
| Read noise, turnoff | `ptc` `NOISE`, `PTC_TURNOFF` (adu); image headers `READNOISE`, `PTCTURNOFF` (electrons); `linearizer` `INPUT_TURNOFF` | `ptc_noise`, `ptc_turnoff` |
| Variance | `ptc` `RAW_VARS` equals `COVARIANCES[:, 0, 0]` to 1e-6 | covariances only |
| Final means | `ptc` `FINAL_MEANS` is `RAW_MEANS` with NaN where `EXP_ID_MASK` is false | `ptc_rawMeans` + `ptc_expIdMask` |
| Covariance model | `ptc` `COVARIANCES_MODEL` | not stored: `PhotonTransferCurveDataset.evalPtcModel` rebuilds it at any lag from gain and the a, b and noise matrices |
| PTC used | `LSST CALIB UUID PTC` in image headers; `PTC_UUID` in linearizer | one PTC id per calib in provenance |
| Detector identity | `INSTRUME`, `DETECTOR`, `DET_NAME`, `DET_SER`, `RAFTNAME`, `SLOTNAME`, `CALIB_ID` in every calib, spelled inconsistently (`lsstCam`/`LSSTCam`, `R22`/`LCA-11021_RTM-024`) | `detector`, `amplifier` from the camera |
| Operating mode | `SEQFILE`, `SEQNAME`, `SEQCKSUM`, `ODP` in every calib | per-calib `seqfile` in provenance. On det 94 the u flat used `FP_E2V_3s_cp_v1.seq`; the others used `…_even2_64.seq` |
| Inputs | `LSST BUTLER INPUT <n> {ID,RUN,DATASETTYPE}`: 400 (bias) to 1,632 (linearizer) inputs × 3 cards | `nInputs` only |

### 2. Plots in the pipeline (Features 2 and 4)

- `CpVerifyFocalPlanePlotTask` (`{instrument}`) reads only scalar columns of `verifyCalibSummary` and `verifyCalibStats`, plus the camera. Its outputs are created dynamically from a config dict (the same pattern analysis_tools uses), so each entry becomes a `Plot` dataset named `verifyCalibFocalPlane_<name>`. The default entries are the prototype's `SUMMARY_STATS` plus one map per verification test, colored by value with failing amplifiers outlined.
- `CpVerifyDetectorPlotTask` (`{instrument, detector}`) makes the detailed per-amplifier figures (`ptc_curve`, `ptc_c10_residual`, `bias_hist`, `defects_map`, `linearizer_residual`, `cti_serial_eper`, …) from the detector's rows of `verifyCalibSummaryDet`, each as a `verifyCalibDetail_<name>` dataset. Only the bias-vs-dark 2D histogram reads images. It lives in a separate `detailedPlots` subset because of the volume: 21 plot types × 205 detectors ≈ 4,300 PNGs.
- The plotting functions live in one module (`plots.py`) that both the tasks and the CLI import, so the pipeline and the comparison report draw the same way.

### 3. Reports and comparisons (Features 2 and 5)

`cpv_calib_report` (in `bin.src/`) takes a repo, an output directory and one or more verifyCalibs output collections. Each is labelled by the first input collection of the run that made it, i.e. the calibration collection that was verified.
- **One collection:** `butler.get` the scalar columns of `verifyCalibSummary` and all of `verifyCalibStats`, `butler.retrieve_artifacts` all `verifyCalib*` plots in a single call, then write HTML with the prototype's `writeReport()`. The front page is the RTN-117-style table, built from the focal-plane rows of `verifyCalibStats`.
- **Two collections:** join on `(detector, amplifier)`. Draw focal-plane maps of B − A or B/A − 1 (chosen per statistic in the plot config), overlaid histograms by detector type, an A-vs-B scatter, and a table of tests whose status changed.

The HTML is assembled outside the pipeline on purpose. It takes seconds, it has to write to a web-visible place (`~/public_html` on S3DF) that BPS workers shouldn't write to, and cross-collection comparison can't be a single quantum graph anyway, because the same dataset type can't be an input from two collections at once.

**Explore page.** The report directory also holds `explore.html`, which draws the statistics without any server. Static `public_html` pages can't query the butler, so `cpv_calib_report` copies each collection's statistics into `data/<input collection>/`, with `/` replaced by `_`:

- `data.js`: every scalar summary column, the derived focal-plane statistics, and each amplifier-level test's value and status, about 2.5 MB per epoch for 189 detectors.
- `verifyCalibSummaryScalars.parq` and `verifyCalibStats.parq`: the same tables, for download.

`data/geometry.js` holds the amplifier positions and `data/epochs.js` lists the epochs, ordered by PTC calibration date. The page is plain JavaScript and SVG and loads its data with `<script>` tags, so it also works from `file://` with no internet access. It shows:

- a focal-plane map and a histogram by detector type for any statistic or test, for epoch A or as B − A or B / A − 1;
- the verification table for both epochs, with changed statuses highlighted.

Clicking a detector on the map opens `detector.html?det=<id>&a=<collection>&b=<collection>`. It shows that detector's failing amplifiers per test and every detail figure (`verifyCalibDetail_*`) for collection A, with collection B's figure beside it when one is chosen. Each collection's detail figures are copied to `data/<collection>/detail/<plot>/<detector>.png`; the per-plot focal-plane pages read the reference collection's copies, so nothing is stored twice. Together with the explore page, this covers what the old "summary" and "detailed" reports showed, so it can replace them.

`--data-only` adds an epoch (its statistics and detail figures) to an existing report without rewriting the summary or per-plot pages.

### 4. Calibrated PTC: `verifyPtcCalibrated` (Feature 3)

This follows RTN-117 §Verification: *"rerun the PTC analysis on the same flat pairs after applying the full set of candidate calibrations, including crosstalk, linearity, deferred charge, and BF corrections, with defects masked."* The `ptcCalibrated` subset runs:

1. `verifyPtcCalibratedIsr` (`IsrTaskLSST`, configured with `configureIsrTaskLSSTForCalibrations` plus bias, dark, crosstalk, linearizer, deferred charge, defects and brighter-fatter corrections). It also runs `isrStats.doCtiStatistics` for serial EPER and per-amplifier image statistics for the defects test, written as `verifyPtcCalibratedIsrStatistics`. The exact config is an open question below.
2. `verifyPtcCalibratedExtractPair` (`lsst.cp.pipe.ptc.PhotonTransferCurveExtractPairTask`, with photodiode extraction on so step 4 can run).
3. `verifyPtcCalibratedSolve` (`PhotonTransferCurveSolveTask`), which writes **`verifyPtcCalibrated`** (`PhotonTransferCurveDataset`, `{instrument, detector}`).
4. `verifyPtcCalibratedResidualLinearizer` (existing `CpvLinearitySolveTask`) refits a linearizer to the calibrated PTC. This gives `verifyLinearizerResidual`, the input for the RTN-117 residual non-linearity test.

**Size.** At the candidate PTC's settings (10 × 10 lags, 543 pairs) each calibrated PTC is about 22.6 MB, so about 4.6 GB for 205 detectors, which makes it the largest kept product. With `maximumRangeCovariancesAstier: 3` it's about 3.6 MB per detector, or 0.74 GB. That's an open question, because the fit range changes the fitted gain slightly. The ISR'd flats (`verifyPtcCalibratedIsrExp`) are intermediates in their own RUN, pruned once the products exist.

### 5. Residual tests on bias, dark and flat frames

Most DMTN-101 bias, dark and flat tests, and RTN-117's bias and dark rows, need the candidate calibrations applied to bias, dark and flat exposures. Neither the summary nor the calibrated PTC covers that. `CpVerifyResidualStatsTask` (`{instrument, detector}`) takes N bias, N dark and N flats per band for one detector. It runs `IsrTaskLSST` as a subtask **in memory**, one exposure at a time. It keeps only per-(exposure, amplifier) statistics (clipped mean and stdev, CR-rejected stdev, overscan noise, reusing `CpVerifyStatsTask.amplifierStats()` and `crImageStats()`) and running sums for the even/odd dark halves. It writes one small `verifyResidualStats` table per detector, and no images. With RTN-117's 40 bias and 40 darks on 205 detectors, persisting ISR output would mean about 8,200 full frames per type, roughly 1 TB per type at 110–165 MB per frame. This task avoids writing them. It's a separate subset (`residuals`) so it can be skipped.

### 6. Verification statistics: `verifyCalibStats`

**Why a separate product.** The verification metrics need inputs that `verifyCalibSummary` doesn't have (the calibrated PTC and residual stats). They're judged against thresholds that change more often than the calibrations, and they live at three levels (amplifier, detector, focal plane). Keeping them separate means they can be recomputed in seconds when a threshold changes or when the calibrated PTC finishes, without touching the 0.35 GB summary.

**How the calibrated-PTC dependency is handled.** Each metric is computed at the lowest level where its inputs live:
- `CpVerifyCalibStatsTask` (`{instrument, detector}`) takes `verifyCalibSummaryDet`. It also takes `verifyPtcCalibrated`, `verifyPtcCalibratedIsrStatistics`, `verifyLinearizerResidual` and `verifyResidualStats`, all optional (`minimum=0`). It writes the detector's amplifier- and detector-level values to `verifyCalibStatsDet`.
- `CpVerifyCalibStatsMergeTask` (`{instrument}`) stacks the detectors and computes population tests (a00 against the detector-type population) and focal-plane tests (inter-chip flat scatter). It then applies the thresholds file to every row and adds one focal-plane summary row per test.
- A metric whose input is missing gets `status = NOT_RUN`, never a silent pass. So the `stats` subset can run right after `summary` for the calib-only tests, and be rerun once `ptcCalibrated` and `residuals` finish. When the whole pipeline runs at once, the quantum graph orders it automatically.

**Format.** A long table, one row per (test, level, detector, amplifier):

| Column | Type | Notes |
|---|---|---|
| `test` | str (dictionary) | key in the thresholds file, e.g. `ptc_turnoff` |
| `calib` | str | `bias`, `dark`, `flat_r`, `defects`, `ptc`, `ptcCalibrated`, `linearizer`, `cti`, … |
| `level` | str | `amp`, `detector` or `focalPlane` |
| `detector`, `amplifier` | int16, str | −1 / "" when not applicable |
| `value` | float64 | the tested quantity, in the units the threshold uses |
| `threshold` | float64 | copied from the thresholds file for self-containment |
| `status` | str | `PASS`, `FAIL`, `NOT_RUN` (input missing), `NOT_APPLICABLE` (e.g. bad amplifier) |
| `median`, `scatter`, `worst`, `nFail`, `nTotal` | float64, int32 | focal-plane summary rows only: the RTN-117 "Measured" column |
| `table.meta` | | thresholds-file hash, input dataset IDs, N exposures used per residual type |

About 32 amplifier-level tests × 3,280 + 7 detector-level × 205 + about 45 focal-plane rows ≈ 106,000 rows. That's **about 7 MB in memory and 1 MB on disk** (measured on a synthetic table of that shape). A wide per-amplifier table would be about 0.9 MB but can't hold the detector and focal-plane rows or the `NOT_RUN` states cleanly.

**Metrics.** Source: **S** = `verifyCalibSummary`, **C** = calibrated-PTC path, **R** = residual subset. DMTN-101 numbers are the ones cited in the cp_verify code. DMTN-101 itself couldn't be read here (see Open questions).

| ID | Metric | Level | Requirement | Reference | Source |
|---|---|---|---|---|---|
| **Bias** | | | | | |
| B1 | Bias-corrected bias mean | amp | consistent with 0: \|mean\| < clipped σ | DMTN-101 4.2; RTN-117 | R |
| B2 | Clipped stdev vs PTC read noise | amp | (σ − σ_RN)/σ_RN ≤ 5% | DMTN-101 4.3; RTN-117 | R + S |
| B3 | Stdev after CR rejection vs clipped stdev | amp | within 5% | DMTN-101 4.4; RTN-117 | R |
| B4 | Noise added to an image by the bias | amp | < 2.5% | RTN-117 (text) | S |
| B5 | Overscan read noise vs PTC read noise | amp | within 5% (informational) | cp_verify `READ_NOISE_CONSISTENT` | R + S |
| **Dark** | | | | | |
| D1–D3 | Same as B1–B3 on bias- and dark-corrected darks | amp | as B1–B3 | DMTN-101 5.2–5.4; RTN-117 | R |
| D4 | Noise added at 31 s dark time | amp | < 2.5% | RTN-117 (text) | S |
| D5 | Even − odd half-dark mean | amp | consistent with 0 | RTN-117 | R |
| D6 | Even − odd half-dark stdev / expected (dark current + read noise) | amp | consistent with 1 | RTN-117 | R |
| **Flat** (per band) | | | | | |
| F1 | Flat-corrected flat scatter | amp | σ ≤ √mean (Poisson) | DMTN-101 10.X | R |
| F2 | Intra-chip scatter | detector | ≤ 5% | DMTN-101 10.Y | R |
| F3 | Inter-chip scatter | focal plane | ≤ 5% | DMTN-101 10.Z | R |
| **Defects** | | | | | |
| DF1 | Calibrated-flat median, defects masked | amp | consistent with 1 | RTN-117 | C |
| DF2 | Calibrated-flat clipped stdev / expected (shot + read) at ~10,000 e⁻ | amp | consistent with 1 | RTN-117 | C |
| DF3 | Fraction of amplifier masked | amp | informational | — | S |
| **PTC** | | | | | |
| P1 | Per-pair gain up to saturation vs candidate PTC gain | amp | max \|ĝ/g − 1\| ≤ 5% | RTN-117 (supersedes DMTN-101 6.1) | C + S |
| P2 | Calibrated PTC gain vs candidate gain | amp | within 5% | RTN-117 text (replaces DMTN-101 16.1 vs nominal) | C + S |
| P3 | Calibrated PTC read noise vs candidate | amp | within 5% | RTN-117 text (replaces DMTN-101 16.2, 6.2) | C + S |
| P4 | PTC turnoff | amp | ≥ 90,000 e⁻ | DMTN-101 16.3; RTN-117 | S |
| P5 | a00 vs detector-type population mean | amp (computed at merge) | within 5σ | RTN-117 (replaces DMTN-101 16.4 ranges) | S |
| P6 | Noise independent of signal (reduced χ² of `noiseList`) | amp | < 1.25 (informational) | cp_verify `NOISE_SIGNAL_INDEPENDENCE` | S |
| P7 | PTC read noise | amp | < 10 e⁻ | added for cp_verify (not in either document) | S |
| **Linearity** | | | | | |
| L1 | Residual non-linearity of a linearizer refit to calibrated flats | amp | < 0.1% (spline) | RTN-117; cp_verify `MAX_RESIDUAL_ERROR` (default 1%, to be aligned) | C |
| L2 | Candidate linearizer max \|fit residual / signal\| below turnoff | amp | informational | — | S |
| **Deferred charge** | | | | | |
| CT1 | Serial EPER after correction, up to saturation | amp | < 5×10⁻⁶ | RTN-117 | C |
| CT2 | Global CTI (not corrected) | amp | < 5×10⁻⁶ | RTN-117 (table notes) | S |
| **Brighter-fatter** | | | | | |
| BF2 | Calibrated-PTC C01 and C10 growth with flux after BF correction | amp | consistent with 0 (*proposed; not in either document*) | — | C |
| **Not automated here** (rows present with `NOT_RUN`) | | | | | |
| — | Visual inspection of inputs | — | no artifacts | RTN-117 | manual |
| — | BF size–magnitude relation δT/T | focal plane | < 10⁻³ | RTN-117; LPM-17 | on-sky |
| — | Crosstalk ghost residuals | amp | consistent with background | RTN-117 | on-sky |
| — | Crosstalk re-measured after correction | detector | no significant coefficients | cp_verify `NO_SIGNIFICANT_DETECTION` | needs crosstalk ISR |

Several requirements are only "consistent with 0 or 1" (B1, D5, D6, DF1, DF2). The thresholds file must pin a tolerance for each (e.g. k × the statistical error) before they can pass or fail (Open questions).

### 7. Thresholds file (Features 4 and 6)

`python/lsst/cp/verify/configs/verifyThresholds.yaml` is the single list of tests, keyed by the `test` names above. Each test is one of three kinds: relative to a fixed requirement, relative to another value in the same run, or relative to the detector population. None of them uses a stored nominal value, so the file doesn't go stale between epochs. `CpVerifyCalibStatsMergeTask` applies it and records its hash in `table.meta`. The CLI can re-evaluate an old `verifyCalibStats` against a newer file without rerunning anything. `doc/lsst.cp.verify/` gets an RST table generated from this file (the metrics table above), so DMTN-101 can point to one canonical list.

### Interfaces and data

**`verifyCalibSummary` schema (decided).** One row per `(detector, amplifier)`, at most 205 × 16 = 3,280 rows. Columns are named `<calib>_<stat>`; arrays are fixed-size list columns padded with NaN to a common length. All floats are float64.

| Calib | Columns (values per amplifier) | Source |
|---|---|---|
| keys | `detector` (int16), `amplifier` | camera |
| ptc | `gain`, `noise`, `turnoff`, `rolloff`, `rolloffTau`, `gainUnadjusted`, `isBad`; `aMatrix`, `bMatrix`, `noiseMatrix` (100 each); `rawMeans`, `expIdMask` (bool), `gainList`, `noiseList` (nPairs = 543 here); `covariances` (nPairs × 6 lags: 00, 01, 10, 11, 02, 20) | `ptc` table |
| linearizer | `abscissa`, `ordinate`, `fitResiduals` (1,086 each), `mask` (1,086 bool), `coeffs` (padded with NaN to the longest in the run: DoubleSpline has 132 to 166 by detector), `turnoff`, `maxSignal`, `isAbsRefAmp` | `linearizer` table |
| cti | `global`, `serialTurnoff`, `signals`, `serialEper` (1,086 each) | `cti` table |
| bias, dark | `median`, `sigma`, `p05`, `p95`, `min`, `max`, `noiseAdded` (7 each) | header percentiles. `noiseAdded` = √(1 + (σ·t/σ_read)²) − 1 with t = 1 (bias) and 31 s (dark). On dets 14 and 94 this gives 0.135% (bias) and 0.30% (dark), matching RTN-117's 0.13% and 0.29% |
| flat (6 bands) | `median`, `sigma`, `p05`, `p95`, `min`, `max` (6 × 6) | header percentiles |
| electroBfDistortionMatrix | 9 fit parameters (`thickness`, `pixelsize`, `zq`, `zsh`, `zsv`, `a`, `b`, `alpha`, `beta`), repeated on the detector's 16 rows | `electroBfDistortionMatrix` table |
| crosstalk | `coeffs`, `coeffsSqr` (16 each: this amp's row of the 16 × 16 linear and quadratic matrices, NaN where invalid) | `crosstalk` table |
| defects | `frac` (fraction of the amp masked); `boxes` (variable-length int32, for the defect map) | `defects` + amp bboxes |
| histograms | 100-bin pixel histograms for bias, dark and 6 flats (800 int32) | images |
| `table.meta` | per calib type: run, calibDate, seqfile, nInputs; per (calib, detector): dataset UUID; `schemaVersion`. No detector-level parameters | 0.14 MB of JSON |

**Size of the decided schema, full focal plane: about 0.30 GB in memory and 0.35 GB on disk (parquet).** That's about 90 kB per amplifier, or 1.5 MB per detector, compared with 845 MB per detector for the calibration files themselves. Measured on real rows from detectors 14 and 94, scaled to 3,280 rows; a 205-detector synthetic table streamed to parquet agreed within 3%.

| Column group | In memory |
|---|---|
| linearizer curves and coefficients | 90 MB |
| `ptc_covariances` (543 pairs × 6 lags) | 85 MB |
| cti curves | 57 MB |
| ptc `gainList`, `noiseList`, `expIdMask` | 29 MB |
| `ptc_rawMeans` | 14 MB |
| pixel histograms | 10.5 MB (4.6 MB on disk) |
| ptc a, b and noise matrices + scalars | 8 MB |
| bias, dark, flat stats; crosstalk; ebf; defects | 3 MB |

Alternatives that were measured and not chosen: all 100 lags (1.64 GB in memory / 1.71 GB on disk), float32 arrays (0.16 GB with 6 lags), and scalars only (3 MB). The prototype's bias-vs-dark 2D histogram is left out (131 MB in memory, 99% empty bins). Reports that only need scalars read a column subset, about 3 MB.

**Thresholds file (excerpt):**

```yaml
ptc_turnoff:            # P4
  calib: ptc
  level: amp
  test: {min: 90000}    # electron
  source: "DMTN-101 16.3; RTN-117 tab:verification_tests"
ptc_a00:                # P5
  calib: ptc
  level: amp
  test: {populationSigma: 5, groupBy: detectorType}
  source: "RTN-117 tab:verification_tests (replaces a00{Min,Max}{ITL,E2V})"
bias_noise:             # B2
  calib: bias
  level: amp
  test: {maxFrac: 0.05}   # value is (sigma - sigma_RN) / sigma_RN
  source: "DMTN-101 4.3; RTN-117 tab:verification_tests"
ptcCalibrated_gainPair: # P1
  calib: ptcCalibrated
  level: amp
  test: {absMax: 0.05}
  source: "RTN-117 tab:verification_tests"
cti_serialEper:         # CT1
  calib: cti
  level: amp
  test: {max: 5.0e-6}
  source: "RTN-117 tab:verification_tests"
```

Test kinds: `min`, `max`, `absMax`, `range`, `maxFrac`, `consistentWith` + `nSigma`, `populationSigma` + `groupBy`.

**New dataset types** *(names tentative)*

| Dataset type | Dimensions | Storage class | Size (205 dets) | Lifetime |
|---|---|---|---|---|
| `verifyCalibSummaryDet` | instrument, detector | ArrowAstropy | 1.5 MB each | intermediate |
| **`verifyCalibSummary`** ① | instrument | ArrowAstropy | 0.35 GB | **keep** |
| `verifyCalibStatsDet` | instrument, detector | ArrowAstropy | ~5 kB each | intermediate |
| **`verifyCalibStats`** ② | instrument | ArrowAstropy | ~1 MB | **keep** |
| `verifyPtcCalibratedIsrExp` | instrument, exposure, detector | Exposure | large | intermediate, pruned |
| `verifyPtcCalibratedIsrStatistics` | instrument, exposure, detector | StructuredDataDict | small | intermediate |
| **`verifyPtcCalibrated`** ③ | instrument, detector | PhotonTransferCurveDataset | 4.6 GB (0.74 GB at 3 × 3 lags) | **keep** |
| `verifyLinearizerResidual` | instrument, detector | Linearizer | ~1.4 MB each | intermediate |
| `verifyResidualStats` | instrument, detector | ArrowAstropy | small | intermediate |
| `verifyCalibFocalPlane_<name>` | instrument | Plot | | keep |
| `verifyCalibDetail_<name>` | instrument, detector | Plot | | keep (optional subset) |

**New pipeline:** `pipelines/LSSTCam/verifyCalibs.yaml` imports `pipelines/_ingredients/verifyCalibsLSST.yaml`, with subsets `summary` (default), `ptcCalibrated`, `residuals`, `stats` and `detailedPlots`. BPS template: `bps/templates/bps_verify_calibs.yaml`.

**New modules:** `summarize.py` (pure stat functions), `calibSummary.py`, `ptcCalibrated.py`, `residualStats.py`, `calibStats.py`, `thresholds.py`, `plots.py`, `plotTasks.py`, `compare.py`, and `calibReport.py` (from the prototype).

## Alternatives considered

| Option | Pros | Cons | Verdict |
|---|---|---|---|
| **Three products: summary, stats, calibrated PTC** | Measurements, judgements and the expensive calibrated PTC have separate lifecycles; stats rerun in seconds | Three task pairs to write | ✅ Chosen |
| Verification values as `pass_<test>` columns in `verifyCalibSummary` (v0.1–0.3) | One product | Needs the calibrated PTC and residuals before the summary can be written; can't hold detector and focal-plane rows; rebuilding 0.35 GB to change a threshold | ❌ |
| Wide per-amplifier stats table | 0.9 MB; easy focal-plane maps | No natural place for detector, focal-plane or `NOT_RUN` rows | ❌ Long table; maps pivot it |
| Residual tests via standard `IsrTaskLSST` with persisted images | Reuses existing pipeline pattern | ~1 TB per type for RTN-117's N = 40 | ❌ Unless the in-memory spike fails |
| Keep the prototype as a SLURM script | Already works; simplest | No persisted product; one node; can't compare without re-running | ❌ Reuse its functions instead |
| Slim the existing det → exp → run hierarchy | Small diff | Still reruns ISR on every exposure; doesn't fix pain points 3–5 | ❌ |
| Write the HTML report inside a pipeline task | Everything in one `pipetask run` | Tasks shouldn't write outside the butler; can't compare collections | ❌ Plots in the pipeline, HTML from the CLI |
| A certified, epoch-dependent reference summary for pass/fail | Automatic per-epoch reference | More moving parts; a thresholds file was chosen | ❌ Not now |

## Impact and risks

| Area / risk | Impact | Likelihood | Mitigation |
|---|---|---|---|
| Calibration lookup at `{instrument, detector}` with no temporal anchor. This works for ticket RUN collections, but `LSSTCam/calib` needs a timespan | High | Med | Spike first in Step 3. Fall back to the `CpVerifyCalibConnections` deferred-load `raw` anchor, or a config option for a reference `day_obs` |
| `CpVerifyResidualStatsTask` must mirror `IsrTaskLSST`'s calibration connections to run it in memory, and can drift from ip_isr | Med | Med | Build its connections from `IsrTaskLSSTConnections` rather than copying; pipeline test that both resolve the same inputs. Fallback: standard ISR with a pruned RUN |
| Calibrated-PTC ISR intermediates (full-frame flats × all pairs × 205 detectors) | High | High | Own RUN, `butler remove-runs` once ③ exists. A fused ISR + extract task (needs cp_pipe changes) is a later option |
| "Consistent with" requirements have no numeric tolerance | Med | High | Pin each in the thresholds file before Step 9 (Open questions) |
| The DMTN-101 test list here is reconstructed from code citations | Med | Med | Cross-check against DMTN-101 before Step 4 |
| Dynamic `Plot` connections make the pipeline graph harder to read | Low | Med | Follow the analysis_tools precedent; unit-test connection construction from config |
| About 4,000 detail `Plot` datasets for a full camera | Med | Med | Separate `detailedPlots` subset, off by default |
| Schema changes break comparisons between old and new tables | Med | Med | `schemaVersion` in meta; the compare tool joins on shared columns and warns about the rest |
| Number of PTC pairs differs between detectors in a run | Low | Low | Pad to the run maximum with NaN and `expIdMask = False` |
| Old and new pipelines diverge in the numbers they report | Med | Med | Parity test in Validation; document intentional differences |
| Losing a path to Sasquatch (RTN-117 §Data Monitoring) | Low | Low | Non-goal for now; a dispatcher could read `verifyCalibStats` later |

## Validation

- **Parity with the existing code:** on the same collection, `ptc_gain`, `ptc_noise` and `ptc_turnoff` in ① match `PTC_PTC_GAIN`, `PTC_PTC_NOISE` and `PTC_PTC_TURNOFF` in `verifyPtcResults`. B1–B3 and D1–D3 values from `verifyResidualStats` match the old `verifyBias`/`verifyDark` `MEAN`, `NOISE` and `CR_NOISE` columns for the same exposures.
- **Reproduce RTN-117 `tab:verification_tests`** from the focal-plane rows of ② on the calibration collection behind RTN-117. Matching every automatable "Measured" value within rounding is the end-to-end acceptance test:
  - bias mean −0.007 ± 0.032 e⁻; clipped stdev +0.03% (max +4.4%); noise added 0.13%; CR ratio 1.016 (max 1.018)
  - dark mean 0.015 ± 0.044 e⁻; clipped stdev −0.22% (max +3.3%); noise added 0.29%; even/odd mean 0.019 ± 0.043 e⁻, stdev 1.002× expected (max 1.007)
  - defects median 0.9999 (min 0.9952, max 1.0052); stdev 1.02× expected at 10,200 e⁻
  - per-pair gain −0.61% (max −2.95%); turnoff median 106,671 e⁻, 274 of 3,030 below 90,000 e⁻; a00 0.39σ (max 20.3σ)
  - residual non-linearity 0.0015% (max 0.094%); serial EPER median 9.7×10⁻⁷ (max 4.0×10⁻⁶); global CTI 26 of 3,072 above 5×10⁻⁶
- **Missing inputs:** running `stats` with only `summary` done gives `NOT_RUN` (not `PASS`) for every C and R test.
- **Performance (G7):** for one calibration run, compare dataset count, bytes and BPS wall time between the old LSSTCam verify pipelines and each new subset.
- **Unit tests:** `tests/test_thresholds.py` (each test kind, including `NOT_RUN`), `tests/test_summarize.py` (mock calibs built with `lsst.ip.isr`), `tests/test_calibStats.py` (synthetic inputs for every metric ID), `tests/test_plotTasks.py` (dynamic connections), `tests/test_compare.py` (a table compared with itself gives zero differences), and the new pipeline registered in `tests/test_pipelines.py`.
- **Retrieval check:** the report CLI makes one `butler.get` per product per collection plus one `retrieve_artifacts` call.

## Implementation plan

Each step leaves the old pipelines untouched and the package building and testing cleanly.

- [ ] **Step 0: Baseline.** Pick the reference calibration collection (the one behind RTN-117). Run the current `verifyPtc`, `verifyBias`, `verifyDark` and `verifyLinearizer` on it, and record dataset count, bytes and wall time. → *Check:* numbers recorded under Validation.
- [ ] **Step 1: Thresholds file and evaluator.** Add `configs/verifyThresholds.yaml` with every metric ID above, plus `thresholds.py` (`loadThresholds()`, `evaluate(table, thresholds) -> Table`, including `NOT_RUN`). → *Check:* `tests/test_thresholds.py` passes; every row of the metrics table has an entry.
- [ ] **Step 2: Summarizers.** Add `summarize.py` with one pure function per calib type, ported from `docs/design/calib-summary-prototype/build_full.py` and the prototype branch, producing the decided schema. → *Check:* `tests/test_summarize.py`; output equals the prototype table for detectors 14 and 94.
- [ ] **Step 3: Summary tasks and pipeline (①).** Start with a spike on the calibration lookup (RUN collection and `LSSTCam/calib`). Then add `calibSummary.py`, `_ingredients/verifyCalibsLSST.yaml` (`summary` subset), `LSSTCam/verifyCalibs.yaml` and `bps/templates/bps_verify_calibs.yaml`, and register the pipeline in `test_pipelines.py`. → *Check:* `pipetask run -p …#summary` on detectors 14 and 94, then the full camera on BPS; size ≈ 0.35 GB; the parity test passes.
- [ ] **Step 4: Verification stats, calib-only tests (②).** Add `calibStats.py` (`CpVerifyCalibStatsTask`, `CpVerifyCalibStatsMergeTask`) and the `stats` subset, implementing the **S** metrics (B4, D4, DF3, P4–P6, L2, CT2). Everything else gets `NOT_RUN`. → *Check:* turnoff and global-CTI rows reproduce RTN-117; the missing-inputs test passes.
- [ ] **Step 5: Focal-plane plots.** Add `plots.py` (port `plotSummary`, `ampPatches`, `focalPlaneExtent`, `addColorbar`) and `CpVerifyFocalPlanePlotTask` with outputs built from config, including one map per verification test. → *Check:* adding a plot is one config entry (`test_plotTasks.py`).
- [ ] **Step 6: Detailed plots.** Add `CpVerifyDetectorPlotTask` reading `verifyCalibSummaryDet` (port `plotPtc`, `plotBias`, `plotDefects`, `plotCti`, `plotLinearizer`, `plotBiasVsDark`; drop `plotBfk`) as the `detailedPlots` subset. → *Check:* the full camera on BPS finishes faster than `slurm/cpv_calib_plots.sh`; images match the prototype.
- [ ] **Step 7: Report and compare CLI.** Port `calibReport.py`, add `compare.py` (`comparisonFigure`, `statusChanges`) and `bin.src/cpv_calib_report.py`, with the RTN-117-style table as the front page. → *Check:* the single-collection report reproduces the prototype; a two-collection report on two real epochs.
- [ ] **Step 8: Calibrated PTC (③).** Add the `ptcCalibrated` subset (`verifyPtcCalibratedIsr` with CTI and image statistics, `…ExtractPair`, `…Solve` → `verifyPtcCalibrated`, `…ResidualLinearizer`). Add the **C** metrics (DF1, DF2, P1–P3, L1, CT1, BF2) to `CpVerifyCalibStatsTask`. Document pruning the ISR run. → *Check:* reproduce the RTN-117 per-pair gain, defects, residual non-linearity and EPER rows on detectors 14 and 94, then the full camera.
- [ ] **Step 9: Residual tests.** Spike running `IsrTaskLSST` in memory inside `CpVerifyResidualStatsTask`. Then add the `residuals` subset and the **R** metrics (B1–B3, B5, D1–D3, D5, D6, F1–F3). → *Check:* parity with the old `verifyBias`/`verifyDark` on the same exposures; reproduce the RTN-117 bias and dark rows; no images persisted.
- [ ] **Step 10: Docs.** Generate the metrics/thresholds RST table into `doc/lsst.cp.verify/`, and update `using-cp-verify.rst` and `README.md`. Fix the `LsstComCam` instrument line in `LSSTCam/verifyGainFromFlatPairs.yaml` on its own ticket. → *Check:* `package-docs build` passes.
- [ ] **Step 11: Full RTN-117 reproduction.** Run all subsets on the reference collection and compare ② with `tab:verification_tests`. → *Check:* every automatable row matches within rounding.
- [ ] **Step 12: Use it at a TAXICAB review** for one real calibration epoch. → *Check:* the report replaces the hand-made verification plots for that review.
- [ ] **Step 13: Deprecate the old LSSTCam pipelines and report scripts.** Follow the DM deprecation policy. → *Check:* deprecation warnings emitted; tests updated.

## Open questions

- [ ] What is the exact ISR config for the calibrated PTC? Are gains applied (electrons, so expect gain ≈ 1) or not? RTN-117 says the per-pair gain is computed "all in ADU". Is `doFlat` on (needed for DF1 and DF2)? Do we reuse cpPtc's flat-pair selection as is? (owner: Alex, blocking: Step 8)
- [ ] Keep the calibrated PTC at 10 × 10 lags (4.6 GB, same fit as the candidate) or 3 × 3 (0.74 GB, slightly different fitted gain)? (owner: Alex, blocking: Step 8)
- [ ] What tolerance does "consistent with" mean for B1, D5, D6, DF1 and DF2 (e.g. within 3σ of the statistical error)? (owner: Alex, blocking: Step 9)
- [ ] Residual tests: how many exposures per type (RTN-117 used 40 bias and 40 darks), and should they be the inputs used to build the calibration (internal) or held out (external)? Should per-amp values be the median or the worst over exposures? (owner: Alex, blocking: Step 9)
- [ ] Should the flat tests F1–F3 use flat exposures in all 6 bands in `residuals`, or the calibrated-PTC flats (one band)? (owner: Alex, blocking: Step 9)
- [ ] Is the DMTN-101 test list complete? It was reconstructed from cp_verify code citations (4.2–4.4, 5.2–5.4, 6.1–6.2, 10.X–Z, 16.1–16.4) because DMTN-101 couldn't be read here. A local clone would settle it. (owner: Alex, blocking: Step 4)
- [ ] Keep BF2 (calibrated-PTC covariance growth after BF correction) as a test, or informational only? It's not in either document. (owner: Alex, blocking: no)
- [ ] Which collection is the reference for reproducing RTN-117's measured values? (owner: Alex, blocking: Step 0)
- [ ] Should the default input be ticket RUN collections only (pre-certification, per DMTN-222), or also certified `LSSTCam/calib` with a time anchor for epoch comparisons? (owner: Alex, blocking: Step 3 spike)
- [ ] Is assembling the HTML from a CLI after the pipeline acceptable, given that plots are made in the pipeline? Could a BPS `finalJob` run it automatically? (owner: Alex, blocking: Step 7)
- [ ] Crosstalk coefficient rows: confirm that row i of `CT_COEFFS` is the amplifier receiving crosstalk. (owner: Alex, blocking: Step 2)

## Assumptions

- Candidate calibrations follow DMTN-101 / DMTN-222 production and naming (`LSSTCam/calib/DM-XXXXX/...` RUN collections), and verification runs before certification.
- LSSTCam has 205 detectors (at most 3,280 amplifiers). Bad or missing calibrations are rows with NaN, not errors.
- All detectors in one run share the same PTC pair list length (543 in `LSSTCam/calib/current`).
- `Plot` storage class, parquet column-subset reads and `butler.retrieve_artifacts` are available in the target stack version.
- The prototype branch `u/abrought/plotting` and `docs/design/calib-summary-prototype/` are the starting point for stats and plotting code.

## Decision log

| Date | Decision | Rationale |
|---|---|---|
| 2026-12-27 | New pipelines alongside the existing ones; deprecate the old ones later | Lets the new outputs be validated against the old ones before anything is removed |
| 2026-12-27 | Pass/fail from a thresholds file only (no obs_lsst nominal values, no reference-collection standard) | Requirements, same-run and population tests don't go stale across epochs |
| 2026-12-27 | No analysis_tools in the new pipelines | Its metrics and plots aren't used and are hard to extend |
| 2026-12-27 | Calibrated PTC = PTC rerun on the same flat pairs with the full candidate calibration set (crosstalk, linearity, deferred charge, BF, defects masked) | RTN-117 §Verification |
| 2026-12-27 | bfk is not summarized or plotted; `electroBfDistortionMatrix` fit parameters are | bfk is no longer used |
| 2026-12-27 | `verifyCalibSummary` stores float64, only covariance lags with i + j ≤ 2, plus every field the detailed plots need: about 0.35 GB on disk | Covers all plots and tests; 5× smaller than all 100 lags; 0.35 GB judged reasonable |
| 2026-12-27 | Three kept products: `verifyCalibSummary`, `verifyCalibStats`, `verifyPtcCalibrated` | Measurements, judgements and the expensive calibrated PTC have different inputs and lifecycles |
| 2026-12-27 | `verifyCalibStats` is a long table with amp, detector and focal-plane rows and `NOT_RUN` for missing inputs | Handles mixed levels and partial runs; focal-plane rows regenerate the RTN-117 table |
