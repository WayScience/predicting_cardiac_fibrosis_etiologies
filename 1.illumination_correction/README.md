# Illumination correction & whole image quality control (QC)

In this module, we apply a modified version of the CellProfiler illumination correction pipeline from the [cellpainting_predicts_cardiac_fibroblasts](https://github.com/WayScience/cellpainting_predicts_cardiac_fibrosis) repository.

## CellProfiler pipeline

The pipeline that we will be utilizing performs two tasks:

1. Whole image quality control (QC) -> skip IC processing on an image set if it is over-saturated.
   Only saturation (`ImageQuality_PercentMaximal_<channel>`, flagged above 1.0 i.e. 100% of pixels at max intensity) is ever used to skip an image set here -- it is never based on blur.
   Blur-based filtering happens later anyway, per single cell rather than per whole image, in [3.preprocessing_profiles/1.sc_quality_control.ipynb](../3.preprocessing_profiles/1.sc_quality_control.ipynb).
   See "IC pipeline versions" below for a difference between the two `.cppipe` files here: whether blur metrics are computed (and wastefully exported, unused) at all.
2. Correct and save images for illumination errors

## IC pipeline versions

| Pipeline | Smoothing method | Blur metrics (`MeasureImageQuality`) | Used for |
| --- | --- | --- | --- |
| [`pipeline/illum.cppipe`](./pipeline/illum.cppipe) (original) | Median Filter | Computed and exported, but unused (never used to skip; see QC note above) | The `hlhs` and `y2_y3` plate groups -- `y2`/`y3` (`CARD-CelIns-CX7_260817090001`, `CARD-CelIns-CX7_260817180001`) are already IC'd and intentionally left as-is for now |
| [`pipeline/illum_fitpoly.cppipe`](./pipeline/illum_fitpoly.cppipe) (new, 2026-12-15) | Fit Polynomial | Disabled -- same reasoning, just no longer wasting compute on an unused metric | The 3 ICM/DCM subtyping plates: `y1` (`CARD-CelIns-CX7_260814100001`, rerun), plate map 3.0 (`CARD-CelIns-CX7_261202170001`), plate map 4.0 (`CARD-CelIns-CX7_261203110001`) |

**Why the smoothing change:** the original pipeline's `CorrectIlluminationCalculate` modules used `Regular` + `Median Filter` smoothing on a 0.2x-downsampled average image.
On this dataset that produced blobby, non-smooth illumination functions -- picking up real cell/debris signal rather than a clean illumination field, rather than genuine vignetting (none of the channels showed a radially-symmetric pattern).
Switching only the smoothing method to `Fit Polynomial` (still `Regular`, still `All: Across cycles`, still `Rescale: Yes`, so no downstream `CorrectIlluminationApply` change needed) fits a single smooth low-order 2D surface instead, which can't represent local blobs by construction.
This was confirmed with a headless CellProfiler comparison on a 300-image subset of `CARD-CelIns-CX7_260814100001` -- it reproduces the smoothness of `CorrectIlluminationCalculate`'s `Background` method, but at `Regular` method's speed (`Background`'s per-image block-statistic step adds real per-image cost that `Fit Polynomial` does not):

![Comparison of the OLD (Median Filter) vs. NEW (Fit Polynomial) illumination functions, per channel](./illum_fitpoly_comparison.png)

**Why blur metrics were also disabled:** confirmed from the pipeline itself (`FlagImage`'s `Skip image set if flagged?` only lists `ImageQuality_PercentMaximal_<channel>` measurements) that blur has never been used to skip an image set here -- only saturation is.
`MeasureImageQuality` was still computing and exporting blur metrics (`Calculate blur metrics? = True`) for no reason, so the new pipeline turns that off (`Calculate blur metrics? = False`) to cut the wasted compute.
Saturation metrics and the saturation-based flagging (`Maximum value: 1.0` for all 5 channels) are unchanged.

`y2`/`y3` are a separate `y2_y3` plate group (own LoadData CSVs and `illum_directory` subfolder, same as `hlhs`) rather than being left in the `icm_dcm` group's skip-if-already-run logic, since that logic can't distinguish "already run with the pipeline we want" from "already run with the old pipeline."
See the "Gardening TODOs" GitHub issue for the planned follow-up cleanup (deciding whether `y2_y3` gets re-processed with the new pipeline later, and whether `hlhs` gets split into its own module).

## Perform IC on data

To calculate, apply, and save images that have been corrected, run the bash script [perform_ic.sh](./perform_ic.sh) using the command below:

```bash
source perform_ic.sh
```

Plates are split into 3 groups, each with its own LoadData CSV directory, `illum_directory` output, and (for `icm_dcm`) IC pipeline:

| `plate_group` | LoadData CSVs | `illum_directory` | Pipeline |
| --- | --- | --- | --- |
| `icm_dcm` (default) | `loaddata_csvs/` | `illum_directory/` | `illum_fitpoly.cppipe` (new) |
| `hlhs` | `loaddata_csvs/loaddata_csvs_hlhs/` | `illum_directory/hlhs_run/` | `illum.cppipe` (original) |
| `y2_y3` | `loaddata_csvs/loaddata_csvs_y2_y3/` | `illum_directory/y2_y3/` | `illum.cppipe` (original) |

To add a new plate: add its image folder to `IMAGE_INPUTS` for the right group in [0.create_loaddata_csv.ipynb](./0.create_loaddata_csv.ipynb) (set `plate_group` there first), then rerun it.
Plates that already have all five illumination functions (`<group's illum_directory>/<plate>/<plate>_Illum<channel>.npy`) are skipped, so only new plates are run -- except `y1`, which is intentionally forced to rerun once (see "IC pipeline versions" above).

Options for [1.illum_correct.ipynb](./1.illum_correct.ipynb) (set in the notebook or pass to the script):

- `--plate-group icm_dcm|hlhs|y2_y3`: which of the 3 groups to run (default `icm_dcm`).
  The HLHS LoadData CSVs are made by running `0.create_loaddata_csv.ipynb` with `plate_group = "hlhs"` (same for `y2_y3`).
- `--overwrite true`: rerun IC on every plate currently in the chosen group.
  For `icm_dcm`, a plate with existing (old-pipeline) output is cleared automatically rather than erroring; for `hlhs` and `y2_y3`, the notebook still stops and lists the plate folders in `illum_directory` to move or delete first.

```bash
python nbconverted/1.illum_correct.py --plate-group hlhs --overwrite true
```

## How long it takes

Run on a 16-core (CPU) machine with 125 GB of RAM, with images read from the mounted lab drive.
Each plate runs as its own CellProfiler process, so plates run in parallel (up to 15 at a time).

| Step | Time | Notes |
| --- | --- | --- |
| Create LoadData CSVs (`0.create_loaddata_csv`) | ~40 seconds for 5 plates | Scans the image folders on the mounted drive |
| Illumination correction (`1.illum_correct`) | ~1 hour 10 minutes per plate | 1,500 image sets per plate; the 3 subtyping plates ran in parallel and all finished in ~1 hour 10 minutes (CellProfiler logs from 2026-09-04) |

Estimate for rerunning IC on all 7 plates (5 subtyping + 2 HLHS) at once: ~1-1.5 hours.
This is an extrapolation, not a measured run.
Running 3 plates in parallel took the same time per plate as one plate is expected to take, and 7 processes still fit within the 15 parallel workers.
It has not been tested how memory use and reading 7 plates from the mounted drive at once would slow things down.
