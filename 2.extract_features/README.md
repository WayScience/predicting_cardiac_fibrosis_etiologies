# Segmentation and feature extraction

In this module, we apply a modified version of the CellProfiler analysis pipeline from the [cellpainting_predicts_cardiac_fibroblasts](https://github.com/WayScience/cellpainting_predicts_cardiac_fibrosis) repository.

## CellProfiler pipeline

The pipeline that we will be utilizing performs two tasks:

1. Segmentation for cellular compartments (nuclei, cells, and cytoplasm)
2. Extract features from compartments per channel.

## Perform analysis on data

To segment and extract features from the plate, run the bash script [perform_extraction.sh](./perform_extraction.sh) using the command below:

```bash
source perform_extraction.sh
```

Plates are found from the LoadData CSVs with illumination functions in [loaddata_csvs](./loaddata_csvs/).
[0.create_loaddata_with_illum_csv.ipynb](./0.create_loaddata_with_illum_csv.ipynb) only writes a CSV for a plate once all of its illumination functions exist, so run [module 1](../1.illumination_correction/) first for new plates.
Plates that already have a complete SQLite output (one row in `Per_Image` for every image set in the LoadData CSV) are skipped, so only new (or incomplete) plates are run.

Options for both notebooks (set in the notebook or pass to the script):

- `--plate-group icm_dcm|hlhs|y2_y3`: which group of plates to run -- `icm_dcm` (default, LoadData CSVs in `loaddata_csvs/`, outputs to `cp_output/`), `hlhs` (`loaddata_csvs/hlhs_run/`, `cp_output/hlhs_run/`), or `y2_y3` (`loaddata_csvs/y2_y3/`, `cp_output/y2_y3/`) -- see [1.illumination_correction](../1.illumination_correction/) for what each group means.
- `--overwrite true` (`1.extract_features` only): rerun every plate in the current group. The CellProfiler pipeline never overwrites the database, so the notebook stops and lists the plate folders in `cp_output` to move or delete first.

```bash
python nbconverted/0.create_loaddata_with_illum_csv.py --plate-group hlhs
python nbconverted/1.extract_features.py --plate-group hlhs --overwrite true
```

## How long it takes

Run on a 16-core (CPU) machine with 125 GB of RAM, with images read from the mounted lab drive.
Each plate runs as its own CellProfiler process, so plates run in parallel (up to 15 at a time).

| Step | Time | Notes |
| --- | --- | --- |
| Create LoadData CSVs with illum functions (`0.create_loaddata_with_illum_csv`) | a few seconds | |
| Segmentation and feature extraction (`1.extract_features`) | ~30–32 hours per plate | 1,500 image sets per plate (~75 seconds per image set). The 3 subtyping plates ran in parallel and took 30.1–31.6 hours (2026-09-04 to 2026-09-05); the 2 HLHS plates took 31.9–32.1 hours (2026-05-20 to 2026-05-21) |

This is by far the slowest module. Estimate for rerunning all 7 plates at once: ~1.5 days or a bit more. This is an extrapolation, not a measured run. Running 2 plates in parallel (HLHS) and 3 plates in parallel (subtyping) both took ~30–32 hours per plate, and 7 processes still fit within the 15 parallel workers. It has not been tested how memory use and disk/network reads with 7 plates at once would slow things down.

