# Preprocessing extracted features

> [!WARNING]
> **The HLHS (`hlhs`) and y2/y3 (`y2_y3`) plate groups are out of date and must be rerun before they are used.**
> Only the 3 ICM/DCM subtyping plates (`CARD-CelIns-CX7_260814100001`, `CARD-CelIns-CX7_261202170001`, `CARD-CelIns-CX7_261203110001`) use the updated illumination correction (`illum_fitpoly.cppipe`, Fit Polynomial smoothing) and the updated single-cell QC in `1.sc_quality_control.ipynb`.
> The HLHS plates (`CARD-CelIns-CX7_260407120001`, `CARD-CelIns-CX7_260407190001`) and y2/y3 plates (`CARD-CelIns-CX7_260817090001`, `CARD-CelIns-CX7_260817180001`) were illumination corrected with the original `illum.cppipe` (Median Filter smoothing), and their profiles were made with the older single-cell QC.
> The updated QC adds two conditions that remove cells: cells that are small for their nucleus (cell/nucleus area ratio) and mis-segmented cells from low F-actin contrast.
> To bring them up to date, rerun illumination correction with the new pipeline, then feature extraction, then every notebook in this module, for each group.
> See [1.illumination_correction](../1.illumination_correction/) for the pipeline change.

In this module, we apply preprocessing scripts to:

1. Harmonize the extracted features from SQLite to single-cell parquet profile with CytoTable.
2. Clean the single-cell profile to remove mis-segmentations and blurry cells with coSMicQC.
3. Annotate, normalize, and feature select the profile with Pycytominer.
4. Aggregate the QC'd single-cell profiles to well-level (bulk) profiles with the median, then annotate, normalize, and feature select the bulk profiles with Pycytominer.

## Perform preprocessing on data

To perform preprocessing on the profile, run the bash script [perform_preprocessing.sh](./perform_preprocessing.sh) using the command below:

```bash
source perform_preprocessing.sh
```

Each plate is annotated with its own platemap, using the plate to platemap mapping in [barcode_platemap.csv](../0.download_data/metadata/barcode_platemap.csv).
To add a new plate, add its platemap to [platemaps](../0.download_data/metadata/platemaps/) and a row for the plate to `barcode_platemap.csv`.
New plates use the default single-cell QC thresholds in `1.sc_quality_control.ipynb`, so check the QC figures in [qc_figures](./qc_figures/) for each new plate.

To run this preprocessing for the `hlhs` or `y2_y3` plate group instead, run each notebook (`0.convert_cytotable.ipynb`, `1.sc_quality_control.ipynb`, `2.single_cell_processing.ipynb`, `3.bulk_processing.ipynb`) manually with `plate_group` set accordingly (e.g. via papermill `-p plate_group hlhs` or `python nbconverted/<script>.py --plate-group hlhs`), since `perform_preprocessing.sh` only runs the `icm_dcm` group.
See [1.illumination_correction](../1.illumination_correction/) for what each of the 3 groups (`icm_dcm`, `hlhs`, `y2_y3`) means.

## How long it takes

Run on a 16-core (CPU) machine with 125 GB of RAM.
Plates are processed one after another, but every step is fast, so the whole module takes a few minutes.

| Step | Time per plate | Notes |
| --- | --- | --- |
| Convert SQLite to parquet with CytoTable (`0.convert_cytotable`) | ~20 seconds | Measured on `CARD-CelIns-CX7_260817180001` (the largest subtyping plate) |
| Single-cell QC with coSMicQC (`1.sc_quality_control`) | ~20–45 seconds | Run per plate with papermill (`render_images = False`); HLHS plates are at the higher end |
| Annotate, normalize, and feature select single cells (`2.single_cell_processing`) | ~10 seconds (subtyping), ~1 minute (HLHS) | 37 seconds for the notebook with 3 subtyping plates |
| Aggregate and process bulk profiles (`3.bulk_processing`) | ~5 seconds | 19 seconds for the notebook with 3 subtyping plates |

Rerunning this module on all plates (subtyping and HLHS) should take less than ~10 minutes.

