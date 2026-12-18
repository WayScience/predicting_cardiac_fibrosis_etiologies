#!/usr/bin/env python
# coding: utf-8

# # Segment and extract features with CellProfiler
# 
# Plates are found from the LoadData CSVs with illumination functions made in `0.create_loaddata_with_illum_csv.ipynb`.
# Plates that already have a complete SQLite output (one row in `Per_Image` for every image set in the LoadData CSV) are skipped, so adding a new plate only runs feature extraction on that plate.
# Set `overwrite = True` (or run `python nbconverted/1.extract_features.py --overwrite true`) to rerun every plate in the current group.
# Set `plate_group` (or `--plate-group icm_dcm|hlhs|y2_y3`) to pick which of the 3 plate groups to run -- see [1.illumination_correction](../1.illumination_correction/) for what each group means.

# ## Import libraries

# In[1]:


import argparse
import pathlib
import pprint
import sqlite3
import sys
from contextlib import closing

import pandas as pd
from IPython.display import display

sys.path.append("../utils/")
import cp_parallel as cp


# ## Helper functions

# In[2]:


def str_to_bool(value) -> bool:
    """Convert a CLI string (e.g., "true", "1", "yes") to a boolean."""
    return str(value).strip().lower() in ("1", "true", "yes")


def count_extracted_image_sets(plate_output_dir: pathlib.Path) -> int:
    """Count the image sets in a plate's CellProfiler SQLite output (0 if there is no complete output).

    CellProfiler writes one row to Per_Image for each image set as it runs, so a
    partial run has fewer rows than the number of image sets in the LoadData CSV.
    """
    sqlite_files = list(plate_output_dir.glob("*.sqlite"))
    if len(sqlite_files) != 1:
        return 0
    with closing(sqlite3.connect(f"file:{sqlite_files[0]}?mode=ro", uri=True)) as conn:
        try:
            return conn.execute("SELECT COUNT(*) FROM Per_Image").fetchone()[0]
        except sqlite3.OperationalError:
            return 0


# ## Set paths and variables

# In[ ]:


# set the run type for the parallelization
run_name = "analysis"

# Select which group of plates to process: "icm_dcm", "hlhs", or "y2_y3"
plate_group = "icm_dcm"

# set to True to rerun plates that already have a complete SQLite output
overwrite = False

# Optional CLI fallback for direct script-style execution
parser = argparse.ArgumentParser(add_help=False)
parser.add_argument(
    "--plate-group", dest="plate_group", choices=["icm_dcm", "hlhs", "y2_y3"], default=plate_group
)
parser.add_argument(
    "--overwrite", dest="overwrite", type=str_to_bool, default=overwrite
)
args, _ = parser.parse_known_args(sys.argv[1:])
plate_group = args.plate_group
overwrite = args.overwrite

# path to analysis pipeline (same pipeline for all plate groups -- it only applies the
# illumination function computed in 1.illumination_correction, so it does not need to change
# when that module's IC pipeline does)
path_to_pipeline = pathlib.Path("./pipeline/analysis.cppipe").resolve(strict=True)

# Per-group directory with LoadData CSVs with paths to illumination corrected images, and
# output directory for SQLite database files per plate folder
PLATE_GROUPS = {
    "icm_dcm": {
        "loaddata_dir": pathlib.Path("./loaddata_csvs"),
        "output_dir": pathlib.Path("./cp_output"),
    },
    "hlhs": {
        "loaddata_dir": pathlib.Path("./loaddata_csvs/hlhs_run"),
        "output_dir": pathlib.Path("./cp_output/hlhs_run"),
    },
    "y2_y3": {
        "loaddata_dir": pathlib.Path("./loaddata_csvs/y2_y3"),
        "output_dir": pathlib.Path("./cp_output/y2_y3"),
    },
}
group_cfg = PLATE_GROUPS[plate_group]
loaddata_dir = group_cfg["loaddata_dir"].resolve(strict=True)
output_dir = group_cfg["output_dir"]
output_dir.mkdir(parents=True, exist_ok=True)

# use the plate name from loaddata csvs to find the resolved path to each plate's loaddata CSV
plate_loaddata_paths = {
    file_path.stem.split("loaddata_with_illum_")[1]: file_path.resolve(strict=True)
    for file_path in sorted(loaddata_dir.glob("loaddata_with_illum_*.csv"))
}

# check which plates already have a complete SQLite output (skipped unless overwrite is True)
plate_status_df = pd.DataFrame(
    {
        "plate": list(plate_loaddata_paths),
        "n_image_sets": [len(pd.read_csv(path)) for path in plate_loaddata_paths.values()],
        "n_image_sets_extracted": [
            count_extracted_image_sets(output_dir / plate) for plate in plate_loaddata_paths
        ],
    }
)
plate_status_df["run_analysis"] = overwrite | (
    plate_status_df["n_image_sets_extracted"] != plate_status_df["n_image_sets"]
)
plates_to_run = plate_status_df.loc[plate_status_df["run_analysis"], "plate"].tolist()

# CellProfiler is set to never overwrite the database, so stop if a plate to run already has an output
plates_with_outputs = [
    str(output_dir / plate)
    for plate in plates_to_run
    if (output_dir / plate).is_dir() and any((output_dir / plate).iterdir())
]
if plates_with_outputs:
    raise FileExistsError(
        "These plates will be rerun but already have CellProfiler outputs (complete or "
        f"partial). Move or delete these folders before rerunning: {plates_with_outputs}"
    )

display(plate_status_df)


# ## Create dictionary with all of the necessary paths to run CellProfiler analysis

# In[4]:


# create plate info dictionary with all parts of the CellProfiler CLI command to run in parallel
plate_info_dictionary = {
    name: {
        "path_to_loaddata": plate_loaddata_paths[name],
        "path_to_output": output_dir / name,
        "path_to_pipeline": path_to_pipeline,
    }
    for name in plates_to_run
}

# view the dictionary to assess that all info is added correctly
pprint.pprint(plate_info_dictionary, indent=4)


# ## Run CellProfiler analysis on all plates
# 
# **Note:** This code cell will not be run in this notebook due to the instability of jupyter notebooks compared to running as a python script. All CellProfiler SQLite outputs will have the same name but outputted into their respective plate folder (due to parallelization).

# In[ ]:


cp.run_cellprofiler_parallel(
    plate_info_dictionary=plate_info_dictionary, run_name=run_name
)

