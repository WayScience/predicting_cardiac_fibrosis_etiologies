#!/usr/bin/env python
# coding: utf-8

# # Run illumination correction on data
# 
# Note: We load in the CellProfiler IC pipeline to use for this process.
# 
# Plates are found from the LoadData CSVs made in `0.create_loaddata_csv.ipynb`.
# Plates that already have all of their illumination functions are skipped, so adding a new plate only runs IC on that plate.
# Set `overwrite = True` (or run `python nbconverted/1.illum_correct.py --overwrite true`) to rerun IC on every plate in the current group.
# 
# Set `plate_group` below (or pass `--plate-group icm_dcm|hlhs|y2_y3`) to pick which of the 3 plate groups to run:
# 
# - `icm_dcm` (default): the 3 ICM/DCM subtyping plates going into the final model, using the new [`pipeline/illum_fitpoly.cppipe`](./pipeline/illum_fitpoly.cppipe). `y1` (`CARD-CelIns-CX7_260814100001`) is an intentional rerun with the new pipeline -- its old output is cleared automatically before rerunning (only `icm_dcm` auto-clears like this; the other two groups still stop and ask you to move/delete first).
# - `hlhs`: the HLHS plates, unchanged, using the original [`pipeline/illum.cppipe`](./pipeline/illum.cppipe).
# - `y2_y3`: `y2`/`y3` (`CARD-CelIns-CX7_260817090001`, `CARD-CelIns-CX7_260817180001`) -- excluded from the ICM/DCM model for now, kept on the original `illum.cppipe` pipeline until the "Gardening TODOs" cleanup decides whether/how to re-include them.
# 
# See [README.md](./README.md#ic-pipeline-versions) for more detail.

# ## Import libraries

# In[ ]:


import argparse
import pathlib
import pprint
import shutil
import sys

import pandas as pd
from IPython.display import display

sys.path.append("../utils")
import cp_parallel


# ## Helper functions

# In[2]:


def str_to_bool(value) -> bool:
    """Convert a CLI string (e.g., "true", "1", "yes") to a boolean."""
    return str(value).strip().lower() in ("1", "true", "yes")


def illum_functions_exist(
    plate_output_dir: pathlib.Path, plate: str, illum_channels: list
) -> bool:
    """Check that the illumination function (npy) for every channel has been saved for a plate.

    The IC pipeline saves one file per channel named <plate>_Illum<channel>.npy.
    """
    return all(
        (plate_output_dir / f"{plate}_Illum{channel}.npy").is_file()
        for channel in illum_channels
    )


# ## Set paths and variables

# ### Set the constants

# In[ ]:


# set the run type for the parallelization
run_name = "illum_correction"

# Select which group of plates to process: "icm_dcm", "hlhs", or "y2_y3"
plate_group = "icm_dcm"

# set to True to rerun IC on plates that already have illumination functions
overwrite = True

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

# channels with an illumination function
illum_channels = ["Actin", "DNA", "ER", "Mito", "PM"]

# Per-group LoadData CSV / output directories and which IC pipeline to use. icm_dcm uses the
# new Fit Polynomial pipeline; hlhs and y2_y3 both stay on the original pipeline (y2/y3 are
# excluded from the ICM/DCM model for now -- see the "Gardening TODOs" GitHub issue). Only
# icm_dcm auto-clears a plate's existing output when overwrite=True (it's the one group we
# are deliberately reprocessing right now); the other two groups keep the stricter
# move-or-delete-first behavior.
PLATE_GROUPS = {
    "icm_dcm": {
        "loaddata_dir": pathlib.Path("./loaddata_csvs"),
        "output_dir": pathlib.Path("./illum_directory"),
        "path_to_pipeline": pathlib.Path("./pipeline/illum_fitpoly.cppipe"),
        "auto_clear_existing": True,
    },
    "hlhs": {
        "loaddata_dir": pathlib.Path("./loaddata_csvs/loaddata_csvs_hlhs"),
        "output_dir": pathlib.Path("./illum_directory/hlhs_run"),
        "path_to_pipeline": pathlib.Path("./pipeline/illum.cppipe"),
        "auto_clear_existing": False,
    },
    "y2_y3": {
        "loaddata_dir": pathlib.Path("./loaddata_csvs/loaddata_csvs_y2_y3"),
        "output_dir": pathlib.Path("./illum_directory/y2_y3"),
        "path_to_pipeline": pathlib.Path("./pipeline/illum.cppipe"),
        "auto_clear_existing": False,
    },
}


# ### Set up paths

# In[ ]:


# set the LoadData CSV directory and the output directory based on the plate group
group_cfg = PLATE_GROUPS[plate_group]
loaddata_dir = group_cfg["loaddata_dir"].resolve(strict=True)
output_dir = group_cfg["output_dir"]
output_dir.mkdir(parents=True, exist_ok=True)

# find the plates from the LoadData CSVs (one CSV per plate)
plate_loaddata_paths = {
    path.stem.replace("loaddata_", ""): path.resolve(strict=True)
    for path in sorted(loaddata_dir.glob("loaddata_*.csv"))
}

# check which plates already have all illumination functions (skipped unless overwrite is True)
plate_status_df = pd.DataFrame(
    {
        "plate": list(plate_loaddata_paths),
        "illum_functions_exist": [
            illum_functions_exist(output_dir / plate, plate, illum_channels)
            for plate in plate_loaddata_paths
        ],
    }
)
plate_status_df["run_ic"] = overwrite | ~plate_status_df["illum_functions_exist"]
plates_to_run = plate_status_df.loc[plate_status_df["run_ic"], "plate"].tolist()

plates_with_outputs = [
    plate
    for plate in plates_to_run
    if (output_dir / plate).is_dir() and any((output_dir / plate).iterdir())
]
if plates_with_outputs and not group_cfg["auto_clear_existing"]:
    # CellProfiler is set to not overwrite files, so stop if a plate to run already has outputs
    raise FileExistsError(
        "These plates will be rerun but already have IC outputs. Move or delete these "
        f"folders before rerunning: {[str(output_dir / p) for p in plates_with_outputs]}"
    )
elif plates_with_outputs:
    # This group is being deliberately reprocessed with a new IC pipeline (e.g. icm_dcm's y1),
    # so clear old outputs rather than erroring. Git history keeps the old version recoverable.
    for plate in plates_with_outputs:
        shutil.rmtree(output_dir / plate)
        print(f"Cleared existing IC output for '{plate}' before rerunning.")

display(plate_status_df)


# ## Create dictionary with all plate data to run CellProfiler in parallel

# In[ ]:


# set path to the illum pipeline for this plate_group
path_to_pipeline = group_cfg["path_to_pipeline"].resolve(strict=True)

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


# ## Run CellProfiler Parallel
# 
# Note: We do not run this code cell as we will run this process through the script.

# In[ ]:


cp_parallel.run_cellprofiler_parallel(
    plate_info_dictionary=plate_info_dictionary, run_name=run_name, group_level="plate"
)

