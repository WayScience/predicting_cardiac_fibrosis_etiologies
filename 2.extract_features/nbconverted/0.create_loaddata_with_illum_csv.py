#!/usr/bin/env python
# coding: utf-8

# # Create CellProfiler LoadData CSV with Illumination Functions
# 
# Create a CellProfiler `LoadData` CSV from raw image paths including paths to the illumination correction functions per channel. Each row is one image set, grouped by plate, well, and site, with one filename/path pair per Cell Painting channel and paths to illumination functions (npy).
# 
# Channel mapping from the main repository README:
# 
# | Image channel | CellProfiler image name |
# | --- | --- |
# | d0 | OrigActin |
# | d1 | OrigMito |
# | d2 | OrigPM |
# | d3 | OrigER |
# | d4 | OrigDNA |
# 
# Run once per `plate_group` (`icm_dcm`, `hlhs`, or `y2_y3`, matching [1.illumination_correction](../1.illumination_correction/)).

# In[ ]:


import argparse
import sys
from pathlib import Path

from IPython.display import display

sys.path.append("../utils")
import loaddata_csv


# ## Helper functions

# In[ ]:


def str_to_bool(value) -> bool:
    """Convert a CLI string (e.g., "true", "1", "yes") to a boolean."""
    return str(value).strip().lower() in ("1", "true", "yes")


# ## Set paths and variables

# In[ ]:


# Select which group of plates to process: "icm_dcm", "hlhs", or "y2_y3"
plate_group = "icm_dcm"

# Optional CLI fallback for direct script-style execution
parser = argparse.ArgumentParser(add_help=False)
parser.add_argument(
    "--plate-group", dest="plate_group", choices=["icm_dcm", "hlhs", "y2_y3"], default=plate_group
)
args, _ = parser.parse_known_args(sys.argv[1:])
plate_group = args.plate_group

# Per-group source LoadData CSVs / illumination functions (from 1.illumination_correction)
# and output directory for the LoadData CSVs with illumination function columns added
PLATE_GROUPS = {
    "icm_dcm": {
        "orig_loaddata_csvs": Path("../1.illumination_correction/loaddata_csvs"),
        "output_dir": Path("loaddata_csvs"),
        "illum_directory": Path("../1.illumination_correction/illum_directory"),
    },
    "hlhs": {
        "orig_loaddata_csvs": Path(
            "../1.illumination_correction/loaddata_csvs/loaddata_csvs_hlhs"
        ),
        "output_dir": Path("loaddata_csvs/hlhs_run"),
        "illum_directory": Path("../1.illumination_correction/illum_directory/hlhs_run"),
    },
    "y2_y3": {
        "orig_loaddata_csvs": Path(
            "../1.illumination_correction/loaddata_csvs/loaddata_csvs_y2_y3"
        ),
        "output_dir": Path("loaddata_csvs/y2_y3"),
        "illum_directory": Path("../1.illumination_correction/illum_directory/y2_y3"),
    },
}
group_cfg = PLATE_GROUPS[plate_group]
orig_loaddata_csvs = group_cfg["orig_loaddata_csvs"].resolve(strict=True)
output_dir = group_cfg["output_dir"]
illum_directory = group_cfg["illum_directory"]
output_dir.mkdir(parents=True, exist_ok=True)

# Set channel mapping to assign name in LoadData CSV
CHANNEL_MAP = {
    "d0": "OrigActin",
    "d1": "OrigMito",
    "d2": "OrigPM",
    "d3": "OrigER",
    "d4": "OrigDNA",
}


# ## Update and save the LoadData CSV with illumination function columns

# In[ ]:


updated_dfs = loaddata_csv.add_illumination_columns_to_loaddata_csvs(
    loaddata_csv_paths=sorted(orig_loaddata_csvs.glob("loaddata_*.csv")),
    illum_directory=illum_directory,
    channel_map=CHANNEL_MAP,
    output_dir=output_dir,
)

# Print one plate example
display(next(iter(updated_dfs.values())).head())

