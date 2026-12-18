#!/usr/bin/env python
# coding: utf-8

# # Perform single-cell quality control
# 
# In this notebook, we perform single-cell quality control using coSMicQC. We use features from the AreaShape, Intensity, and Texture modules to assess the quality of the segmented single-cells.
# 
# ## QC conditions
# 
# Each condition flags cells by z-score within the plate. The thresholds are set in the cell for each condition.
# At the end, `label_outliers` adds a `Metadata_cqc_<condition>_is_outlier` column for every condition, and the cells that fail any condition are dropped.
# 
# | Condition | Feature(s) | Flagged when |
# | --- | --- | --- |
# | Oversegmented nuclei | Nuclei DNA mass displacement and compactness | both high | |
# | Poorly segmented nuclei | Nuclei solidity | low | |
# | Small cells (area) | Cells area | low | |
# | Small cells (cell/nucleus ratio) | log10(Cells area / Nuclei area) | low |
# | Mis-segmented cells (low F-actin contrast) | Cells form factor and Cells actin mean intensity | both low | |
# | Blurry cells | Nuclei DNA texture and Cells actin texture (InfoMeas1) | both low | |
# 
# The cell/nucleus ratio is computed in this notebook. It is inspired by the nucleus/cell volume ratio that Mike Lippincott uses for single-cell QC in [WayScience/NF1_3D_organoid_profiling_pipeline (PR #183)](https://github.com/WayScience/NF1_3D_organoid_profiling_pipeline/pull/183).

# ## Import modules

# In[22]:


import argparse
import pathlib
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from cosmicqc import find_outliers, label_outliers
from cytodataframe import CytoDataFrame
from IPython.display import display


# ## Papermill parameters

# In[23]:


# Set default plate name (will be updated by papermill)
# Available plates for testing (copy/paste one below):
#   CARD-CelIns-CX7_260814100001 (y1, icm_dcm)
#   CARD-CelIns-CX7_261202170001 (plate map 3.0, icm_dcm)
#   CARD-CelIns-CX7_261203110001 (plate map 4.0, icm_dcm)
#   CARD-CelIns-CX7_260817090001 (y2, y2_y3)
#   CARD-CelIns-CX7_260817180001 (y3, y2_y3)
plate_name = "CARD-CelIns-CX7_260814100001"

# Select which group of plates this plate belongs to: "icm_dcm", "hlhs", or "y2_y3"
# (will be updated by papermill)
plate_group = "icm_dcm"

# Set to False to skip rendering CytoDataFrame cell images. Rendering is useful for
# interactive QC review, but can be slow or hang during full, non-interactive papermill
# runs across many plates.
render_images = True


# In[24]:


# Optional CLI fallback for direct script-style execution.
def _str_to_bool(value):
    return str(value).strip().lower() in ("1", "true", "yes")


parser = argparse.ArgumentParser(add_help=False)
parser.add_argument("--plate", "--plate-name", dest="plate_name", default=plate_name)
parser.add_argument(
    "--plate-group", dest="plate_group", choices=["icm_dcm", "hlhs", "y2_y3"], default=plate_group
)
parser.add_argument(
    "--render-images", dest="render_images", type=_str_to_bool, default=render_images
)
args, _ = parser.parse_known_args(sys.argv[1:])
plate_name = args.plate_name
plate_group = args.plate_group
render_images = args.render_images


# ## Set paths and variables

# In[25]:


# Per-group data/cleaned/qc-summary directories, and the matching cp_output directory (for
# CytoDataFrame's segmentation outline images)
PLATE_GROUPS = {
    "icm_dcm": {
        "data_dir": pathlib.Path("./data/converted_profiles"),
        "cleaned_dir": pathlib.Path("./data/cleaned_profiles"),
        "qc_summary_dir": pathlib.Path("./data"),
        "cp_output_dir": pathlib.Path("../2.extract_features/cp_output"),
    },
    "hlhs": {
        "data_dir": pathlib.Path("./data/converted_profiles/hlhs"),
        "cleaned_dir": pathlib.Path("./data/cleaned_profiles/hlhs"),
        "qc_summary_dir": pathlib.Path("./data/hlhs"),
        "cp_output_dir": pathlib.Path("../2.extract_features/cp_output/hlhs_run"),
    },
    "y2_y3": {
        "data_dir": pathlib.Path("./data/converted_profiles/y2_y3"),
        "cleaned_dir": pathlib.Path("./data/cleaned_profiles/y2_y3"),
        "qc_summary_dir": pathlib.Path("./data/y2_y3"),
        "cp_output_dir": pathlib.Path("../2.extract_features/cp_output/y2_y3"),
    },
}
group_cfg = PLATE_GROUPS[plate_group]
data_dir = group_cfg["data_dir"]
cleaned_dir = group_cfg["cleaned_dir"]
qc_summary_dir = group_cfg["qc_summary_dir"]
cleaned_dir.mkdir(parents=True, exist_ok=True)
qc_summary_dir.mkdir(parents=True, exist_ok=True)

# Set outline context directory
outline_context_dir = group_cfg["cp_output_dir"] / plate_name

# Directory to save qc figures
qc_fig_dir = pathlib.Path("./qc_figures")
qc_fig_dir.mkdir(exist_ok=True)

# QC conditions (name: feature thresholds), added by each QC section below and used
# by label_outliers to annotate every cell
qc_conditions = {}


# ## Load in plate to perform QC on

# In[26]:


if not plate_name:
    available_plates = sorted(
        path.stem.replace("_converted", "")
        for path in data_dir.glob("*_converted.parquet")
    )
    raise ValueError(
        "Set plate_name with papermill using `-p plate_name <plate>`. "
        f"Available plates: {available_plates}"
    )

plate = plate_name
file_path = data_dir / f"{plate}_converted.parquet"

if not file_path.exists():
    available_plates = sorted(
        path.stem.replace("_converted", "")
        for path in data_dir.glob("*_converted.parquet")
    )
    raise FileNotFoundError(
        f"No converted parquet found for plate_name={plate!r}: {file_path}. "
        f"Available plates: {available_plates}"
    )

# Load in converted plate data
plate_df = pd.read_parquet(file_path)

# Add plate metadata column if absent
if "Image_Metadata_Plate" not in plate_df.columns:
    plate_df["Image_Metadata_Plate"] = plate

print(plate_df.shape)
plate_df.head()


# In[27]:


# set compartment for segmentation mask
compartment = "Nuclei"

# channels to include for cytodataframe visualization
channels = ["OrigDNA", "OrigActin"]

# metadata columns to include in output data frame
metadata_columns = [
    "Image_Metadata_Plate",
    "Image_Metadata_Well",
    "Image_Metadata_Site",
    *[f"Metadata_{compartment}_Location_Center_{axis}" for axis in ("X", "Y")],
    *[f"Image_FileName_{ch}" for ch in channels],
    *[f"Image_PathName_{ch}" for ch in channels],
    *[
        f"{compartment}_AreaShape_BoundingBox{bound}_{axis}"
        for bound in ("Maximum", "Minimum")
        for axis in ("X", "Y")
    ],
]


# In[28]:


# create an outline and orig mapping dictionary to map original images to outlines
# note: we turn off formatting here to avoid the key-value pairing definition
# from being reformatted by black, which is normally preferred.
# fmt: off
outline_to_orig_mapping = {}
for record in plate_df[
    [
        "Image_Metadata_Plate",
        "Image_Metadata_Well",
        "Image_Metadata_Site",
    ]
].to_dict(orient="records"):
    site_raw = str(record["Image_Metadata_Site"])
    # extract digits from the site string (e.g., 'f09' -> '09')
    site_digits = re.sub(r"\D", "", site_raw)
    if site_digits == "":
        site_fmt = site_raw
    else:
        site_fmt = f"{int(site_digits):02d}"

    key = rf"{compartment}Outlines_{record['Image_Metadata_Plate']}_{record['Image_Metadata_Well']}_{record['Image_Metadata_Site']}.tiff"
    value = rf"{record['Image_Metadata_Plate']}_{record['Image_Metadata_Well']}f{site_fmt}d\d+.TIF"
    outline_to_orig_mapping[key] = value
# fmt: on

next(iter(outline_to_orig_mapping.items()))


# ## Oversegmented nuclei

# In[29]:


if plate_name == "CARD-CelIns-CX7_260407120001":
    # find large nuclei clusters
    feature_thresholds = {
        "Nuclei_Intensity_MassDisplacement_DNA": 2.0,
        "Nuclei_AreaShape_Compactness": 2.0,
    }
else:
    # find large nuclei clusters
    feature_thresholds = {
        "Nuclei_Intensity_MassDisplacement_DNA": 1.5,
        "Nuclei_AreaShape_Compactness": 1.0,
    }

qc_conditions["oversegmented_nuclei"] = feature_thresholds

oversegmented_nuclei_outliers = find_outliers(
    df=plate_df,
    metadata_columns=metadata_columns,
    feature_thresholds=feature_thresholds,
)

if render_images:
    # MUST SET DATA AS DATAFRAME FOR OUTLINE DIR TO WORK
    oversegmented_nuclei_outliers_cdf = CytoDataFrame(
        data=pd.DataFrame(oversegmented_nuclei_outliers),
        data_outline_context_dir=outline_context_dir,
        segmentation_file_regex=outline_to_orig_mapping,
        display_options={
            "center_dot": False,
            "outline_color": (180, 30, 180),  # magenta
            "brightness": 1,
        },
    )[
        [
            "Nuclei_Intensity_MassDisplacement_DNA",
            "Nuclei_AreaShape_Compactness",
            "Image_FileName_OrigDNA",
        ]
    ]

    print(oversegmented_nuclei_outliers_cdf.shape)
    display(
        oversegmented_nuclei_outliers_cdf.sort_values(
            by="Nuclei_AreaShape_Compactness", ascending=False
        ).head(5).T
    )
    # display(oversegmented_nuclei_outliers_cdf.sample(n=5).T)
else:
    print(
        f"{len(oversegmented_nuclei_outliers)} oversegmented nuclei outliers found "
        "(image rendering skipped, render_images=False)"
    )


# In[30]:


# find non-round nuclei (poorly segmented)
feature_thresholds = {
    "Nuclei_AreaShape_Solidity": -2,
}

qc_conditions["poorly_segmented_nuclei"] = feature_thresholds

poorly_segmented_outliers = find_outliers(
    df=plate_df,
    metadata_columns=metadata_columns,
    feature_thresholds=feature_thresholds,
)

if render_images:
    # MUST SET DATA AS DATAFRAME FOR OUTLINE DIR TO WORK
    poorly_segmented_outliers_cdf = CytoDataFrame(
        data=pd.DataFrame(poorly_segmented_outliers),
        data_outline_context_dir=outline_context_dir,
        segmentation_file_regex=outline_to_orig_mapping,
        display_options={
            "center_dot": False,
            "outline_color": (180, 30, 180),  # magenta
            "brightness": 1,
        },
    )[
        [
            "Nuclei_AreaShape_Solidity",
            "Image_FileName_OrigDNA",
        ]
    ]

    print(poorly_segmented_outliers_cdf.shape)
    display(
        poorly_segmented_outliers_cdf.sort_values(
            by="Nuclei_AreaShape_Solidity", ascending=False
        ).head(5).T
    )
    # display(poorly_segmented_outliers_cdf.sample(n=5).T)
else:
    print(
        f"{len(poorly_segmented_outliers)} poorly segmented nuclei outliers found "
        "(image rendering skipped, render_images=False)"
    )


# ### Scatterplot of mass displacement to compactness

# In[31]:


# Set the default value to 'inlier'
plate_df["Outlier_Status"] = "Single-cell passed QC"

# Mark outliers from both nuclei clusters and poorly segmented nuclei
combined_idx = pd.Index(oversegmented_nuclei_outliers.index).union(
    pd.Index(poorly_segmented_outliers.index)
)
plate_df.loc[plate_df.index.isin(combined_idx), "Outlier_Status"] = (
    "Single-cell failed QC"
)

# Create scatter plot
plt.figure(figsize=(10, 6))
plot = sns.scatterplot(
    data=plate_df,
    x="Nuclei_Intensity_MassDisplacement_DNA",
    y="Nuclei_AreaShape_Compactness",
    hue="Outlier_Status",
    palette={
        "Single-cell passed QC": "#006400",
        "Single-cell failed QC": "#990090",
    },  # Specify colors
    alpha=0.6,
)

plt.title(f"Nuclei Compactness vs. Nuclei Mass Displacement for {plate}")
plt.xlabel("Nuclei Mass Displacement")
plt.ylabel("Nuclei Compactness")
plt.tight_layout()

# Show the legend
plt.legend(loc="lower right", bbox_to_anchor=(1.0, 0), prop={"size": 10})

# Save figure
plt.savefig(pathlib.Path(f"{qc_fig_dir}/{plate}_nuclei_outliers.png"), dpi=500)

plt.show()


# ## Mis-segmented cells due to high confluence (segmentation for cells around the nuclei)

# In[32]:


# set compartment for segmentation mask
compartment = "Cells"

# channels to include for cytodataframe visualization
channels = ["OrigDNA", "OrigActin"]

# metadata columns to include in output data frame
metadata_columns = [
    "Image_Metadata_Plate",
    "Image_Metadata_Well",
    "Image_Metadata_Site",
    *[f"Metadata_{compartment}_Location_Center_{axis}" for axis in ("X", "Y")],
    *[f"Image_FileName_{ch}" for ch in channels],
    *[f"Image_PathName_{ch}" for ch in channels],
    *[
        f"{compartment}_AreaShape_BoundingBox{bound}_{axis}"
        for bound in ("Maximum", "Minimum")
        for axis in ("X", "Y")
    ],
]


# In[33]:


# create an outline and orig mapping dictionary to map original images to outlines
# note: we turn off formatting here to avoid the key-value pairing definition
# from being reformatted by black, which is normally preferred.
# fmt: off
outline_to_orig_mapping = {}
for record in plate_df[
    [
        "Image_Metadata_Plate",
        "Image_Metadata_Well",
        "Image_Metadata_Site",
    ]
].to_dict(orient="records"):
    site_raw = str(record["Image_Metadata_Site"])
    # extract digits from the site string (e.g., 'f09' -> '09')
    site_digits = re.sub(r"\D", "", site_raw)
    if site_digits == "":
        site_fmt = site_raw
    else:
        site_fmt = f"{int(site_digits):02d}"

    key = rf"{compartment}Outlines_{record['Image_Metadata_Plate']}_{record['Image_Metadata_Well']}_{record['Image_Metadata_Site']}.tiff"
    value = rf"{record['Image_Metadata_Plate']}_{record['Image_Metadata_Well']}f{site_fmt}d\d+.TIF"
    outline_to_orig_mapping[key] = value
# fmt: on

next(iter(outline_to_orig_mapping.items()))


# In[34]:


# find under-segmented cells (small cells)
feature_thresholds = {
    "Cells_AreaShape_Area": -1.1,
}

qc_conditions["small_cells"] = feature_thresholds

small_cells_outliers = find_outliers(
    df=plate_df,
    metadata_columns=metadata_columns,
    feature_thresholds=feature_thresholds,
)

if render_images:
    # MUST SET DATA AS DATAFRAME FOR OUTLINE DIR TO WORK
    small_cells_outliers_cdf = CytoDataFrame(
        data=pd.DataFrame(small_cells_outliers),
        data_outline_context_dir=outline_context_dir,
        segmentation_file_regex=outline_to_orig_mapping,
        display_options={
            "center_dot": False,
            "outline_color": (180, 30, 180),  # magenta
            "brightness": 1,
        },
    )[
        [
            "Cells_AreaShape_Area",
            "Image_FileName_OrigActin",
        ]
    ]

    print(small_cells_outliers_cdf.shape)
    display(
        small_cells_outliers_cdf.sort_values(
            by="Cells_AreaShape_Area", ascending=False
        ).head(5).T
    )
    # display(small_cells_outliers_cdf.sample(n=5).T)
else:
    print(
        f"{len(small_cells_outliers)} small cell outliers found "
        "(image rendering skipped, render_images=False)"
    )


# In[35]:


# Set default value
plate_df["Outlier_Status"] = "Single-cell passed QC"

# Mark outliers from under-segmented cells
combined_idx = pd.Index(small_cells_outliers.index)
plate_df.loc[plate_df.index.isin(combined_idx), "Outlier_Status"] = (
    "Single-cell failed QC"
)

# Create plot
plt.figure(figsize=(10, 6))
ax = sns.histplot(
    data=plate_df,
    x="Cells_AreaShape_Area",
    hue="Outlier_Status",
    palette={
        "Single-cell passed QC": "#006400",
        "Single-cell failed QC": "#990090",
    },
    element="step",
    bins=50,
    alpha=0.5,
    kde=True,  # adds KDE overlay
)

plt.title(f"Distribution of Cell Area for {plate}")
plt.xlabel("Cell Area")
plt.ylabel("Count")

# Customize the Seaborn-generated legend instead of creating a new one
ax.legend_.set_title("Outlier Status")
ax.legend_.set_bbox_to_anchor((1.0, 1.0))
for text in ax.legend_.get_texts():
    text.set_fontsize(10)
ax.legend_.get_title().set_fontsize(11)

plt.tight_layout()
plt.savefig(pathlib.Path(f"{qc_fig_dir}/{plate}_cells_outliers.png"), dpi=500)
plt.show()


# ### Detect cells that are small for their nucleus (cell/nucleus area ratio)
# 
# A cell mask that only outlines the nucleus has a cell/nucleus area ratio close to 1, whether the nucleus is small or large.
# This finds mis-segmented cells that cell area alone misses when the nucleus is large.
# Below, we compare which cells each of the two small cell conditions flags (both conditions remove cells).
# 
# We use log10 of the ratio, as in Mike Lippincott's [PR #183](https://github.com/WayScience/NF1_3D_organoid_profiling_pipeline/pull/183), because a few very high ratios inflate the standard deviation and distort the low cutoff. His metric is nucleus/cell volume and flags tiny nuclei in large cells. Ours is cell/nucleus area and flags the opposite: cells that are too small for their nucleus.

# In[36]:


# compute the cell/nucleus area ratio (Metadata_ prefix so it is not treated as a CellProfiler feature)
plate_df["Metadata_CQC_Log10CellToNucleusAreaRatio"] = np.log10(
    plate_df["Cells_AreaShape_Area"] / plate_df["Nuclei_AreaShape_Area"]
)

# find cells that are small relative to their nucleus
feature_thresholds = {
    "Metadata_CQC_Log10CellToNucleusAreaRatio": -1.5,
}

qc_conditions["small_cell_nucleus_ratio"] = feature_thresholds

small_ratio_outliers = find_outliers(
    df=plate_df,
    metadata_columns=metadata_columns,
    feature_thresholds=feature_thresholds,
)

if render_images:
    # MUST SET DATA AS DATAFRAME FOR OUTLINE DIR TO WORK
    small_ratio_outliers_cdf = CytoDataFrame(
        data=pd.DataFrame(small_ratio_outliers),
        data_outline_context_dir=outline_context_dir,
        segmentation_file_regex=outline_to_orig_mapping,
        display_options={
            "center_dot": False,
            "outline_color": (180, 30, 180),  # magenta
            "brightness": 1,
        },
    )[
        [
            "Metadata_CQC_Log10CellToNucleusAreaRatio",
            "Image_FileName_OrigActin",
            "Image_FileName_OrigDNA",
        ]
    ]

    # show the flagged cells closest to the threshold
    display(
        small_ratio_outliers_cdf.sort_values(
            by="Metadata_CQC_Log10CellToNucleusAreaRatio", ascending=False
        ).head(5).T
    )


# In[ ]:


# Label each cell by which of the two small cell conditions flagged it
failed_area = plate_df.index.isin(small_cells_outliers.index)
failed_ratio = plate_df.index.isin(small_ratio_outliers.index)

small_cell_comparison_df = pd.DataFrame(
    {
        "Cell Area": plate_df["Cells_AreaShape_Area"],
        "Cell/Nucleus Area Ratio": plate_df["Cells_AreaShape_Area"]
        / plate_df["Nuclei_AreaShape_Area"],
        "Flagged By": np.select(
            [failed_area & failed_ratio, failed_area, failed_ratio],
            ["Both", "Area only", "Ratio only"],
            default="Neither",
        ),
    }
)

# Create scatter plot
plt.figure(figsize=(10, 6))
ax = sns.scatterplot(
    data=small_cell_comparison_df,
    x="Cell Area",
    y="Cell/Nucleus Area Ratio",
    hue="Flagged By",
    hue_order=["Neither", "Both", "Area only", "Ratio only"],
    palette={
        "Neither": "#BBBBBB",
        "Both": "#990090",
        "Area only": "#E69F00",
        "Ratio only": "#0072B2",
    },
    alpha=0.6,
    s=15,
)
ax.set_xscale("log")
ax.set_yscale("log")

plt.title(f"Cell Area vs. Cell/Nucleus Area Ratio for {plate}")
plt.tight_layout()

# Save figure
plt.savefig(
    pathlib.Path(f"{qc_fig_dir}/{plate}_cell_nucleus_ratio_outliers.png"), dpi=500
)
plt.show()

# Number of cells and median values per group
small_cell_comparison_summary_df = (
    small_cell_comparison_df.groupby("Flagged By")
    .agg(
        Cells=("Cell Area", "size"),
        Median_Cell_Area=("Cell Area", "median"),
        Median_Cell_Nucleus_Ratio=("Cell/Nucleus Area Ratio", "median"),
    )
    .reindex(["Both", "Area only", "Ratio only", "Neither"])
)
small_cell_comparison_summary_df["Cells"] = (
    small_cell_comparison_summary_df["Cells"].fillna(0).astype(int)
)
small_cell_comparison_summary_df["Percent"] = (
    small_cell_comparison_summary_df["Cells"] / len(plate_df) * 100
)
display(small_cell_comparison_summary_df)


# ## Detect mis-segmented cells from low F-actin contrast
# 
# When the F-actin stain is dim, the cell segmentation can spread into the background around the cell, giving large cells with ragged edges.
# We flag cells with both a low form factor (irregular boundary) and a low mean actin intensity (background pixels inside the mask).
# This condition and its thresholds come from the `missegmented_cells` condition in [predicting_mouse_cardiac_fibrosis](https://github.com/WayScience/predicting_mouse_cardiac_fibrosis).

# In[41]:


# find cells that expand into the background
feature_thresholds = {
    "Cells_AreaShape_FormFactor": -0.7,
    "Cells_Intensity_MeanIntensity_Actin": -0.7,
}

qc_conditions["missegmented_cells"] = feature_thresholds

missegmented_cells_outliers = find_outliers(
    df=plate_df,
    metadata_columns=metadata_columns,
    feature_thresholds=feature_thresholds,
)

if render_images and not missegmented_cells_outliers.empty:
    # MUST SET DATA AS DATAFRAME FOR OUTLINE DIR TO WORK
    missegmented_cells_outliers_cdf = CytoDataFrame(
        data=pd.DataFrame(missegmented_cells_outliers),
        data_outline_context_dir=outline_context_dir,
        segmentation_file_regex=outline_to_orig_mapping,
        display_options={
            "center_dot": False,
            "brightness": 1,
            # expand the crop around the cell to see the background it spreads into
            "offset_bounding_box": {
                "x_min": -200,
                "y_min": -200,
                "x_max": 200,
                "y_max": 200,
            },
        },
    )[
        [
            "Cells_AreaShape_FormFactor",
            "Cells_Intensity_MeanIntensity_Actin",
            "Image_FileName_OrigActin",
        ]
    ]

    display(
        missegmented_cells_outliers_cdf.sort_values(
            by="Cells_AreaShape_FormFactor", ascending=True
        ).head(5).T
    )


# In[ ]:


# Set the default value to 'inlier'
plate_df["Outlier_Status"] = "Single-cell passed QC"

# Mark outliers from mis-segmented cells
plate_df.loc[
    plate_df.index.isin(missegmented_cells_outliers.index), "Outlier_Status"
] = "Single-cell failed QC"

# Create scatter plot
plt.figure(figsize=(10, 6))
plot = sns.scatterplot(
    data=plate_df,
    x="Cells_AreaShape_FormFactor",
    y="Cells_Intensity_MeanIntensity_Actin",
    hue="Outlier_Status",
    palette={
        "Single-cell passed QC": "#006400",
        "Single-cell failed QC": "#990090",
    },
    alpha=0.6,
)

plt.title(f"Cells Form Factor vs. Cells Actin Intensity for {plate}")
plt.xlabel("Cells Form Factor")
plt.ylabel("Cells Mean Actin Intensity")
plt.tight_layout()

# Show the legend
plt.legend(loc="upper right", prop={"size": 10})

# Save figure
plt.savefig(pathlib.Path(f"{qc_fig_dir}/{plate}_missegmented_outliers.png"), dpi=500)

plt.show()


# ## Detect blurry cells
# 
# We decided to use texture in the nucleus (nucleus compartment) and actin (cells compartment) to identify out-of-focus cells as it is expected that the pixel intensities will be homogenous across the cell (lack of texture).

# In[17]:


# find blurry cells
feature_thresholds = {
    "Nuclei_Texture_InfoMeas1_DNA_3_02_256": -1.0,
    "Cells_Texture_InfoMeas1_Actin_3_02_256": -1.0,
}

qc_conditions["blurry_cells"] = feature_thresholds

blurry_cells_outliers = find_outliers(
    df=plate_df,
    metadata_columns=metadata_columns,
    feature_thresholds=feature_thresholds,
)

if render_images:
    # MUST SET DATA AS DATAFRAME FOR OUTLINE DIR TO WORK
    blurry_cells_outliers_cdf = CytoDataFrame(
        data=pd.DataFrame(blurry_cells_outliers),
        data_outline_context_dir=outline_context_dir,
        segmentation_file_regex=outline_to_orig_mapping,
        display_options={
            "center_dot": True,
            "brightness": 5,
        },
    )[
        [
            "Image_Metadata_Well",
            "Image_Metadata_Site",
            "Nuclei_Texture_InfoMeas1_DNA_3_02_256",
            "Cells_Texture_InfoMeas1_Actin_3_02_256",
            "Image_FileName_OrigActin",
        ]
    ]

    print(blurry_cells_outliers_cdf.shape)
    # display(
    #     blurry_cells_outliers_cdf.sort_values(
    #         by="Cells_Texture_InfoMeas1_Actin_3_02_256", ascending=False
    #     ).head(5).T
    # )
    display(blurry_cells_outliers_cdf.sample(n=5).T)
else:
    print(
        f"{len(blurry_cells_outliers)} blurry cell outliers found "
        "(image rendering skipped, render_images=False)"
    )


# In[18]:


# Set the default value to 'inlier'
plate_df["Outlier_Status"] = "Single-cell passed QC"

# Mark outliers from under-segmented cells
combined_idx = pd.Index(blurry_cells_outliers.index)
plate_df.loc[plate_df.index.isin(combined_idx), "Outlier_Status"] = (
    "Single-cell failed QC"
)

# Create scatter plot
plt.figure(figsize=(10, 6))
plot = sns.scatterplot(
    data=plate_df,
    x="Nuclei_Texture_InfoMeas1_DNA_3_02_256",
    y="Cells_Texture_InfoMeas1_Actin_3_02_256",
    hue="Outlier_Status",
    palette={
        "Single-cell passed QC": "#006400",
        "Single-cell failed QC": "#990090",
    },  # Specify colors
    alpha=0.6,
)

plt.title(f"Nuclei Texture vs. Cells Texture for {plate}")
plt.xlabel("Nuclei Texture")
plt.ylabel("Cells Texture")
plt.tight_layout()

# Show the legend
plt.legend(loc="lower right", bbox_to_anchor=(1.0, 0), prop={"size": 10})

# Save figure
plt.savefig(pathlib.Path(f"{qc_fig_dir}/{plate}_blurry_outliers.png"), dpi=500)

plt.show()


# ## Label outliers, remove them, and save the cleaned data frame
# 
# We label every cell with `label_outliers`, using all of the QC conditions above at once.
# This adds one `Metadata_cqc_<condition>_is_outlier` column per condition.
# Cells that fail any condition are dropped, and the label columns are removed before saving, since every cell left passes.
# The `find_outliers` results above are only used to look at example outlier cells and make the plots.

# In[ ]:


# Annotate every cell with one Metadata_cqc_<condition>_is_outlier column per condition
# (Outlier_Status is only used for the plots above)
qc_labeled_df = pd.DataFrame(
    label_outliers(
        df=plate_df.drop(columns="Outlier_Status"),
        feature_thresholds=qc_conditions,
    )
)

# A cell fails QC when it fails any condition
qc_label_columns = {
    name: f"Metadata_cqc_{name}_is_outlier" for name in qc_conditions
}
failed_qc = qc_labeled_df[list(qc_label_columns.values())].any(axis=1)

# Remove the failed cells and the QC label columns
plate_df_cleaned = qc_labeled_df.loc[~failed_qc].drop(
    columns=list(qc_label_columns.values())
)

# Save cleaned data for this plate
metadata_plate = plate_df["Image_Metadata_Plate"].iloc[0]
if metadata_plate != plate:
    raise ValueError(
        f"Loaded plate metadata ({metadata_plate}) does not match requested plate ({plate})."
    )

cleaned_path = cleaned_dir / f"{plate}_cleaned.parquet"
plate_df_cleaned.to_parquet(cleaned_path)

# Number and percentage of cells that failed each condition
display(
    pd.DataFrame(
        {
            "Failed_Cells": qc_labeled_df[list(qc_label_columns.values())].sum(),
            "Failed_Pct": qc_labeled_df[list(qc_label_columns.values())].mean() * 100,
        }
    )
)

# Verify the result
print(plate_df_cleaned.shape)
plate_df_cleaned.head()


# In[ ]:


# Per-well number and percentage of cells that failed QC
well_stats = (
    pd.DataFrame(
        {
            "Image_Metadata_Well": qc_labeled_df["Image_Metadata_Well"],
            "failed": failed_qc,
        }
    )
    .groupby("Image_Metadata_Well")["failed"]
    .agg(total="size", failed="sum")
)
well_stats["failed_pct"] = well_stats["failed"] / well_stats["total"] * 100

# Show the wells with the highest percentage of failed cells
well_stats.sort_values("failed_pct", ascending=False).head(10)


# ## Save per-plate QC summary across conditions
# 
# We save one combined CSV summarizing, per plate, the percentage of single-cells that failed each QC condition and the overall percentage failed. Each run of this notebook overwrites only the row(s) for the current `plate`, so re-running QC for one plate does not affect the summary rows for other plates.

# In[ ]:


total_cells = len(qc_labeled_df)

# Percentage of single-cells that failed each QC condition, named from the condition
# (e.g., small_cells -> Small_Cells_Failed_Pct)
summary_row = {"Plate": plate, "Total_Cells": total_cells}
for name, column in qc_label_columns.items():
    summary_name = "_".join(word.capitalize() for word in name.split("_"))
    summary_row[f"{summary_name}_Failed_Pct"] = qc_labeled_df[column].mean() * 100

# Overall failure percentage counts each cell once (a cell can fail more than one
# condition)
summary_row["Overall_Failed_Pct"] = failed_qc.mean() * 100

new_summary_row_df = pd.DataFrame([summary_row])

# Single combined summary CSV shared across all plates in this dataset
# (HLHS runs save to data/hlhs/qc_summary.csv, matching the converted/cleaned profile dirs)
qc_summary_path = qc_summary_dir / "qc_summary.csv"

if qc_summary_path.exists():
    qc_summary_df = pd.read_csv(qc_summary_path)
    # Drop any existing row for this plate so this run's results overwrite it
    qc_summary_df = qc_summary_df[qc_summary_df["Plate"] != plate]
    qc_summary_df = pd.concat([qc_summary_df, new_summary_row_df], ignore_index=True)
else:
    qc_summary_df = new_summary_row_df

qc_summary_df = qc_summary_df.sort_values("Plate").reset_index(drop=True)
qc_summary_df.to_csv(qc_summary_path, index=False)

print(f"Saved QC summary for {plate} to {qc_summary_path}")
qc_summary_df

