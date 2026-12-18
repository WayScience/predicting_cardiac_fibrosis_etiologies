# Preprocessing environment (uv)

Replaces the deprecated `fibrosis_preprocessing_env` conda environment (`../preprocessing_env.yml`) for [3.preprocessing_profiles](../../3.preprocessing_profiles/).
The old conda env's version pins were already inaccurate in practice (pip silently upgraded `pandas`/`numpy`/`scipy` past their conda-pinned versions when installing `pycytominer`), so this isn't just a lateral move -- it fixes that too.
We are rerunning preprocessing anyway, so this does not attempt to match the old environment's exact versions.
It intentionally picks newer versions of our most important dependencies (`pycytominer`, `cytotable`, `cosmicqc`), letting `uv` resolve everything else to a mutually-compatible set.
`nb_conda_kernels` was dropped since it is conda-specific and has no uv equivalent.

## Setup

```bash
uv sync --locked --project environments/preprocessing
```

Activate it directly:

```bash
source environments/preprocessing/.venv/bin/activate
```

Or use it as a Jupyter kernel (already registered on this machine as `fibrosis-preprocessing-uv`; run this again after re-syncing elsewhere):

```bash
source environments/preprocessing/.venv/bin/activate
python -m ipykernel install --user --name=fibrosis-preprocessing-uv --display-name="Python (fibrosis-preprocessing-uv)"
```

## Key versions

Resolved and installed successfully (`uv sync`), with all packages below import-tested.

| Package | Old conda env | New uv env |
| --- | --- | --- |
| pycytominer | 1.3.1 | 1.7.1 |
| cytotable | 1.1.3 | 1.3.1 |
| cosmicqc | 1.0.1 | 1.1.2 |
| pandas | 2.3.3 (installed; yml pinned 1.4.4) | 2.3.3 |
| numpy | 1.24.4 (installed; yml pinned 1.22) | 2.5.5 |
| scipy | 1.15.3 (installed; yml pinned 1.10.0) | 1.18.1 |
| Python | 3.10 | 3.11-3.14 range (`cytotable>=1.3` requires Python >=3.11) |

`cosmicqc` pins `pandas<3`, which is why `pandas` did not jump to the newly-released `pandas` 3.x; `uv`'s resolver enforced that automatically.

## Real-data test on plate y1 (`CARD-CelIns-CX7_260814100001`)

Import-testing alone wasn't enough -- actually running `cytotable.convert()` on y1's real 313 MB CellProfiler SQLite output (`2.extract_features/cp_output/CARD-CelIns-CX7_260814100001/cfret_features.sqlite`) failed:

```
AttributeError: '_duckdb.DuckDBPyConnection' object has no attribute 'fetch_arrow_table'. Did you mean: 'to_arrow_table'?
```

`duckdb` 2.0.0 (released 2026-10-21) renamed `fetch_arrow_table` to `to_arrow_table`, and `cytotable==1.3.1` still calls the old name, but `cytotable`'s own dependency constraint on `duckdb` has no upper bound, so `uv` picked the newest (broken) one.
Fixed by pinning `duckdb<2` in `pyproject.toml`, which resolves to `duckdb==1.5.6`.

After that fix, all three of our most important packages were confirmed against real y1 data, not just imports:

| Check | Result |
| --- | --- |
| `cytotable.convert()` on the real 313 MB SQLite file | Succeeded in 19.4s, produced a 161 MB parquet |
| `cosmicqc.find_outliers()` on the converted data (oversegmented nuclei, poorly segmented nuclei) | Succeeded: 130/7630 (1.70%) and 178/7630 (2.33%) outliers found, in line with expected rates |
| `pycytominer.normalize()` (mad_robustize) + `pycytominer.feature_select()` on y1's existing annotated profiles | Succeeded: 6673x2491 -> 6673x1061 after feature selection |

Nothing from this test was written back into the repo's real data directories -- all of it ran against scratch output paths.
