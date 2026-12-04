# Xue et al. (2026) — Qimugen PETM code and data

Code and data supporting the manuscript **“Tipping-like shallow-marine reorganization during the Paleocene–Eocene Thermal Maximum”** by Haozhong Xue, Peizong Lü, Dan Liu, Song Song, Xu Wang, Dangpeng Xi, Zuoling Chen, Shiling Yang and Zihua Tang.

The repository is self-contained for inspection of the published analysis tables and regeneration of Figs. 2–4, the Extended Data figures and the Supplementary figures. Fig. 1 map-production scripts and GIS source data are intentionally not included. All included scripts use repository-relative paths and do not require the original workstation directory structure.

## Repository layout

- `paper1_workflow/`: reusable Python modules for quality control, alignment, PCA, changepoint/cluster analysis, early-warning signals and recurrence analysis.
- `scripts_processing/`: data-processing and statistical-analysis scripts.
- `scripts_figures/`: plotting scripts for the current manuscript figures.
- `config/`: example workflow configuration.
- `tests/`: lightweight import and environment checks.
- `data/source_archive/`: raw or near-raw XRF source archive.
- `data/source_standardized/`: cleaned and standardized isotope, XRF and magnetic-susceptibility tables.
- `data/derived_proxy_tables/`: 5 cm proxy grids and derived analysis inputs.
- `data/main_result_tables/`: compact tables supporting the main results.
- `data/supplementary_result_tables_large/`: full PCA, bootstrap, posterior and sensitivity tables; the large proxy posterior is stored as `.csv.gz`.
- `data/active_figure_data/`: input tables for main and Extended Data figures.
- `data/active_si_figure_data/`: input tables for Supplementary figures.
- `data/workflow/`: precomputed intermediate analysis outputs used by the plotting scripts.
- `data/supplementary_fig1/`: digitized and published isotope tables used for Supplementary Fig. 1.
- `data/qc/`: row-level XRF quality-control flags.
- `data/data_dictionary/`: source inventories and column documentation.

Generated figures are written to `outputs/` and are ignored by Git.

## Restore split data files

To avoid upload interruptions on the current network, files larger than 1 MiB are stored as ordered chunks under `.large-files/`. After cloning or downloading the repository, restore the original tables before running analyses:

```bash
python3 reassemble_large_files.py
```

The script uses only the Python standard library, restores every original path, and verifies each file against the SHA256 checksums in `large_file_manifest.json`. The split chunks can remain in place after restoration.

## Python environment

Python 3.10 or later is recommended.

```bash
cd Xue2026_PETM_GitHub
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pip install pytest pillow
python -m pytest tests
```

Run commands from the repository root. Python plotting scripts can be called directly, for example:

```bash
python scripts_figures/plot_fig2_full_core_proxy_stack.py
python scripts_figures/plot_fig3_transition_convergence.py
python scripts_figures/plot_fig4_state_tracking.py
python scripts_figures/plot_extended_data_fig1_pca_structure_sensitivity.py
python scripts_figures/plot_extended_data_fig2_ca_sr_diagenesis_screen.py
python scripts_figures/plot_extended_data_fig3_transition_robustness.py
python scripts_figures/plot_extended_data_fig4_proxy_departure_profiles.py
python scripts_figures/plot_extended_data_fig5_ews_constraint.py
python scripts_figures/plot_extended_data_fig6_rqa_recurrence_plots.py
python scripts_figures/plot_extended_data_fig7_det_dynamics.py
python scripts_figures/plot_supplementary_fig1_stratigraphic_correlation.py
python scripts_figures/plot_supplementary_fig2_xrf_qc_filtering.py
python scripts_figures/plot_supplementary_fig3_scan_sample_depth_mismatch.py
python scripts_figures/plot_supplementary_fig4_pelt_changepoint_sensitivity.py
python scripts_figures/plot_supplementary_fig5_coniss_clustering_sensitivity.py
```

## R environment

Several processing and sensitivity-analysis scripts use R. Install the required packages with:

```bash
Rscript install_r_packages.R
```

The package list covers `readr`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `dtw`, `zoo`, `scales`, `changepoint`, `rioja` and `RRatepol`.

## Data and reproduction scope

- The supplied standardized and derived tables are sufficient to regenerate Figs. 2–4, the Extended Data figures and the Supplementary figures without access to private local directories.
- Scripts that begin with instrument-specific laboratory Excel files use relative `data/raw/` paths. Those optional original spreadsheets are not needed when starting from the standardized tables included here.
- Large posterior tables are gzip-compressed (`.csv.gz`) and can be read directly by pandas; duplicate uncompressed copies are omitted.
- Supplementary Fig. 1 uses published data from Li et al. (2021), Jiang et al. (2025) and Cao et al. (2018), as identified in the manuscript and `section_metadata.json`. Digitized values are approximate plotted values, not substitutes for the original analytical tables.
- `MANIFEST_SHA256.txt` provides file-integrity checksums for the complete repository.

## Citation and reuse

Please cite the manuscript and this repository when using the code or data. Repository licensing should be confirmed by the authors before public redistribution or reuse.
