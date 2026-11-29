# bachelorthesis-outlier-ont-data

**Bachelor thesis: Methylation outlier detection in ONT data of families with neurodegenerative diseases**

This project compares Oxford Nanopore (ONT) methylation data from affected individuals with data from their healthy relatives. The goal is to find disease-associated methylation outliers.

**Saarland University** · Author: Simon

## Pipeline

| Script | Content | Status |
|---|---|---|
| `00_config.R` | Paths, sample selection, sample sheet & metadata | ✅ done |
| `01_build_tables.R` | Reduced/island files (awk, bedtools), CpG & island tables | ✅ done |
| `02_Outlier.R` | Outlier detection: leave-family-out reference, deviance, fastseg, z-scores | ✅ done |
| `03_Outlier_Selection.R` | Selection of patient-specific outliers | 🚧 TODO |
| `04_PCA.R` | PCA on CpG and island level, before and after correction | ✅ done |
| `05_hidden_factors.R` | Hidden factor correction (based on METAFORA) | 🚧 TODO |
| `check.R` | Comparison of v1 (inner join) vs. v2 (median filter) | 🔧 in progress |
| `main.R` | Controls the pipeline steps via `RUN_*` switches | 🔧 in progress |

## Open tasks

- [ ] Implement `03_Outlier_Selection.R`
- [ ] Implement `05_hidden_factors.R`
- [ ] `main.R`: align the file names `05_compare_Versions.R` and `05_hidden_factors.R`
- [ ] `check.R`: replace the placeholder paths
- [ ] Write the thesis (`thesis/`)

## Data

- Blood samples `22085LRa1xx` from families: index patient (I), mother (M), father (V), siblings (G)
- Excluded: buccal swab samples and the low-depth samples `22085LRa128/129/130_01`
- The data stays on the cluster and is **not** version-controlled

## Structure

```
scripts/   R pipeline (see table)
jobs/      SLURM job scripts
notes/     Decisions & changelog
thesis/    LaTeX sources of the thesis
data/      on the cluster only (not version-controlled)
results/   Plots & results (large files not version-controlled)
```

## Usage

```bash
conda activate sipi03_core
sbatch jobs/run_main.sh
```
