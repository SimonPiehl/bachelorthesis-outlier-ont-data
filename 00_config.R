# ======================================================================
# 00_config.R – Configuration
# ----------------------------------------------------------------------
# Paths, sample selection (blood samples 22085LRa1xx only, low-depth samples excluded),
# sample sheet and metadata maps (family, relationship, status, age, gender).
#
# Status: done
# ======================================================================

library(data.table)
library(stringr)


working_dir <- "/walter/projects/students/sipi03"
data_dir <- file.path(working_dir, "data")

sample_data_dir <- "/jmsh/projects/researchers/nkster/projects/PhD/processed"

sample_sheet_path <- "/jmsh/projects/researchers/nkster/projects/PhD/config/epiprospect_samplesheet.tab"

island_annotation <- file.path(data_dir, "annotation", "cpgIslands_hg38.bed")
island_annotation_sorted <- file.path(data_dir, "annotation", "cpgIslands_hg38_sorted.bed")

results_dir <- file.path(working_dir, "results")
plots_dir <- file.path(results_dir, "plots")
outlier_dir <- file.path(results_dir, "outliers")

# preprocessed data.tables
processed_dir <- file.path(data_dir, "processed")
counts_path <- file.path(processed_dir, "cpg_counts.rds")
island_table_path <- file.path(processed_dir, "island_table.rds")

sample_ids <- list.files(path = sample_data_dir, pattern = "^22085LRa1[0-9]{2}_01$")

exclude_samples <- c(
  "22085LRa128_01",
  "22085LRa129_01",
  "22085LRa130_01"
)
sample_ids <- setdiff(sample_ids, exclude_samples)

raw_bed_paths <- file.path(
  sample_data_dir,
  sample_ids,
  "methylation",
  str_c(sample_ids, ".combined.bed")
)
reduced_bed_paths <- file.path(data_dir, "reduced", str_c(sample_ids, "_reduced.bed"))
island_paths <- file.path(data_dir, "islands", str_c(sample_ids, "_islands.bed"))

depth_cols <- str_c("depth_", sample_ids)
meth_cols <- str_c("methylated_", sample_ids)

num_samples <- length(sample_ids)


sample_sheet <- fread(sample_sheet_path, select = c(1:4))
sample_sheet[, c("family", "relationship") := tstrsplit(name_external, "_", keep = 1:2)]
sample_sheet[, relationship := sub("^I.*", "I", relationship)]
sample_sheet[, relationship := sub("^G.*", "G", relationship)]
sample_sheet[, affected := ifelse(relationship == "I", "patient", "healthy")]

family_map <- setNames(sample_sheet$family, sample_sheet$name)
relationship_map <- setNames(sample_sheet$relationship, sample_sheet$name)
affected_map <- setNames(sample_sheet$affected, sample_sheet$name)
age_map <- setNames(sample_sheet$age, sample_sheet$name)
gender_map <- setNames(sample_sheet$gender, sample_sheet$name)
