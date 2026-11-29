# ======================================================================
# main.R – Pipeline control
# ----------------------------------------------------------------------
# Runs the individual steps via the RUN_* switches.
#
# Status: work in progress
# ======================================================================

scripts_dir <- "/walter/projects/students/sipi03/scripts"

source(file.path(scripts_dir, "00_config.R"))


RUN_BUILD_TABLES <- FALSE
RUN_OUTLIER      <- TRUE
RUN_SELECTION    <- FALSE
RUN_PCA          <- FALSE
RUN_HIDDEN_FACTORS   <- TRUE

if (RUN_BUILD_TABLES) {
  unlink(c(counts_path, island_table_path))
  source(file.path(scripts_dir, "01_build_tables.R"))
}

if (RUN_OUTLIER) {
  source(file.path(scripts_dir, "02_Outlier.R"))
}


if (RUN_SELECTION) {
  source(file.path(scripts_dir, "03_Outlier_Selection.R"))
}

if (RUN_PCA) {
  source(file.path(scripts_dir, "04_PCA.R"))
}

if (RUN_HIDDEN_FACTORS) {
  # TODO: file is named 05_hidden_factors.R – check name
  source(file.path(scripts_dir, "05_compare_Versions.R"))
}
