# ======================================================================
# 01_build_tables.R – Build CpG and island tables
# ----------------------------------------------------------------------
# 1. Reduced files via awk (autosomal 5mC CpGs)
# 2. Island files via bedtools map (coverage-weighted)
# 3. CpG table: left join, median depth >= 5 (METAFORA variant, v2)
# 4. Island table: beta = methylated / valid reads, islands with >= 5 CpGs
#
# Status: done
# ======================================================================

source("/walter/projects/students/sipi03/scripts/00_config.R")

library(matrixStats)

run_awk_bedtools <- FALSE

MIN_MEDIAN_CPG_DEPTH <- 5

# keep autosomal 5mC CpGs (no coverage filter; filtering by median depth in build_cpg_counts)
create_reduced_files <- function() {
  for (i in seq_along(raw_bed_paths)) {
    system(str_c(
      "awk -F'\\t' -v OFS='\\t' '$1 ~ /^chr[0-9]+$/ && $4 == \"m\" ",
      "{print $1, $2, $3, $10, $11, $12}' ",
      raw_bed_paths[i], " > ", reduced_bed_paths[i]
    ))
  }
}

# per island: sum of valid reads (V5), sum of modified reads (V6), number of CpGs (V7)
create_island_files <- function() {
  system2("sort",
    args   = c("-k1,1", "-k2,2n", island_annotation),
    stdout = island_annotation_sorted
  )

  for (i in seq_along(reduced_bed_paths)) {
    system(str_c(
      "sort -k1,1 -k2,2n ", reduced_bed_paths[i],
      " | bedtools map -a ", island_annotation_sorted,
      " -b stdin -c 4,6,4 -o sum,sum,count",
      " > ", island_paths[i]
    ))
  }
}

cpg_methylation_values <- function(i) {
  data <- fread(reduced_bed_paths[i],
    select = c(1, 2, 4, 6),
    sep = "\t"
  )
  data <- setnames(data[, .(V1, V2, V6, V4)], c(
    "chrom",
    "start",
    str_c("methylated_", sample_ids[i]),
    str_c("depth_", sample_ids[i])
  ))
  data
}

# CpG table: depth and methylated reads per sample,
# all CpGs (left join, missing = depth 0), kept if median depth >= min_median
build_cpg_counts <- function(min_median = MIN_MEDIAN_CPG_DEPTH) {
  all_cpgs <- NULL
  for (i in seq_along(reduced_bed_paths)) {
    all_cpgs <- unique(rbind(all_cpgs, cpg_methylation_values(i)[, .(chrom, start)]))
  }
  
  cpg_table <- copy(all_cpgs)
  for (i in seq_along(reduced_bed_paths)) {
    data <- cpg_methylation_values(i)[all_cpgs, on = .(chrom, start)]
    new_cols <- setdiff(names(data), c("chrom", "start"))
    cpg_table[, (new_cols) := data[, new_cols, with = FALSE]]
  }
  setnafill(cpg_table, fill = 0L, cols = c(meth_cols, depth_cols))
  
  keep <- rowMedians(as.matrix(cpg_table[, ..depth_cols])) >= min_median
  cat("CpGs total:", nrow(cpg_table), " after median filter:", sum(keep), "\n")
  cpg_table <- cpg_table[keep]
  cpg_table
}

# island table: coverage-weighted beta per island, islands with >= 5 CpGs only,
build_island_table <- function() {
  read_one <- function(i) {
    data <- fread(island_paths[i], na.strings = ".")[!is.na(V5) & V7 >= 5]
    setnames(data[, .(V1, V2, V6 / V5)], c("chrom", "start", sample_ids[i]))
  }
  island_table <- read_one(1)
  for (i in seq_along(island_paths)[-1]) {
    island_table <- merge(island_table, read_one(i), by = c("chrom", "start"))
  }
  island_table
}


if (run_awk_bedtools) {
  create_reduced_files()
  create_island_files()
}


if (!file.exists(counts_path)) {
  cpg_table <- build_cpg_counts()
  saveRDS(cpg_table, counts_path, compress = FALSE)
}

if (!file.exists(island_table_path)) {
  island_table <- build_island_table()
  saveRDS(island_table, island_table_path, compress = FALSE)
}
