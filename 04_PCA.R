# ======================================================================
# 04_PCA.R – PCA on CpG and island level
# ----------------------------------------------------------------------
# PCA before and after correcting for gender and age
# (disease status protected in the design), colored by family.
#
# Status: done
# ======================================================================

source("/walter/projects/students/sipi03/scripts/00_config.R")
library(ggplot2)
library(matrixStats)
library(limma)


cpg_table <- readRDS(counts_path)
island_table <- readRDS(island_table_path)

# beta matrices: rows = CpGs/islands, cols = samples
depth_mat <- as.matrix(cpg_table[, ..depth_cols])
complete <- rowMins(depth_mat) >= 5
cpg_matrix <- as.matrix(cpg_table[complete, ..meth_cols]) / depth_mat[complete, ]
rm(depth_mat)
colnames(cpg_matrix) <- sample_ids

island_matrix <- as.matrix(island_table[, ..sample_ids])

# removes gender and age effects, protects disease status (design)
remove_covariates <- function(matrix) {
  ids <- colnames(matrix)
  ages <- suppressWarnings(as.numeric(age_map[ids]))
  genders <- gender_map[ids]
  affected <- affected_map[ids]

  known <- !is.na(ages) & !is.na(genders) & !is.na(affected)
  cat("Samples excluded from correction (missing metadata):", sum(!known), "\n")

  design <- model.matrix(~ affected[known])

  removeBatchEffect(matrix[, known],
    batch      = genders[known],
    covariates = ages[known],
    design     = design
  )
}


# input: rows = samples, cols = CpGs/islands
perform_pca <- function(dataset_matrix) {
  keep <- colSds(dataset_matrix) > 0
  dataset_matrix <- dataset_matrix[, keep]

  pca_result <- prcomp(dataset_matrix)
  dataframe_result <- as.data.frame(pca_result$x)
  pca_variances <- pca_result$sdev^2 / sum(pca_result$sdev^2) * 100

  id <- rownames(dataframe_result)
  dataframe_result$id <- id
  dataframe_result$family <- family_map[id]
  dataframe_result$relationship <- relationship_map[id]

  ggplot(
    dataframe_result,
    aes(x = PC1, y = PC2, color = family, shape = relationship)
  ) +
    geom_point(size = 3) +
    geom_text(aes(label = id),
      size = 2, vjust = -1,
      check_overlap = TRUE, show.legend = FALSE
    ) +
    guides(color = "none") +
    labs(
      x = str_c("PC1 (", round(pca_variances[1], 2), " %)"),
      y = str_c("PC2 (", round(pca_variances[2], 2), " %)"),
      shape = "Relationship"
    )
}


ggsave(file.path(plots_dir, "PCA_CpG.pdf"),
  perform_pca(t(cpg_matrix)),
  width = 6, height = 6
)

ggsave(file.path(plots_dir, "PCA_CpG_Islands.pdf"),
  perform_pca(t(island_matrix)),
  width = 6, height = 6
)

ggsave(file.path(plots_dir, "Corrected_PCA_CpG.pdf"),
  perform_pca(t(remove_covariates(cpg_matrix))),
  width = 6, height = 6
)

ggsave(file.path(plots_dir, "Corrected_PCA_CpG_Islands.pdf"),
  perform_pca(t(remove_covariates(island_matrix))),
  width = 6, height = 6
)
