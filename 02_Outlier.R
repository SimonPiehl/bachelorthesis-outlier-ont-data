# ======================================================================
# 02_Outlier.R – Outlier detection (METAFORA-like)
# ----------------------------------------------------------------------
# Leave-family-out reference, per-CpG deviance (beta distribution -> z),
# segmentation with fastseg, region z-scores after correcting for
# gender, age and median depth (limma::removeBatchEffect).
#
# Status: done (parameters may still need tuning)
# ======================================================================

source("/walter/projects/students/sipi03/scripts/00_config.R")
suppressPackageStartupMessages(library(fastseg))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(parallel))
N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

MAX_DEPTH <- 30
SEG_ALPHA <- 0.01
MIN_SEG <- 20
MIN_SEG_DEPTH <- 5 
MIN_ABS_Z <- 3
MIN_ABS_DELTA <- 0.25

cpg_table <- readRDS(counts_path)
setDT(cpg_table)


# coverage-weighted mean over all samples, depth capped, Laplace pseudocount
# (+1/+2 per sample with data)
compute_reference <- function(cpg_table, ref_samples, max_depth = MAX_DEPTH) {
  d <- as.matrix(cpg_table[, str_c("depth_", ref_samples), with = FALSE])
  m <- as.matrix(cpg_table[, str_c("methylated_", ref_samples), with = FALSE])
  b <- m / pmax(d, 1)   
  d_cap <- pmin(d, max_depth)
  n_obs <- rowSums(d_cap > 0)
  (rowSums(b * d_cap) + n_obs) / (rowSums(d_cap) + 2 * n_obs)
}


compute_deviance <- function(cpg_table, sample_id, max_depth = MAX_DEPTH) {
  depth_all <- cpg_table[[str_c("depth_", sample_id)]]
  D <- median(pmin(depth_all[depth_all > 0], MAX_DEPTH)) # TODO: use max_depth instead of MAX_DEPTH?
  
  keep <- depth_all > 0 & !is.na(cpg_table$population_mean_beta)
  depth <- depth_all[keep]
  meth <- cpg_table[[str_c("methylated_", sample_id)]][keep]
  
  d <- pmin(depth, max_depth) # cap depth
  b <- (meth / depth * d + 1) / (d + 2) # Laplace-corrected beta
  mu <- cpg_table$population_mean_beta[keep]
  
  deviance <- qnorm(pbeta(
    q = b,
    shape1 = mu * d,
    shape2 = (1 - mu) * d
  ))
  
  min_z <- max(1, 1.172304 + 0.0355 * D) # segmentation threshold
  max_z <- 5.5 + 0.16654 * D # winsorization threshold
  deviance <- pmin(pmax(deviance, -max_z), max_z)
  
  list(
    data = data.table(
      chrom = cpg_table$chrom[keep],
      start = cpg_table$start[keep],
      deviance = deviance
    ),
    D = D,
    min_z = min_z,
    max_z = max_z
  )
}


# blocks: contiguous CpGs, new block at gaps > 1 kb, per chromosome
segment_block <- function(block,
                          min_z,
                          min_seg = MIN_SEG,
                          alpha = SEG_ALPHA) {
  if (nrow(block) < min_seg || max(abs(block$deviance)) <= min_z) {
    return(NULL)
  }
  
  s <- as.data.table(fastseg(
    block$deviance,
    alpha      = alpha,
    minSeg     = min_seg,
    segMedianT = c(min_z, -min_z)
  ))
  
  s[, `:=`(
    chrom = block$chrom[1],
    start = block$start[start],
    end   = block$start[end]
  )]
  s[, .(chrom, start, end, num.mark, seg.mean)]
}

segment_sample <- function(dev_data, min_z, n_cores = N_CORES) {
  setorder(dev_data, chrom, start)
  dev_data[, block_id := cumsum(c(1, diff(start) > 1000)), by = chrom]
  blocks <- split(dev_data, by = c("chrom", "block_id"))
  rbindlist(mclapply(blocks, segment_block, min_z = min_z, mc.cores = n_cores))
}

call_outliers <- function(cpg_table,
                          candidates,
                          sample_id,
                          ref_samples,
                          covariates,
                          min_abs_z = MIN_ABS_Z,
                          min_abs_delta = MIN_ABS_DELTA) {
  candidates <- copy(candidates)
  candidates[, seg_id := .I]
  
  segs <- candidates[, .(seg_id, chrom, seg_start = start, seg_end = end)]
  
  hits <- cpg_table[segs, on = .(chrom, start >= seg_start, start <= seg_end), c(.(seg_id = i.seg_id), mget(c(meth_cols, depth_cols)))]
  
  
  sums <- hits[, lapply(.SD, sum), by = seg_id, .SDcols = c(meth_cols, depth_cols)]
  setorder(sums, seg_id)
  meth_sum <- as.matrix(sums[, ..meth_cols])
  depth_sum <- as.matrix(sums[, ..depth_cols])
  colnames(meth_sum) <- sample_ids
  colnames(depth_sum) <- sample_ids
  region_beta <- (meth_sum + 1) / (depth_sum + 2)
  n_cpg <- hits[, .N, by = seg_id][order(seg_id), N]
  region_beta[depth_sum / n_cpg < MIN_SEG_DEPTH] <- NA
  
  ref_median <- apply(region_beta[, ref_samples, drop = FALSE], 1, median, na.rm = TRUE)
  delta <- region_beta[, sample_id] - ref_median
  
  M <- log(region_beta / (1 - region_beta))
  cov <- covariates[match(colnames(M), sample_id)]
  M_corr <- removeBatchEffect(M, batch = cov$gender, covariates = as.matrix(cov[, .(age, median_depth)]),
                              design = matrix(1, ncol(M), 1))
  
  ref_mean <- rowMeans(M_corr[, ref_samples, drop = FALSE], na.rm = TRUE)
  ref_sd <- apply(M_corr[, ref_samples, drop = FALSE], 1, sd, na.rm = TRUE)
  zscore <- (M_corr[, sample_id] - ref_mean) / ref_sd
  
  sample_beta <- region_beta[, sample_id]
  
  candidates[sums$seg_id, `:=`(
    sample_beta = sample_beta,
    ref_median  = ref_median,
    delta       = delta,
    zscore      = zscore
  )]
  candidates[, is_outlier := !is.na(zscore) & !is.na(delta) &
               abs(zscore) > min_abs_z & abs(delta) > min_abs_delta]
  candidates
}

# run outlier analysis for one sample
run_sample <- function(sample_id, ref_samples) {
  
  dev <- compute_deviance(cpg_table, sample_id)
  
  segments <- segment_sample(dev$data, dev$min_z)
  
  candidates <- segments[!is.na(seg.mean) &
                           abs(seg.mean) > dev$min_z]
  
  if (nrow(candidates) == 0) {
    return(NULL)
  }
  
  candidates[, direction := ifelse(seg.mean > 0, "hyper", "hypo")]
  candidates[, sample_id := sample_id]
  candidates[, median_depth := dev$D]
  
  candidate_results <- call_outliers(
    cpg_table,
    candidates,
    sample_id,
    ref_samples,
    sample_covariates
  )
  
  cat(
    "   D:",
    dev$D,
    " candidates:",
    nrow(candidate_results),
    " outliers:",
    sum(candidate_results$is_outlier, na.rm = TRUE),
    "\n"
  )
  
  fwrite(candidate_results, file.path(outlier_dir, str_c("candidate_results_", sample_id, ".tsv")), sep = "\t")
  candidate_results
}


sample_covariates <- data.table(
  sample_id = sample_ids,
  relationship = relationship_map[sample_ids],
  gender = gender_map[sample_ids],
  age = suppressWarnings(as.numeric(age_map[sample_ids])),
  median_depth = sapply(depth_cols, function(col) {
    x <- cpg_table[[col]]
    median(x[x > 0])
  })
)
sample_covariates[, age_missing := is.na(age)]
sample_covariates[, age := ifelse(is.na(age), median(age, na.rm = TRUE), age), by = relationship]

# one reference per family (all samples except this family)
families <- unique(family_map[sample_ids])

all_candidate_results <- list()

for (fam in families) {
  members <- sample_ids[family_map[sample_ids] == fam]
  ref_samples <- setdiff(sample_ids, members)
  cat(
    "\nFamily",
    fam,
    ":",
    length(members),
    "samples \n"
  )
  
  cpg_table[, population_mean_beta := compute_reference(cpg_table, ref_samples)]
  
  for (s in members) {
    cat("  ", s, relationship_map[s], "\n")
    all_candidate_results[[s]] <- run_sample(s, ref_samples)
  }
}

all_candidate_results <- rbindlist(all_candidate_results)
all_candidate_results[, relationship := relationship_map[sample_id]]
all_candidate_results[, family := family_map[sample_id]]
fwrite(all_candidate_results,
       file.path(outlier_dir, "candidate_results_all_samples.tsv"),
       sep = "\t"
)

summary_tab <- all_candidate_results[, .(
  candidates = .N,
  outliers = sum(is_outlier, na.rm = TRUE)
), by = .(sample_id, family, relationship)]

print(summary_tab[order(family, relationship)])
