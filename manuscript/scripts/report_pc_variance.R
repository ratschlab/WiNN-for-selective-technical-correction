#!/usr/bin/env Rscript
# Report PC1–5 coverage and the matching batch or biological association from
# the standardized log-intensity panel used in each published point estimate.
args <- commandArgs(trailingOnly = TRUE)
option <- function(name, default = NULL) {
  values <- args[startsWith(args, paste0("--", name, "="))]
  if (length(values) > 1L) stop("Duplicate --", name)
  if (length(values)) return(sub(paste0("^--", name, "="), "", values))
  default
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(script))
manuscript <- dirname(here)
source(file.path(here, "nearest_baseline", "derivative_biology_helpers.R"))
source_dir <- file.path(manuscript, "figures", "source_data")

public <- c("mtbls79", "batchcorr_set1", "sacurine", "waveica")
seeds <- sprintf("SIM%02d", 1:10)
requested <- option("datasets", "simulation")
datasets <- switch(requested, simulation = seeds, public = public,
                   empirical = c(public, "clinical_fiams"), strsplit(requested, ",", fixed = TRUE)[[1]])
stopifnot(length(datasets) > 0L, all(datasets %in% c(public, "clinical_fiams", seeds)))
simulation <- all(datasets %in% seeds)
if (!simulation && any(datasets %in% seeds)) stop("Run empirical and simulated datasets separately.")
expected_file <- if (simulation) "simulation_pc_variance_coverage.csv" else "empirical_pc_variance_coverage.csv"
reference <- read.csv(file.path(source_dir, expected_file))
all_methods <- unique(reference$method_id)
requested <- option("methods", "raw,winn_fixed_no_qc")
methods <- if (requested == "all") all_methods else strsplit(requested, ",", fixed = TRUE)[[1]]
stopifnot(length(methods) > 0L, all(methods %in% all_methods))
inputs <- option("input-root", "results/revision_inputs")
matrices <- option("matrix-root")
rfsc <- option("rfsc-root")
canonical <- option("canonical-root", "data/simulated/canonical")
out_path <- option("output")
if (is.null(out_path)) stop("Supply --output=/path/to/results.csv")

score <- function(z, targets, dataset, method, name, provenance) {
  sd_feature <- apply(z, 1L, sd)
  n_features <- sum(is.finite(sd_feature) & sd_feature > 0)
  # The helper returns unnormalized eigenvalues of the standardized cross-product.
  # Its trace equals (n - 1) times the number of nonconstant, finite features.
  basis <- pca_basis_from_log_exact(z)
  stopifnot(length(basis$weights) == 5L)
  coverage <- 100 * sum(basis$weights) / ((ncol(z) - 1L) * n_features)
  result <- lapply(names(targets), function(metric) {
    target <- targets[[metric]]
    type <- if (is.factor(target)) "categorical" else "continuous"
    association <- pca_r2_from_basis(basis, target, type)
    match_set <- if (simulation) {
      reference$seed_id == dataset
    } else {
      reference$dataset == dataset & reference$metric == metric
    }
    observed <- reference[match_set & reference$method_id == method, , drop = FALSE]
    if (nrow(observed) != 1L || !isTRUE(all.equal(association, observed$weighted_pc_r2, tolerance = 1e-7, scale = 1))) {
      stop(dataset, "/", method, "/", metric, ": weighted PC association differs from the published point.")
    }
    if (simulation) {
      data.frame(seed_id = dataset, method_id = method, study_units = ncol(z), features_used = n_features,
                 pc1_to_5_variance_percent = coverage, weighted_pc_r2 = association,
                 frozen_weighted_pc_r2 = observed$frozen_weighted_pc_r2, raw_input_sha256 = provenance)
    } else {
      data.frame(dataset, method_id = method, panel = name, metric, study_units = ncol(z),
                 features_used = n_features, pc1_to_5_variance_percent = coverage,
                 weighted_pc_r2 = association, matrix_sha256 = provenance)
    }
  })
  do.call(rbind, result)
}

load_input <- function(dataset) {
  path <- file.path(inputs, paste0("input_", dataset, ".rds"))
  if (file.exists(path)) return(readRDS(path))
  if (simulation) {
    dir <- file.path(canonical, dataset)
    return(list(x = readRDS(file.path(dir, "raw_intensity.rds")),
                meta = read.csv(file.path(dir, "sample_metadata.csv"))))
  }
  stop("Missing prepared input: ", path)
}

get_matrix <- function(dataset, method, p) {
  path <- NULL
  if (method == "qc_rfsc") {
    if (is.null(rfsc)) stop("QC-RFSC requires --rfsc-root containing the chronological fitted matrices.")
    path <- file.path(rfsc, dataset, "corrected_training_qc_abundance.rds")
  } else if (!is.null(matrices)) {
    path <- file.path(matrices, dataset, method, "corrected_matrix.rds")
  }
  if (!is.null(path)) {
    if (!file.exists(path)) stop("Missing fitted matrix: ", path)
    return(list(x = readRDS(path), sha256 = digest::digest(path, file = TRUE, algo = "sha256")))
  }
  if (method == "raw") return(list(x = p$x, sha256 = NA_character_))
  if (method != "winn_fixed_no_qc") stop("Supply --matrix-root for ", method)
  stopifnot(packageVersion("winn") == "0.1.6")
  value <- winn::winn(p$x, batch = p$meta$batch, run_order = p$meta$run_order, control_samples = NULL,
                      parameters = "fixed", ljung_box_fitdf = 0L, return_details = TRUE)$data
  list(x = value, sha256 = NA_character_)
}

results <- list()
for (dataset in datasets) {
  p <- load_input(dataset)
  stopifnot(identical(colnames(p$x), as.character(p$meta$sample_id)))
  study <- if (simulation) !as.logical(p$meta$is_qc) else p$meta$is_study
  stopifnot(is.logical(study), !anyNA(study), length(study) == ncol(p$x))
  md <- p$meta[study, , drop = FALSE]
  raw_hash <- if (simulation) digest::digest(p$x, algo = "sha256") else NULL
  for (method in methods) {
    corrected <- get_matrix(dataset, method, p)
    stopifnot(identical(dimnames(corrected$x), dimnames(p$x)), all(is.finite(corrected$x)), all(corrected$x >= 0))
    intensity <- corrected$x[, study, drop = FALSE]
    z <- log1p(intensity)
    provenance <- if (simulation) raw_hash else corrected$sha256
    name <- if (dataset == "clinical_fiams") "study pair means" else "study injections"
    targets <- list(batch_weighted_pc_r2_categorical = factor(md$batch))
    if (dataset == "waveica") targets$biological_weighted_pc_r2 <- factor(md$biological_group)
    results[[length(results) + 1L]] <- score(z, targets, dataset, method, name, provenance)
    if (dataset == "mtbls79") {
      units <- unique(md$sample_rep)
      collapsed <- vapply(units, function(u) rowMeans(z[, md$sample_rep == u, drop = FALSE]), numeric(nrow(z)))
      species <- factor(md$class[match(units, md$sample_rep)])
      results[[length(results) + 1L]] <- score(collapsed, list(biological_weighted_pc_r2 = species),
                                               dataset, method, "20 extract means on log scale", provenance)
    } else if (dataset == "sacurine") {
      scaled <- log1p(sweep(intensity, 2L, md$osmolality, "/"))
      targets <- list(age_weighted_pc_r2 = md$age, bmi_weighted_pc_r2 = md$bmi, gender_weighted_pc_r2 = factor(md$gender))
      results[[length(results) + 1L]] <- score(scaled, targets, dataset, method, "osmolality-scaled study injections", provenance)
    }
  }
}
combined <- do.call(rbind, results)
combined <- if (simulation) {
  combined[order(combined$seed_id, combined$method_id), ]
} else {
  combined[order(combined$dataset, combined$method_id, combined$metric), ]
}
dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
write.csv(combined, out_path, row.names = FALSE, na = "")
