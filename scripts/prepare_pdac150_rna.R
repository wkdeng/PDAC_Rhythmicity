#!/usr/bin/env Rscript
# Rebuild the RNA inputs used by the PDAC150 publication analyses.
# This script deliberately starts from unnormalised count matrices.  It refuses
# to substitute a historical TMM matrix or to write a partial product set.

usage <- function() {
  cat("Usage: Rscript scripts/prepare_pdac150_rna.R [--project-root PATH] [--source-data PATH] [--cores N] [--check|--refit-regression]\n")
}

parse_args <- function(x) {
  ans <- list(project_root = normalizePath(file.path(getwd()), mustWork = FALSE),
              source_data = NULL, cores = 2L, check = FALSE, refit_regression = FALSE)
  i <- 1L
  while (i <= length(x)) {
    key <- x[[i]]
    if (key == "--check") ans$check <- TRUE
    else if (key == "--refit-regression") ans$refit_regression <- TRUE
    else if (key %in% c("--project-root", "--source-data", "--cores")) {
      if (i == length(x)) stop(key, " requires a value")
      i <- i + 1L
      ans[[gsub("-", "_", sub("^--", "", key))]] <- x[[i]]
    } else stop("Unknown argument: ", key)
    i <- i + 1L
  }
  ans$cores <- max(1L, min(2L, as.integer(ans$cores)))
  ans
}

sha256 <- function(path) {
  out <- suppressWarnings(system2("shasum", c("-a", "256", path), stdout = TRUE, stderr = FALSE))
  if (!length(out)) stop("shasum is required for provenance checksums")
  sub("\\s+.*$", "", out[[1]])
}

read_expression <- function(path, sep, genes_by_samples = NULL) {
  # Historical exports use both comma and tab delimiters.  Preserve the
  # requested contract, but detect a mismatched delimiter before parsing.
  header <- readLines(path, n = 1L, warn = FALSE)
  if (length(header) && !grepl(sep, header, fixed = TRUE)) sep <- if (grepl("\t", header, fixed = TRUE)) "\t" else ","
  if (requireNamespace("data.table", quietly = TRUE)) {
    raw <- suppressWarnings(data.table::fread(path, sep = sep, data.table = FALSE, check.names = FALSE, showProgress = FALSE))
    rownames(raw) <- raw[[1]]; raw[[1]] <- NULL; x <- raw
  } else {
    x <- read.table(path, header = TRUE, sep = sep, quote = "\"", check.names = FALSE,
                    comment.char = "", stringsAsFactors = FALSE, row.names = 1)
  }
  x <- as.matrix(x); storage.mode(x) <- "numeric"
  if (is.null(genes_by_samples)) {
    # Matrix rows can be ENSGs or symbols; sample columns identify either form.
    sample_like_rows <- mean(grepl("^(TCGA|GTEX|C3[LN]|HCM|SRR)[-A-Z0-9]", rownames(x))) > .5
    sample_like_cols <- mean(grepl("^(TCGA|GTEX|C3[LN]|HCM|SRR)[-A-Z0-9]", colnames(x))) > .5
    if (sample_like_rows == sample_like_cols) stop("Cannot infer matrix orientation: ", path)
    genes_by_samples <- sample_like_cols
  }
  if (!genes_by_samples) x <- t(x)
  if (anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) stop("Expression matrix has duplicated IDs: ", path)
  if (any(!is.finite(x)) || any(x < 0)) stop("Counts must be finite non-negative values: ", path)
  x
}

read_metadata <- function(path, sep) {
  x <- read.table(path, header = TRUE, sep = sep, quote = "\"", check.names = FALSE,
                  comment.char = "", stringsAsFactors = FALSE, row.names = 1)
  x$Sample <- rownames(x)
  required <- c("Project", "Group", "Info", "Sample")
  if (!all(required %in% names(x))) stop("Metadata missing: ", paste(setdiff(required, names(x)), collapse = ", "))
  x
}

canonical_ensg <- function(x) sub("\\..*$", "", x)

# Exact, ordered CHIRAL list from original 2.1.3 cell 8 (CIART, not CLOCK).
clock12 <- c("ENSG00000105516", "ENSG00000049246", "ENSG00000167074", "ENSG00000174738", "ENSG00000179094", "ENSG00000132326", "ENSG00000170485", "ENSG00000133794", "ENSG00000126368", "ENSG00000008405", "ENSG00000121671", "ENSG00000159208")
reference_ids <- c("ENSG00000179094", "ENSG00000133794", "ENSG00000105516")

read_gene_map <- function(path) {
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  x$ensg <- canonical_ensg(x$GENEID)
  x <- x[!duplicated(x$ensg), c("ensg", "GENENAME"), drop = FALSE]
  x
}

normalise_counts <- function(counts) {
  dge <- edgeR::DGEList(counts = counts)
  dge <- edgeR::calcNormFactors(dge, method = "TMM")
  edgeR::cpm(dge, normalized.lib.sizes = TRUE, log = TRUE, prior.count = .25)
}

harmonic_table <- function(logcpm, phase, gene_map) {
  stopifnot(identical(colnames(logcpm), names(phase)))
  theta <- 2 * pi * phase / (2 * pi) # phase is radians; retained explicitly for the historical 24-hour model
  design <- cbind(Intercept = 1, cos = cos(theta), sin = sin(theta))
  fit <- stats::lm.fit(design, t(logcpm))
  coefficient_matrix <- as.matrix(fit$coefficients)
  residual <- t(logcpm) - design %*% coefficient_matrix
  rss <- colSums(residual^2); n <- nrow(design); p <- ncol(design)
  centered <- sweep(t(logcpm), 2, colMeans(t(logcpm)), "-")
  tss <- colSums(centered^2)
  fstat <- ((tss - rss) / 2) / (rss / (n - p))
  pval <- stats::pf(fstat, 2, n - p, lower.tail = FALSE)
  beta <- coefficient_matrix[2:3, , drop = FALSE]
  amp <- 2 * sqrt(colSums(beta^2)) # exact common_header.r peak-to-trough amplitude
  acro <- (atan2(beta[2, ], beta[1, ]) * 24 / (2 * pi)) %% 24
  ids <- canonical_ensg(rownames(logcpm))
  symbols <- gene_map$GENENAME[match(ids, gene_map$ensg)]
  symbols[is.na(symbols) | !nzchar(symbols)] <- ids[is.na(symbols) | !nzchar(symbols)]
  out <- data.frame(Group = NA_character_, Gene = symbols, ENSG = ids, Amplitude = amp,
                    p = pval, acrophase = acro, stringsAsFactors = FALSE)
  out
}

run_chiral <- function(logcpm, ensg, gene_map, constrain, cores, chiral_script) {
  keep <- rowMeans(logcpm) >= 3 | canonical_ensg(ensg) %in% clock12
  e <- logcpm[keep, , drop = FALSE]
  rownames(e) <- canonical_ensg(ensg[keep])
  if (anyDuplicated(rownames(e))) stop("ENSG identities are duplicated in CHIRAL input")
  refs <- reference_ids
  clocks <- clock12
  sd_e <- apply(e, 1, stats::sd)
  e <- e[is.finite(sd_e) & sd_e > 0, , drop = FALSE]
  e <- t(scale(t(e)))
  e <- e[apply(e, 1, function(z) all(is.finite(z))), , drop = FALSE]
  if (!all(refs %in% rownames(e))) stop("CHIRAL reference genes absent after zero-SD filtering: ", paste(setdiff(refs, rownames(e)), collapse = ", "))
  if (!all(clocks %in% rownames(e))) stop("CHIRAL clock genes absent after zero-SD filtering")
  if (qr(t(e[clocks, , drop = FALSE]))$rank < 3L) stop("CHIRAL clock subset has insufficient rank")
  source(chiral_script, local = TRUE)
  set.seed(213)
  result <- CHIRAL_dual_penalty(e, clockgenes = clocks, constrain_12h_window = constrain,
                                window_start = 0, window_width = pi,
                                reference_genes = refs, reference_phases = c(pi, 1.8 * pi, 2 * pi / 3),
                                n_cores = cores)
  phi <- as.numeric(result$phi)
  if (length(phi) != ncol(logcpm) || any(!is.finite(phi))) stop("CHIRAL returned invalid phi")
  stats::setNames(phi, colnames(logcpm))
}

write_tsv <- function(x, path, row.names = FALSE) write.table(x, path, sep = "\t", quote = FALSE, row.names = row.names, col.names = if (row.names) NA else TRUE)

validate_harmonic_qc <- function(x, phi, group, result, variant) {
  ids <- unique(c(intersect(clock12, rownames(x)), head(setdiff(rownames(x), clock12), 3L)))
  rows <- lapply(ids, function(id) {
    y <- as.numeric(x[id, ]); theta <- as.numeric(phi)
    row <- result[result$ENSG == canonical_ensg(id), , drop=FALSE]
    if (nrow(row) != 1L) stop("QC gene mapping is not unique: ", id)
    fit <- stats::lm(y ~ cos(theta) + sin(theta))
    f <- summary(fit)$fstatistic
    rp <- if (!is.null(f) && all(is.finite(f))) stats::pf(f[1], f[2], f[3], lower.tail=FALSE) else NA_real_
    ra <- 2 * sqrt(sum(stats::coef(fit)[2:3]^2))
    delta_a <- abs(row$Amplitude - ra)
    delta_p <- if (is.finite(rp) && is.finite(row$p)) abs(log10(max(rp, .Machine$double.xmin)) - log10(max(row$p, .Machine$double.xmin))) else NA_real_
    valid <- delta_a < 1e-8 && (is.na(delta_p) || delta_p < 1e-5)
    if (!valid) stop("Independent harmonic-regression QC failed: ", group, " / ", id)
    data.frame(variant=variant, Group=group, ENSG=id, Gene=row$Gene, n=ncol(x),
               Amplitude=row$Amplitude, p=row$p, q=row$q, acrophase=row$acrophase,
               independent_lm_amplitude=ra, independent_lm_p=rp,
               amplitude_abs_difference=delta_a, log10_p_abs_difference=delta_p, passed=valid)
  })
  do.call(rbind, rows)
}

refit_regression <- function(root, manifest, gm) {
  data <- file.path(root, "data"); merged <- file.path(data, "Merged")
  proof_path <- file.path(data, "pdac150_preparation", "rna_provenance.json")
  if (!file.exists(proof_path)) stop("Existing RNA proof is missing")
  proof <- jsonlite::read_json(proof_path, simplifyVector=FALSE)
  if (!identical(proof$manifest_sha256, sha256(manifest))) stop("Existing cohort manifest differs")
  for (relative in names(proof$products)) {
    path <- file.path(data, relative)
    if (!file.exists(path) || !identical(sha256(path), proof$products[[relative]]))
      stop("Existing RNA product changed: ", relative)
  }
  specs <- list(geo=c("GTEx_TCGA_GEO_merged_TMM_unfiltered_expression.csv", "GTEx_TCGA_GEO_merged_meta.csv", "CHIRAL_dual_penalty_phi_12h_geo.csv", ","),
                nongeo=c("GTEx_TCGA_merged_TMM_unfiltered_expression.csv", "GTEx_TCGA_merged_meta.csv", "CHIRAL_dual_penalty_phi_12h.csv", "\t"))
  stage <- tempfile("pdac150_regression_"); dir.create(stage); on.exit(unlink(stage, recursive=TRUE), add=TRUE)
  products <- character(); qc <- list()
  for (variant in names(specs)) {
    spec <- specs[[variant]]; message("Refitting regression: ", variant)
    frame <- if (requireNamespace("data.table", quietly=TRUE)) as.data.frame(data.table::fread(file.path(merged, spec[1]), check.names=FALSE)) else read.csv(file.path(merged,spec[1]),check.names=FALSE)
    ids <- as.character(frame[[1]]); x <- as.matrix(frame[,-1,drop=FALSE]); rownames(x) <- ids; storage.mode(x) <- "numeric"
    meta <- read_metadata(file.path(merged,spec[2]),spec[4])[colnames(x),,drop=FALSE]
    phase <- read.csv(file.path(merged,spec[3]),check.names=FALSE)
    if (!identical(names(phase),c("sample","phi"))) stop("Invalid phase header")
    phi <- setNames(phase$phi,phase$sample)[colnames(x)]
    if (any(!is.finite(phi)) || sum(meta$Info == "TCGA-PAAD_Tumor") != 150L) stop("Invalid phases or cohort")
    parts <- lapply(unique(meta$Info), function(group) {
      samples <- colnames(x)[meta$Info == group]
      z <- harmonic_table(x[,samples,drop=FALSE],phi[samples],gm); z$Group <- group; z$q <- p.adjust(z$p,"BH")
      qc[[paste(variant,group)]] <<- validate_harmonic_qc(x[,samples,drop=FALSE],phi[samples],group,z,variant)
      z
    })
    allfits <- do.call(rbind,parts)
    directory <- if (variant == "geo") "regression" else "regression_nongeo"
    dir.create(file.path(stage,"Merged",directory),recursive=TRUE)
    if (variant == "geo") {
      relative <- "Merged/regression_periodic_12h_geo.txt"; aggregate <- allfits; aggregate$Gene <- aggregate$ENSG; write_tsv(aggregate,file.path(stage,relative)); products <- c(products,relative)
      dir.create(file.path(stage,"Merged/regression_windowed"))
    }
    for (group in unique(meta$Info)) {
      z <- allfits[allfits$Group == group,,drop=FALSE]
      allname <- paste0("all_genes_regression_periodic_12h_",group,".txt")
      signame <- sub("^all_","sig_",allname)
      relatives <- file.path("Merged",directory,c(allname,signame))
      write_tsv(z,file.path(stage,relatives[1])); write_tsv(z[is.finite(z$q)&z$q<.05&is.finite(z$Amplitude)&z$Amplitude>.1,,drop=FALSE],file.path(stage,relatives[2]))
      products <- c(products,relatives)
      if (variant == "geo") {
        relative <- file.path("Merged/regression_windowed",sub("_12h","",allname))
        write_tsv(z,file.path(stage,relative)); products <- c(products,relative)
      }
    }
  }
  qc_relative <- "pdac150_preparation/core_clock_fit_qc.tsv"
  dir.create(file.path(stage,"pdac150_preparation")); write_tsv(do.call(rbind,qc),file.path(stage,qc_relative)); products <- c(products,qc_relative)
  # All corrected products pass independent lm checks before replacing our generated fits.
  for (relative in products) {
    destination <- file.path(data,relative); dir.create(dirname(destination),recursive=TRUE,showWarnings=FALSE)
    temporary <- paste0(destination,".refit-tmp")
    if (!file.copy(file.path(stage,relative),temporary,overwrite=TRUE) || !file.rename(temporary,destination)) stop("Refit promotion failed: ",relative)
    proof$products[[relative]] <- sha256(destination)
  }
  proof$regression_refit <- list(method="ordinary least squares with column-centered TSS",independent_lm_qc=qc_relative)
  proof$runtime <- list(R=R.version.string,platform=R.version$platform)
  jsonlite::write_json(proof,proof_path,pretty=TRUE,auto_unbox=TRUE)
  message("Regression refit and independent clock-gene QC complete")
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  a <- parse_args(args)
  a$project_root <- normalizePath(a$project_root, mustWork = TRUE)
  if (is.null(a$source_data)) a$source_data <- file.path(dirname(a$project_root), "ChronoTherapy", "data")
  a$source_data <- normalizePath(a$source_data, mustWork = FALSE)
  required <- c(
    geo_counts = file.path(a$source_data, "Merged", "GTEx_TCGA_GEO_merged_expression.csv"),
    nongeo_counts = file.path(a$source_data, "Merged", "GTEx_TCGA_merged_expression.csv"),
    geo_meta = file.path(a$source_data, "Merged", "GTEx_TCGA_GEO_merged_meta.csv"),
    nongeo_meta = file.path(a$source_data, "Merged", "GTEx_TCGA_merged_meta.csv"),
    t2g = file.path(a$source_data, "Ref", "t2g.txt"),
    tcga_tpm = file.path(a$source_data, "Merged", "Group_TPM_TCGA-PAAD_Tumor.csv"),
    manifest = file.path(a$project_root, "config", "tcga_pdac_150.tsv"),
    chiral = file.path(a$project_root, "scripts", "CHIRAL_dual_penalty.R")
  )
  missing <- required[!file.exists(required)]
  packages <- c("edgeR", "foreach", "doParallel", "tictoc", "jsonlite")
  absent_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  report <- data.frame(item = c(names(required), paste0("R_package:", packages)),
                       path_or_value = c(unname(required), packages), available = c(file.exists(required), !(packages %in% absent_packages)))
  if (a$check) { print(report, row.names = FALSE); if (length(missing) || length(absent_packages)) quit(status = 2); return(invisible(report)) }
  if (length(missing)) stop("Missing required primary inputs: ", paste(names(missing), collapse = ", "))
  if (length(absent_packages)) stop("Missing R packages: ", paste(absent_packages, collapse = ", "))
  if (a$refit_regression) { refit_regression(a$project_root, required[["manifest"]], read_gene_map(required[["t2g"]])); return(invisible()) }

  manifest <- read.delim(required[["manifest"]], stringsAsFactors = FALSE)
  if (!identical(names(manifest), c("patient_id", "sample_id")) || nrow(manifest) != 150L || anyDuplicated(manifest$sample_id) || anyDuplicated(manifest$patient_id)) stop("Manifest must contain 150 unique patient_id/sample_id records")
  gm <- read_gene_map(required[["t2g"]])
  message("Loading raw expression variants (data.table::fread when available)")
  datasets <- list(
    geo = list(counts = read_expression(required[["geo_counts"]], ","), meta = read_metadata(required[["geo_meta"]], ",")),
    nongeo = list(counts = read_expression(required[["nongeo_counts"]], "\t"), meta = read_metadata(required[["nongeo_meta"]], "\t"))
  )
  stage <- tempfile("pdac150_rna_"); dir.create(stage)
  stage_merged <- file.path(stage, "Merged")
  dir.create(stage_merged)
  dir.create(file.path(stage_merged, "regression"))
  dir.create(file.path(stage_merged, "regression_windowed"))
  products <- character(); qc_rows <- list()
  for (variant in names(datasets)) {
    message("Preparing variant: ", variant)
    d <- datasets[[variant]]; common <- intersect(colnames(d$counts), rownames(d$meta)); d$counts <- d$counts[, common, drop = FALSE]; d$meta <- d$meta[common, , drop = FALSE]
    is_tcga_tumor <- d$meta$Info == "TCGA-PAAD_Tumor"
    tcga_ids <- colnames(d$counts)[is_tcga_tumor]
    wanted <- manifest$sample_id[manifest$sample_id %in% tcga_ids]
    if (length(wanted) != 150L) stop(variant, ": only ", length(wanted), " of 150 manifest samples occur in genuine counts")
    keep <- !is_tcga_tumor | colnames(d$counts) %in% wanted
    counts <- d$counts[, keep, drop = FALSE]; meta <- d$meta[colnames(counts), , drop = FALSE]
    if (sum(meta$Info == "TCGA-PAAD_Tumor") != 150L) stop("TCGA filtering invariant failed")
    # TMM is estimated separately in every biological cohort after the PDAC150 filter.
    eligible_groups <- names(Filter(function(samples) length(samples) >= 10L, split(colnames(counts), meta$Info)))
    if (!length(eligible_groups)) stop("No cohort has at least 10 samples")
    keep_eligible <- meta$Info %in% eligible_groups; counts <- counts[, keep_eligible, drop = FALSE]; meta <- meta[colnames(counts), , drop = FALSE]
    logcpm <- do.call(cbind, lapply(split(colnames(counts), meta$Info), function(samples) normalise_counts(counts[, samples, drop = FALSE])))
    logcpm <- logcpm[, colnames(counts), drop = FALSE]
    # Historical constraint policy: tumors use the 12-hour window; normal cohorts do not.
    phi_parts <- lapply(split(colnames(logcpm), meta$Info), function(samples) {
      group <- unique(meta[samples, "Info"])
      message("CHIRAL ", variant, " / ", group, " (n=", length(samples), ")")
      run_chiral(logcpm[, samples, drop = FALSE], rownames(logcpm), gm,
                 constrain = group != "GTEx_Normal", a$cores, required[["chiral"]])
    })
    phi <- do.call(c, unname(phi_parts))
    phi <- phi[colnames(logcpm)]
    if (any(!is.finite(phi))) stop("Phase alignment failed")
    phase <- data.frame(sample = names(phi), phi = unname(phi), stringsAsFactors = FALSE)
    prefix <- if (variant == "geo") "GTEx_TCGA_GEO" else "GTEx_TCGA"
    expr_name <- paste0(prefix, "_merged_TMM_unfiltered_expression.csv")
    meta_name <- paste0(prefix, "_merged_meta.csv")
    phase_name <- paste0("CHIRAL_dual_penalty_phi_12h", if (variant == "geo") "_geo" else "", ".csv")
    write.csv(logcpm, file.path(stage_merged, expr_name), quote = TRUE); if (variant == "geo") write.csv(meta, file.path(stage_merged, meta_name), quote = TRUE) else write_tsv(meta, file.path(stage_merged, meta_name), row.names = TRUE); write.csv(phase, file.path(stage_merged, phase_name), row.names = FALSE, quote = TRUE)
    products <- c(products, file.path("Merged", expr_name), file.path("Merged", meta_name), file.path("Merged", phase_name))
    allfits <- do.call(rbind, lapply(unique(meta$Info), function(group) { z <- harmonic_table(logcpm[, meta$Info == group, drop = FALSE], phi[colnames(logcpm)[meta$Info == group]], gm); z$Group <- group; z$q <- p.adjust(z$p, "BH"); z }))
    for (group in unique(meta$Info)) {
      samples <- colnames(logcpm)[meta$Info == group]
      qc_rows[[paste(variant,group)]] <- validate_harmonic_qc(logcpm[,samples,drop=FALSE],phi[samples],group,allfits[allfits$Group == group,,drop=FALSE],variant)
    }
    if (variant == "geo") { aggregate <- allfits; aggregate$Gene <- aggregate$ENSG; write_tsv(aggregate, file.path(stage_merged, "regression_periodic_12h_geo.txt")); products <- c(products, file.path("Merged", "regression_periodic_12h_geo.txt")) }
    for (group in unique(meta$Info)) {
      z <- allfits[allfits$Group == group, , drop = FALSE]; base <- paste0("all_genes_regression_periodic_12h_", group, ".txt"); sig <- paste0("sig_genes_regression_periodic_12h_", group, ".txt")
      out_dir <- if (variant == "geo") "regression" else "regression_nongeo"
      dir.create(file.path(stage_merged, out_dir), showWarnings = FALSE)
      write_tsv(z, file.path(stage_merged, out_dir, base)); write_tsv(z[is.finite(z$q) & is.finite(z$Amplitude) & z$q < .05 & z$Amplitude > .1, , drop = FALSE], file.path(stage_merged, out_dir, sig)); products <- c(products, file.path("Merged", out_dir, base), file.path("Merged", out_dir, sig))
      if (variant == "geo") { alias <- sub("_12h", "", base); write_tsv(z, file.path(stage_merged, "regression_windowed", alias)); products <- c(products, file.path("Merged", "regression_windowed", alias)) }
    }
  }
  # The original TPM file is required for this product; never derive it from counts or TMM.
  tpm <- required[["tcga_tpm"]]
  tpm_mat <- read_expression(tpm, ",", TRUE)
  tpm_keep <- manifest$sample_id[manifest$sample_id %in% colnames(tpm_mat)]
  if (length(tpm_keep) != 150L) stop("Genuine TPM matrix contains only ", length(tpm_keep), " of the 150 manifest samples")
  write_tsv(as.data.frame(tpm_mat[, tpm_keep, drop = FALSE]), file.path(stage_merged, "Group_TPM_TCGA-PAAD_Tumor.csv"), row.names = TRUE)
  products <- c(products, file.path("Merged", "Group_TPM_TCGA-PAAD_Tumor.csv"))
  qc_relative <- "pdac150_preparation/core_clock_fit_qc.tsv"
  dir.create(file.path(stage,"pdac150_preparation")); write_tsv(do.call(rbind,qc_rows),file.path(stage,qc_relative))
  products <- c(products,qc_relative)
  if (!all(file.exists(file.path(stage, products)))) stop("Internal validation failed: a required product was not written")
  staged_phase <- read.csv(file.path(stage_merged, "CHIRAL_dual_penalty_phi_12h.csv"), check.names = FALSE)
  if (!identical(names(staged_phase), c("sample", "phi")) || anyDuplicated(staged_phase$sample)) stop("Staged phase header validation failed")
  dest_data <- file.path(a$project_root, "data")
  dir.create(file.path(dest_data, "Merged", "regression"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dest_data, "Merged", "regression_windowed"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dest_data, "Merged", "regression_nongeo"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dest_data,"pdac150_preparation"),recursive=TRUE,showWarnings=FALSE)
  destinations <- file.path(dest_data, products)
  if (any(file.exists(destinations))) stop("Refusing to overwrite existing PDAC150 RNA products")
  if (!all(file.copy(file.path(stage, products), destinations, overwrite = FALSE))) stop("Transactional copy failed before provenance marker")
  provenance_dir <- file.path(dest_data, "pdac150_preparation"); dir.create(provenance_dir, recursive = TRUE, showWarnings = FALSE)
  provenance <- list(
    manifest_sha256 = sha256(required[["manifest"]]),
    source_hashes = as.list(vapply(required[c("geo_counts", "nongeo_counts", "geo_meta", "nongeo_meta", "t2g", "tcga_tpm")], sha256, character(1))),
    products = as.list(vapply(file.path(dest_data, products), sha256, character(1))),
    parameters = list(seed = 213L, cores = a$cores, tmm_prior_count = .25, chiral_mean_logCPM_min = 3, chiral_12h_constraint_policy = "group != GTEx_Normal", reference_genes = c("PER1", "ARNTL", "DBP"), reference_phases = c(pi, 1.8 * pi, 2 * pi / 3)),
    runtime = list(R=R.version.string, platform=R.version$platform),
    engine_sha256 = sha256(required[["chiral"]]),
    coreclockQC = list(clock12_ensg = clock12, required_reference_ensg = reference_ids, independent_lm_qc=qc_relative)
  )
  names(provenance$products) <- products
  jsonlite::write_json(provenance, file.path(provenance_dir, "rna_provenance.json"), pretty = TRUE, auto_unbox = TRUE)
  unlink(stage, recursive = TRUE)
  message("PDAC150 RNA preparation complete: ", length(products), " products")
}

if (sys.nframe() == 0L && !interactive()) main()
