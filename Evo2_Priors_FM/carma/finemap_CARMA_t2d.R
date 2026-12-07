################################################################################
# finemap_CARMA_t2d.R
#
# CARMA fine-mapping for MVP T2D EUR loci.
# Adapted from Betanfer/paper_analyses/.../CARMA/finemap_CARMA.R.
#
# Usage:
#   Rscript finemap_CARMA_t2d.R \
#       <sumstats_tsv> <vcor1_file> <out_file> \
#       [--use-priors] [--prior-file <file>] [--input-alpha <float>] \
#       [--permute-priors] [--permute-seed <int>] \
#       [--outlier-check TRUE|FALSE] [--lambda <float>] [--rho <float>] \
#       [--seed <int>]
#
# Required positional arguments:
#   1: summary statistics TSV  (columns: SNP_ID, BETA, SE, N, ...)
#   2: plink2 .vcor1 LD matrix file
#   3: output TSV file path
#
# Optional keyword arguments (any order after position 3):
#   --use-priors             enable informed priors (requires --prior-file)
#   --prior-file <file>      per-variant prior weight TSV (SNP_ID, prior_weight).
#                            Works for Evo2 and PolyFun prior files alike.
#   --input-alpha <float>    passed to CARMA's input.alpha (default: 0.1)
#   --permute-priors         randomly shuffle the aligned prior weights across
#                            the variants analysed in this locus (null control)
#   --permute-seed <int>     seed for the shuffle (default: 1). Independent of
#                            --seed, so CARMA retries keep the same permutation.
#   --outlier-check <bool>   enable outlier detection (default: TRUE)
#   --lambda <float>         Poisson prior on causal count (default: 1)
#   --rho <float>            credible set confidence (default: 0.99)
#   --seed <int>             random seed for CARMA (default: 5)
#
# Output columns:
#   SNP_ID, Z_SCORE, PIP, CS_ID (0 = not in any CS), PRIOR_WEIGHT (NA if uniform;
#   for permuted runs this is the weight actually used after shuffling)
#
# Rerun safety:
#   - Exits immediately if <out_file> already exists.
#   - Output is written to a temp file and renamed, so an interrupted run never
#     leaves a partial <out_file> that looks complete.
#   - If CARMA fails after all retries, <out_file>.failed is written so the
#     command generator does not requeue it (unless asked to). A later success
#     removes the marker.
#   - Each run gets its own scratch working directory, so parallel runs that
#     share an output directory cannot collide on files CARMA writes to its cwd.
################################################################################

library(CARMA)

# ---------------------------------------------------------------------------
# 1) Parse arguments
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  cat("Usage: Rscript finemap_CARMA_t2d.R sumstats.tsv matrix.vcor1 out.tsv [options]\n")
  quit(save = "no", status = 1)
}

sumstats_file <- args[1]
ld_file       <- args[2]
out_file      <- normalizePath(args[3], mustWork = FALSE)
failed_file   <- paste0(out_file, ".failed")

# ---------------------------------------------------------------------------
# 1b) Skip if output already exists
# ---------------------------------------------------------------------------

if (file.exists(out_file)) {
  cat(paste0("Output file already exists, skipping: ", out_file, "\n"))
  quit(save = "no")
}

# Defaults
use_priors      <- FALSE
prior_file      <- NULL
input_alpha     <- 0.1
permute_priors  <- FALSE
permute_seed    <- 1L
outlier_check   <- TRUE
lambda          <- 1.0
rho             <- 0.99
random_seed     <- 5L

# Parse keyword args
i <- 4
while (i <= length(args)) {
  switch(args[i],
    "--use-priors"     = { use_priors <- TRUE },
    "--prior-file"     = { i <- i + 1; prior_file <- args[i] },
    "--input-alpha"    = { i <- i + 1; input_alpha <- as.numeric(args[i]) },
    "--permute-priors" = { permute_priors <- TRUE },
    "--permute-seed"   = { i <- i + 1; permute_seed <- as.integer(args[i]) },
    "--outlier-check"  = { i <- i + 1
                           first <- tolower(substr(args[i], 1, 1))
                           outlier_check <- (first == "t" || first == "y") },
    "--lambda"         = { i <- i + 1; lambda <- as.numeric(args[i]) },
    "--rho"            = { i <- i + 1; rho <- as.numeric(args[i]) },
    "--seed"           = { i <- i + 1; random_seed <- as.integer(args[i]) },
    { cat(paste0("ERROR: unknown argument: ", args[i], "\n")); quit(save = "no", status = 1) }
  )
  i <- i + 1
}

# ---------------------------------------------------------------------------
# 2) Validate inputs
# ---------------------------------------------------------------------------

error_ind <- FALSE

if (!file.exists(sumstats_file)) {
  cat(paste0("ERROR: sumstats file not found: ", sumstats_file, "\n"))
  error_ind <- TRUE
}

if (!file.exists(ld_file)) {
  cat(paste0("ERROR: LD matrix not found: ", ld_file, "\n"))
  error_ind <- TRUE
}

if (!dir.exists(dirname(out_file))) {
  cat(paste0("ERROR: output directory does not exist: ", dirname(out_file), "\n"))
  error_ind <- TRUE
}

if (use_priors) {
  if (is.null(prior_file) || !file.exists(prior_file)) {
    cat(paste0("ERROR: --use-priors set but prior file not found: ", prior_file, "\n"))
    error_ind <- TRUE
  }
}

if (permute_priors && !use_priors) {
  cat("ERROR: --permute-priors requires --use-priors and --prior-file.\n")
  error_ind <- TRUE
}

if (error_ind) quit(save = "no", status = 1)

# Per-run scratch directory (removed on exit)
work_dir <- file.path(dirname(out_file), paste0(".work_", basename(out_file), "_", Sys.getpid()))
dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)
setwd(work_dir)
cleanup <- function() {
  setwd(dirname(out_file))
  unlink(work_dir, recursive = TRUE)
}

# ---------------------------------------------------------------------------
# 3) Load LD matrix and variant list
# ---------------------------------------------------------------------------

vars_file <- paste0(ld_file, ".vars")
if (!file.exists(vars_file)) {
  cat(paste0("ERROR: variant list not found: ", vars_file, "\n"))
  cleanup(); quit(save = "no", status = 1)
}

var_ids <- read.csv(vars_file, sep = "\t", header = FALSE)[, 1]
R <- as.matrix(read.csv(ld_file, sep = "\t", header = FALSE))
rownames(R) <- var_ids
colnames(R) <- var_ids


n_variants_before <- length(var_ids)

# First pass: drop fully-NA rows/columns all at once. Removing a fully-NA
# variant can't change whether any other row/column is "fully NA" (it only
# ever removes one NA entry from each remaining row), so this is safe to do
# in a single batch rather than one at a time.
full_na <- rowSums(is.na(R)) == ncol(R)
if (any(full_na)) {
  R <- R[!full_na, !full_na, drop = FALSE]
  var_ids <- var_ids[!full_na]
}

# Second pass: iteratively remove the variant with the most remaining NAs.
repeat {
  na_counts <- rowSums(is.na(R))
  if (all(na_counts == 0)) break
  worst <- which.max(na_counts)
  R <- R[-worst, -worst, drop = FALSE]
  var_ids <- var_ids[-worst]
}

n_removed <- n_variants_before - length(var_ids)
if (n_removed > 0) {
  cat(paste0("NOTE: removed ", n_removed, " variant(s) with NAs from LD matrix; ",
             length(var_ids), " variant(s) remain.\n"))
}

if (length(var_ids) == 0) {
  cat("ERROR: all variants removed from LD matrix due to NAs.\n")
  cleanup(); quit(save = "no", status = 1)
}

# ---------------------------------------------------------------------------
# 4) Load and align summary statistics
# ---------------------------------------------------------------------------

ss <- read.table(sumstats_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

required <- c("SNP_ID", "BETA", "SE")
missing_cols <- required[!required %in% colnames(ss)]
if (length(missing_cols) > 0) {
  cat(paste0("ERROR: missing columns in sumstats: ", paste(missing_cols, collapse = ", "), "\n"))
  cleanup(); quit(save = "no", status = 1)
}

ss <- ss[ss$SNP_ID %in% var_ids, ]
if (nrow(ss) == 0) {
  cat("ERROR: no variants from LD matrix found in summary statistics.\n")
  cleanup(); quit(save = "no", status = 1)
}

ss <- ss[match(var_ids, ss$SNP_ID), ]
missing_mask <- is.na(ss$SNP_ID)
if (any(missing_mask)) {
  cat(paste0("WARNING: ", sum(missing_mask), " LD matrix variants not in sumstats; dropping.\n"))
  keep <- !missing_mask
  ss    <- ss[keep, ]
  R     <- R[keep, keep]
  var_ids <- var_ids[keep]
}

z_scores <- ss$BETA / ss$SE
z.list     <- list(z_scores)
ld.list    <- list(as.matrix(R))
lambda.list <- list(lambda)

# ---------------------------------------------------------------------------
# 5) Load priors (optional)
# ---------------------------------------------------------------------------

w.list <- NULL

if (use_priors) {
  pw <- read.table(prior_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  # Align prior weights to the order of variants in the LD matrix / sumstats
  weights_aligned <- pw$prior_weight[match(var_ids, pw$SNP_ID)]
  n_with_weight <- sum(!is.na(weights_aligned))
  # Variants with no informed score get a neutral weight of 1.0
  weights_aligned[is.na(weights_aligned)] <- 1.0

  # Permutation null: shuffle the final weight vector across the variants that
  # are actually analysed (after LD/sumstats filtering and neutral filling).
  # The multiset of weights is therefore identical to the unpermuted run; only
  # the variant-to-weight assignment is broken. The shuffle uses its own seed
  # and happens once, before the CARMA retry loop re-seeds the RNG.
  if (permute_priors) {
    set.seed(permute_seed)
    weights_aligned <- weights_aligned[sample.int(length(weights_aligned))]
    cat(paste0("Prior weights permuted across ", length(weights_aligned),
               " variants (permute seed = ", permute_seed, ")\n"))
  }

  # CARMA fits its logistic annotation-prior model with glmnet internally,
  # and glmnet hard-refuses any x matrix with fewer than 2 columns ("x
  # should be a matrix with 2 or more columns") -- this is a glmnet
  # limitation, not something specific to CARMA. Since we only have one
  # real annotation, pad with a second, near-duplicate column purely to
  # satisfy that >=2-column requirement. The pad carries no independent
  # information (it's the same column rescaled by a negligible factor),
  # so it doesn't meaningfully change the fitted prior.
  w_matrix <- cbind(
    prior     = weights_aligned,
    prior_pad = weights_aligned * (1 + 1e-6)
  )
  rownames(w_matrix) <- var_ids
  w.list <- list(w_matrix)
  cat(paste0("Priors loaded from ", basename(prior_file), ": ", n_with_weight,
             "/", length(var_ids), " variants have informed weights (input.alpha=",
             input_alpha, ")\n"))
}

# ---------------------------------------------------------------------------
# 6) Define CARMA caller
# ---------------------------------------------------------------------------

call_carma <- function(z.list, ld.list, lambda.list, rho, outlier_check, w.list, input_alpha) {
  suppressWarnings(
    CARMA(
      z.list         = z.list,
      ld.list        = ld.list,
      w.list         = w.list,
      lambda.list    = lambda.list,
      output.labels  = work_dir,
      input.alpha    = if (!is.null(w.list)) input_alpha else 0,
      outlier.switch = outlier_check,
      rho.index      = rho,
      BF.index       = 1000000,
      Max.Model.Dim  = 10000000
    )
  )
}

# ---------------------------------------------------------------------------
# 7) Execute CARMA (retry loop)
# ---------------------------------------------------------------------------

attempts <- 0
max_attempts <- 10
success <- FALSE
carma_time_seconds <- NA
last_error <- ""

while (!success && attempts < max_attempts) {
  tryCatch({
    set.seed(random_seed)
    t_start <- Sys.time()
    carma_results <- call_carma(z.list, ld.list, lambda.list, rho, outlier_check, w.list, input_alpha)
    t_end <- Sys.time()
    carma_time_seconds <- as.numeric(difftime(t_end, t_start, units = "secs"))
    success <- TRUE
  }, error = function(e) {
    attempts    <<- attempts + 1
    last_error  <<- conditionMessage(e)
    random_seed <<- random_seed * 2L
    cat(paste0("WARNING: attempt ", attempts, " failed (", last_error,
               "); retrying with seed ", random_seed, "\n"))
  })
}

# ---------------------------------------------------------------------------
# 8) Build output data frame
# ---------------------------------------------------------------------------

if (!success) {
  cat(paste0("ERROR: CARMA failed after ", max_attempts, " attempts for ", out_file, ". No output written.\n"))
  writeLines(c(paste0("CARMA failed after ", max_attempts, " attempts"),
               paste0("last error: ", last_error),
               paste0("time: ", format(Sys.time()))),
             failed_file)
  cleanup()
  quit(save = "no", status = 1)
}

prior_weight_col <- if (!is.null(w.list)) as.vector(w.list[[1]][, "prior"]) else rep(NA_real_, length(var_ids))

cat(paste0("SUCCESS: CARMA completed in ", round(carma_time_seconds, 2), "s after ",
           attempts, " failed attempt(s).\n"))

pips <- carma_results[[1]]$PIPs

cs_ids <- integer(length(var_ids))
cs_list <- carma_results[[1]]$"Credible set"[[2]]
if (length(cs_list) > 0) {
  for (s in seq_along(cs_list)) {
    cs_ids[cs_list[[s]]] <- as.integer(s)
  }
}

out_data <- data.frame(
  SNP_ID       = var_ids,
  Z_SCORE      = z_scores,
  PIP          = pips,
  CS_ID        = cs_ids,
  PRIOR_WEIGHT = prior_weight_col
)

# Atomic write: temp file in the same directory, then rename
tmp_out <- paste0(out_file, ".tmp.", Sys.getpid())
write.table(out_data, file = tmp_out,
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
if (!file.rename(tmp_out, out_file)) {
  cat(paste0("ERROR: could not move ", tmp_out, " to ", out_file, "\n"))
  cleanup(); quit(save = "no", status = 1)
}
if (file.exists(failed_file)) file.remove(failed_file)
cleanup()

cat(paste0("Output written to: ", out_file, "\n"))
cat(paste0("Variants in any CS: ", sum(out_data$CS_ID > 0), "\n"))
