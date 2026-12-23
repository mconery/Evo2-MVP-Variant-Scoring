################################################################################
# compare_finemapping.R
#
# Collates CARMA fine-mapping results under four prior settings and compares
# them against each other and against the original MVP phenome-wide mapping
# results from Supplementary Table S11:
#
#   uniform     Uniform prior                       carma_results/without_priors
#   evo2_prior  Evo2-informed prior                 carma_results/with_priors
#   permuted    Evo2 prior, shuffled within locus   carma_results/with_permuted_priors
#   polyfun     PolyFun (UKB snpvar_meta) prior     carma_results/with_polyfun_priors
#
# Any setting with no outputs yet is skipped with a warning (uniform and Evo2
# are required). Pairwise comparisons always use the loci that BOTH settings
# have results for, so a missing locus in one setting does not change the
# others' comparisons.
#
# Comparisons (a vs b; tests are paired Wilcoxon signed-rank):
#   Evo2 vs Uniform, Permuted vs Uniform, PolyFun vs Uniform,
#   Evo2 vs Permuted   (does Evo2 beat a prior with identical values but
#                       random variant assignment? -- the key null control)
#   Evo2 vs PolyFun    (Evo2 vs an established functional prior)
# BH-adjusted p-values are given within each metric across these comparisons.
#
# Metrics:
#   - Per-locus credible set (CS) sizes and counts
#   - Top-PIP variant per locus
#   - Pairwise Jaccard overlap between settings' CS per locus
#   - Overlap of each setting's CS with the original S11 EUR credible set
#   - Paired tests: total CS size, Jaccard overlap with S11 CS, and PIP given
#     to original high-confidence (PIP > 0.95) S11 variants
#   - Permutation sanity check: permuted runs use exactly the Evo2 weight values
#   - PolyFun prior coverage: share of each setting's CS variants that had no
#     PolyFun prior (MVP variant absent from PolyFun's UKB SNP set). Those
#     variants were NOT dropped from fine-mapping; they were kept with the
#     neutral weight 1.0 (the locus median PolyFun weight).
#   - Agreement between Evo2 and PolyFun prior weights (per-locus Spearman)
#
# Outputs (written to $BASE/collation/):
#   per_locus_summary.tsv          -- one row per locus, columns per setting
#   cs_comparison.tsv              -- one row per locus x setting x CS
#   s11_highpip_capture.tsv        -- one row per original high-PIP signal
#   paired_tests.tsv               -- every paired test, with BH-adjusted p
#   polyfun_coverage.tsv           -- PolyFun coverage summary per setting
#   cs_variant_prior_coverage.tsv  -- one row per CS variant per setting
#   prior_correlation.tsv          -- per-locus Spearman, Evo2 vs PolyFun weights
#   permutation_check.tsv          -- per-locus check of permuted weights
#   {setting}_variants_rsid.csv / {setting}_variants_position.csv
#   aggregate_metrics.txt          -- printed summary statistics + tests
#   plots/cs_size_violin.pdf       -- all settings; brackets = Evo2 comparisons
#   plots/cs_size_change_vs_uniform.pdf -- paired per-locus change vs uniform
#   plots/pip_scatter.pdf          -- top PIP, each informed prior vs uniform
#   plots/jaccard_histogram.pdf    -- one panel per pairwise comparison
#   plots/venn_overlap.pdf         -- pooled CS variants: S11 vs uniform vs Evo2
#   plots/venn_overlap_evo2_polyfun.pdf -- S11 vs Evo2 vs PolyFun
#   plots/polyfun_coverage.pdf     -- % CS variants without a PolyFun prior
#   plots/prior_correlation_histogram.pdf
#   plots/locuszoom/{locus_id}_locuszoom.pdf
#                                  -- stacked panels sharing a genomic x-axis:
#                                     GWAS -log10(p), then PIP under each setting
#   (all plots are written as vector PDFs; dpi = 300 is passed through for any
#    rasterized elements, e.g. if a typesetter rasterizes the PDF on intake)
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(stringr)
  library(readr)
  library(purrr)
  library(patchwork)
})

BASE              <- "/grand/GeomicVar/mconery/evo2_variant_scoring_mapping"
S11_FILE          <- paste0(BASE, "/mapping_loci/Supplementary_Table-S11.txt")
LOCI_FILE         <- paste0(BASE, "/loci_definition/t2d_eur_loci.tsv")
VARIANT_LIST_DIR  <- paste0(BASE, "/variant_lists")
EVO2_PRIOR_DIR    <- paste0(BASE, "/priors")
POLYFUN_PRIOR_DIR <- paste0(BASE, "/priors_polyfun")
OUT_DIR           <- paste0(BASE, "/collation")

# Which permutation replicate to use (generate_carma_commands.py writes
# {locus}.perm{r}.carma.tsv; with N_PERMUTATIONS = 1 only perm1 exists).
PERM_REPLICATE <- 1L

APPROACHES <- data.frame(
  id     = c("uniform", "evo2_prior", "permuted", "polyfun"),
  key    = c("uniform", "evo2", "permuted", "polyfun"),   # used in column / file names
  label  = c("Uniform Prior", "Evo2 Prior", "Permuted Evo2 Prior", "PolyFun Prior"),
  dir    = paste0(BASE, "/carma_results/",
                  c("without_priors", "with_priors", "with_permuted_priors", "with_polyfun_priors")),
  colour = c("#4393C3", "#D6604D", "#BF812D", "#8073AC"),
  stringsAsFactors = FALSE
)

COMPARISONS <- data.frame(
  a = c("evo2_prior", "permuted", "polyfun", "evo2_prior", "evo2_prior"),
  b = c("uniform",    "uniform",  "uniform", "permuted",   "polyfun"),
  stringsAsFactors = FALSE
)

key_of   <- function(id) APPROACHES$key[match(id, APPROACHES$id)]
label_of <- function(id) APPROACHES$label[match(id, APPROACHES$id)]

dir.create(paste0(OUT_DIR, "/plots"), recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1) Load loci list
# ---------------------------------------------------------------------------

loci <- read_tsv(LOCI_FILE, col_types = cols(.default = "c"), show_col_types = FALSE)
cat(sprintf("Loaded %d loci\n", nrow(loci)))

# ---------------------------------------------------------------------------
# 2) Load S11 original fine-mapping results for T2D EUR
# ---------------------------------------------------------------------------

s11_raw <- read_tsv(S11_FILE, col_types = cols(.default = "c"), show_col_types = FALSE)
s11_raw <- s11_raw %>% filter(phenotype != "phenotype")  # drop duplicate header

s11_t2d <- s11_raw %>%
  filter(phenotype == "Phe_250_2",
         !is.na(EUR.best_variant) & EUR.best_variant != "") %>%
  select(locus_id = locus, signal,
         EUR.best_variant, EUR.max_overall_pip, EUR.variant_ids) %>%
  mutate(signal = as.integer(signal),
         EUR.max_overall_pip = as.numeric(EUR.max_overall_pip))

# Parse EUR.variant_ids: comma-separated list of variants in the original CS
# (NOTE: fixed from semicolon -- the S11 file delimits multi-variant fields
# with commas, e.g. "10:114758349:C:T,10:114754071:T:C")
s11_t2d <- s11_t2d %>%
  mutate(orig_cs_variants = str_split(EUR.variant_ids, ","))

cat(sprintf("S11: %d T2D EUR signals across %d unique loci\n",
            nrow(s11_t2d), n_distinct(s11_t2d$locus_id)))

# High-confidence original signals: those whose best variant reached
# PIP > 0.95 in the original SuSiE (in-sample LD) analysis. S11 only reports
# a PIP for each signal's best variant, so "high-PIP variant" here means
# a signal-level best variant clearing that threshold.
s11_highpip <- s11_t2d %>%
  filter(!is.na(EUR.max_overall_pip), EUR.max_overall_pip > 0.95) %>%
  select(locus_id, signal, orig_variant = EUR.best_variant, orig_pip = EUR.max_overall_pip)

cat(sprintf("S11: %d high-PIP (>0.95) original signals across %d loci\n",
            nrow(s11_highpip), n_distinct(s11_highpip$locus_id)))

# ---------------------------------------------------------------------------
# Helper: load CARMA output for all loci from a directory
# ---------------------------------------------------------------------------

load_carma_dir <- function(dir_path, label, perm_rep = NULL) {
  files <- list.files(dir_path, pattern = "\\.carma\\.tsv$", full.names = TRUE)
  if (!is.null(perm_rep)) {
    files <- files[grepl(paste0("\\.perm", perm_rep, "\\.carma\\.tsv$"), basename(files))]
  }
  if (length(files) == 0) {
    warning(sprintf("No CARMA outputs found in %s", dir_path))
    return(tibble())
  }
  purrr::map_dfr(files, function(f) {
    locus_id <- str_replace(basename(f), "(\\.perm[0-9]+)?\\.carma\\.tsv$", "")
    tryCatch(
      read_tsv(f, col_types = cols(.default = "c"), show_col_types = FALSE) %>%
        mutate(locus_id = locus_id,
               approach = label,
               PIP     = as.numeric(PIP),
               Z_SCORE = as.numeric(Z_SCORE),
               CS_ID   = as.integer(CS_ID),
               PRIOR_WEIGHT = suppressWarnings(as.numeric(PRIOR_WEIGHT))),
      error = function(e) {
        warning(sprintf("Failed to load %s: %s", f, e$message))
        tibble()
      }
    )
  })
}

res <- list()
for (i in seq_len(nrow(APPROACHES))) {
  id <- APPROACHES$id[i]
  cat(sprintf("Loading %s results ...\n", APPROACHES$label[i]))
  res[[id]] <- load_carma_dir(APPROACHES$dir[i], id,
                              perm_rep = if (id == "permuted") PERM_REPLICATE else NULL)
  cat(sprintf("  %d loci loaded\n",
              if (nrow(res[[id]]) > 0) n_distinct(res[[id]]$locus_id) else 0L))
}

active <- APPROACHES$id[vapply(APPROACHES$id, function(id) nrow(res[[id]]) > 0, logical(1))]
if (!all(c("uniform", "evo2_prior") %in% active)) {
  stop("Uniform-prior and Evo2-prior CARMA results are both required.")
}
skipped <- setdiff(APPROACHES$id, active)
if (length(skipped) > 0) {
  warning(sprintf("No results yet for: %s -- these settings are skipped.",
                  paste(label_of(skipped), collapse = ", ")))
}
res         <- res[active]
APPROACHES  <- APPROACHES[APPROACHES$id %in% active, ]
COMPARISONS <- COMPARISONS[COMPARISONS$a %in% active & COMPARISONS$b %in% active, ]

# ---------------------------------------------------------------------------
# 2b) Diagnostics: do S11 and CARMA actually key on the same IDs?
# ---------------------------------------------------------------------------
# If every locus shows zero S11 overlap, that is almost always a join/ID-format
# problem rather than a real biological result -- check both possible failure
# points before trusting jaccard_orig_vs_* downstream.

cat("\n--- Diagnostic: S11 vs CARMA identifier formats ---\n")
cat("S11 locus_id examples:     ",
    paste(head(unique(s11_t2d$locus_id), 5), collapse = " | "), "\n")
cat("CARMA locus_id examples:   ",
    paste(head(unique(res$uniform$locus_id), 5), collapse = " | "), "\n")

n_locus_matches <- length(intersect(s11_t2d$locus_id, res$uniform$locus_id))
cat(sprintf("Locus IDs shared between S11 and CARMA: %d / %d S11 loci, %d / %d CARMA loci\n",
            n_locus_matches, n_distinct(s11_t2d$locus_id),
            n_locus_matches, n_distinct(res$uniform$locus_id)))
if (n_locus_matches == 0) {
  warning(paste(
    "No locus_id overlap at all between S11 ('locus' column, e.g.",
    "'chr10.114250001.115250000') and CARMA output (derived from filenames).",
    "Every S11 overlap metric (jaccard_orig_vs_*, high-PIP capture)",
    "will be degenerate (NA/0) until locus_id formats are reconciled -- check",
    "delimiter (dot vs underscore vs colon/dash), chr prefix, and coordinate",
    "convention (start/end vs signal-specific ranges) on both sides."
  ))
}

s11_variant_examples   <- head(unique(unlist(s11_t2d$orig_cs_variants)), 5)
carma_variant_examples <- head(unique(res$uniform$SNP_ID), 5)
cat("S11 variant ID examples:   ", paste(s11_variant_examples, collapse = " | "), "\n")
cat("CARMA variant ID examples: ", paste(carma_variant_examples, collapse = " | "), "\n")

n_variant_matches <- length(intersect(unique(unlist(s11_t2d$orig_cs_variants)),
                                      unique(res$uniform$SNP_ID)))
cat(sprintf("Variant IDs shared between S11 and CARMA, genome-wide: %d\n", n_variant_matches))
if (n_variant_matches == 0) {
  warning(paste(
    "No variant ID overlap at all between S11 and CARMA output, even before",
    "restricting to matching loci -- CARMA output appears to use rsIDs while",
    "S11 uses chr:pos:ref:alt positional IDs. Resolved below by translating",
    "CARMA's rsIDs via the per-locus variant list files."
  ))
}
cat("--- End diagnostic ---\n\n")

# ---------------------------------------------------------------------------
# 2c) Translate CARMA rsIDs to chr:pos:ref:alt IDs via variant list files
# ---------------------------------------------------------------------------
# CARMA output identifies variants by rsID (SNP_ID); S11 identifies them by
# chr:pos:ref:alt. Each locus has a variant list file (named the same way as
# the locus itself, e.g. "chr10.114250001.115250000.variants.tsv") with
# columns SNP_ID/CHR/POS/REF/ALT that let us build that mapping per locus.

cat("Loading variant ID maps (rsID -> chr:pos:ref:alt) from variant list files ...\n")

all_res_loci <- unique(unlist(lapply(res, function(d) unique(d$locus_id))))

variant_map <- purrr::map_dfr(all_res_loci, function(lid) {
  f <- paste0(VARIANT_LIST_DIR, "/", lid, ".variants.tsv")
  if (!file.exists(f)) {
    warning(sprintf("No variant list file found for locus %s (expected %s)", lid, f))
    return(tibble())
  }
  tryCatch(
    read_tsv(f, col_types = cols(.default = "c"), show_col_types = FALSE) %>%
      transmute(locus_id = lid,
                SNP_ID   = SNP_ID,
                CHR      = CHR,
                POS      = POS,
                PVAL     = PVAL,
                pos_id   = paste(CHR, POS, REF, ALT, sep = ":")),
    error = function(e) {
      warning(sprintf("Failed to load variant list %s: %s", f, e$message))
      tibble()
    }
  )
})

cat(sprintf("  Loaded variant ID maps for %d loci (%d variant rows total)\n",
            n_distinct(variant_map$locus_id), nrow(variant_map)))

res <- lapply(res, function(d) {
  d %>% left_join(variant_map %>% select(locus_id, SNP_ID, pos_id), by = c("locus_id", "SNP_ID"))
})

for (id in names(res)) {
  n_unmapped <- sum(is.na(res[[id]]$pos_id))
  if (n_unmapped > 0) {
    warning(sprintf(
      "%d %s CARMA variants had no matching rsID in their locus's variant list file; these will not contribute to S11 overlap metrics.",
      n_unmapped, label_of(id)))
  }
}

# Post-translation sanity check: overlap should now be non-trivial if the
# translation worked.
n_variant_matches_post <- length(intersect(unique(unlist(s11_t2d$orig_cs_variants)),
                                           unique(na.omit(res$uniform$pos_id))))
cat(sprintf("Post-translation: %d variant IDs now shared between S11 and CARMA (uniform), genome-wide\n\n",
            n_variant_matches_post))

# ---------------------------------------------------------------------------
# 2d) Prior coverage: which variants had an Evo2 / PolyFun prior?
# ---------------------------------------------------------------------------
# Read from the prior files themselves, because the CARMA PRIOR_WEIGHT column
# already has unscored variants filled with the neutral weight 1.0.
# has_polyfun_prior is NA for loci where PolyFun priors were never built.

read_prior_file <- function(f) {
  if (!file.exists(f)) return(NULL)
  read_tsv(f, col_types = cols(.default = "c"), show_col_types = FALSE) %>%
    transmute(SNP_ID, weight = suppressWarnings(as.numeric(prior_weight))) %>%
    filter(!is.na(weight)) %>%
    distinct(SNP_ID, .keep_all = TRUE)
}

cat("Loading Evo2 and PolyFun prior files for coverage ...\n")
prior_coverage <- purrr::map_dfr(all_res_loci, function(lid) {
  vm <- variant_map %>% filter(locus_id == lid) %>% distinct(SNP_ID)
  if (nrow(vm) == 0) return(tibble())
  pf <- read_prior_file(file.path(POLYFUN_PRIOR_DIR, paste0(lid, ".polyfun_prior_weights.tsv")))
  pf_nomatch <- file.exists(file.path(POLYFUN_PRIOR_DIR, paste0(lid, ".polyfun_prior_weights.nomatch")))
  ev <- read_prior_file(file.path(EVO2_PRIOR_DIR, paste0(lid, ".prior_weights.tsv")))
  tibble(
    locus_id          = lid,
    SNP_ID            = vm$SNP_ID,
    polyfun_weight    = if (!is.null(pf)) pf$weight[match(vm$SNP_ID, pf$SNP_ID)] else NA_real_,
    has_polyfun_prior = if (!is.null(pf)) vm$SNP_ID %in% pf$SNP_ID else if (pf_nomatch) FALSE else NA,
    evo2_weight       = if (!is.null(ev)) ev$weight[match(vm$SNP_ID, ev$SNP_ID)] else NA_real_,
    has_evo2_prior    = if (!is.null(ev)) vm$SNP_ID %in% ev$SNP_ID else NA
  )
})
if (nrow(prior_coverage) == 0) {
  prior_coverage <- tibble(locus_id = character(), SNP_ID = character(),
                           polyfun_weight = numeric(), has_polyfun_prior = logical(),
                           evo2_weight = numeric(), has_evo2_prior = logical())
}

res <- lapply(res, function(d) {
  d %>% left_join(prior_coverage %>% select(locus_id, SNP_ID, has_polyfun_prior, has_evo2_prior),
                  by = c("locus_id", "SNP_ID"))
})

pf_known_loci <- prior_coverage %>% filter(!is.na(has_polyfun_prior)) %>% pull(locus_id) %>% unique()
cat(sprintf("  PolyFun prior status known for %d loci; Evo2 prior files found for %d loci\n\n",
            length(pf_known_loci),
            n_distinct(prior_coverage$locus_id[!is.na(prior_coverage$has_evo2_prior)])))

# ---------------------------------------------------------------------------
# 3) Per-locus CS summary
# ---------------------------------------------------------------------------

summarize_locus <- function(df, approach_label) {
  df %>%
    group_by(locus_id) %>%
    summarise(
      approach          = approach_label,
      n_variants        = n(),
      n_cs              = n_distinct(CS_ID[CS_ID > 0]),
      total_cs_size     = sum(CS_ID > 0),
      median_cs_size    = if (n_distinct(CS_ID[CS_ID > 0]) == 0) NA_real_ else {
        cs_sizes <- table(CS_ID[CS_ID > 0])
        median(as.integer(cs_sizes))
      },
      top_pip           = max(PIP, na.rm = TRUE),
      top_variant       = SNP_ID[which.max(PIP)],
      n_singleton_cs    = {
        if (n_distinct(CS_ID[CS_ID > 0]) == 0) 0L
        else sum(table(CS_ID[CS_ID > 0]) == 1L)
      },
      .groups = "drop"
    )
}

sums <- setNames(lapply(names(res), function(id) summarize_locus(res[[id]], id)), names(res))

# ---------------------------------------------------------------------------
# 4) Pairwise Jaccard overlap between settings' CS per locus
# ---------------------------------------------------------------------------

# NOTE: returns NA if EITHER set is empty, not just if both are. A 0 here
# should mean "we compared two non-trivial sets and they truly don't overlap" --
# not "one side had no data" (e.g. because of a join/parsing mismatch). Treating
# an empty-vs-nonempty case as a hard 0 would silently mask exactly that failure
# mode, which is otherwise indistinguishable from genuine non-overlap.
jaccard <- function(a, b) {
  if (length(a) == 0 || length(b) == 0) return(NA_real_)
  length(intersect(a, b)) / length(union(a, b))
}

cs_set <- function(df, lid, col = "SNP_ID") {
  hit <- df %>% filter(locus_id == lid, CS_ID > 0)
  hit[[col]]
}

comparison_name  <- function(a, b) paste0(key_of(b), "_vs_", key_of(a))   # e.g. uniform_vs_evo2
comparison_label <- function(a, b) paste(label_of(a), "vs", label_of(b))

pair_jaccard <- purrr::pmap_dfr(COMPARISONS, function(a, b) {
  shared <- intersect(sums[[a]]$locus_id, sums[[b]]$locus_id)
  purrr::map_dfr(shared, function(lid) {
    sa <- cs_set(res[[a]], lid)
    sb <- cs_set(res[[b]], lid)
    tibble(locus_id = lid, a = a, b = b,
           comparison    = comparison_name(a, b),
           jaccard       = jaccard(sa, sb),
           cs_size_a     = length(sa),
           cs_size_b     = length(sb),
           cs_size_delta = length(sa) - length(sb))
  })
})

# ---------------------------------------------------------------------------
# 5) Overlap with original S11 credible sets (per setting)
# ---------------------------------------------------------------------------

overlap_long <- purrr::map_dfr(names(res), function(id) {
  purrr::map_dfr(unique(res[[id]]$locus_id), function(lid) {
    orig_variants <- s11_t2d %>%
      filter(locus_id == lid) %>%
      pull(orig_cs_variants) %>%
      unlist() %>%
      unique()
    # Use pos_id (chr:pos:ref:alt), not the raw rsID SNP_ID, since S11 identifies
    # variants positionally -- see section 2c for the rsID -> pos_id translation.
    cs <- na.omit(cs_set(res[[id]], lid, "pos_id"))
    s11_best_variants <- s11_t2d$EUR.best_variant[s11_t2d$locus_id == lid]
    tibble(locus_id        = lid,
           approach        = id,
           jaccard_orig    = jaccard(orig_variants, cs),
           n_orig_variants = length(orig_variants),
           orig_top_in_cs  = any(s11_best_variants %in% cs))
  })
})

# ---------------------------------------------------------------------------
# 5b) Capture of original high-PIP (>0.95) variants by each setting
# ---------------------------------------------------------------------------
# For each S11 signal with a best variant PIP > 0.95, check whether each
# setting put that variant in a credible set, and what PIP it assigned. A
# variant absent from a setting's output at a locus that setting DID run is
# treated as PIP = 0 (not captured). Signals at loci a setting did not run are
# left out of that setting's paired tests (see 6b).

lookup_pip <- function(df, lid, variant) {
  hit <- df %>% filter(locus_id == lid, pos_id == variant)
  if (nrow(hit) == 0) return(tibble(pip = NA_real_, in_cs = FALSE))
  tibble(pip = max(hit$PIP, na.rm = TRUE), in_cs = any(hit$CS_ID > 0, na.rm = TRUE))
}

highpip_capture <- s11_highpip
if (nrow(s11_highpip) > 0) {
  for (id in names(res)) {
    k <- key_of(id)
    vals <- purrr::map2_dfr(s11_highpip$locus_id, s11_highpip$orig_variant,
                            function(lid, v) lookup_pip(res[[id]], lid, v))
    highpip_capture[[paste0(k, "_pip")]]        <- vals$pip
    highpip_capture[[paste0(k, "_in_cs")]]      <- vals$in_cs
    highpip_capture[[paste0(k, "_pip_filled")]] <- ifelse(is.na(vals$pip), 0, vals$pip)
  }
  # Did the original high-PIP variant have a PolyFun prior?
  highpip_capture <- highpip_capture %>%
    left_join(variant_map %>% select(locus_id, orig_variant = pos_id, orig_rsid = SNP_ID) %>%
                distinct(locus_id, orig_variant, .keep_all = TRUE),
              by = c("locus_id", "orig_variant")) %>%
    left_join(prior_coverage %>% select(locus_id, orig_rsid = SNP_ID,
                                        orig_has_polyfun_prior = has_polyfun_prior),
              by = c("locus_id", "orig_rsid"))
}

write_tsv(highpip_capture, paste0(OUT_DIR, "/s11_highpip_capture.tsv"))
cat(sprintf("Written: %s/s11_highpip_capture.tsv\n", OUT_DIR))

# ---------------------------------------------------------------------------
# 6) Assemble per-locus summary table (one column set per setting)
# ---------------------------------------------------------------------------

per_locus <- loci
for (id in names(res)) {
  k <- key_of(id)
  s <- sums[[id]] %>% select(locus_id, n_cs, top_pip, top_variant, n_singleton_cs, total_cs_size)
  names(s) <- c("locus_id", paste0(c("n_cs_", "top_pip_", "top_var_", "n_singleton_", "total_cs_size_"), k))
  per_locus <- per_locus %>% left_join(s, by = "locus_id")
}
for (i in seq_len(nrow(COMPARISONS))) {
  cmp <- comparison_name(COMPARISONS$a[i], COMPARISONS$b[i])
  pj  <- pair_jaccard %>%
    filter(a == COMPARISONS$a[i], b == COMPARISONS$b[i]) %>%
    select(locus_id, jaccard, cs_size_delta)
  names(pj) <- c("locus_id", paste0("jaccard_", cmp), paste0("cs_size_delta_", cmp))
  per_locus <- per_locus %>% left_join(pj, by = "locus_id")
}
per_locus <- per_locus %>%
  left_join(overlap_long %>% filter(approach == "uniform") %>% select(locus_id, n_orig_variants),
            by = "locus_id")
for (id in names(res)) {
  k <- key_of(id)
  o <- overlap_long %>% filter(approach == id) %>% select(locus_id, jaccard_orig, orig_top_in_cs)
  names(o) <- c("locus_id", paste0("jaccard_orig_vs_", k), paste0("orig_top_in_", k, "_cs"))
  per_locus <- per_locus %>% left_join(o, by = "locus_id")
}

write_tsv(per_locus, paste0(OUT_DIR, "/per_locus_summary.tsv"))
cat(sprintf("Written: %s/per_locus_summary.tsv\n", OUT_DIR))

# ---------------------------------------------------------------------------
# 6b) Paired tests (by locus, or by signal for high-PIP PIPs)
# ---------------------------------------------------------------------------

paired_test <- function(metric, x_a, x_b, a, b) {
  ok  <- !is.na(x_a) & !is.na(x_b)
  x_a <- x_a[ok]; x_b <- x_b[ok]
  wt  <- if (length(x_a) >= 2 && any(x_a != x_b)) {
    suppressWarnings(wilcox.test(x_a, x_b, paired = TRUE))
  } else NULL
  tibble(
    metric      = metric,
    a           = a,
    b           = b,
    comparison  = comparison_label(a, b),
    n           = length(x_a),
    median_a    = median(x_a),
    median_b    = median(x_b),
    median_diff = median(x_a - x_b),
    n_a_higher  = sum(x_a > x_b),
    n_a_lower   = sum(x_a < x_b),
    n_tied      = sum(x_a == x_b),
    V           = if (!is.null(wt)) unname(wt$statistic) else NA_real_,
    p           = if (!is.null(wt)) wt$p.value else NA_real_
  )
}

tests <- purrr::pmap_dfr(COMPARISONS, function(a, b) {
  # Total CS size, paired by locus
  cs <- inner_join(sums[[a]] %>% select(locus_id, xa = total_cs_size),
                   sums[[b]] %>% select(locus_id, xb = total_cs_size), by = "locus_id")
  # Jaccard overlap with the original S11 CS, paired by locus
  jo <- inner_join(overlap_long %>% filter(approach == a) %>% select(locus_id, xa = jaccard_orig),
                   overlap_long %>% filter(approach == b) %>% select(locus_id, xb = jaccard_orig),
                   by = "locus_id")
  out <- bind_rows(
    paired_test("total_cs_size", cs$xa, cs$xb, a, b),
    paired_test("jaccard_with_s11_cs", jo$xa, jo$xb, a, b)
  )
  # PIP given to original high-PIP variants, paired by signal; only signals
  # at loci that both settings ran
  if (nrow(highpip_capture) > 0) {
    both <- highpip_capture$locus_id %in% intersect(sums[[a]]$locus_id, sums[[b]]$locus_id)
    out <- bind_rows(out, paired_test(
      "s11_highpip_variant_pip",
      highpip_capture[[paste0(key_of(a), "_pip_filled")]][both],
      highpip_capture[[paste0(key_of(b), "_pip_filled")]][both], a, b))
  }
  out
})

tests <- tests %>%
  group_by(metric) %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH", n = sum(!is.na(p)))) %>%
  ungroup()

write_tsv(tests, paste0(OUT_DIR, "/paired_tests.tsv"))
cat(sprintf("Written: %s/paired_tests.tsv\n", OUT_DIR))

# ---------------------------------------------------------------------------
# 6c) Permutation sanity check
# ---------------------------------------------------------------------------
# Each permuted run should use exactly the same multiset of weights as the
# Evo2 run at that locus, assigned to different variants.

perm_check <- tibble()
if ("permuted" %in% names(res)) {
  shared <- intersect(unique(res$evo2_prior$locus_id), unique(res$permuted$locus_id))
  perm_check <- purrr::map_dfr(shared, function(lid) {
    e <- res$evo2_prior %>% filter(locus_id == lid)
    p <- res$permuted   %>% filter(locus_id == lid)
    same_n <- nrow(e) == nrow(p)
    tibble(
      locus_id          = lid,
      n_variants        = nrow(e),
      same_weight_values = same_n && isTRUE(all.equal(sort(e$PRIOR_WEIGHT), sort(p$PRIOR_WEIGHT),
                                                      tolerance = 1e-8)),
      frac_weight_unchanged = if (same_n && all(e$SNP_ID == p$SNP_ID)) {
        mean(abs(e$PRIOR_WEIGHT - p$PRIOR_WEIGHT) < 1e-12)
      } else NA_real_
    )
  })
  write_tsv(perm_check, paste0(OUT_DIR, "/permutation_check.tsv"))
}

# ---------------------------------------------------------------------------
# 6d) PolyFun prior coverage of credible-set variants
# ---------------------------------------------------------------------------
# Variants without a PolyFun prior (not in PolyFun's UKB SNP set) stayed in
# the analysis with the neutral weight 1.0. These metrics show how much of
# each setting's fine-mapping signal sits on such variants, i.e. where the
# PolyFun prior could not inform the result. Restricted to loci whose PolyFun
# prior status is known.

coverage <- purrr::map_dfr(names(res), function(id) {
  d    <- res[[id]] %>% filter(locus_id %in% pf_known_loci)
  cs   <- d %>% filter(CS_ID > 0)
  lead <- cs %>% group_by(locus_id) %>% slice_max(PIP, n = 1, with_ties = FALSE) %>% ungroup()
  no_pf_all  <- d$has_polyfun_prior %in% FALSE
  no_pf_cs   <- cs$has_polyfun_prior %in% FALSE
  pct_bg     <- 100 * mean(no_pf_all)
  pct_cs     <- 100 * mean(no_pf_cs)
  tibble(
    approach                    = id,
    label                       = label_of(id),
    n_loci                      = n_distinct(d$locus_id),
    n_variants_analysed         = nrow(d),
    pct_analysed_no_polyfun     = pct_bg,
    n_cs_variants               = nrow(cs),
    n_cs_variants_no_polyfun    = sum(no_pf_cs),
    pct_cs_no_polyfun           = pct_cs,
    pct_cs_pip_mass_no_polyfun  = 100 * sum(cs$PIP[no_pf_cs]) / sum(cs$PIP),
    enrichment_vs_background    = pct_cs / pct_bg,
    n_loci_with_cs              = nrow(lead),
    n_lead_cs_variant_no_polyfun = sum(lead$has_polyfun_prior %in% FALSE)
  )
})
write_tsv(coverage, paste0(OUT_DIR, "/polyfun_coverage.tsv"))

cs_variant_coverage <- purrr::map_dfr(names(res), function(id) {
  res[[id]] %>%
    filter(CS_ID > 0) %>%
    transmute(locus_id, approach = id, SNP_ID, pos_id, CS_ID, PIP,
              has_polyfun_prior, has_evo2_prior)
})
write_tsv(cs_variant_coverage, paste0(OUT_DIR, "/cs_variant_prior_coverage.tsv"))
cat(sprintf("Written: %s/polyfun_coverage.tsv and cs_variant_prior_coverage.tsv\n", OUT_DIR))

# How did PolyFun change the PIP of uniform-CS variants with vs without a
# PolyFun prior? Shows whether the neutral weight systematically pushed
# uncovered variants up or down.
pip_shift <- tibble()
if ("polyfun" %in% names(res)) {
  pip_shift <- res$uniform %>%
    filter(CS_ID > 0, locus_id %in% pf_known_loci) %>%
    select(locus_id, SNP_ID, uniform_pip = PIP, has_polyfun_prior) %>%
    inner_join(res$polyfun %>% select(locus_id, SNP_ID, polyfun_pip = PIP),
               by = c("locus_id", "SNP_ID")) %>%
    mutate(delta = polyfun_pip - uniform_pip) %>%
    group_by(has_polyfun_prior) %>%
    summarise(n = n(), median_delta = median(delta), mean_delta = mean(delta), .groups = "drop")
}

# ---------------------------------------------------------------------------
# 6e) Agreement between Evo2 and PolyFun prior weights
# ---------------------------------------------------------------------------

prior_cor <- prior_coverage %>%
  filter(!is.na(evo2_weight), !is.na(polyfun_weight)) %>%
  group_by(locus_id) %>%
  summarise(n_both = n(),
            spearman_rho = if (n() >= 10) suppressWarnings(
              cor(evo2_weight, polyfun_weight, method = "spearman")) else NA_real_,
            .groups = "drop")
pooled_rho <- with(prior_coverage %>% filter(!is.na(evo2_weight), !is.na(polyfun_weight)),
                   if (length(evo2_weight) >= 10) suppressWarnings(
                     cor(evo2_weight, polyfun_weight, method = "spearman")) else NA_real_)
write_tsv(prior_cor, paste0(OUT_DIR, "/prior_correlation.tsv"))

# ---------------------------------------------------------------------------
# 7) Per-CS comparison table and credible-set variant lists
# ---------------------------------------------------------------------------

get_cs_rows <- function(df, approach_label) {
  df %>%
    filter(CS_ID > 0) %>%
    group_by(locus_id, CS_ID) %>%
    summarise(
      approach       = approach_label,
      cs_size        = n(),
      top_pip        = max(PIP, na.rm = TRUE),
      top_variant    = SNP_ID[which.max(PIP)],
      top_variant_pos_id = pos_id[which.max(PIP)],
      variants       = paste(SNP_ID, collapse = ";"),
      variants_pos_id = paste(pos_id, collapse = ";"),
      .groups = "drop"
    )
}

cs_all <- bind_rows(lapply(names(res), function(id) get_cs_rows(res[[id]], id)))
write_tsv(cs_all, paste0(OUT_DIR, "/cs_comparison.tsv"))
cat(sprintf("Written: %s/cs_comparison.tsv\n", OUT_DIR))

# Extract credible set lists. pull() gives a plain character vector; indexing
# a tibble with [rows, "col"] returns a one-column tibble, which str_split()
# would coerce into a single deparsed 'c("...", ...)' string.
for (id in names(res)) {
  k    <- key_of(id)
  rows <- cs_all %>% filter(approach == id)
  writeLines(unlist(str_split(pull(rows, variants), ";")),
             paste0(OUT_DIR, "/", k, "_variants_rsid.csv"))
  writeLines(unlist(str_split(pull(rows, variants_pos_id), ";")),
             paste0(OUT_DIR, "/", k, "_variants_position.csv"))
}

# ---------------------------------------------------------------------------
# 8) Aggregate metrics
# ---------------------------------------------------------------------------

agg_metrics <- function(label, sumdf) {
  cat(sprintf("\n=== %s ===\n", label))
  cat(sprintf("  Loci with ≥1 CS:          %d / %d\n",
              sum(sumdf$n_cs > 0, na.rm = TRUE), nrow(sumdf)))
  cat(sprintf("  Loci with ≥1 singleton CS: %d\n",
              sum(sumdf$n_singleton_cs > 0, na.rm = TRUE)))
  cat(sprintf("  Median total CS size:       %.1f\n",
              median(sumdf$total_cs_size, na.rm = TRUE)))
  cat(sprintf("  Mean total CS size:         %.1f\n",
              mean(sumdf$total_cs_size, na.rm = TRUE)))
  cat(sprintf("  Median top PIP:             %.3f\n",
              median(sumdf$top_pip, na.rm = TRUE)))
}

fmt_p <- function(p) if (is.na(p)) "NA" else format.pval(p, digits = 3, eps = 1e-4)

sink(paste0(OUT_DIR, "/aggregate_metrics.txt"))
cat("=== CARMA Fine-Mapping Comparison: T2D EUR (MVP) ===\n")
if (length(skipped) > 0) {
  cat(sprintf("NOTE: no results yet for %s; skipped.\n", paste(label_of(skipped), collapse = ", ")))
}
for (id in names(res)) agg_metrics(label_of(id), sums[[id]])

cat("\n=== Pairwise CS comparison (loci run under both settings) ===\n")
for (i in seq_len(nrow(COMPARISONS))) {
  ca <- COMPARISONS$a[i]; cb <- COMPARISONS$b[i]
  pj <- pair_jaccard %>% filter(a == ca, b == cb)
  cat(sprintf("\n  %s (n = %d loci)\n", comparison_label(ca, cb), nrow(pj)))
  cat(sprintf("    Loci where %s CS is smaller: %d\n", label_of(ca), sum(pj$cs_size_delta < 0, na.rm = TRUE)))
  cat(sprintf("    Loci where %s CS is same:    %d\n", label_of(ca), sum(pj$cs_size_delta == 0, na.rm = TRUE)))
  cat(sprintf("    Loci where %s CS is larger:  %d\n", label_of(ca), sum(pj$cs_size_delta > 0, na.rm = TRUE)))
  cat(sprintf("    Median Jaccard:  %.3f\n", median(pj$jaccard, na.rm = TRUE)))
}

cat("\n=== Overlap with Original S11 Mapping ===\n")
for (id in names(res)) {
  o <- overlap_long %>% filter(approach == id)
  cat(sprintf("  %-22s S11 top var in CS: %3d loci | median Jaccard (orig vs setting): %.3f\n",
              label_of(id), sum(o$orig_top_in_cs, na.rm = TRUE), median(o$jaccard_orig, na.rm = TRUE)))
}

metric_titles <- c(
  total_cs_size           = "Total CS size, paired by locus",
  jaccard_with_s11_cs     = "Jaccard overlap with original S11 CS, paired by locus",
  s11_highpip_variant_pip = "PIP assigned to original high-PIP (>0.95) variants, paired by signal (0 if not found)"
)
for (m in intersect(names(metric_titles), unique(tests$metric))) {
  cat(sprintf("\n=== Wilcoxon signed-rank: %s ===\n", metric_titles[[m]]))
  tm <- tests %>% filter(metric == m)
  for (j in seq_len(nrow(tm))) {
    cat(sprintf("  %-40s n=%3d  median %.3g vs %.3g  a higher/lower/tied = %d/%d/%d  V=%s  p=%s  p_BH=%s\n",
                tm$comparison[j], tm$n[j], tm$median_a[j], tm$median_b[j],
                tm$n_a_higher[j], tm$n_a_lower[j], tm$n_tied[j],
                ifelse(is.na(tm$V[j]), "NA", sprintf("%.1f", tm$V[j])),
                fmt_p(tm$p[j]), fmt_p(tm$p_adj_BH[j])))
  }
}

cat("\n=== Capture of original high-PIP (>0.95) variants ===\n")
if (nrow(highpip_capture) > 0) {
  cat(sprintf("  Total high-PIP original signals: %d\n", nrow(highpip_capture)))
  for (id in names(res)) {
    k <- key_of(id)
    in_cs <- highpip_capture[[paste0(k, "_in_cs")]]
    cat(sprintf("  %-22s captured in a CS: %d (%.1f%%) | median PIP (0 if not found): %.3f\n",
                label_of(id), sum(in_cs), 100 * mean(in_cs),
                median(highpip_capture[[paste0(k, "_pip_filled")]])))
  }
  if ("orig_has_polyfun_prior" %in% names(highpip_capture)) {
    cat(sprintf("  Original high-PIP variants WITHOUT a PolyFun prior: %d of %d with known status\n",
                sum(highpip_capture$orig_has_polyfun_prior %in% FALSE),
                sum(!is.na(highpip_capture$orig_has_polyfun_prior))))
  }
} else {
  cat("  No original signals exceeded PIP > 0.95.\n")
}

if (nrow(perm_check) > 0) {
  cat("\n=== Permutation sanity check (permuted vs Evo2 weights) ===\n")
  cat(sprintf("  Loci checked: %d | identical weight values: %d | median fraction of variants keeping their weight: %.3f\n",
              nrow(perm_check), sum(perm_check$same_weight_values),
              median(perm_check$frac_weight_unchanged, na.rm = TRUE)))
  if (!all(perm_check$same_weight_values)) {
    cat("  WARNING: some loci differ -- see permutation_check.tsv\n")
  }
}

cat("\n=== PolyFun prior coverage (variants not in PolyFun's UKB SNP set) ===\n")
cat("  These variants were kept in fine-mapping with the neutral weight 1.0, not dropped.\n")
if (length(pf_known_loci) == 0) {
  cat("  No PolyFun prior files found; skipped.\n")
} else {
  for (j in seq_len(nrow(coverage))) {
    cv <- coverage[j, ]
    cat(sprintf(paste0("  %-22s CS variants without PolyFun prior: %d / %d (%.1f%%; %.1f%% of CS PIP mass) | ",
                       "background %.1f%% (enrichment %.2fx) | lead CS variant uncovered at %d / %d loci\n"),
                cv$label, cv$n_cs_variants_no_polyfun, cv$n_cs_variants, cv$pct_cs_no_polyfun,
                cv$pct_cs_pip_mass_no_polyfun, cv$pct_analysed_no_polyfun, cv$enrichment_vs_background,
                cv$n_lead_cs_variant_no_polyfun, cv$n_loci_with_cs))
  }
  if (nrow(pip_shift) > 0) {
    cat("  PIP change under PolyFun vs uniform, for variants in the uniform CS:\n")
    for (j in seq_len(nrow(pip_shift))) {
      cat(sprintf("    %-28s n=%4d  median change %+.4f  mean change %+.4f\n",
                  ifelse(isTRUE(pip_shift$has_polyfun_prior[j]), "with PolyFun prior",
                         ifelse(isFALSE(pip_shift$has_polyfun_prior[j]), "without PolyFun prior", "status unknown")),
                  pip_shift$n[j], pip_shift$median_delta[j], pip_shift$mean_delta[j]))
    }
  }
}

cat("\n=== Agreement between Evo2 and PolyFun prior weights ===\n")
if (nrow(prior_cor) > 0) {
  cat(sprintf("  Loci with both priors: %d | median per-locus Spearman rho: %.3f | pooled rho: %.3f\n",
              sum(!is.na(prior_cor$spearman_rho)), median(prior_cor$spearman_rho, na.rm = TRUE), pooled_rho))
} else {
  cat("  No variants with both priors; skipped.\n")
}
sink()
cat(sprintf("Written: %s/aggregate_metrics.txt\n", OUT_DIR))

# ---------------------------------------------------------------------------
# 9) Plots
# ---------------------------------------------------------------------------

# Display labels for the settings, used on plots only -- the underlying
# "approach" ids are left untouched everywhere else (joins, grouping, files).
approach_display_levels <- APPROACHES$label
approach_fill_values    <- setNames(APPROACHES$colour, APPROACHES$label)
recode_approach_display <- function(x) factor(label_of(x), levels = approach_display_levels)

plot_data <- bind_rows(lapply(sums, function(s) s %>% select(locus_id, approach, total_cs_size, top_pip))) %>%
  filter(!is.na(total_cs_size)) %>%
  mutate(approach_label = recode_approach_display(approach))

# CS size violin, all settings. Brackets show the paired Wilcoxon tests for
# Evo2 against each other setting (full table in paired_tests.tsv). Drawn
# with base ggplot2 annotate() rather than ggsignif, to avoid a dependency.
cs_y_max <- if (nrow(plot_data) > 0) max(plot_data$total_cs_size, na.rm = TRUE) else 1
bracket_tests <- tests %>% filter(metric == "total_cs_size", a == "evo2_prior")

p1 <- ggplot(plot_data, aes(x = approach_label, y = total_cs_size, fill = approach_label)) +
  geom_violin(alpha = 0.6, trim = FALSE) +
  geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.8) +
  scale_fill_manual(values = approach_fill_values) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2 + 0.12 * nrow(bracket_tests)))) +
  labs(x = "Approach", y = "Total CS size (variants)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))

for (j in seq_len(nrow(bracket_tests))) {
  x1  <- match(label_of(bracket_tests$a[j]), approach_display_levels)
  x2  <- match(label_of(bracket_tests$b[j]), approach_display_levels)
  y   <- cs_y_max * (1.08 + 0.12 * (j - 1))
  tip <- cs_y_max * 0.03
  lab <- sprintf("p = %s", if (is.na(bracket_tests$p[j])) "NA"
                 else format.pval(bracket_tests$p[j], digits = 2, eps = 1e-4))
  p1 <- p1 +
    annotate("segment", x = x1, xend = x1, y = y - tip, yend = y) +
    annotate("segment", x = x2, xend = x2, y = y - tip, yend = y) +
    annotate("segment", x = x1, xend = x2, y = y, yend = y) +
    annotate("text", x = (x1 + x2) / 2, y = y + cs_y_max * 0.015, label = lab, vjust = 0, size = 3.5)
}
ggsave(paste0(OUT_DIR, "/plots/cs_size_violin.pdf"), p1,
       width = 1.6 * length(approach_display_levels) + 1, height = 5.5, dpi = 300, bg = "white")

# Paired per-locus change in CS size relative to uniform. Unlike the violin,
# this keeps the locus pairing that the Wilcoxon tests use.
chg <- pair_jaccard %>%
  filter(b == "uniform") %>%
  mutate(log2_ratio = log2((cs_size_a + 1) / (cs_size_b + 1)),
         approach_label = recode_approach_display(a))
if (nrow(chg) > 0) {
  chg_labels <- tests %>%
    filter(metric == "total_cs_size", b == "uniform") %>%
    transmute(approach_label = recode_approach_display(a),
              label = sprintf("p = %s", vapply(p, function(x) if (is.na(x)) "NA"
                                               else format.pval(x, digits = 2, eps = 1e-4), character(1))))
  y_lab <- max(abs(chg$log2_ratio), na.rm = TRUE) * 1.1
  p_chg <- ggplot(chg, aes(x = approach_label, y = log2_ratio, fill = approach_label)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.5) +
    geom_jitter(width = 0.12, height = 0, size = 1, alpha = 0.5) +
    geom_text(data = chg_labels, aes(x = approach_label, y = y_lab, label = label),
              inherit.aes = FALSE, size = 3.5) +
    scale_fill_manual(values = approach_fill_values) +
    labs(x = NULL, y = "log2[(CS size + 1) / (uniform CS size + 1)]") +
    theme_bw(base_size = 12) +
    theme(legend.position = "none")
  ggsave(paste0(OUT_DIR, "/plots/cs_size_change_vs_uniform.pdf"), p_chg,
         width = 1.8 * n_distinct(chg$a) + 1.5, height = 5, dpi = 300, bg = "white")
}

# Top-PIP scatter: each informed prior vs uniform, one panel each
scat <- bind_rows(lapply(setdiff(names(res), "uniform"), function(id) {
  inner_join(sums$uniform %>% select(locus_id, top_pip_uniform = top_pip),
             sums[[id]]   %>% select(locus_id, top_pip_prior = top_pip), by = "locus_id") %>%
    mutate(approach_label = recode_approach_display(id))
}))
if (nrow(scat) > 0) {
  p2 <- ggplot(scat, aes(x = top_pip_uniform, y = top_pip_prior)) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    facet_wrap(~ approach_label, nrow = 1) +
    labs(x = "Top PIP (Uniform Prior)", y = "Top PIP (informed prior)") +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    theme_bw(base_size = 12)
  ggsave(paste0(OUT_DIR, "/plots/pip_scatter.pdf"), p2,
         width = 4 * n_distinct(scat$approach_label) + 1, height = 4.5, dpi = 300, bg = "white")
}

# Jaccard histogram, one panel per pairwise comparison
if (nrow(pair_jaccard) > 0) {
  cmp_levels <- comparison_label(COMPARISONS$a, COMPARISONS$b)
  jd <- pair_jaccard %>%
    filter(!is.na(jaccard)) %>%
    mutate(cmp_label = factor(comparison_label(a, b), levels = cmp_levels))
  p3 <- ggplot(jd, aes(x = jaccard)) +
    geom_histogram(bins = 20, fill = "#4393C3", colour = "white") +
    facet_wrap(~ cmp_label, ncol = min(3, length(cmp_levels))) +
    labs(x = "Jaccard index", y = "Locus count") +
    theme_bw(base_size = 12)
  ggsave(paste0(OUT_DIR, "/plots/jaccard_histogram.pdf"), p3,
         width = 4 * min(3, length(cmp_levels)) + 1, height = 3.5 * ceiling(length(cmp_levels) / 3) + 0.5,
         dpi = 300, bg = "white")
}

# Venn diagrams: overlap between original S11 CS variants and two settings'
# CS variants, pooled across all loci. Uses pos_id (chr:pos:ref:alt)
# throughout since that's the ID space shared with S11 -- pooling is safe
# because loci are non-overlapping genomic windows, so a given pos_id cannot
# appear in more than one locus.
make_venn <- function(A, B, C, set_names, set_colours, out_file) {
  if (length(A) == 0 || length(B) == 0 || length(C) == 0) {
    warning(sprintf("Skipped %s: at least one of the three variant sets is empty.", basename(out_file)))
    return(invisible(NULL))
  }
  # ---- Precompute the 7 region counts + percentages ourselves --------------
  # ggvenn's built-in percentage labels round to a fixed number of DECIMAL
  # PLACES (its `digits` argument), which does not translate into a fixed
  # number of SIGNIFICANT figures across the whole range of possible
  # percentages (e.g. digits=0 gives 1 sig fig for "3%" but 2 for "34%").
  # So instead of leaning on that formatting, we compute the region counts
  # ourselves (exact integers, left unrounded) and independently derive
  # percentages of the pooled total, rounded to 2 significant figures with
  # signif(), then draw the diagram manually so we have full control over
  # both.
  region_counts <- c(
    A_only  = length(setdiff(A, union(B, C))),
    B_only  = length(setdiff(B, union(A, C))),
    C_only  = length(setdiff(C, union(A, B))),
    AB_only = length(setdiff(intersect(A, B), C)),
    AC_only = length(setdiff(intersect(A, C), B)),
    BC_only = length(setdiff(intersect(B, C), A)),
    ABC     = length(Reduce(intersect, list(A, B, C)))
  )
  venn_total <- sum(region_counts)  # = |A ∪ B ∪ C|, since the 7 regions partition it

  sig2_pct <- function(n) paste0(format(signif(100 * n / venn_total, 2), trim = TRUE), "%")

  venn_labels <- data.frame(
    region = names(region_counts),
    label  = paste0(unname(region_counts), "\n(", unname(sapply(region_counts, sig2_pct)), ")")
  )

  # ---- Manual 3-circle layout (independent of any plotting package's
  # internal geometry, so we know exactly what numbers land where) ----------
  circle_pts <- function(cx, cy, r, n = 200) {
    t <- seq(0, 2 * pi, length.out = n)
    data.frame(x = cx + r * cos(t), y = cy + r * sin(t))
  }
  centers <- setNames(list(c(x = -0.8, y = 0.5), c(x = 0.8, y = 0.5), c(x = 0.0, y = -0.8)),
                      set_names)
  circle_r <- 1.5

  circles_df <- purrr::imap_dfr(centers, function(ctr, nm) {
    cbind(circle_pts(ctr["x"], ctr["y"], circle_r), set = nm)
  })

  set_name_pos <- data.frame(
    set = names(centers),
    x   = c(centers[[1]]["x"], centers[[2]]["x"], centers[[3]]["x"]),
    y   = c(centers[[1]]["y"] + circle_r + 0.25,
            centers[[2]]["y"] + circle_r + 0.25,
            centers[[3]]["y"] - circle_r - 0.25)
  )

  label_pos <- data.frame(
    region = c("A_only", "B_only", "C_only", "AB_only", "AC_only", "BC_only", "ABC"),
    x = c(-1.5, 1.5, 0, 0, -0.9, 0.9, 0),
    y = c(1.0, 1.0, -1.9, 1.0, -0.55, -0.55, 0.0)
  ) %>%
    left_join(venn_labels, by = "region")

  p <- ggplot() +
    geom_polygon(data = circles_df, aes(x = x, y = y, fill = set, group = set),
                 alpha = 0.5, colour = "black", linewidth = 0.6) +
    geom_text(data = set_name_pos, aes(x = x, y = y, label = set),
              size = 4, fontface = "bold") +
    geom_text(data = label_pos, aes(x = x, y = y, label = label),
              size = 4, lineheight = 0.9) +
    scale_fill_manual(values = setNames(set_colours, set_names)) +
    coord_fixed(clip = "off") +
    theme_void() +
    theme(legend.position = "none",
          plot.margin = margin(20, 20, 20, 20))

  ggsave(out_file, p, width = 6, height = 6, dpi = 300, bg = "white")
}

cs_pos_ids <- function(id) res[[id]] %>% filter(CS_ID > 0) %>% pull(pos_id) %>% na.omit() %>% unique()
orig_all_variants <- unique(unlist(s11_t2d$orig_cs_variants))

make_venn(orig_all_variants, cs_pos_ids("uniform"), cs_pos_ids("evo2_prior"),
          c("Original (S11)", "Uniform Prior", "Evo2 Prior"),
          c("#66C2A5", APPROACHES$colour[APPROACHES$id == "uniform"],
            APPROACHES$colour[APPROACHES$id == "evo2_prior"]),
          paste0(OUT_DIR, "/plots/venn_overlap.pdf"))
if ("polyfun" %in% names(res)) {
  make_venn(orig_all_variants, cs_pos_ids("evo2_prior"), cs_pos_ids("polyfun"),
            c("Original (S11)", "Evo2 Prior", "PolyFun Prior"),
            c("#66C2A5", APPROACHES$colour[APPROACHES$id == "evo2_prior"],
              APPROACHES$colour[APPROACHES$id == "polyfun"]),
            paste0(OUT_DIR, "/plots/venn_overlap_evo2_polyfun.pdf"))
}
if ("permuted" %in% names(res) & "polyfun" %in% names(res)) {
  make_venn(orig_all_variants, cs_pos_ids("permuted"), cs_pos_ids("polyfun"),
            c("Original (S11)", "Permuted Evo2 Prior", "PolyFun Prior"),
            c("#66C2A5", APPROACHES$colour[APPROACHES$id == "evo2_prior"],
              APPROACHES$colour[APPROACHES$id == "polyfun"]),
            paste0(OUT_DIR, "/plots/venn_overlap_permuted_polyfun.pdf"))
}

# PolyFun coverage: % of each setting's CS variants without a PolyFun prior,
# against the background % among all analysed variants (dashed line)
if (length(pf_known_loci) > 0 && nrow(coverage) > 0) {
  cov_plot <- coverage %>% mutate(approach_label = recode_approach_display(approach))
  bg <- coverage$pct_analysed_no_polyfun[coverage$approach == "uniform"]
  p_cov <- ggplot(cov_plot, aes(x = approach_label, y = pct_cs_no_polyfun, fill = approach_label)) +
    geom_col(width = 0.6) +
    geom_hline(yintercept = bg, linetype = "dashed", colour = "grey30") +
    geom_text(aes(label = sprintf("%d / %d", n_cs_variants_no_polyfun, n_cs_variants)),
              vjust = -0.4, size = 3.5) +
    annotate("text", x = 0.5, y = bg, label = sprintf("all analysed variants: %.1f%%", bg),
             hjust = 0, vjust = -0.5, size = 3.2, colour = "grey30") +
    scale_fill_manual(values = approach_fill_values) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "% of CS variants without a PolyFun prior") +
    theme_bw(base_size = 12) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))
  ggsave(paste0(OUT_DIR, "/plots/polyfun_coverage.pdf"), p_cov,
         width = 1.6 * nrow(cov_plot) + 1.5, height = 5, dpi = 300, bg = "white")
}

# Per-locus Spearman correlation between Evo2 and PolyFun prior weights
if (sum(!is.na(prior_cor$spearman_rho)) > 0) {
  p_cor <- ggplot(prior_cor %>% filter(!is.na(spearman_rho)), aes(x = spearman_rho)) +
    geom_histogram(bins = 25, fill = "#8073AC", colour = "white") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    labs(x = "Spearman rho, Evo2 vs PolyFun prior weight (per locus)", y = "Locus count") +
    theme_bw(base_size = 12)
  ggsave(paste0(OUT_DIR, "/plots/prior_correlation_histogram.pdf"), p_cor,
         width = 5.5, height = 4, dpi = 300, bg = "white")
}

cat("\nAll outputs written to:", OUT_DIR, "\n")

# ---------------------------------------------------------------------------
# 10) Per-locus stacked plots: GWAS -log10(p) and PIP under each setting
# ---------------------------------------------------------------------------
# One "locuszoom-style" figure per locus, panels stacked on a shared
# genomic-position x-axis: GWAS -log10(p), then uniform-prior PIP, Evo2-prior
# PIP, and (when available) permuted-Evo2 PIP and PolyFun PIP.
#
# FILL (every panel): uniform-prior CS membership, shades of red.
# RING (border): Evo2-prior CS membership (shades of blue) on the GWAS,
#   uniform and Evo2 panels -- unchanged from the original 3-panel figure.
#   The permuted panel rings that setting's own CS (shades of brown), and the
#   PolyFun panel rings PolyFun's own CS (shades of purple).
# SHAPE (PolyFun panel only): triangles mark variants with no PolyFun prior
#   (kept at the neutral weight); circles everywhere else.
# Points in no CS render plain light grey. Palettes are re-built per locus
# since CS numbering is locus-local, not shared genome-wide.

red_palette <- function(n) colorRampPalette(c("#FFB3B3", "#800000"))(n)
ring_palettes <- list(
  evo2_prior = function(n) colorRampPalette(c("#A6D0FF", "#00204D"))(n),
  permuted   = function(n) colorRampPalette(c("#FEE391", "#8C2D04"))(n),
  polyfun    = function(n) colorRampPalette(c("#DADAEB", "#3F007D"))(n)
)

# Mechanical label rule per your spec: title case, underscores -> spaces.
# Note this will render acronyms as "Pval"/"Pip" rather than "PVAL"/"PIP" --
# let me know if you'd rather I hand-curate those instead.
axis_label <- function(x) str_to_title(gsub("_", " ", x))

locuszoom_dir <- paste0(OUT_DIR, "/plots/locuszoom")
dir.create(locuszoom_dir, showWarnings = FALSE, recursive = TRUE)

build_panel <- function(data, yvar, x_range, fill_values, ring_col, colour_values,
                        shape_col, is_bottom, x_title = NULL) {
  ggplot(data, aes(x = POS_num, y = .data[[yvar]])) +
    geom_point(aes(fill = fill_grp, colour = .data[[ring_col]], shape = .data[[shape_col]]),
               size = 2.8, stroke = 1.1) +
    scale_fill_manual(values = fill_values, guide = "none") +
    scale_colour_manual(values = colour_values, guide = "none") +
    scale_shape_manual(values = c(has_prior = 21, no_prior = 24), guide = "none") +
    scale_x_continuous(limits = x_range, labels = scales::comma) +
    labs(y = axis_label(yvar), x = x_title) +
    theme_bw(base_size = 18) +
    theme(
      axis.title.y     = element_text(size = 18, face = "bold"),
      axis.text.y      = element_text(size = 14),
      axis.title.x     = element_text(size = 18, face = "bold"),
      axis.text.x      = if (is_bottom) element_text(size = 14) else element_blank(),
      axis.ticks.x     = if (is_bottom) element_line() else element_blank(),
      panel.grid.minor = element_blank()
    )
}

cs_group <- function(x) ifelse(!is.na(x) & x > 0, as.character(x), "None")

loci_with_both <- intersect(sums$uniform$locus_id, sums$evo2_prior$locus_id)
cat(sprintf("Generating %d per-locus stacked plots ...\n", length(loci_with_both)))

n_locuszoom_written <- 0
for (lid in loci_with_both) {

  vm <- variant_map %>% filter(locus_id == lid)
  if (nrow(vm) == 0) {
    warning(sprintf("Skipping locuszoom plot for %s: no variant list data found.", lid))
    next
  }

  locus_df <- vm %>%
    mutate(POS_num  = suppressWarnings(as.numeric(POS)),
           PVAL_num = suppressWarnings(as.numeric(PVAL)))
  for (k in APPROACHES$key) {
    id <- APPROACHES$id[APPROACHES$key == k]
    r  <- res[[id]] %>% filter(locus_id == lid) %>% select(SNP_ID, PIP, CS_ID)
    names(r) <- c("SNP_ID", paste0(k, "_pip"), paste0(k, "_cs"))
    locus_df <- locus_df %>% left_join(r, by = "SNP_ID")
  }
  for (k in c("uniform", "evo2", "permuted", "polyfun")) {
    if (!paste0(k, "_pip") %in% names(locus_df)) {
      locus_df[[paste0(k, "_pip")]] <- NA_real_
      locus_df[[paste0(k, "_cs")]]  <- NA_integer_
    }
  }

  locus_df <- locus_df %>%
    left_join(prior_coverage %>% filter(locus_id == lid) %>% select(SNP_ID, has_polyfun_prior),
              by = "SNP_ID") %>%
    mutate(
      # A GWAS p-value of exactly 0 reflects numerical underflow (MVP is a
      # very large cohort), not a true p = 0 -- capped at -log10(p) = 320
      # rather than plotted as Inf.
      neg_log10_pval = ifelse(is.na(PVAL_num), NA_real_,
                              ifelse(PVAL_num <= 0, 320, -log10(PVAL_num))),
      fill_grp      = cs_group(uniform_cs),
      ring_evo2     = cs_group(evo2_cs),
      ring_permuted = cs_group(permuted_cs),
      ring_polyfun  = cs_group(polyfun_cs),
      shape_all     = "has_prior",
      shape_polyfun = ifelse(has_polyfun_prior %in% FALSE, "no_prior", "has_prior")
    )

  # Draw highlighted (in-CS) points last so they render on top of the grey background
  locus_df <- locus_df %>%
    mutate(is_highlighted = fill_grp != "None" | ring_evo2 != "None" |
             ring_permuted != "None" | ring_polyfun != "None") %>%
    arrange(is_highlighted)

  fill_levels <- sort(setdiff(unique(locus_df$fill_grp), "None"))
  pal_fill    <- if (length(fill_levels) > 0) setNames(red_palette(length(fill_levels)), fill_levels) else character(0)
  fill_values <- c(pal_fill, "None" = "grey80")

  panels <- list(
    list(y = "neg_log10_pval", ring = "ring_evo2", ring_id = "evo2_prior", shape = "shape_all"),
    list(y = "uniform_pip",    ring = "ring_evo2", ring_id = "evo2_prior", shape = "shape_all"),
    list(y = "evo2_pip",       ring = "ring_evo2", ring_id = "evo2_prior", shape = "shape_all")
  )
  if (any(!is.na(locus_df$permuted_pip))) {
    panels <- c(panels, list(list(y = "permuted_pip", ring = "ring_permuted",
                                  ring_id = "permuted", shape = "shape_all")))
  }
  if (any(!is.na(locus_df$polyfun_pip))) {
    panels <- c(panels, list(list(y = "polyfun_pip", ring = "ring_polyfun",
                                  ring_id = "polyfun", shape = "shape_polyfun")))
  }

  x_range <- range(locus_df$POS_num, na.rm = TRUE)
  chr_num <- unique(locus_df$CHR)[1]

  panel_plots <- lapply(seq_along(panels), function(j) {
    pn <- panels[[j]]
    ring_levels <- sort(setdiff(unique(locus_df[[pn$ring]]), "None"))
    pal_ring <- if (length(ring_levels) > 0) {
      setNames(ring_palettes[[pn$ring_id]](length(ring_levels)), ring_levels)
    } else character(0)
    # NOTE: "None" must NOT map to NA here. geom_point() treats colour as a
    # required aesthetic even with shape 21 (fill + border), so an NA colour
    # value causes ggplot to silently drop that row entirely via
    # remove_missing() -- not just render an invisible border. Using the same
    # grey as the fill keeps the row visible while showing no distinguishable
    # ring (fill and border are indistinguishable in that colour).
    colour_values <- c(pal_ring, "None" = "grey80")
    is_bottom <- j == length(panels)
    build_panel(locus_df, pn$y, x_range, fill_values, pn$ring, colour_values, pn$shape,
                is_bottom = is_bottom,
                x_title = if (is_bottom) paste0("Chromosome ", chr_num) else NULL)
  })

  combined <- wrap_plots(panel_plots, ncol = 1)

  ggsave(paste0(locuszoom_dir, "/", lid, "_locuszoom.pdf"), combined,
         width = 8, height = 10 / 3 * length(panels), dpi = 300, bg = "white")
  n_locuszoom_written <- n_locuszoom_written + 1
}

cat(sprintf("Written %d locuszoom-style plots to %s\n", n_locuszoom_written, locuszoom_dir))
