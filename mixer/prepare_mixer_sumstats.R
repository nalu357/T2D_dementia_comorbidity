#!/usr/bin/env Rscript

# Reformat a GWAS summary statistics file into MiXeR-compatible format.
#
# Output (tab-separated, gzipped): SNP  CHR  BP  A1  A2  N  Z
#   - A1 = effect allele
#   - Z  = signed test statistic (Z>0 => A1 increases trait/risk)
#   - N  = sample size; for case/control use EFFECTIVE N = 4/(1/ncase + 1/ncontrol)
#   - MHC region (chr6:26-34 Mb) is removed.
#
# MiXeR needs EITHER an SNP/rs# column OR CHR+BP (ideally both); it matches on rs#
# first, then falls back to CHR:BP:A1:A2. Do NOT pre-filter to HapMap3 SNPs.
#
# Requires: data.table, optparse
#   (in your env:  install.packages(c("data.table","optparse"))  if missing)
#
# Examples
# --------
# POI (beta + SE available, per-SNP N column present):
#   Rscript prepare_mixer_sumstats.R \
#     --input poi_finngen_metal_gwas_funcannoQC.txt --out POI \
#     --snp-col SNP --chr-col CHR --bp-col BP --a1-col A1 --a2-col A2 \
#     --beta-col BETA --se-col SE --n-col N
#
# Asthma (GBMI-style; '#CHR' header handled automatically, per-SNP N_case/N_ctrl):
  # Rscript prepare_mixer_sumstats.R \
  #   --input /rfs/project/rfs-mpB3sSsgAn4/Studies/People/Ana/autoimmune_traits/data/asthma_hg19_lifted.tsv.gz --out ASTHMA \
  #   --snp-col rsid --chr-col CHR --bp-col POS --a1-col ALT --a2-col REF \
  #   --beta-col inv_var_meta_beta --se-col inv_var_meta_sebeta \
  #   --ncase-col N_case --ncontrol-col N_ctrl

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

option_list <- list(
  make_option("--input", type = "character", help = "Input sumstats (plain or .gz)"),
  make_option("--out",   type = "character", help = "Output prefix; writes <out>.sumstats.gz"),
  make_option("--sep",   type = "character", default = NULL,
              help = "Input delimiter. Default: auto-detect."),
  
  # marker / allele columns in the INPUT file
  make_option("--snp-col", type = "character", default = NULL, dest = "snp_col"),
  make_option("--chr-col", type = "character", default = NULL, dest = "chr_col"),
  make_option("--bp-col",  type = "character", default = NULL, dest = "bp_col"),
  make_option("--a1-col",  type = "character", default = NULL, dest = "a1_col",
              help = "EFFECT allele column (required)"),
  make_option("--a2-col",  type = "character", default = NULL, dest = "a2_col",
              help = "OTHER allele column (required)"),
  
  # how to obtain Z (pick one route)
  make_option("--z-col",   type = "character", default = NULL, dest = "z_col"),
  make_option("--beta-col",type = "character", default = NULL, dest = "beta_col"),
  make_option("--se-col",  type = "character", default = NULL, dest = "se_col"),
  make_option("--or-col",  type = "character", default = NULL, dest = "or_col"),
  make_option("--p-col",   type = "character", default = NULL, dest = "p_col"),
  
  # how to obtain N (pick one route)
  make_option("--n-col",        type = "character", default = NULL, dest = "n_col"),
  make_option("--ncase-col",    type = "character", default = NULL, dest = "ncase_col"),
  make_option("--ncontrol-col", type = "character", default = NULL, dest = "ncontrol_col"),
  make_option("--n-eff",        type = "double",    default = NULL, dest = "n_eff"),
  make_option("--ncase",        type = "double",    default = NULL),
  make_option("--ncontrol",     type = "double",    default = NULL),
  
  # MHC handling
  make_option("--mhc-start", type = "double", default = 26e6, dest = "mhc_start"),
  make_option("--mhc-end",   type = "double", default = 34e6, dest = "mhc_end"),
  make_option("--keep-mhc",  action = "store_true", default = FALSE, dest = "keep_mhc")
)

opt <- parse_args(OptionParser(option_list = option_list))

fail <- function(msg) { message("ERROR: ", msg); quit(status = 1) }
if (is.null(opt$input)) fail("--input is required.")
if (is.null(opt$out))   fail("--out is required.")
if (is.null(opt$a1_col)) fail("--a1-col is required.")
if (is.null(opt$a2_col)) fail("--a2-col is required.")

# ---- read (everything as character, mirror-safe coercion below) ----
fread_args <- list(file = opt$input, colClasses = "character",
                   data.table = TRUE, showProgress = FALSE)
if (!is.null(opt$sep)) fread_args$sep <- opt$sep
df <- do.call(fread, fread_args)
setnames(df, sub("^#", "", names(df)))   # strip leading '#' (e.g. '#CHR' -> 'CHR')
message(sprintf("Read %s rows, columns: %s",
                format(nrow(df), big.mark = ","), paste(names(df), collapse = ", ")))

getcol <- function(name) {
  if (is.null(name)) return(NULL)
  if (!name %in% names(df))
    fail(sprintf("column '%s' not found. Available: %s", name, paste(names(df), collapse = ", ")))
  df[[name]]
}

out <- data.table()

# ---- marker / alleles ----
if (!is.null(opt$snp_col)) out[, SNP := as.character(getcol(opt$snp_col))]

chrv <- getcol(opt$chr_col)
bpv  <- getcol(opt$bp_col)
if (!is.null(chrv)) {
  chr_clean <- gsub("chr", "", chrv, ignore.case = TRUE)
  chr_clean <- gsub("^X$", "23", chr_clean, ignore.case = TRUE)
  out[, CHR := chr_clean]
}
if (!is.null(bpv)) out[, BP := suppressWarnings(as.numeric(bpv))]

if (!("SNP" %in% names(out)) && !(all(c("CHR", "BP") %in% names(out))))
  fail("need either --snp-col, or both --chr-col and --bp-col.")

out[, A1 := toupper(as.character(getcol(opt$a1_col)))]
out[, A2 := toupper(as.character(getcol(opt$a2_col)))]

# ---- Z ----
if (!is.null(opt$z_col)) {
  out[, Z := suppressWarnings(as.numeric(getcol(opt$z_col)))]
} else if (!is.null(opt$beta_col) && !is.null(opt$se_col)) {
  beta <- suppressWarnings(as.numeric(getcol(opt$beta_col)))
  se   <- suppressWarnings(as.numeric(getcol(opt$se_col)))
  out[, Z := beta / se]
} else if (!is.null(opt$p_col) && (!is.null(opt$beta_col) || !is.null(opt$or_col))) {
  pval <- suppressWarnings(as.numeric(getcol(opt$p_col)))
  if (!is.null(opt$beta_col)) {
    sgn <- sign(suppressWarnings(as.numeric(getcol(opt$beta_col))))
  } else {
    sgn <- sign(suppressWarnings(as.numeric(getcol(opt$or_col))) - 1)
  }
  out[, Z := -qnorm(pval * 0.5) * sgn]
} else {
  fail("specify Z via --z-col, or --beta-col + --se-col, or --p-col + (--beta-col|--or-col).")
}

# ---- N ----
if (!is.null(opt$n_col)) {
  out[, N := suppressWarnings(as.numeric(getcol(opt$n_col)))]
} else if (!is.null(opt$ncase_col) && !is.null(opt$ncontrol_col)) {
  ncase    <- suppressWarnings(as.numeric(getcol(opt$ncase_col)))
  ncontrol <- suppressWarnings(as.numeric(getcol(opt$ncontrol_col)))
  out[, N := 4 / (1 / ncase + 1 / ncontrol)]   # per-SNP effective N
  message(sprintf("Per-SNP effective N: median = %.1f", median(out$N, na.rm = TRUE)))
} else if (!is.null(opt$n_eff)) {
  out[, N := opt$n_eff]
} else if (!is.null(opt$ncase) && !is.null(opt$ncontrol)) {
  neff <- 4 / (1 / opt$ncase + 1 / opt$ncontrol)
  out[, N := neff]
  message(sprintf("Effective N = %.1f", neff))
} else {
  fail("specify N via --n-col, --ncase-col + --ncontrol-col, --n-eff, or --ncase + --ncontrol.")
}

# ---- MHC removal ----
if (!opt$keep_mhc) {
  if (all(c("CHR", "BP") %in% names(out))) {
    chr_num <- suppressWarnings(as.integer(out$CHR))
    mhc <- !is.na(chr_num) & chr_num == 6 & out$BP > opt$mhc_start & out$BP < opt$mhc_end
    message(sprintf("Removing %s MHC variants (chr6:%.0f-%.0f).",
                    format(sum(mhc, na.rm = TRUE), big.mark = ","),
                    opt$mhc_start, opt$mhc_end))
    out <- out[!mhc]
  } else {
    message("WARNING: no CHR/BP, cannot remove MHC here. ",
            "MiXeR will exclude it via --exclude-ranges in the job.")
  }
}

# ---- finalise ----
out <- out[!is.na(A1) & !is.na(A2) & !is.na(Z) & !is.na(N)]
col_order <- c("SNP", "CHR", "BP", "A1", "A2", "N", "Z")
setcolorder(out, intersect(col_order, names(out)))
out <- out[N>=median(out$N)] # QC recommended by MiXeR

outfile <- paste0(opt$out, ".sumstats.gz")
fwrite(out, outfile, sep = "\t", quote = FALSE, na = "nan", compress = "gzip")
message(sprintf("Wrote %s variants to %s", format(nrow(out), big.mark = ","), outfile))