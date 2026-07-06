.libPaths(c("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/R", "/home/itg/ana.arruda/container.home/R/x86_64-pc-linux-gnu-library/4.1", .libPaths()))
setwd("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/")

suppressPackageStartupMessages(library(hyprcoloc))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(readr))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(purrr))
suppressPackageStartupMessages(library(tidyr))

run_hyprcoloc_prior_sensitivity_from_significant <- function(
    base_dir,
    prior1 = 1e-4,
    priorc_values = c(0.01, 0.02, 0.05, 0.1),
    pp_threshold = 0.8
) {
  suppressPackageStartupMessages(library(hyprcoloc))
  suppressPackageStartupMessages(library(dplyr))
  suppressPackageStartupMessages(library(readr))
  suppressPackageStartupMessages(library(stringr))
  suppressPackageStartupMessages(library(tidyr))
  suppressPackageStartupMessages(library(purrr))
  
  sig_files <- list.files(
    base_dir,
    pattern = "^HyPrColoc_results_PP4gt0\\.8_.*\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )
  
  message("Found ", length(sig_files), " significant HyPrColoc result files.")
  
  all_sensitivity <- list()
  
  for (sig_file in sig_files) {
    results_dir <- dirname(sig_file)
    tissue_dir  <- dirname(results_dir)
    tissue      <- basename(tissue_dir)
    dataset     <- basename(dirname(tissue_dir))
    region      <- basename(dirname(dirname(tissue_dir)))
    disease     <- basename(dirname(dirname(dirname(tissue_dir))))
    
    sig_hits <- read_csv(sig_file, show_col_types = FALSE) %>%
      distinct(gene)
    
    message("Processing: ", disease, " / ", region, " / ", dataset, " / ", tissue,
            " | genes: ", nrow(sig_hits))
    
    for (gene_id in sig_hits$gene) {
      mol_file <- file.path(tissue_dir, paste0(gene_id, "_molQTL.csv"))
      nd_file  <- file.path(tissue_dir, paste0(gene_id, "_ND.csv"))
      t2d_file <- file.path(tissue_dir, paste0(gene_id, "_T2D.csv"))
      
      if (!file.exists(mol_file) | !file.exists(nd_file) | !file.exists(t2d_file)) {
        message("Missing input files for gene: ", gene_id)
        next
      }
      
      molqtl <- read_csv(mol_file, show_col_types = FALSE)
      nd     <- read_csv(nd_file, show_col_types = FALSE)
      t2d    <- read_csv(t2d_file, show_col_types = FALSE)
      
      common_snps <- Reduce(intersect, list(molqtl$rsid, nd$rsid, t2d$rsid))
      if (length(common_snps) < 2) next
      
      molqtl <- molqtl %>% filter(rsid %in% common_snps) %>% arrange(rsid)
      nd     <- nd %>% filter(rsid %in% common_snps) %>% arrange(rsid)
      t2d    <- t2d %>% filter(rsid %in% common_snps) %>% arrange(rsid)
      
      betas_mat <- cbind(molqtl$effect, nd$effect, t2d$effect)
      ses_mat   <- cbind(molqtl$se, nd$se, t2d$se)
      
      rownames(betas_mat) <- molqtl$rsid
      rownames(ses_mat)   <- molqtl$rsid
      colnames(betas_mat) <- c("molQTL", "ND", "T2D")
      colnames(ses_mat)   <- c("molQTL", "ND", "T2D")
      
      binary.traits <- c(0, 1, 1)
      
      for (priorc in priorc_values) {
        res <- tryCatch({
          hyprcoloc::hyprcoloc(
            betas_mat,
            ses_mat,
            trait.names = colnames(betas_mat),
            snp.id = rownames(betas_mat),
            bb.alg = FALSE,
            binary.outcomes = binary.traits,
            prior.1 = prior1,
            prior.c = priorc
          )
        }, error = function(e) {
          message("HyPrColoc error for ", gene_id, " prior.c=", priorc, ": ", e$message)
          NULL
        })
        
        if (!is.null(res)) {
          res_df <- res$results %>%
            mutate(
              gene = gene_id,
              disease = disease,
              region = region,
              dataset = dataset,
              tissue = tissue,
              prior1 = prior1,
              priorc = priorc,
              pass_PP4_0.8 = posterior_prob > pp_threshold
            )
          
          all_sensitivity[[length(all_sensitivity) + 1]] <- res_df
        }
      }
    }
  }
  
  sensitivity_long <- bind_rows(all_sensitivity)
  
  long_out <- file.path("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/HyPrColoc_prior_sensitivity_all_significant_long.csv")
  write_csv(sensitivity_long, long_out)
  
  sensitivity_summary <- sensitivity_long %>%
    group_by(disease, region, dataset, tissue, gene) %>%
    summarise(
      n_priors_tested = n_distinct(priorc),
      n_priors_pass = sum(pass_PP4_0.8, na.rm = TRUE),
      min_posterior_prob = min(posterior_prob, na.rm = TRUE),
      max_posterior_prob = max(posterior_prob, na.rm = TRUE),
      posterior_prob_range = max_posterior_prob - min_posterior_prob,
      min_regional_prob = min(regional_prob, na.rm = TRUE),
      max_regional_prob = max(regional_prob, na.rm = TRUE),
      n_unique_candidate_snps = n_distinct(candidate_snp),
      candidate_snps = paste(unique(candidate_snp), collapse = ";"),
      lead_snp_stable = n_unique_candidate_snps == 1,
      robustness_class = case_when(
        n_priors_pass == n_priors_tested & lead_snp_stable ~ "Robust",
        n_priors_pass == n_priors_tested & !lead_snp_stable ~ "PP robust, SNP changes",
        n_priors_pass > 0 ~ "Prior-sensitive",
        TRUE ~ "Not robust"
      ),
      .groups = "drop"
    )
  
  summary_out <- file.path("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/HyPrColoc_prior_sensitivity_all_significant_summary.csv")
  write_csv(sensitivity_summary, summary_out)
  
  message("Saved long results: ", long_out)
  message("Saved summary results: ", summary_out)
  
  return(list(
    long = sensitivity_long,
    summary = sensitivity_summary
  ))
}

base_dir <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/molecular_QTLs/colocalization_analysis_hyprcoloc/preprocessing"

sensitivity_results <- run_hyprcoloc_prior_sensitivity_from_significant(
  base_dir = base_dir,
  prior1 = 1e-4,
  priorc_values = c(0.01, 0.02, 0.05, 0.1),
  pp_threshold = 0.8
)
cd A