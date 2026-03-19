.libPaths(c("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/R", .libPaths()))

project_folder <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/"
setwd(project_folder)
pwcoco.path <- "/lustre/groups/itg/teams/zeggini/projects/T2D-diamante/T2DGGI_MR/multi_omics_github/scripts/pwcoco/build/pwcoco"
ref.bfile.path <- "/lustre/groups/itg/shared/referenceData/1kG/EAS-SAS-AMR-EUR-AFR_1kg_v3/"
genes.data <- "/lustre/groups/itg/teams/zeggini/projects/SCZ_T2D/data/UCSC_GRCh37_Genes_UniqueList.txt"
output_dir <- "GWASColoc/new/pwcoco"
ld.path <- "GWASColoc/LDvariants/"

for(trait in c("AD", "LBD", "FTD")){
  regions <- data.table::fread(paste0("GWASColoc/new/T2D_", trait, "_GWAS_regions.csv"))
  
  ##################
  # GWAS 1
  ##################
  sumstats1 <- data.table::fread(paste0("GWASColoc/new/T2D_GWAS_", trait, "_analysis.txt"))
  sumstats1_pwcoco <- sumstats1[,c("chr", "pos", "snp", "ea", "nea", "eaf", "beta", "se", "pval", "n", "ncases")]
  system(paste0('mkdir -p ', paste0(output_dir, trait)))
  
  ##################
  # GWAS 2
  ##################
  sumstats2 <- data.table::fread(paste0("GWASColoc/new/", trait, "_GWAS_", trait, "_analysis.txt"))
  if(unique(is.na(sumstats2$eaf))) {
    sumstats2_pwcoco <- sumstats2[,c("chr", "pos", "snp", "ea", "nea", "beta", "se", "pval", "n", "ncases")]
    sumstats2_pwcoco <- merge(sumstats2_pwcoco, sumstats1_pwcoco[, .(snp, eaf)], by="snp")
  }
  else sumstats2_pwcoco <- sumstats2[,c("chr", "pos", "snp", "ea", "nea", "eaf", "beta", "se", "pval", "n", "ncases")]
  
  for(i in 1:nrow(regions)){
    reg <- regions[i]
    sumstats1_name <- paste0(output_dir, trait, "/T2D_sumstats.tsv")
    sumstats2_name <-paste0(output_dir, trait, "/", trait, "_sumstats.tsv")
    
    data.table::fwrite(sumstats1_pwcoco[chr==reg$CHR & data.table::between(pos, reg$start, reg$end), c("snp", "ea", "nea", "eaf", "beta", "se", "pval", "n", "ncases")], file = sumstats1_name, sep = "\t")
    data.table::fwrite(sumstats2_pwcoco[chr==reg$CHR & data.table::between(pos, reg$start, reg$end), c("snp", "ea", "nea", "eaf",  "beta", "se", "pval", "n", "ncases")], file = sumstats2_name, sep = "\t")
    
    system(paste0(pwcoco.path, ' --bfile ', ref.bfile.path, "EUR", ' --sum_stats1 ',  sumstats1_name,  ' --sum_stats2 ', sumstats2_name, ' --top_snp 5 --maf 0.01 --p_cutoff1 5e-8 --p_cutoff2 5e-8 --out_cond --out ', output_dir, trait, '/', trait, '_reg_', i, '_output'))                        
    print('pwcoco completed')
  }
}

output.pwcoco <- data.table::data.table()
for(trait in c("AD", "LBD", "FTD")){
  regions <- data.table::fread(paste0("GWASColoc/new/T2D_", trait, "_GWAS_regions.csv"))
  
  pwcoco.dt <- data.table::data.table()
  for(i in 1:nrow(regions)){
    if(file.exists(paste0(output_dir, trait, "/", trait, '_reg_', i, '_output.coloc'))){
      tmp <- data.table::fread(paste0(output_dir, trait, "/", trait, '_reg_', i, '_output.coloc'))
      tmp$region <- i
      pwcoco.dt <- rbind(pwcoco.dt, tmp)
    }
  }
  
  # Compare with coloc results
  coloc.dt <- data.table::fread(paste0("GWASColoc/new/coloc_abf_T2D_", trait, "_result.csv"))
  
  sig.pwcoco <- pwcoco.dt[H4>0.8]
  sig.pwcoco$trait <- trait
  pwcoco.dt[region %in% sig.pwcoco$region]

  for(i in 1:nrow(sig.pwcoco)){
    cur <- sig.pwcoco[i]
    if(cur$SNP1=="unconditioned" & cur$SNP2=="unconditioned") next

    sumstats1 <- data.table::fread(paste0("GWASColoc/new/pwcoco", trait, "/", trait, "_reg_", cur$region, "_output.T2D_sumstats.tsv.included"))
    sumstats1 <- sumstats1[, .(snp=SNP, chr=regions[cur$region, CHR], pos=BP, eaf=Freq, beta=B, se=SE, pval=Pval)]
    
    sumstats2 <- data.table::fread(paste0("GWASColoc/new/pwcoco", trait, "/", trait, "_reg_", cur$region, "_output.", trait, "_sumstats.tsv.included"))
    sumstats2 <- sumstats2[, .(snp=SNP, chr=regions[cur$region, CHR], pos=BP, eaf=Freq, beta=B, se=SE, pval=Pval)]
    
    cur.data1 <- unique(sumstats1[chr==regions[cur$region, CHR] & data.table::between(pos, regions[cur$region, start], regions[cur$region, end])], by="snp")
    lead.snp <- cur.data1[pval==min(cur.data1$pval), snp][1]
  
    if(cur$SNP1!="unconditioned") {
      lead.snp <- cur$SNP1
      if(grepl("\\*", cur$SNP1)){
        cur.file <- list.files(path=paste0("GWASColoc/new/pwcoco", trait, "/"), pattern=paste0(trait, "_reg_", cur$region, "_output.T2D_sumstats.tsv.*.cojo"))
        sumstats1 <- data.table::fread(paste0("GWASColoc/new/pwcoco", trait, "/", cur.file))
        lead.snp <- sumstats1[pC==min(sumstats1$pC), SNP]
        sumstats1 <- sumstats1[, .(snp=SNP, chr=Chr, pos=bp, ea=refA, eaf=freq, beta=bC, se=bC_se, pval=pC)]
      }
      else{
        sumstats1 <- data.table::fread(paste0("GWASColoc/new/pwcoco", trait, "/", trait, "_reg_", cur$region, "_output.T2D_sumstats.tsv.", cur$SNP1, ".cojo"))
        sumstats1 <- sumstats1[, .(snp=SNP, chr=Chr, pos=bp, ea=refA, eaf=freq, beta=bC, se=bC_se, pval=pC)]
      }
    }
    
    if(cur$SNP2!="unconditioned") {
      lead.snp <- cur$SNP2
      if(grepl("\\*", cur$SNP2)){
        cur.file <- list.files(path=paste0("GWASColoc/new/pwcoco", trait, "/"), pattern=paste0(trait, "_reg_", cur$region, "_output.", trait, "_sumstats.tsv.*.cojo"))
        # lead.snp <- gsub(".*\\.", "", gsub("\\.cojo", "", cur.file))
        sumstats2 <- data.table::fread(paste0("GWASColoc/new/pwcoco", trait, "/", cur.file))
        lead.snp <- sumstats2[pC==min(sumstats2$pC), SNP]
        sumstats2 <- sumstats2[, .(snp=SNP, chr=Chr, pos=bp, ea=refA, eaf=freq, beta=bC, se=bC_se, pval=pC)]
      }
      else{
        sumstats2 <- data.table::fread(paste0("GWASColoc/new/pwcoco", trait, "/", trait, "_reg_", cur$region, "_output.", trait, "_sumstats.tsv.", sub("\\*", "", cur$SNP2), ".cojo"))
        sumstats2 <- sumstats2[, .(snp=SNP, chr=Chr, pos=bp, ea=refA, eaf=freq, beta=bC, se=bC_se, pval=pC)]
      }
    }
    
    if(cur$SNP1!="unconditioned" & cur$SNP2!="unconditioned"){
      lead.snp <- ifelse(grepl("\\*", cur$SNP1), cur$SNP2, cur$SNP1)
    }
    sig.pwcoco[i, `:=` (coloc.snp=lead.snp, chr=sumstats2[snp==lead.snp, chr], pos=sumstats2[snp==lead.snp, pos])]
  }
  output.pwcoco <- rbind(output.pwcoco, sig.pwcoco)
}

data.table::fwrite(output.pwcoco, "GWASColoc/new/significant_pwcoco_results.csv")


