.libPaths(c("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/R", .libPaths()))
library(data.table)

project_folder <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/"
setwd(project_folder)
source(paste0(project_folder, "scripts/config_file.R"))
output.path <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/GWASColoc/new_server_240125/"
coloc.plots.path <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/GWASColoc/new_server_240125/plots/"

result.dt <- data.table()
credset.dt <- data.table()
genes.dt <- data.table()
for(trait in c("AD", "FTD", "LBD")){
  tmp <- data.table::fread(paste0(output.path, paste0("coloc_abf_T2D_", trait, "_credible_set.csv")))
  colnames(tmp) <- sub(paste0(".", trait), "", colnames(tmp))
  tmp$trait <- trait
  credset.dt <- rbind(credset.dt, tmp)
  tmp <- data.table::fread(paste0(output.path, paste0("coloc_abf_T2D_", trait, "_result.csv")))
  colnames(tmp) <- sub(paste0(".", trait), "", colnames(tmp))
  tmp$trait <- trait
  result.dt <- rbind(result.dt, tmp)
  tmp <- data.table::fread(paste0(output.path, "T2D_", trait, "_all_genes.csv"))
  tmp$trait <- trait
  genes.dt <- rbind(genes.dt, tmp)
}

duplicated.genes <- genes.dt[duplicated(genes.dt$id), id]
for(g in duplicated.genes){
  unique.traits <- genes.dt[id==g, unique(trait)]
  genes.dt <- genes.dt[!(id==g & trait %in% unique.traits[-1])]
  genes.dt[id==g, trait:=paste(unique.traits, collapse=", ")]
}
genes.dt[, seq_len:=NULL]
genes.dt <- genes.dt[name!="Y_RNA"]
genes.dt <- genes.dt[name!="snoU13"]
fwrite(genes.dt, "GWASColoc/new/dementia_genes_abf.csv")
fwrite(result.dt, "GWASColoc/new/dementia_results_abf.csv")
fwrite(credset.dt, "GWASColoc/new/dementia_credset_abf.csv")

# Plot coloc
library(gwasvcf)
library(geni.plots)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

source("scripts/fig_region_geni_plots.R")

coloc.res <- fread("GWASColoc/new_server_240125/dementia_results_abf.csv")
for(t in unique(coloc.res$trait)){
  t2d <- fread(paste0("GWASColoc/T2D_GWAS_", t, "_analysis.txt"))
  dementia <- fread(paste0("GWASColoc/", t, "_GWAS_", t, "_analysis.txt"))
  t.name <- ifelse(t=="AD", "Alzheimer's disease", ifelse(t=="FTD", "Frontotemporal dementia", "Lewy body dementia"))
  
  for(reg in coloc.res[trait==t, region]){
    cur.coloc <- unique(coloc.res[trait==t & region==reg])
    dementia_stats <- dementia[pos<=cur.coloc$POS+5e+5 & pos>=cur.coloc$POS-5e+5 & chr==cur.coloc$CHR, .(marker=snp, chr, pos, pvalue=pval)]
    t2d_stats <- t2d[pos<=cur.coloc$POS+5e+5 & pos>=cur.coloc$POS-5e+5 & chr==cur.coloc$CHR, .(marker=snp, chr, pos, pvalue=pval)]
    #t2d_stats <- t2d_stats[marker %in% dementia_stats$marker]
    top.snp <- cur.coloc$lead.SNP
    plot.dt <- merge(t2d_stats, dementia_stats, by=c("marker", "chr", "pos"), suffix=c("_1", "_2"))
    
    # Get LD matrix
    if(!file.exists(paste0("GWASColoc/LDvariants/", t, "_region", reg, "_LD.ld"))){
      print("Calculating LD with plink")
      ld.matrix <- NULL
      system(paste0("~/plink --bim /lustre/groups/itg/teams/data-informatics/projects/ukbb/genotypes/imputed/EGAD00010001474/GO2_var_ids_fake_sample_IDs/ukbb.imputed.v3.chr", cur.coloc$CHR, ".bim.orig --bed /lustre/groups/itg/teams/data-informatics/projects/ukbb/genotypes/imputed/EGAD00010001474/GO2_var_ids_fake_sample_IDs/ukbb.imputed.v3.chr", cur.coloc$CHR, ".bed --fam /lustre/groups/itg/teams/data-informatics/projects/ukbb/genotypes/imputed/EGAD00010001474/GO2_var_ids_fake_sample_IDs/ukbb.imputed.v3.chr", cur.coloc$CHR, ".fam --from ",  plot.dt[pos==min(plot.dt$pos), marker], " --to ", plot.dt[pos==max(plot.dt$pos), marker], " --threads 10 --r2 inter-chr --ld-snp ", cur.coloc$lead.SNP, "  --ld-window-r2 0 --out GWASColoc/LDvariants/", t, "_region", reg, "_LD"))
    }
    ld.matrix <- fread(paste0("GWASColoc/LDvariants/", t, "_region", reg, "_LD.ld"))
    mat <- matrix(ld.matrix$R2, nrow = 1)
    colnames(mat) <- ld.matrix$SNP_B
    
    print(paste0("Running plot function for T2D and ", t, " in region ", reg))
    png(file=paste0("GWASColoc/new_server_240125/plots/new_T2D_", t, "_", reg, ".png"), width=10, height=11, units="in", res=600)
    fig_region_stack(
      data = plot.dt,
      traits = c("Type 2 diabetes", t.name),
      top_marker = top.snp,
      corr_top = mat[, plot.dt$marker], #geni.plots::geni_test_stack_region$corr,
      build = 37,
      highlights = top.snp,
      title_center = TRUE,
      r2=TRUE
    )
    dev.off()
  }
}

# Add PWCoCo results to get more genes
overlap_ensembl <- function(chr, start, end){
  server <- "https://grch37.rest.ensembl.org"
  ext <- paste0("/overlap/region/human/", chr, ":", start, "-", end, "?feature=gene")
  r <- httr::GET(paste(server, ext, sep = ""), httr::content_type("application/json"))
  httr::stop_for_status(r)
  
  gene.dt <- data.table::as.data.table(jsonlite::fromJSON(jsonlite::toJSON(httr::content(r))))[, .(name=as.character(external_name), id=as.character(id), chr=seq_region_name, start, end)]
  
  return(gene.dt)
}

pwcoco <- fread("GWASColoc/new_server_240125/significant_pwcoco_results.csv")
pwcoco.regions <- unique(pwcoco[SNP1!="unconditioned" | SNP2!="unconditioned", .(trait, coloc.snp, chr, pos, start=pos-5e+5, end=pos+5e+5)])
pwcoco.genes.dt <- data.table()
for(t in unique(pwcoco.regions$trait)){
  tmp <- pwcoco.regions[trait==t, overlap_ensembl(chr, start, end), by=seq_len(nrow(pwcoco.regions[trait==t]))]
  tmp$trait <- t
  pwcoco.genes.dt <- rbind(pwcoco.genes.dt, tmp, fill=TRUE)
  pwcoco.genes.dt <- unique(pwcoco.genes.dt, by=c('name', 'id'))
}
pwcoco.genes.dt[, `:=`(chr=as.integer(chr), start=as.integer(start), end=as.integer(end))]
pwcoco.genes.dt$analysis <- "pwcoco"
pwcoco.genes.dt$seq_len <- NULL
fwrite(pwcoco.genes.dt, "GWASColoc/new/dementia_genes_pwcoco.csv")

genes.dt$analysis <- "coloc.abf"
all.genes <- unique(rbind(genes.dt, pwcoco.genes.dt))
fwrite(all.genes, "GWASColoc/new/dementia_genes_all.csv")

# Plot PWCoCo
coloc.res <- pwcoco.regions[c(4,5)]
my.pwcoco <- pwcoco[c(6,10)]
for(i in 1:nrow(my.pwcoco)){
  cur <- my.pwcoco[i]
  reg <- my.pwcoco[i, region]
  trait <- cur$trait
  t.name <- ifelse(trait=="AD", "Alzheimer's disease", ifelse(trait=="FTD", "Frontotemporal dementia", "Lewy body dementia"))

  # Plot unconditioned
  sumstats1 <- data.table::fread(paste0("GWASColoc/pwcoco", trait, "/", trait, "_reg_", cur$region, "_output.T2D_sumstats.tsv.included"))
  sumstats1 <- sumstats1[, .(snp=SNP, chr=cur$chr, pos=BP, eaf=Freq, beta=B, se=SE, pval=Pval)]
  
  sumstats2 <- data.table::fread(paste0("GWASColoc/pwcoco", trait, "/", trait, "_reg_", cur$region, "_output.", trait, "_sumstats.tsv.included"))
  sumstats2 <- sumstats2[, .(snp=SNP, chr=cur$chr, pos=BP, eaf=Freq, beta=B, se=SE, pval=Pval)]
  
  # lead.snp <- gsub("\\*", "", ifelse(cur$SNP1=="unconditioned" & cur$SNP2=="unconditioned", plot.data1[P==min(plot.data1$P), SNP], ifelse(cur$SNP1!="unconditioned", plot.data2[P==min(plot.data2$P), SNP], plot.data1[P==min(plot.data1$P), SNP])))
  cur.data1 <- unique(sumstats1[chr==cur$chr & data.table::between(pos, coloc.res[i, start], coloc.res[i, end])], by="snp")
  cur.data2 <- unique(sumstats2[chr==cur$chr & data.table::between(pos, coloc.res[i, start], coloc.res[i, end])], by="snp")
  lead.snp <- cur.data1[pval==min(cur.data1$pval), snp][1]
  
  top.snp <- cur.data1[pval==min(cur.data1$pval), snp][1]
  top.snp=ifelse(i==1, "rs2230288", "rs9904865")
  plot.dt <- merge(cur.data1[, .(marker=snp, chr, pos, pvalue=pval)], cur.data2[, .(marker=snp, chr, pos, pvalue=pval)], by=c("marker", "chr", "pos"), suffix=c("_1", "_2"))

  # Get LD matrix
  if(!file.exists(paste0("GWASColoc/LDvariants/", trait, "_region", reg, "_LD.ld"))){
    print("Calculating LD with plink")
    ld.matrix <- NULL
    system(paste0("~/plink --bim /lustre/groups/itg/teams/data-informatics/projects/ukbb/genotypes/imputed/EGAD00010001474/GO2_var_ids_fake_sample_IDs/ukbb.imputed.v3.chr", cur.coloc$CHR, ".bim.orig --bed /lustre/groups/itg/teams/data-informatics/projects/ukbb/genotypes/imputed/EGAD00010001474/GO2_var_ids_fake_sample_IDs/ukbb.imputed.v3.chr", cur.coloc$CHR, ".bed --fam /lustre/groups/itg/teams/data-informatics/projects/ukbb/genotypes/imputed/EGAD00010001474/GO2_var_ids_fake_sample_IDs/ukbb.imputed.v3.chr", cur.coloc$CHR, ".fam --from ",  plot.dt[pos==min(plot.dt$pos), marker], " --to ", plot.dt[pos==max(plot.dt$pos), marker], " --threads 10 --r2 inter-chr --ld-snp ", cur.coloc$lead.SNP, "  --ld-window-r2 0 --out GWASColoc/LDvariants/", t, "_region", reg, "_LD"))
  }
  ld.matrix <- fread(paste0("GWASColoc/LDvariants/", trait, "_region", reg, "_LD.ld"))
  mat <- matrix(ld.matrix$R2, nrow = 1)
  colnames(mat) <- ld.matrix$SNP_B
  
  print(paste0("Running plot function for T2D and ", trait, " in region ", reg))
  png(file=paste0("GWASColoc/new_server_240125/plots/new_T2D_", trait, "_", reg, ".png"), width=10, height=11, units="in", res=600)
  fig_region_stack(
    data = plot.dt,
    traits = c("Type 2 diabetes", t.name),
    top_marker = top.snp,
    corr_top = mat[, plot.dt$marker], #geni.plots::geni_test_stack_region$corr,
    build = 37,
    highlights = top.snp,
    title_center = TRUE,
    r2=TRUE
  )
  dev.off()
  
  plot.pwcoco(sumstats1, sumstats2, trait, res.pwcoco=cur, reg=regions[cur$region], sel.snp=lead.snp, genes.data, plot.path, ld.path, out.file=paste0(plot.path, paste("T2D", trait, cur$region, sep="_"), ".png"))
  
  # Plot adjusted summary stats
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
      # sumstats1 <- data.table::fread(paste0("GWASColoc/new/pwcoco", trait, "/", trait, "_reg_", cur$region, "_output.T2D_sumstats.tsv.", sub("\\*", "", cur$SNP1), ".cojo"))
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
  plot.pwcoco(sumstats1, sumstats2, trait, res.pwcoco=cur, reg=regions[cur$region], sel.snp=lead.snp, genes.data, plot.path, ld.path, out.file=paste0(plot.path, paste("adjusted_T2D", trait, cur$region, sep="_"), ".png"))
}
output.pwcoco <- rbind(output.pwcoco, sig.pwcoco)
