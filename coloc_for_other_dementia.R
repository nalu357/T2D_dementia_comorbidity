.libPaths(c("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/R", .libPaths()))

library(data.table)
library(geni.plots)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

project_folder <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/"
setwd(project_folder)
source(paste0(project_folder, "scripts/config_file.R"))
output.path <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/GWASColoc/"

region.dt <- data.table(dementia=c("AD", "AD", "AD", "AD", "FTD", "FTD", "FTD", "FTD", "LBD", "LBD", "LBD", "LBD"),
                        og_trait=c("LBD", "LBD", "FTD", "AD", "LBD", "AD", "LBD", "FTD", "AD", "FTD", "LBD", "LBD"),
                        snp=c("rs2230288", "rs4787489", "rs9904865", "rs12419690", "rs2230288", "rs12419690", "rs4787489", "rs9904865", "rs12419690", "rs9904865","rs2230288", "rs4787489"),
                        build=c(38,38,38,38,37,37,37,37,38,38,38,38),
                        CHR=c(1,16,17,11,1,11,16,17,11,17,1,16),
                        POS=c(155236376,29984559,46830897,45858584,155206167,45858584,29995880,44908263,45837033,46830897,155236376,29984559))
region.dt[, `:=`(start=POS-5e+5, end=POS+5e+5)]

res.dt <- data.table()
for (trait in c("AD", "FTD", "LBD")){
  t2d <- data.table::fread(paste0(output.path, "T2D_GWAS_", trait, "_analysis.txt"))
  dementia <- data.table::fread(paste0(output.path, trait, "_GWAS_", trait, "_analysis.txt"))
  data <- merge(t2d, dementia, 
                by=c("snp", "chr", "pos", "ea", "nea"), allow.cartesian = T, suffixes=paste0(".", traits))
  region=region.dt[dementia==trait]
  
  N_trait1=t1.samplesize
  Ncases_trait1=t1.ncases
  
  if(trait=="LBD"){
    N_trait2=2591+4027
    Ncases_trait2=2591
  }
  if(trait=="AD"){
    N_trait2=t2.samplesize
    Ncases_trait2=t2.ncases
  }
  if(trait=="FTD"){
    N_trait2=3756+11233
    Ncases_trait2=3756
  }
  
  for(i in 1:nrow(region)){
    data_tmp <- data[chr==region[i, CHR] & data.table::between(pos, region[i,start], region[i,end])]
    D1=list(beta=data_tmp[, get(paste0("beta.T2D"))], varbeta=(data_tmp[, get(paste0("se.T2D"))])^2, type="cc", s=Ncases_trait1/N_trait1, N=N_trait1, snp=data_tmp$snp, position=data_tmp$pos)
    D2=list(beta=data_tmp[, get(paste0("beta.AD"))], varbeta=(data_tmp[, get(paste0("se.AD"))])^2, type="cc", s=Ncases_trait2/N_trait2, N=N_trait2, snp=data_tmp$snp, position=data_tmp$pos)
    res <- coloc::coloc.abf(dataset1=D1, dataset2=D2)
    res.dt <- rbind(res.dt, data.table::data.table(dementia=trait,
                                                   CHR=region[i, CHR],
                                                   POS=region[i, POS],
                                                   PP4=round(unname(res$summary[paste0("PP.H4.abf")]), digits=3),
                                                   PP3=round(unname(res$summary[paste0("PP.H3.abf")]), digits=3),
                                                   PP2=round(unname(res$summary[paste0("PP.H2.abf")]), digits=3),
                                                   PP1=round(unname(res$summary[paste0("PP.H1.abf")]), digits=3),
                                                   PP0=round(unname(res$summary[paste0("PP.H0.abf")]), digits=3)), fill=T)
    
    tmp <- dementia[pos<=region[i,POS]+5e+5 & pos>=region[i,POS]-5e+5 & chr==region[i,CHR], .(marker=snp, chr, pos, pvalue=pval)]
    res.dt[dementia==trait & CHR==region[i, CHR], minP:=tmp[,min(pvalue)]]
    
    dt <- dementia[pos<=region[i,POS]+5e+5 & pos>=region[i,POS]-5e+5 & chr==region[i,CHR], .(marker=snp, chr, pos, pvalue=pval)]
    # Compute -log10(P)
    dt[, logp := -log10(pvalue)]
    
    # Highlight the top SNP
    lead_snp <- dt[which.min(pvalue), marker]
    dt[, is_lead := marker == lead_snp]
    
    # Regional plot
    
    dt[, logp := -log10(pvalue)]
    lead_idx <- which.min(dt$pvalue)
    lead_snp <- dt$marker[lead_idx]
    
    ggplot(dt, aes(x = pos / 1e6, y = logp)) +
      geom_point(color = "steelblue", size = 3) +
      geom_point(data = dt[lead_idx], color = "red", size = 4) +
      geom_text(
        data = dt[lead_idx],
        aes(label = marker),
        vjust = -1,
        fontface = "bold",
        color = "red"
      ) +
      labs(
        title = paste0("Regional plot chr", region[i, CHR], " for ", trait),
        x = paste0("Genomic position on chr", unique(dt$chr), " (Mb)"),
        y = expression(-log[10](italic(P)))
      ) +
      theme_classic(base_size = 13)
    ggsave(paste0("GWASColoc/new_server_240125/plots/revision_", trait, "_chr", region[i, CHR], ".png"), width=10, height=7, units="in", dpi=600)
  }
}

fwrite(res.dt, "GWASColoc/new_server_240125/revsion_coloc_other_dementia.csv")

