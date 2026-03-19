.libPaths(c("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/R", .libPaths()))

#####################################################################################
#---------------------------------- Functions --------------------------------------#
#####################################################################################
#' Define regions aroung distinct association signals from all traits of interest
#'
#' @param file.lst list of paths for excel file containing independent signals for the traits of interest (columns: CHR, POS, rsID, ID)
#' @param out.path filepath to save regions for trait
#' @param wd window around signals, defines regions' size
#' @return regions to perform colocalization
#' @export
get.regions <- function(file.lst, out.path, out.name, wd=5e+5, build="") {
  signals <- data.table::data.table()
  for (file in file.lst) {
    # signals <- rbind(signals, data.table::fread(file)[, .(CHR, POS, rsID, ID)])
    signals <- rbind(signals, data.table::fread(file, select=c(paste0("CHR", build), paste0("POS", build), "rsID")))
  }
  data.table::setcolorder(signals, c(paste0("CHR", build), paste0("POS", build), "rsID"))
  data.table::setnames(signals, c("CHR", "POS", "rsID"))
  
  regions <- unique(na.omit(signals))[, ":="(start = ifelse(POS-wd>0, POS-wd, 0), end = POS+wd)]
  regions <- regions[order(CHR, POS)]
  data.table::fwrite(regions, paste0(out.path, out.name))
  # GWAS_overlap_regions <- regions[, data.table::as.data.table(IRanges::reduce(IRanges::IRanges(start, end), min.gapwidth = 0L)), CHR]
  
  return(regions)
}

#' Define regions around distinct association signals from all traits of interest
#'
#' @param gwas.file excluding indels (columns: snp, chr, pos, ea, nea, eaf, maf, beta, se, pval, n, ncases)
#' @param wd window around signals, defines regions' size
#' @return regions to perform colocalization
#' @export
read.gwas <- function(trait, gwas.file, dict, snp="rsID", chr="CHR", pos="POS", ea="EA", nea="NEA", eaf="EAF", maf="MAF", beta="beta", se="se", pval="pval", n="N", ncases="Ncases") {
  dict[[trait]] <- data.table::fread(gwas.file, select=c(snp, chr, pos, ea, nea, eaf, maf, beta, se, pval, n, ncases), verbose = FALSE)
  data.table::setcolorder(dict[[trait]], c(snp, chr, pos, ea, nea, eaf, maf, beta, se, pval, n, ncases))
  data.table::setnames(dict[[trait]], c("snp", "chr", "pos", "ea", "nea", "eaf", "maf", "beta", "se", "pval", "n", "ncases"))
}

# Extract GWAS variants within 1Mb from merged independent signals
select.gwas <- function(dict, regions, trait) {
  clumped.gwas <- data.table::data.table()
  for (i in 1:nrow(regions)) {
    tmp <- dict[[trait]][chr %in% regions$CHR[i] & data.table::between(pos, regions$start[i], regions$end[i])]
    clumped.gwas <- data.table::rbindlist(list(clumped.gwas, tmp), use.names=TRUE, fill=TRUE)
  }
  dict[[paste0(trait, "_coloc")]] <- unique(clumped.gwas)
}

# Flip alleles based on reference GWAS
flip.alleles <- function(dict, ref_trait, alt_trait) {
  tmp.dt <- merge(dict[[ref_trait]][, .(chr, pos, snp, ea, nea)], dict[[paste0(alt_trait, "_coloc")]], by=c("chr", "pos", "snp"), suffixes=c(".ref", ""), all.y=TRUE)
  swap <- tmp.dt$ea != tmp.dt$ea.ref
  # Update only the necessary rows using vectorized operations
  tmp.dt[swap, `:=`(beta = -beta, ea = nea, nea = ea)]
  dict[[paste0(alt_trait, "_coloc")]] <- tmp.dt[, .(chr, pos, snp, ea, nea, eaf, maf, se, beta, pval, n, ncases)]
}

preprocess.gwas <- function(signals.lst, gwas.lst, traits, out.path, out.file.suffix="_analysis.txt", wd=5e+5, build=".b38") {
  GWAS <- hash::hash()
  
  print("Loading independent GWAS signals")
  # if(build==".b38") regions <- get.regions(file.lst=signals.lst, out.path=out.path, out.name=paste(traits[1], traits[2], "GWAS_regions.csv", sep="_"), wd=wd, build="")
  # else regions <- get.regions(file.lst=signals.lst, out.path=out.path, out.name=paste(traits[1], traits[2], "GWAS_regions.csv", sep="_"), wd=wd, build=build)
  regions <- get.regions(file.lst=signals.lst, out.path=out.path, out.name=paste(traits[1], traits[2], "GWAS_regions.csv", sep="_"), wd=wd, build=build)
  
  idx=1
  for (trait in c("t1", "t2")){  # ES FUNKTIONIERT :O
    print(paste0("Loading GWAS data for ", traits[idx]))
    read.gwas(trait, get(paste0(trait, ".filepath")), GWAS, chr=paste0("CHR", build), pos=paste0("POS", build))
    
    print("Selecting GWAS signals around merged independent signals")
    select.gwas(GWAS, regions, trait)
    
    if(trait!="t1") {
      print("Flipping alleles if needed")
      flip.alleles(dict=GWAS, ref_trait="t1", alt_trait=trait)
    }
    
    print("Outputing GWAS files for colocalization")
    data.table::fwrite(GWAS[[paste0(trait, "_coloc")]], paste0(out.path, traits[idx], "_GWAS_", traits[2], out.file.suffix))
    idx=idx+1
  }
}

#' Output a concise data table for the 95% credible set of colocalized regions
#'
#' @param res list of colocalization result for each region
#' @param credset list of 95% credible set for each region
#' @return data table for 95% credible set with PP4 for each variant
#' @export
output.coloc.result <- function(data, res, region, all.regions) {
  # output credible set as data.table for GWAS eQTL colocalization
  o <- order(res$results$SNP.PP.H4,decreasing=TRUE)
  cs <- cumsum(res$results$SNP.PP.H4[o])
  w <- which(cs > 0.95)[1]
  credset <- res$results[o,][1:w,]$snp
  lead.snp <- credset[1]
  credset.dt <- data.table::data.table(region=region, 
                                       snp=credset,
                                       # rsID=data[, snp[match(credset, snp)]],
                                       CHR=data[, chr[match(credset, snp)]],
                                       POS=data[, pos[match(credset, snp)]],
                                       PP4=rep(round(unname(res$summary[paste0("PP.H4.abf")]), digits=3), length(credset)),
                                       PP3=rep(round(unname(res$summary[paste0("PP.H3.abf")]), digits=3), length(credset)),
                                       SNP.PP4=res$results$SNP.PP.H4[o][1:length(credset)],
                                       N_credset=length(credset))
  credset.dt <- merge(credset.dt, data[, .(snp, ea, nea, get(paste0("beta.", traits[1])), get(paste0("se.", traits[1])), get(paste0("pval.", traits[1])), get(paste0("beta.", traits[2])), get(paste0("se.", traits[2])), get(paste0("pval.", traits[2])))], by=c("snp"))
  colnames(credset.dt) <- c(colnames(credset.dt)[1:10], eval(paste0("beta.", traits[1])), eval(paste0("se.", traits[1])), eval(paste0("pval.", traits[1])), eval(paste0("beta.", traits[2])), eval(paste0("se.", traits[2])), eval(paste0("pval.", traits[2])))
  
  res.dt <- data.table::data.table(region=region,
                                   N_credset=length(credset),
                                   lead.SNP=lead.snp,
                                   # rsID=data[, snp[match(lead.snp, snp)]],
                                   CHR=data[, chr[match(lead.snp, snp)]],
                                   POS=data[, pos[match(lead.snp, snp)]],
                                   PP4=round(unname(res$summary[paste0("PP.H4.abf")]), digits=3),
                                   PP3=round(unname(res$summary[paste0("PP.H3.abf")]), digits=3),
                                   SNP.PP4=res$results$SNP.PP.H4[o][1])
  return(list(result=res.dt, credset=credset.dt))
}

plot.coloc <- function(data.plot, traits, res.coloc, credset, region, genes.data, coloc.path, plot.path, ld.path, range=5e+5){
  source(paste0(project_folder, "scripts/plot_functions.R"))
  GRCh37_Genes <- read.delim(genes.data, stringsAsFactors = FALSE, header = TRUE)
  
  # Get data
  data=unique(data.plot, by="snp")
  data[get(paste0("pval.", traits[1]))==0, eval(paste0("pval.", traits[1])):=1e-310]
  data[get(paste0("pval.", traits[2]))==0, eval(paste0("pval.", traits[2])):=1e-310]
  trait1.region <- data[, .(CHR=chr, SNP=snp, P=get(paste0("pval.", traits[1])), BP=pos, logP=-log10(as.numeric(get(paste0("pval.", traits[1])))))]
  trait2.region <- data[, .(CHR=chr, SNP=snp, P=get(paste0("pval.", traits[2])), BP=pos, logP=-log10(as.numeric(get(paste0("pval.", traits[2])))))]
  data.lst <- list(trait1.region, trait2.region)
  names(data.lst) <-  c(traits[1], traits[2])
  
  sel.snp <- res.coloc$lead.SNP
  sel.chr <- res.coloc$CHR
  sel.pos <- res.coloc$POS
  sel.PP4 <- res.coloc$PP4
  
  # data.lst[logP==Inf]
  
  # Get LD matrix
  if(!file.exists(paste0(ld.path, "region", region, "_LD.ld"))){
    print("Calculating LD with plink")
    ld.file <- NULL
    system(paste0("plink --bim /lustre/groups/itg/teams/data-informatics/projects/ukbb/genotypes/imputed/EGAD00010001474/GO2_var_ids/ukbb.imputed.v3.chr", sel.chr, ".bim.orig --bed /lustre/groups/itg/teams/data-informatics/projects/ukbb/genotypes/imputed/EGAD00010001474/GO2_var_ids/ukbb.imputed.v3.chr", sel.chr, ".bed --fam /lustre/groups/itg/teams/data-informatics/projects/ukbb/genotypes/imputed/EGAD00010001474/GO2_var_ids/ukbb.imputed.v3.chr", sel.chr, ".fam --from ",  data[pos==min(data$pos), snp], " --to ", data[pos==max(data$pos), snp], " --threads 10 --r2 inter-chr --ld-snp ", sel.snp, "  --ld-window-r2 0 --out ", ld.path, "region", region, "_LD"))
  }
  else{
    ld.file <- data.table::fread(paste0(ld.path, "region", region, "_LD.ld"))[SNP_A==sel.snp | SNP_B==sel.snp]
    ld.file[SNP_B==sel.snp, c("SNP_B", "SNP_A") := .(SNP_A, SNP_B)]
  }
  
  # Regional association plot
  locus.zoom(data = data.lst,
             offset_bp = range,
             genes.data = GRCh37_Genes,
             file.name = paste0(plot.path, paste(traits[1], traits[2], region, sep="_"), ".png"),
             # secondary.snp = ifelse(credible.set<2, NA, credible.set),
             snp=sel.snp,
             ignore.lead=TRUE,
             ld.file=ld.file,
             pp="PP4",
             pp.value=round(unname(sel.PP4), digits=3),
             nplots=TRUE)
  
  # Plot PP4 of credible set
  locus.zoom(data = credset[, .(CHR, SNP=snp, PP4=SNP.PP4, BP=POS, logP=SNP.PP4)],
             region = c(sel.chr, credset[, min(POS)]-100,credset[, max(POS)]+100),
             genes.data = GRCh37_Genes,
             file.name = paste0(plot.path, paste(traits[1], traits[2], "PP4", region, sep="_"), ".png"),
             snp=sel.snp,
             ignore.lead=TRUE,
             ld.file=ld.file,
             sig.type="PP4")
  # else{
  #   # Regional association plot without ld colouring
  #   locus.zoom(data = data.lst,
  #              region = c(res.coloc$CHR, res.coloc$start, res.coloc$end),
  #              offset_bp = 0,
  #              genes.data = GRCh37_Genes,
  #              file.name = paste0(plot.path, paste(traits[1], traits[2], region, "PP3", out.file.suffix, ".png", sep="_")),
  #              pp="PP3",
  #              pp.value=round(unname(res.coloc$PP3), digits=3),
  #              nplots=TRUE)
  # }
}

ld_matrix_local <- function(GWAS, chr, fname, bfile){
  if(!file.exists(paste0("GWASColoc/Coloc_susie/LD/", fname,".LD.ld"))){
    ## write a table with SNP names
    write.table(GWAS[,c('SNP','A2')], paste0('GWASColoc/Coloc_susie/LD/',fname,'.SNP.REF.txt'), col.names=F, row.names=F, sep='\t', quote=F)
    write.table(GWAS[,c('SNP')], paste0('GWASColoc/Coloc_susie/LD/', fname,'.SNP.extract'), col.names=F, row.names=F, sep='\t', quote=F)
    
    system(paste0('cut -f 2 ', bfile,'.bim | sort | uniq -d > GWASColoc/ukb_ld/', chr, '.dups'))
    system(paste0('~/plink --bfile ', bfile, ' --exclude GWASColoc/ukb_ld/', chr, '.dups --const-fid --extract GWASColoc/Coloc_susie/LD/', fname,'.SNP.extract --threads 1 --update-ref-allele GWASColoc/Coloc_susie/LD/', fname,'.SNP.REF.txt 2 1 --r square --out GWASColoc/Coloc_susie/LD/', fname,'.LD --make-just-bim'))
  }
  
  ## read in the resulting plink files
  snp_names <- read.table(paste0('GWASColoc/Coloc_susie/LD/', fname, '.LD.bim'), 
                          stringsAsFactors = FALSE)
  
  # Read the LD matrix from the output file
  ld_matrix <- as.matrix(read.table(paste0('GWASColoc/Coloc_susie/LD/', fname, '.LD.ld')))
  
  # Add row and column names using the SNP IDs (column 2 of the .bim file contains SNP IDs)
  rownames(ld_matrix) <- snp_names[,2]
  colnames(ld_matrix) <- snp_names[,2]
  
  ld_subset <- ld_matrix[rownames(ld_matrix) %in% GWAS$SNP, colnames(ld_matrix) %in% GWAS$SNP]
  return(ld_subset)
}

#' Perform pairwise colocalization analysis on multiple loci using coloc.abf
#'
#' @param regions regions to perform colocalization (columns: CHR, start end)
#' @param trait1 summary stats of trait1 as a data.table (essential columns: )
#' @param trait2 summary stats of trait2 as a data.table (essential columns: )
#' @param cc_ratio1 case vs. control ratio for trait1
#' @param cc_ratio2 case vs. control ratio for trait2
#' @param pp4.thres PP4 threshold for defining colocalized regions (default=0.8)
#' @return result of colocalization for each region along with 95% credible set for regions that reach PP4 threshold
#' @export
gwas.coloc <- function(traits, N_trait1, N_trait2, Ncases_trait1, Ncases_trait2, out.file.suffix="_analysis.txt", out.path, plot.path, ld.path, genes.data){
  # regions <- data.table::fread(paste0(out.path, "GWAS_regions", out.file.suffix, ".csv"))[CHR!=23]
  regions <- data.table::fread(paste0(out.path, paste(traits[1], traits[2], "GWAS_regions.csv", sep="_")))[CHR!=23]
  data <- merge(data.table::fread(paste0(out.path, traits[1], "_GWAS_", traits[2], out.file.suffix)),
                data.table::fread(paste0(out.path, traits[2], "_GWAS_", traits[2], out.file.suffix)), 
                by=c("snp", "chr", "pos", "ea", "nea"), allow.cartesian = T, suffixes=paste0(".", traits))
  
  print("Colocalization analysis using coloc.abf")
  MHCregion <- data.frame(chr="6", start=28477797, end=33448354)
  credset.dt <- data.table::data.table()
  res.pp4.dt <- data.table::data.table()
  susie.regions <- numeric()
  susie.res.full <- data.table::data.table()
  
  for (i in 1:nrow(regions)){  # [CHR==19 & POS>40000000]
    # reg=regions[CHR==19 & POS>40000000][i]
    reg=regions[i]
    data_tmp <- data[chr==reg$CHR & data.table::between(pos, reg$start, reg$end)]
    if(nrow(data_tmp)==0) next
    data_tmp <- data_tmp[!is.na(get(paste0("beta.", traits[1])))]
    data_tmp <- data_tmp[!is.na(get(paste0("beta.", traits[2])))]
    data_tmp <- data_tmp[snp!=""]
    data_tmp <- unique(data_tmp, by="snp")
    
    D1=list(beta=data_tmp[, get(paste0("beta.", traits[1]))], varbeta=(data_tmp[, get(paste0("se.", traits[1]))])^2, type="cc", s=Ncases_trait1/N_trait1, N=N_trait1, snp=data_tmp$snp, position=data_tmp$pos)
    D2=list(beta=data_tmp[, get(paste0("beta.", traits[2]))], varbeta=(data_tmp[, get(paste0("se.", traits[2]))])^2, type="cc", s=Ncases_trait2/N_trait2, N=N_trait2, snp=data_tmp$snp, position=data_tmp$pos)
    res <- coloc::coloc.abf(dataset1=D1, dataset2=D2)
    
    if (!is.na(res$summary[6]) & (res$summary[6]>=0.8)){  # || (res$summary[6]>0.6 & (res$summary[6]/res$summary[5])>2))){
      output.coloc <- output.coloc.result(data=data_tmp, res=res, region=i, all.regions=regions)
      # Get 95% credible set for regions where PP4 > 0.8
      credset.dt <- rbind(credset.dt, output.coloc$credset)
      res.pp4.dt <- rbind(res.pp4.dt, output.coloc$result)
      
      # plot with LD colouring
      print("Plotting colocalization result")
      plot.coloc(data.plot=data_tmp, traits=traits, res.coloc=output.coloc$result, credset=output.coloc$credset, region=i, genes.data, coloc.path, 
                 plot.path, ld.path)
    }
  }
  
  res.pp4.dt <- unique(res.pp4.dt, by=colnames(res.pp4.dt)[2:6])
  data.table::fwrite(credset.dt[region %in% res.pp4.dt$region], paste0(out.path, "coloc_abf_", paste(traits[1], traits[2], sep="_"), "_credible_set.csv"))
  data.table::fwrite(res.pp4.dt, paste0(out.path, "coloc_abf_", paste(traits[1], traits[2], sep="_"), "_result.csv"))
  data.table::fwrite(data.table::data.table(region=susie.regions), paste0(out.path, "regions_susie_", paste(traits[1], traits[2], sep="_"), ".csv"))
  data.table::fwrite(susie.res.full, file= file.path("Coloc_susie", paste0("ColocSusie_results_", traits[1], "_", traits[2], ".txt")), sep="\t")
  # data.table::fwrite(res.pp3.dt[, data.table::as.data.table(IRanges::reduce(IRanges::IRanges(start, end), min.gapwidth = 0L)), CHR], paste0(out.path, "final_coloc_result_pp3", out.file.suffix, ".csv"))
}

overlap_ensembl <- function(chr, start, end){
  server <- "https://grch37.rest.ensembl.org"
  ext <- paste0("/overlap/region/human/", chr, ":", start, "-", end, "?feature=gene")
  r <- httr::GET(paste(server, ext, sep = ""), httr::content_type("application/json"))
  httr::stop_for_status(r)
  
  gene.dt <- data.table::as.data.table(jsonlite::fromJSON(jsonlite::toJSON(httr::content(r))))[, .(name=as.character(external_name), id=as.character(id), chr=seq_region_name, start, end)]
  
  return(gene.dt)
}

gene.overlap <- function(out.path, genes.path, fname, wd=5e+05){
  genes.dt <- data.table::data.table(name=character(), id=character())
  dt <- data.table::fread(paste0(out.path, fname))
  dt[, `:=` (start=ifelse(POS-wd<0, 0, POS-wd), end=POS+wd)]
  
  tmp <- dt[, overlap_ensembl(CHR, start, end), by=seq_len(nrow(dt))]
  genes.dt <- rbind(genes.dt, tmp, fill=TRUE)
  genes.dt <- unique(genes.dt, by=c('name', 'id'))
  
  data.table::fwrite(genes.dt, genes.path)
}

################################################################################
#---------------------------------- Main --------------------------------------#
################################################################################
project_folder <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/"
setwd(project_folder)
source(paste0(project_folder, "scripts/config_file.R"))
output.path <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/GWASColoc/new/" 
coloc.plots.path <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/GWASColoc/new/plots/"

#----------------- AD ------------------
preprocess.gwas(signals.lst=list(t1.indep.signals, t2.indep.signals), out.path=output.path, traits=traits, build=".b38")
gwas.coloc(traits=traits, N_trait1=t1.samplesize, N_trait2=t2.samplesize, Ncases_trait1=t1.ncases, 
           Ncases_trait2=t2.ncases, out.path=output.path, plot.path=coloc.plots.path, ld.path=ld.path, 
           genes.data=genes.data)
gene.overlap(out.path=output.path, fname=paste0("coloc_abf_", traits[1], "_", traits[2], "_result.csv"), genes.path=paste0(output.path, traits[1], "_", traits[2], "_all_genes.csv"))

# Reorder credset table
credset.dt <- data.table::fread(paste0(output.path, paste0("coloc_abf_", traits[1], "_", traits[2], "_credible_set.csv")))
credset.dt <- credset.dt[order(region, -SNP.PP4)]
data.table::fwrite(credset.dt, paste0(output.path, paste0("coloc_abf_", traits[1], "_", traits[2], "_credible_set.csv")))

# Remove duplicated genes
dt <- data.table::fread(paste0(output.path, traits[1], "_", traits[2], "_all_genes.csv"))
dt[duplicated(dt$name)]
dt <- dt[name!="Y_RNA"]
data.table::fwrite(dt, paste0(output.path, traits[1], "_", traits[2], "_all_genes.csv"))

#----------------- Lewy body dementia b38 ------------------
t2.filepath <- "data/lewy_body_dementia.txt"
t2d.indep.signals <- "data/lbd_indep_signals.txt"
traits=c("T2D", "LBD")
preprocess.gwas(signals.lst=list(t1.indep.signals, t2d.indep.signals), out.path=output.path, traits=c("T2D", "LBD"), build=".b38")
# Change from b38 to b37
t2d.all <- data.table::fread("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/data/EUR_MetalFixed_LDSC-CORR_Results1TBL_rsid.gz") 
lbd <- data.table::fread("GWASColoc/new/LBD_GWAS_LBD_analysis.txt")
lbd <- data.table::fwrite(lbd, "GWASColoc/new/LBD_GWAS_LBD_analysis_b38.txt")
t2d <- data.table::fread("GWASColoc/new/T2D_GWAS_LBD_analysis.txt")
t2d <- data.table::fread(t2d, "GWASColoc/new/T2D_GWAS_LBD_analysis_b38.txt")
t2d[, `:=` (chr.b38=chr, pos.b38=pos)]
t2d[, `:=` (chr=NULL, pos=NULL)]
t2d <- merge(t2d, t2d.all[, .(snp=RSID, chr=CHR_HG19, pos=POS_HG19)], by="snp")
t2d <- t2d[!is.na(chr)]
t2d[, chr:=as.integer(sub("chr", "", chr))]
data.table::fwrite(t2d, "GWASColoc/new/T2D_GWAS_LBD_analysis.txt")

lbd[, `:=` (chr.b38=chr, pos.b38=pos)]
lbd[, `:=` (chr=NULL, pos=NULL)]
lbd <- merge(lbd, t2d[, .(snp, chr, pos)], by="snp")
lbd <- lbd[!is.na(chr)]
lbd[, chr:=sub("chr", "", chr)]
data.table::fwrite(lbd, "GWASColoc/new/LBD_GWAS_LBD_analysis.txt")

regions <- data.table::fread("GWASColoc/new/T2D_LBD_GWAS_regions.csv")
regions[, `:=` (chr.b38=CHR, pos.b38=POS)]
regions[, `:=` (CHR=NULL, POS=NULL)]
regions.b37 <- merge(regions, t2d[, .(rsID=snp, CHR=chr, POS=pos)], by="rsID")
regions.b37$start <- regions.b37$POS-5e+5
regions.b37$end <- regions.b37$POS+5e+5
regions.b37 <- regions.b37[order(CHR)]
data.table::fwrite(regions.b37, "GWASColoc/new/T2D_LBD_GWAS_regions.csv")

gwas.coloc(traits=c("T2D", "LBD"), N_trait1=t1.samplesize, N_trait2=2591+4027, Ncases_trait1=t1.ncases, 
           Ncases_trait2=2591, out.path=output.path, plot.path=coloc.plots.path, ld.path=ld.path, genes.data=genes.data)
gene.overlap(out.path=output.path, fname=paste0("coloc_abf_", traits[1], "_", traits[2], "_result.csv"), genes.path=paste0(output.path, traits[1], "_", traits[2], "_all_genes.csv"))

# Reorder credset table
credset.dt <- data.table::fread(paste0(output.path, paste0("coloc_abf_", traits[1], "_", traits[2], "_credible_set.csv")))
credset.dt <- credset.dt[order(region, -SNP.PP4)]
data.table::fwrite(credset.dt, paste0(output.path, paste0("coloc_abf_", traits[1], "_", traits[2], "_credible_set.csv")))

# Remove duplicated genes
dt <- data.table::fread(paste0(output.path, traits[1], "_", traits[2], "_all_genes.csv"))
dt[duplicated(dt$name)]
data.table::fwrite(dt, paste0(output.path, traits[1], "_", traits[2], "_all_genes.csv"))

#----------------- Sporadic frontotemporal dementia b37 ------------------
t2.filepath <- "data/sporadic_frontotemporal_dementia_processed.txt"
t2d.indep.signals <- "data/sporadic_frontotemporal_dementia_indep_signals.txt"
traits=c("T2D", "FTD")
preprocess.gwas(signals.lst=list(t1.indep.signals, t2d.indep.signals), out.path=output.path, traits=c("T2D", "FTD"), build=".b37")
gwas.coloc(traits=c("T2D", "FTD"), N_trait1=t1.samplesize, N_trait2=3756+11233, Ncases_trait1=t1.ncases, 
           Ncases_trait2=3756, out.path=output.path, plot.path=coloc.plots.path, ld.path=ld.path, genes.data=genes.data)
gene.overlap(out.path=output.path, fname=paste0("coloc_abf_", traits[1], "_", traits[2], "_result.csv"), genes.path=paste0(output.path, traits[1], "_", traits[2], "_all_genes.csv"))

# Reorder credset table
credset.dt <- data.table::fread(paste0(output.path, paste0("coloc_abf_", traits[1], "_", traits[2], "_credible_set.csv")))
credset.dt <- credset.dt[order(region, -SNP.PP4)]
data.table::fwrite(credset.dt, paste0(output.path, paste0("coloc_abf_", traits[1], "_", traits[2], "_credible_set.csv")))

# Remove duplicated genes
dt <- data.table::fread(paste0(output.path, traits[1], "_", traits[2], "_all_genes.csv"))
dt[duplicated(dt$name)]
dt <- dt[name!="TAP2"]
data.table::fwrite(dt, paste0(output.path, traits[1], "_", traits[2], "_all_genes.csv"))

