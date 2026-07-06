library(dplyr)

################################################################################
#--------------------------------- FUNCTIONS ----------------------------------#
################################################################################
get_value <- function(x, data){
  if (is.na(x)) return(NA)
  else return(data[, get(x)])
}

get_trait_data <- function(trait, tmp_data){
  dt <- data.table::fread(trait$FILE, tmpdir=tmp_data)
  output.dt <- dt[, .(p_value=get(trait$pval.col), 
                      beta=get(trait$beta.col),
                      standard_error=get(trait$se.col), 
                      rs_id=get(trait$rsid.col), 
                      effect_allele=toupper(get(trait$ea.col)), 
                      other_allele=toupper(get(trait$nea.col)))]
  # dt <- dt[, .(chr=ifelse(is.na(trait$chr.col), NA, get(trait$chr.col)),
  #              pos=ifelse(is.na(trait$pos.col), NA, get(trait$pos.col)),
  #              p_value=get(trait$pval.col), 
  #              beta=get(trait$beta.col),
  #              standard_error=get(trait$se.col), 
  #              rs_id=get(trait$rsid.col), 
  #              effect_allele=toupper(get(trait$ea.col)), 
  #              other_allele=toupper(get(trait$nea.col)),
  #              effect_allele_frequency=ifelse(is.na(trait$eaf.col), NA, get(trait$eaf.col)), 
  #              n=ifelse(is.na(trait$n.col), trait$N, get(trait$n.col)),
  #              ncases=ifelse(is.na(trait$ncases.col), trait$NCASES, get(trait$ncases.col)))]
  output.dt$chr <- sapply(trait$chr.col, get_value, data=dt)
  output.dt$pos <- sapply(trait$pos.col, get_value, data=dt)
  output.dt$effect_allele_frequency <- sapply(trait$eaf.col, get_value, data=dt)
  output.dt$n <- sapply(trait$n.col, get_value, data=dt)
  output.dt$ncases <- sapply(trait$ncases.col, get_value, data=dt)
  
  # output.dt <- output.dt[chr!="X"]
  if(unique(!is.na(output.dt$chr))) output.dt[, chr:=as.integer(sub("chr", "", chr))]
  
  #Keep only SNVs with rsID
  output.dt <- output.dt[effect_allele %in% c("A", "T", "C", "G")]
  output.dt <- output.dt[other_allele %in% c("A", "T", "C", "G")]
  output.dt<- subset(output.dt, !is.na(rs_id))
  output.dt<- subset(output.dt, !grepl(",", rs_id))
  output.dt<- output.dt[rs_id!="."]
  output.dt<- output.dt[rs_id!=""]
  
  return(output.dt)
}

get_t2d_data <- function(info.t2d, path_T2DGGI, ancestry_T2DGGI){  # out.path
  # Read ancestry-specific T2D data
  info.t2d.ancestry <- subset(info.t2d, ancestry == ancestry_T2DGGI)
  t2d <- data.table::fread(paste0(path_T2DGGI, ancestry_T2DGGI, "_MetalFixed_LDSC-CORR_Results1TBL_rsid.gz"))
  t2d <- t2d[, .(chr.b38=as.integer(sub("chr", "", CHR_HG38)),
                 pos.b38=POS_HG38,
                 chr.b37=as.integer(sub("chr", "", CHR_HG19)),
                 pos.b37=POS_HG19, 
                 rs_id=RSID,
                 p_value=as.numeric(`P-value`), 
                 beta=Effect,
                 standard_error=StdErr, 
                 effect_allele_frequency=Freq1, 
                 n=info.t2d.ancestry$n.cases+info.t2d.ancestry$n.controls, 
                 ncases=info.t2d.ancestry$n.cases, 
                 effect_allele=toupper(Allele1), 
                 other_allele=toupper(Allele2))]
  return(t2d)
}

clumping <- function(out.path, exposure.name, exposure.file, ref.bfile.path, pval.thr, r2_thr, kb_thr, plink, rsid.col="rs_id", pval.col="p_value"){
  #Clump the variants
  if(!file.exists(paste0(out.path, exposure.name, ".clumped"))) system(paste0(plink, " --bfile ", ref.bfile.path, " --clump-p1 ", pval.thr, " --clump-r2 ", r2_thr, " --clump-kb ", kb_thr, " --clump ", exposure.file, " --clump-snp-field ", rsid.col, " --clump-field ", pval.col, " --out ", out.path, exposure.name))
  
  #Import the clumping results
  clumping.res <- data.table::fread(paste0(out.path, exposure.name, ".clumped"))
  
  # clumped.ivs <- clumping.res$SNP
  return(clumping.res)
}

proxy_search <- function(need.proxy, outcome, clumping.res, ref.bfile.path){
  proxies <- NULL
  # iv=need.proxy[1]
  for (iv in need.proxy){
    cluster.snps <- unlist(strsplit(gsub("\\(1\\)", "", clumping.res[SNP==iv, SP2]), split=","))
    
    # Check LD between iv and potential.proxy
    ld.matrix <- ieugwasr::ld_matrix(c(iv, cluster.snps),
                                     plink_bin = genetics.binaRies::get_plink_binary(),
                                     bfile = ref.bfile.path)
    
    #Take the corresponding iv and remove the correlation with itself
    ld.vector <- ld.matrix[grep(rownames(ld.matrix), pattern = iv),-grep(rownames(ld.matrix), pattern = iv)]
    rm(ld.matrix)
    
    #Check if any of the proxies is in t2d
    all.potential.proxies = sub("_.*", "", names(which((ld.vector**2)>0.8)))
    if(nrow(subset(outcome[rs_id %in% all.potential.proxies]))>0){
      for (potential.proxy in sub("_.*", "", names(which((ld.vector**2)>0.8)))){
        # Check if potential.proxy is in T2D data
        if(nrow(outcome[rs_id==potential.proxy])!=0) break
      }
      proxies <- c(proxies, potential.proxy)
    }
  }
  return(proxies)
}

get_ivs <- function(exposure, exposure.name, exposure.file, outcome, out.path, ref.bfile.path, api.token, rsid.col, pval.col, ancestry){
  #Clumping
  clumping.res <- tryCatch(
    clumping(out.path, exposure.name, exposure.file, ref.bfile.path, pval.thr=5e-8, r2_thr = 0.001, kb_thr = 10000, plink = "~/plink", rsid.col, pval.col),
    error=function(e) e
  )
  if(inherits(clumping.res, "error")){
    print("No significant clumping results")
    file.create(paste0(out.path, exposure.name, "_", ancestry, "_ivs.txt"))
    return(NULL)
  }
  clumped.ivs <- clumping.res$SNP
  # clumped.ivs <- local.clump(data=exposure, ref.bfile.path)
  
  #F-stat
  exposure[, snp_fstat:=(exposure$beta)^2/(exposure$standard_error)^2]
  
  #Only keep the variants that are clumped
  exposure[, iv:=ifelse(rs_id %in% clumped.ivs & snp_fstat>=10, TRUE, FALSE)]
  
  #Check which clumped IVs are not available in T2D of matching ancestry
  need.proxy <- subset(exposure, iv)$rs_id[which(!(subset(exposure, iv)$rs_id %in% outcome$rs_id))]
  
  #Find proxies
  if(length(need.proxy)>0){
    proxies <- proxy_search(need.proxy, outcome, clumping.res, ref.bfile.path)
    ## Update IVs in sig.qtl
    exposure[rs_id %in% need.proxy, iv:=FALSE]
    exposure[rs_id %in% proxies, iv:=TRUE]
  }
  #Save list of IVs
  
  data.table::fwrite(data.table::data.table(clumped.ivs=exposure[iv==TRUE, rs_id]), paste0(out.path, exposure.name, "_", ancestry, "_ivs.txt"))
  
  return(exposure[iv==TRUE, rs_id])
}

proxy_lookup <- function(snp, api.token, population, outcome){
  proxies <- NULL
  all.potential.proxies <- data.table::as.data.table(LDlinkR::LDproxy(snp = snp, 
                                                                      pop = population, 
                                                                      r2d = "r2", 
                                                                      token = api.token,
                                                                      genome_build = "grch37"))
  all.potential.proxies <- all.potential.proxies[R2>0.8, RS_Number]
  chosen.proxy <- NA
  
  #Check if any of the proxies is included in the oa data
  if(nrow(outcome[rs_id %in% all.potential.proxies])>0){
    for (potential.proxy in all.potential.proxies){
      # Check if potential.proxy is in T2D data
      if(nrow(outcome[rs_id==potential.proxy])!=0) break
    }
    chosen.proxy <- potential.proxy
  }
  
  return(chosen.proxy)
}

get_t2d_ivs <- function(exposure, exposure.name, outcome, out.path, t2d.ivs.file, api.token, ancestry){
  t2d.ivs.dt <- data.table::fread(t2d.ivs.file)
  
  #F-stat
  exposure[, snp_fstat:=(exposure$beta)^2/(exposure$standard_error)^2]
  
  #Only keep the variants that are in the t2d.ivs list
  exposure[, iv:=ifelse(rs_id %in% t2d.ivs.dt$clumped.ivs & snp_fstat>=10, TRUE, FALSE)]
  
  #Check which clumped IVs are not available in T2D of matching ancestry
  need.proxy <- subset(exposure, iv)$rs_id[which(!(subset(exposure, iv)$rs_id %in% outcome$rs_id))]
  
  #Find proxies
  if(length(need.proxy)>0){
    for(i in need.proxy){
      chosen.proxy <- tryCatch(
        proxy_lookup(snp=i, api.token, population=ancestry, outcome),
        error=function(e) e
      )
      
      if(inherits(chosen.proxy, "error")) return(next)
      
      # create data table with columns: iv, OA trait, proxy
      if(!is.na(chosen.proxy)){
        exposure[rs_id==i, iv:=FALSE]
        exposure[rs_id==chosen.proxy, iv:=TRUE]
        t2d.ivs.dt[clumped.ivs==i, clumped.iv:=chosen.proxy]
      }
    }
  }
  
  #Save list of IVs
  data.table::fwrite(t2d.ivs.dt, paste0(out.path, "t2d_", ancestry, "_ivs.txt"))
  
  return(exposure[iv==TRUE, rs_id])
}

preprocess_t2d_ivs <- function(index.snps.file, one.per.locus.file){
  index.snps <- data.table::as.data.table(readxl::read_excel(index.snps.file))
  one_per_locus <- data.table::as.data.table(index.snps[, .SD[which.min(MR_MEGA_P)], by=Locus]$`Index SNV`)
  data.table::fwrite(one_per_locus, one.per.locus.file)
  return(one_per_locus)
}

preprocess.data <- function(datasets.dt, project.path, tmp_data, info.t2d, t2d.path, path.ref, api.token="d1fe6afcb763"){
  for(pop in unique(datasets.dt$ANCESTRY)){
    t2d <- get_t2d_data(info.t2d, t2d.path, pop)
    
    ref.bfile.path=paste0(path.ref, pop)
    
    for(t in datasets.dt[ANCESTRY==pop, TRAIT]){
      trait <- datasets.dt[ANCESTRY==pop & TRAIT==t]
      
      system(paste0("mkdir -p ", trait$PATH))
      #Read trait data and rename columns
      disease <- get_trait_data(trait, tmp_data)
      
      #Get IVs of trait data
      ivs.trait <- get_ivs(exposure=disease, exposure.name=trait$TRAIT, exposure.file=trait$FILE, outcome=t2d, out.path=trait$PATH, 
                           ref.bfile.path=ref.bfile.path, ancestry=pop, api.token=api.token, rsid.col=trait$rsid.col, pval.col=trait$pval.col)
      # exposure=disease
      # exposure.name=trait$TRAIT
      # exposure.file=trait$FILE
      # outcome=t2d
      # out.path=trait$PATH
      # ref.bfile.path=ref.bfile.path
      # ancestry=pop
      # rsid.col=trait$rsid.col
      # pval.col=trait$pval.col
      t2d.ivs.file <- "MR/cluster_ivs.txt"
      
      #Check if t2d ivs need proxy
      t2d.ivs <- get_t2d_ivs(exposure=t2d, exposure.name="t2d", outcome=disease, out.path=trait$PATH, t2d.ivs.file, api.token, ancestry=pop)
      
      all.ivs <- unique(c(ivs.trait, t2d.ivs))
      
      #Output
      data.table::fwrite(disease[rs_id %in% all.ivs], paste0(trait$PATH, trait$TRAIT, "_", pop, "_forMR.txt"))
      data.table::fwrite(t2d[rs_id %in% all.ivs], paste0(trait$PATH, "t2d_", pop, "_forMR.txt"))
      rm(disease)
      rm(ivs.trait)
    }
  }
}

comorbid.MR <- function(analysis, datasets.dt, path.code, ref.bfile){
  one.per.locus <- data.table::fread("MR/one_ivs_per_locus.txt")
  
  for(pop in unique(datasets.dt$ANCESTRY)){
    ref.bfile.path <- paste0(ref.bfile, pop)
    clumped <- data.table::fread(paste0("/lustre/groups/itg/teams/zeggini/projects/T2D-diamante/T2DGGI_MR/project2/t2d_ivs/index_snps_clumped_t2d_", pop, ".txt"))
    
    for(t in datasets.dt[ANCESTRY==pop, TRAIT]){
      trait <- datasets.dt[ANCESTRY==pop & TRAIT==t]
      
      # Read T2D ivs
      t2d.all.ivs <- data.table::fread(paste0(trait$PATH, "t2d_", pop, "_ivs.txt"))
      if("clumped.iv" %in% colnames(t2d.all.ivs)) t2d.all.ivs[, final.ivs:=ifelse(clumped.iv=="", clumped.ivs, clumped.iv), by=seq_len(nrow(t2d.all.ivs))]
      else t2d.all.ivs[, final.ivs:=clumped.ivs]
      
      forward <- wrap.MR(exposure.file=paste0(trait$PATH, trait$TRAIT, "_", pop, "_forMR.txt"),
                         outcome.file=paste0(trait$PATH, "t2d_", pop, "_forMR.txt"),
                         exposure.name=trait$TRAIT,
                         outcome.name="t2d",
                         ivs=data.table::fread(paste0(trait$PATH, trait$TRAIT, "_", pop, "_ivs.txt"))$clumped.ivs,
                         ref.bfile.path)
      
      for(a in analysis){
        if(a=="all") t2d.ivs <- t2d.all.ivs$final.ivs
        else if (a=="one_per_locus") t2d.ivs <- t2d.all.ivs[clumped.ivs %in% one.per.locus$clumped.ivs, final.ivs]
        else if (a=="clumped") t2d.ivs <- t2d.all.ivs[clumped.ivs %in% clumped$clumped.ivs, final.ivs]
        else if (a=="cluster_specific") t2d.ivs <- t2d.all.ivs[clumped.ivs %in% clumped$clumped.ivs, final.ivs]   
        
        backward <-  wrap.MR(exposure.file=paste0(trait$PATH, "t2d_", pop, "_forMR.txt"),  
                             outcome.file=paste0(trait$PATH, trait$TRAIT, "_", pop, "_forMR.txt"),
                             exposure.name="t2d",
                             outcome.name=trait$TRAIT,
                             ivs=t2d.ivs,
                             ref.bfile.path,
                             correlated=ifelse(a=="all", TRUE, FALSE))
        
        cluster.mr <- data.table::data.table()
        for (c in unique(t2d.all.ivs$`Cluster assignment`)){
          if(c=="Liver/lipid metabolism") next  # do not run for the cluster that has only 2 SNPs
          
          if(a=="all") ivs.cluster <- t2d.all.ivs[`Cluster assignment`==c, final.ivs]
          else if (a=="one_per_locus") ivs.cluster <- t2d.all.ivs[`Cluster assignment`==c & clumped.ivs %in% one.per.locus$clumped.ivs, final.ivs]
          else if (a=="clumped") ivs.cluster <- t2d.all.ivs[`Cluster assignment`==c & clumped.ivs %in% clumped$clumped.ivs, final.ivs]
          else if (a=="cluster_specific") {
            if(!file.exists(paste0("t2d_ivs/", sub(" ", "_", sub("\\/", "_", c)), "_index_snps_clumped_t2d_", pop, ".txt"))) next
            cluster.ivs <- data.table::fread(paste0("t2d_ivs/", sub(" ", "_", sub("\\/", "_", c)), "_index_snps_clumped_t2d_", pop, ".txt"))
            
            ivs.cluster <- tryCatch(t2d.all.ivs[`Cluster assignment`==c & clumped.ivs %in% cluster.ivs$clumped.ivs, final.ivs],
                                    error=function(e) e)
            if(inherits(ivs.cluster, "error")) {
              print("No clumped ivs for this cluster")
              next
            }
          }
          
          cluster.mr <- rbind(cluster.mr, wrap.MR(exposure.file=paste0(trait$PATH, "t2d_", pop, "_forMR.txt"),  # or "_all_forMR.txt"
                                                  outcome.file=paste0(trait$PATH, trait$TRAIT, "_", pop, "_forMR.txt"),  # or "_all_forMR.txt"
                                                  exposure.name="t2d",
                                                  outcome.name=trait$TRAIT,
                                                  ivs=ivs.cluster,
                                                  cluster.name=c,
                                                  ref.bfile.path,
                                                  correlated=ifelse(a=="all", TRUE, FALSE)), fill=TRUE)
        }
        res.dt <- rbind(forward, backward, cluster.mr, fill=TRUE)
        res.dt$ancestry <- pop
        if(nrow(res.dt)==0) return(res.dt)
        
        data.table::setnames(res.dt, old=c("b", "se", "pval", "or", "or_lci95", "or_uci95", "egger_intercept_se", "egger_intercept_pval"),
                             new=c("beta", "standard_error", "p_value", "odds_ratio", "ci_lower", "ci_upper", "egger_intercept_standard_error", "egger_intercept_pvalue"))
        
        res.dt[is.na(cluster), cluster:="Full"]
        data.table::fwrite(res.dt[, `:=` (analysis=ifelse(is.na(a), "cluster_specific", a), ancestry=pop)], paste0("mr_results_", trait$TRAIT, "_", pop, ifelse(is.na(a), "_cluster_specific", paste0("_", a)), ".txt"), na = "NA", sep = "\t", quote = F)
      }
    }
  }
}

function.processMR <- function(res.mr, weighted.mode.sensitivity = F){
  #If no look at Radial filtering, remove it from results
  res.mr <- subset(res.mr, method != "Sign concordance test")
  
  #Agreed not to look at weighted mode
  if(!weighted.mode.sensitivity){
    res.mr <- subset(res.mr, method != "Weighted mode")
  }
  #Subset the results to keep the IVW p-value and effect size if at least 3 snps
  res.mr.IVW <- subset(res.mr, method == "Inverse variance weighted" & nsnp > 2)
  #Only keep Wald Ratio if only one or two SNPs
  res.mr.wald <- subset(res.mr, method == "Wald ratio")
  
  res.mr.all <- data.table::data.table()
  
  ###########################Sensitivity analyses
  for(out in unique(res.mr$outcome)){
    for (pop in unique(res.mr[outcome==out, ancestry])){
      #Flag if the MR Egger intercept is significant
      res.mr.MREgger <- subset(res.mr, outcome==out & method == "MR Egger" & ancestry==pop)
      res.mr.MREgger$pval_fdr <- p.adjust(res.mr.MREgger$egger_intercept_pvalue, method = "fdr")
      MREgger.sig <- subset(res.mr.MREgger, pval_fdr < 0.05)$cluster
      #Look at whether heterogeneity is above threshold
      Het.sig <- subset(res.mr.IVW, outcome==out & I2>0.5 & ancestry==pop)$cluster
      #Flag reverse causation (Steiger filtered IVW has a different direction of effect as IVW)
      Steiger.diff <- res.mr[outcome==out & ancestry==pop & method %in% c("Steiger Inverse variance weighted","Inverse variance weighted"), length(unique(sign(beta)))>1, by=cluster] %>% .[V1==TRUE, cluster]
      
      for (z in unique(res.mr$cluster)){
        tmp.res <- res.mr[cluster==z & outcome==out & ancestry==pop]
        if(nrow(tmp.res)==0) next
        if(any(grepl(tmp.res$method, pattern = "MR_PRESSO"))){
          #Modify the distortion p-value field to have it in numeric
          subset(tmp.res, method == "MR_PRESSO_IVW_Outliers")[, Distortion_pval:=ifelse(Distortion_pval == "<0.001", 1e-4, as.numeric(Distortion_pval))]
          tmp.res[, Distortion_pval:=as.numeric(Distortion_pval)]
          # res.mr$Distortion_pval <- as.numeric(ifelse(subset(res.mr, cluster == z & method == "MR_PRESSO_IVW_Outliers")$Distortion_pval == "<0.001", 1e-4, subset(res.mr, cluster == z & method == "MR_PRESSO_IVW_Outliers")$Distortion_pval))
          beta.sensitivity <- data.frame(MRPRESSO = ifelse(subset(tmp.res, method == "MR_PRESSO_IVW_Outliers")$Distortion_pval<0.05 & !is.na(subset(tmp.res, method == "MR_PRESSO_IVW_Outliers")$Distortion_pval), subset(tmp.res, method == "MR_PRESSO_IVW_Outliers")$beta, subset(tmp.res, method == "MR_PRESSO_IVW_Raw")$beta),
                                         MREgger = ifelse(length(subset(tmp.res, method == "MR Egger")$beta)!=0, subset(tmp.res, method == "MR Egger")$beta, NA),
                                         WeightedMedian = ifelse(length(subset(tmp.res, method == "Weighted median")$beta)!=0, subset(tmp.res, method == "Weighted median")$beta, NA),
                                         Steiger = ifelse(length(subset(tmp.res, method == "Steiger Inverse variance weighted")$beta)!=0, subset(tmp.res, method == "Steiger Inverse variance weighted")$beta, NA))
        }else{
          beta.sensitivity <- data.frame(MREgger = ifelse(length(subset(tmp.res, method == "MR Egger")$beta)!=0, subset(tmp.res, method == "MR Egger")$beta, NA),
                                         WeightedMedian = ifelse(length(subset(tmp.res, method == "Weighted median")$beta)!=0, subset(tmp.res, method == "Weighted median")$beta, NA),
                                         Steiger = ifelse(length(subset(tmp.res, method == "Steiger Inverse variance weighted")$beta)!=0, subset(tmp.res, method == "Steiger Inverse variance weighted")$beta, NA))
        }
        Prop.SameDir <- sum(sign(beta.sensitivity)!=sign(subset(res.mr.IVW, cluster==z & outcome==out & ancestry==pop)$beta), na.rm=TRUE)
        
        #Flag the results that don't have same direction
        res.mr.IVW[cluster==z & outcome==out & ancestry==pop, DiffDirection:=ifelse(Prop.SameDir!=0, TRUE, FALSE)]
      }
      
      #Combine the two files
      res.mr.out <- rbind(res.mr.IVW[outcome==out & ancestry==pop], res.mr.wald[outcome==out & ancestry==pop], fill=TRUE)
      
      #Flag the results that have significant het, pleio
      res.mr.out$FlagPleiotropy <- ifelse(res.mr.out$cluster %in% unique(MREgger.sig), T, F)
      res.mr.out$FlagHeterogeneity <- ifelse(res.mr.out$cluster %in% unique(Het.sig), T, F)
      res.mr.out$FlagSteiger <- ifelse(res.mr.out$cluster %in% unique(Steiger.diff), T, F)
      
      res.mr.all <- rbind(res.mr.all, res.mr.out, fill=TRUE)
    }
  }
  
  #Compute the final ajusted p-value
  res.mr.all$p_value_fdr <- p.adjust(res.mr.all$p_value, method = "fdr")
  res.mr.all[, p_value_plot:=ifelse(p_value_fdr<0.05 & DiffDirection==FALSE & FlagHeterogeneity==FALSE & FlagPleiotropy==FALSE, 0, 2)]
  
  return(res.mr.all)                            
}

function.process.cmMR <- function(res.mr, weighted.mode.sensitivity = F){
  #If no look at Radial filtering, remove it from results
  res.mr <- subset(res.mr, method != "Sign concordance test")
  
  #Agreed not to look at weighted mode
  if(!weighted.mode.sensitivity){
    res.mr <- subset(res.mr, method != "Weighted mode")
  }
  #Subset the results to keep the IVW p-value and effect size if at least 3 snps
  res.mr.IVW <- subset(res.mr, method == "Inverse variance weighted")
  #Only keep Wald Ratio if only one or two SNPs
  res.mr.wald <- subset(res.mr, method == "Wald ratio")
  
  res.mr.all <- data.table::data.table()
  
  ###########################Sensitivity analyses
  for(out in unique(res.mr$outcome)){
    for (pop in unique(res.mr[outcome==out, ancestry])){
      #Flag if the MR Egger intercept is significant
      res.mr.MREgger <- subset(res.mr, outcome==out & method == "MR Egger" & ancestry==pop)
      res.mr.MREgger$pval_fdr <- p.adjust(res.mr.MREgger$egger_intercept_pvalue, method = "fdr")
      MREgger.sig <- subset(res.mr.MREgger, pval_fdr < 0.05)$exposure
      #Look at whether heterogeneity is above threshold
      Het.sig <- subset(res.mr.IVW, outcome==out & I2>0.5 & ancestry==pop)$exposure
      #Flag reverse causation (Steiger filtered IVW has a different direction of effect as IVW)
      Steiger.diff <- res.mr[outcome==out & ancestry==pop & method %in% c("Steiger Inverse variance weighted","Inverse variance weighted"), length(unique(sign(beta)))>1, by=exposure] %>% .[V1==TRUE, exposure]
      
      tmp.res <- res.mr[outcome==out & ancestry==pop]
      if(nrow(tmp.res)==0) next
      
      beta.sensitivity <- data.frame(MREgger = ifelse(length(subset(tmp.res, method == "MR Egger")$beta)!=0, subset(tmp.res, method == "MR Egger")$beta, NA),
                                     WeightedMedian = ifelse(length(subset(tmp.res, method == "Weighted median")$beta)!=0, subset(tmp.res, method == "Weighted median")$beta, NA),
                                     Steiger = ifelse(length(subset(tmp.res, method == "Steiger Inverse variance weighted")$beta)!=0, subset(tmp.res, method == "Steiger Inverse variance weighted")$beta, NA))
      
      Prop.SameDir <- sum(sign(beta.sensitivity)!=sign(subset(res.mr.IVW, outcome==out & ancestry==pop)$beta), na.rm=TRUE)
      
      #Flag the results that don't have same direction
      res.mr.IVW[outcome==out & ancestry==pop, DiffDirection:=ifelse(Prop.SameDir!=0, TRUE, FALSE)]
      
      #Combine the two files
      res.mr.out <- rbind(res.mr.IVW[outcome==out & ancestry==pop], res.mr.wald[outcome==out & ancestry==pop], fill=TRUE)
      
      #Flag the results that have significant het, pleio
      res.mr.out$FlagPleiotropy <- ifelse(res.mr.out$exposure %in% unique(MREgger.sig), T, F)
      res.mr.out$FlagHeterogeneity <- ifelse(res.mr.out$exposure %in% unique(Het.sig), T, F)
      res.mr.out$FlagSteiger <- ifelse(res.mr.out$exposure %in% unique(Steiger.diff), T, F)
      
      res.mr.all <- rbind(res.mr.all, res.mr.out, fill=TRUE)
    }
  }
  
  #Compute the final ajusted p-value
  res.mr.all$p_value_fdr <- p.adjust(res.mr.all$p_value, method = "fdr")
  res.mr.all[, p_value_plot:=ifelse(p_value_fdr<0.05 & DiffDirection==FALSE & FlagHeterogeneity==FALSE & FlagPleiotropy==FALSE, 0, 2)]
  
  return(res.mr.all)                            
}

add_odds_ratios <- function(dt){
  dt$odds_ratio <- exp(dt$beta)
  dt$ci_lower <- exp(dt$beta - 1.96 * dt$standard_error)
  dt$ci_upper <- exp(dt$beta + 1.96 * dt$standard_error)
  return(dt)
}

################################################################################
#--------------------------------- VARIABLES ----------------------------------#
################################################################################
.libPaths(c("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/R/", .libPaths()))
project_folder <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/"
setwd(project_folder)
path_T2DGGI = "/lustre/groups/itg/teams/zeggini/projects/T2D-diamante/T2DGGI_MR/datasets/T2DGGI_bothbuilds/"
path_1kG = "/lustre/groups/itg/shared/referenceData/1kG/EAS-SAS-AMR-EUR-AFR_1kg_v3/"
path_code = "scripts/"
tmp_dir = "tmpdata/"
pathMR = "MR/"

##Dataframe with the different datasets to use
info.datasets <- data.table::as.data.table(readxl::read_excel("neurodegenerative_diseases.xlsx"))

#Number of cases and controls in each of the ancestries (numbers obtained from Kostas)
info.T2DGGI <- data.frame(ancestry = c("AFR", "EAS", "EUR", "AMR", "SAS"),
                          n.cases = c(50251, 88109, 242283, 29375, 16832),
                          n.controls = c(103909, 339395, 1569734, 59368, 33767))

################################################################################
#----------------------------------- MAIN -------------------------------------#
################################################################################
pop="EUR"
api.token <- "d1fe6afcb763"

# Preprocess data
preprocess.data(datasets.dt=info.datasets[-1],
                project.path=pathMR,
                tmp_data=tmp_dir,
                info.t2d=info.T2DGGI,
                t2d.path=path_T2DGGI,
                path.ref=path_1kG)

# Run MR
source("scripts/MR_functions.R")
comorbid.MR(analysis=c("all", "cluster_specific"),
            datasets.dt=info.datasets,
            path.code=path_code,
            ref.bfile=path_1kG)

# Process MR results
analysis="all"
dt <- data.table::data.table()
all.files <- list.files(pathMR)[grepl(paste0("_", analysis, ".txt"), list.files(pathMR))]
dt <- data.table::rbindlist(lapply(paste0(pathMR, all.files), data.table::fread), fill=TRUE)
dt[, `:=`(plt.egger_intercept=NULL, plt.pval=NULL, plt.se=NULL)]
data.table::fwrite(dt, paste0(pathMR, "mr_all_analysis_results.txt"))

#-------------- T2D --> disease direction
dt=data.table::fread(paste0(pathMR, "mr_all_analysis_results.txt"))
processed.dt <- function.processMR(dt[outcome!="t2d"])
processed.dt[, `:=`(egger_intercept_pvalue=NULL, Distortion_pval=NULL, egger_intercept=NULL, egger_intercept_standard_error=NULL)]
unique(processed.dt)[p_value_plot==0] %>% .[, .(outcome, cluster, beta, standard_error, p_value)]
processed.dt[p_value_fdr<0.05, .(outcome, ancestry, cluster, beta, p_value)]
processed.dt[, overlap_null:=ifelse(sign(beta-standard_error)!=sign(beta+standard_error), TRUE, FALSE)]
processed.dt[DiffDirection==F & FlagPleiotropy==F & FlagHeterogeneity==F & FlagSteiger==F & overlap_null==F & p_value<0.05, .(outcome, ancestry, cluster, beta, standard_error, p_value)]

#------------ Add reverse direction to adjust p-value
info.datasets <- as.data.table(readxl::read_excel("neurodegenerative_diseases.xlsx"))
processed.dt <- merge(processed.dt, unique(info.datasets[, .(outcome=TRAIT, disease, CLASS)]), by="outcome", all.x=TRUE)
<<<<<<< HEAD
data.table::fwrite(processed.dt, "all_analysis_results_w_meta_analysis_reverse.tsv")
=======
<<<<<<< HEAD
data.table::fwrite(processed.dt, "MR/all_analysis_results_w_meta_analysis_reverse.tsv")
=======
data.table::fwrite(processed.dt, "all_analysis_results_w_meta_analysis_reverse.tsv")
>>>>>>> 07fd7da2803e167bb59580097f40063296771d84
>>>>>>> d2447c3873220b4c6a3b172ac2b170d5884978bb


processed.dt[ancestry!="Meta_Analysis", p_value_plot:=ifelse(p_value_fdr<0.05 & DiffDirection==FALSE & FlagHeterogeneity==FALSE & FlagPleiotropy==FALSE, 0, 2)]
processed.dt[ancestry=="Meta_Analysis", p_value_plot:=ifelse(p_value_fdr<0.05 & FlagHeterogeneity==FALSE, 0, 2)]
processed.dt[ancestry=="Meta_Analysis" & p_value_fdr<0.05]
processed.dt[p_value_fdr<0.05 & DiffDirection==TRUE]  # no consistent direction of effect across methods
processed.dt[p_value_fdr<0.05 & FlagPleiotropy==TRUE]  # evidence of pleiotropy
processed.dt[p_value_fdr<0.05 & FlagHeterogeneity==TRUE] # evidence of heterogeneity
processed.dt[p_value_fdr<0.05 & FlagSteiger==TRUE] # evidence of reverse causation
processed.dt[p_value_plot==0] # most robust results

# Plot FDR significant results
ggforestplot::forestplot(
  df = processed.dt[outcome!="t2d"],
  name = disease,
  estimate = beta,
  se = standard_error,
  pvalue = p_value_plot,
  psignif = 1,
  colour = cluster,
  xlab = "Odds ratio (95% CI)",
  y.lab = NA, 
  title = "All FDR significant results",
  logodds = TRUE)
ggplot2::ggsave("MR/plots/all_forward_significant.png", dpi=600, height=9.5, width=8.5)

# Output grouping
fwrite(processed.dt[p_value_fdr<0.05, .(outcome, ancestry, cluster, DiffDirection, FlagPleiotropy, FlagHeterogeneity, FlagSteiger)], "ResultsMR/new/all_fdr_significant_sensitivity.csv")
# For pleiotropic cases, look at MR-PRESSO


# Ancestry-specific results plot
result <- fread("ResultsMR/new/all_analysis_results_w_meta_analysis.tsv")
plot.dt <- result[p_value_fdr<0.05 & ancestry!="Meta_Analysis" & outcome %in% c("OP", "depression", "asthma", "scz", "RA", "COPD")]
ggforestplot::forestplot(
  df = plot.dt,
  name = y.axis.name,
  estimate = beta,
  se = standard_error,
  pvalue = p_value_plot,
  psignif = 1,
  colour = cluster,
  xlab = "Odds ratio (95% CI)",
  y.lab = NA, 
  title = "Ancestry-specific FDR significant results",
  logodds = TRUE)
ggplot2::ggsave("ResultsMR/new/plots/ancestry_specific_fdr_significant.png", dpi=600, height=8, width=7)

#-------------- Reverse direction
reverse.dt <- function.processMR(dt[outcome=="t2d"])
reverse.dt[p_value_fdr<0.05]
reverse.dt[p_value_fdr<0.05 & DiffDirection==TRUE]
reverse.dt[p_value_fdr<0.05 & DiffDirection==TRUE & FlagPleiotropy==TRUE]  # evidence of pleiotropy
reverse.dt[p_value_fdr<0.05 & DiffDirection==TRUE & FlagHeterogeneity==TRUE] # evidence of heterogeneity
reverse.dt[p_value_fdr<0.05 & DiffDirection==TRUE & FlagSteiger==TRUE] # evidence of reverse causation
reverse.dt[, y.axis.name:=paste(exposure, ancestry, sep="_")]
info.datasets <- as.data.table(readxl::read_excel("neurodegenerative_diseases.xlsx"))
reverse.dt <- merge(reverse.dt, unique(info.datasets[, .(exposure=TRAIT, disease, CLASS)]), by="exposure", all.x=TRUE)
data.table::fwrite(reverse.dt, "MR/reverse_results.tsv")

ggforestplot::forestplot(
  df = reverse.dt,
  name = disease,
  estimate = beta,
  se = standard_error,
  pvalue = p_value_fdr,
  psignif = 0.05,
  xlab = "Odds ratio (95% CI)",
  y.lab = NA, 
  logodds = TRUE)
ggplot2::ggsave("MR/plots/reverse_all.png", dpi=600, height=5, width=6)

fwrite(reverse.dt[p_value_fdr<0.05, .(outcome, ancestry, cluster, DiffDirection, FlagPleiotropy, FlagHeterogeneity, FlagSteiger)], "ResultsMR/new/reverse_all_fdr_significant_sensitivity.csv")

