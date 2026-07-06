.libPaths(c("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/R", .libPaths()))
setwd("/lustre/groups/itg/teams/zeggini/projects/AD_T2D/")
library(data.table)
library(dplyr)
library(ggplot2)
library(ggforestplot)

dt <- fread("MR/mr_all_analysis_results.txt")
dt[method=="Inverse variance weighted", pval_fdr:=p.adjust(p_value, method="fdr")]
dt[exposure=="t2d", exposure:="T2D"]
dt[outcome=="t2d", outcome:="T2D"]
fwrite(dt, "MR/mr_all_analysis_results.txt")

plot_dt <- as_tibble(dt) |>
  filter(exposure != outcome,!is.na(beta),!is.na(standard_error))

ivw <- plot_dt |>
  filter(method=="Inverse variance weighted") |>
  mutate(comparison=factor(paste(exposure,"\u2192",outcome),
                           levels=paste(exposure,"\u2192",outcome)[order(beta)]))

ggforestplot::forestplot(
  df=ivw,
  name=comparison,
  estimate=beta,
  se=standard_error,
  pvalue=pval_fdr,
  logodds=TRUE,
  psignif=0.05,
  xlab="Odds ratio (95% CI)"
)+
  geom_vline(xintercept=1,linetype=2)+
  theme_bw() +
  ggplot2::theme(axis.text=element_text(size=12))

ggsave("MR/plot_ivw_bidirectinal.png")
