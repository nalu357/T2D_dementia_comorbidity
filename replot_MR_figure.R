setwd("/Users/ald73/Library/CloudStorage/OneDrive-UniversityofCambridge/ITG/T2D_dementia")
library(data.table)
library(ggplot2)
library(dplyr)

mr <- as.data.table(readxl::read_excel("Archit_files/Sent_29_01_2026/MR/MR_results_table.xlsx"))
mr[, fdr:=as.numeric(`FDR Pval`)]
plot_data <- mr[!`Gene Name` %in% c("ZNF180", "TMEM219", "ASPHD1")]

mr_long <- plot_data[, .(
  MR_beta = Beta,
  OR = exp(Beta),
  CI_lower = exp(Beta - 1.96 * SE),
  CI_upper = exp(Beta + 1.96 * SE),
  tissue = Tissue,
  trait = Disease,
  label = paste0(`Gene Name`, " (", `Genetic Instrument (rsID)`, ")"),
  gene = `Gene Name`,
  dataset = Dataset
)]

# 1. CREATE TISSUE GROUPS
# We create a new column 'tissue_group' to consolidate the names
mr_long <- mr_long %>%
  mutate(tissue_group = case_when(
    # Combine Brains
    #dataset %in% c("Brain cortex", "Brain frontal cortex") ~ "Brain cortex",
    # Combine Brains
    tissue == "Brain - Excitatory Neurons" ~ "Excitatory neurons",
    # Combine Brains
    tissue =="Brain - Oligodendrocytes" ~ "Oligodendrocytes",
    # Combine Adipose
    tissue %in% c("Adipose Tissue", "Adipose subcuteneous") ~ "Adipose subcutaneous",
    # Keep everything else as it was
    TRUE ~ tissue
  ))

## Add dementia subtype annotation
mr_long <- mr_long %>%
  mutate(
    dementia_subtype = case_when(
      gene %in% c("CRY2") ~ "AD",
      gene %in% c("DOC2A", "HIRIP3", "INO80E", "TAOK2") ~ "LBD",
      TRUE ~ "Other"
    )
  ) %>%
  filter(dementia_subtype != "Other")

# 2. DEFINE PALETTE
# Since we have fewer groups now, we can likely use the standard color-blind palette
# or a standard R palette. 
# If you still have >8 groups, we keep the interpolation logic:
n_colors <- length(unique(mr_long$tissue_group))
cb_palette <- c("#E69F00", "darkgrey", "#009E73", "#F0E442", 
                "#56B4E9", "#D55E00", "#0072B2", "#CC79A7", "#333333")
cb_palette <- c(
  "#0072B2", # blue
  "#009E73", # bluish green
  "#D55E00", # vermillion
  "#CC79A7", # reddish purple
  "#56B4E9", # sky blue
  "#E69F00", # orange
  "#332288", # dark blue
  "#117733", # dark green
  "#882255", # wine
  "#999933"  # olive
)
final_palette <- colorRampPalette(cb_palette)(n_colors)

# Make gene order explicit
gene_levels <- rev(sort(unique(as.character(mr_long$gene))))

mr_long$gene <- factor(mr_long$gene, levels = gene_levels)

# Positions for horizontal separator lines
hline_positions <- seq(1.5, length(gene_levels) - 0.5, by = 1)

mr_long <- mr_long[!(gene == "INO80E" & dataset == "Meta-brain eQTL")]

# 3. PLOT
p <- ggplot(mr_long, aes(x = OR, y = gene,
                         color = tissue_group, shape = trait)) + # Changed color to tissue_group
  geom_point(size = 3, position = position_dodge(width = 0.7)) +
  geom_hline(yintercept = hline_positions, color = "darkgrey", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                 height = 0.2, position = position_dodge(width = 0.7)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
  scale_color_manual(values = final_palette) + 
  labs(
    x = "OR (95% CI)",
    y = "",
    color = "Tissue", # Updated legend title
    shape = "Outcome Trait",
    title = ""
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.justification = "center",
    legend.box.justification = "cenetr",
    legend.margin = margin(t = 0, r = 0, b = 0, l = -90, unit = "pt"),
    legend.text  = element_text(size = 12),
    
    # --- THIS LINE ITALICIZES THE GENE NAMES ---
    axis.text.y = element_text(size = 12, face = "italic") 
    # -------------------------------------------
  ) +
  guides(
    color = guide_legend(nrow = 3, byrow = TRUE), 
    shape = guide_legend(nrow = 1)
  ) +
  scale_x_log10()

print(p)

ggsave("paper/Figures/MR_forest_plot.jpg", plot = p, width =11, height = 6.5, dpi=600)

mr_long_facet <- mr_long %>%
  mutate(
    dementia_subtype = factor(dementia_subtype, levels = c("AD", "LBD")),
    gene = factor(gene, levels = rev(unique(gene[order(dementia_subtype, gene)])))
  )

p_facet <- ggplot(mr_long_facet, aes(x = OR, y = gene,
                                     color = tissue_group, shape = trait)) +
  geom_point(size = 3, position = position_dodge(width = 0.7)) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                 height = 0.2, position = position_dodge(width = 0.7)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
  facet_grid(dementia_subtype ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = final_palette) +
  scale_x_log10() +
  labs(
    x = "OR (95% CI)",
    y = "",
    color = "Tissue",
    shape = "Outcome trait"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    strip.text.y = element_text(size = 13, face = "bold"),
    axis.text.y = element_text(size = 12, face = "italic")
  ) +
  guides(
    color = guide_legend(nrow = 3, byrow = TRUE),
    shape = guide_legend(nrow = 1)
  )

print(p_facet)

ggsave("paper/Figures/MR_forest_plot_facet.jpg",
       plot = p_facet, width = 11, height = 6.5, dpi = 600)
