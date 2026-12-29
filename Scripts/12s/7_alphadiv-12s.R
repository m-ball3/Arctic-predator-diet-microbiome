# ------------------------------------------------------------------------------
# COMPUTES AND INTERPRETS ALPHA DIVERSITY METRICS ON 12s DATA
# THIS IS THE FIRST STATISTICAL INVESTIGATION 
# 1_rownames_match_ubiome.R, 2_decontam_ubiome.R, 
# 3_replicates_ubiome.R, 4_phyloseq_ubiome.R should all be run before this
# ------------------------------------------------------------------------------

# install.packages(
#   "rbiom",
#   type = "binary",
#   repos = "https://cran.rstudio.com"
# )

## Sets up the Environment and Loads Libraries
library(tidyverse)
library(dplyr)
library(tibble)
library(stringr)
library(phyloseq)
library(Hmisc)
library(rbiom)
library(mia) # via bioconductor

getwd()
load("./Scripts/ubiome/rdata/ubiome.ps-major.Rdata")

# ------------------------------------------------------------------------------
# Formats data for downstream analysis
# ------------------------------------------------------------------------------
metadata <- data.frame(sample_data(ps.major))

metadata <- metadata %>%
  dplyr::filter(Predator != "fin whale")

class(metadata)

# gets the otu table
asv_mat <- as(otu_table(ps.major), "matrix")

asv_mat <- as.data.frame(asv_mat) %>% 
  rownames_to_column(var = "row_id") %>% 
  dplyr::filter(!row_id %in% c("WADE-003-150-A", "WADE-003-150-B")) %>% 
  column_to_rownames(var = "row_id")


# ------------------------------------------------------------------------------
# Richness
# ------------------------------------------------------------------------------

# Robbins
## the ratio of singletons to total taxa

# ------------------------------------------------------------------------------
# Gets richness, dominance, and information metrics for alpha diversity
# ------------------------------------------------------------------------------

alpha_div <- data.frame(
  LabID = rownames(asv_mat),
  
  # Observed ASV richness
  Observed = rowSums(asv_mat > 0),
  
  # Berger-Parker dominance: dominant ASV reads / total sample reads
  Berger_Parker = apply(asv_mat, 1, max) / rowSums(asv_mat),
  
  # Shannon diversity
  Shannon = vegan::diversity(asv_mat, index = "shannon"),
  
  # Useful QC covariate
  n_reads = rowSums(asv_mat),
  
  row.names = NULL
)


# gets the otu table
asv_mat <- as(otu_table(ps.major), "matrix")

asv_mat <- as.data.frame(asv_mat) %>% 
  rownames_to_column(var = "row_id") %>% 
  dplyr::filter(!row_id %in% c("WADE-003-150-A", "WADE-003-150-B")) %>% 
  column_to_rownames(var = "row_id")


# Number of observed ASVs per sample
n_asvs <- rowSums(asv_mat > 0)

# Optional: data frame with sample IDs
asv_per_sample <- data.frame(
  LabID = names(n_asvs),
  n_ASVs = unname(n_asvs),
  row.names = NULL
)

asv_per_sample
hist(asv_per_sample$n_ASVs)

# Adds the observed features to the metadata table by LabID
metadata <- as.data.frame(dplyr::left_join(metadata, asv_per_sample, by= "LabID"))
metadata$Predator# adds alpha_div metrics to the metadata tables
metadata <- metadata %>%
  dplyr::left_join(alpha_div, by = "LabID")

# BY PREDATOR----------------------------------------------------------------------------
# Kruskall-Wallis test
obs_test_host <- kruskal.test(Observed ~ Predator, data = metadata)
obs_test_host #  p-value = 1.472e-08 (significant)

# Dunn test to determine which groups are significantly different
#?dunn_test()
obs_dunn_results_host <- metadata %>%
  dunn_test(
    Observed ~ Predator,
    p.adjust.method = "hochberg"
  )
obs_dunn_results_host

# Add x- and y-coordinates for the comparison brackets
obs_dunn_plot_host <- obs_dunn_results_host %>%
  add_xy_position(x = "Predator")

# Inspect the table used for plotting
obs_dunn_plot_host

host_colors <- c(
  "bearded seal" = "#74C476",
  "beluga whale" = "darkturquoise", 
  "ringed seal"  = "#542788")


# Box-and-whisker plot, with individual samples overlaid
obs_plot <- ggplot(metadata, aes(x = Predator, y = Observed, fill = Predator)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.8) +
  stat_pvalue_manual(
    obs_dunn_plot_host,
    label = "p.adj.signif",
    hide.ns = TRUE,
    tip.length = 0.01
  ) +
  scale_fill_manual(
    values = host_colors,
    drop = FALSE,
    na.value = "grey70"
  )+
  labs(
    x = "Host",
    y = "Number of taxa per sample",
    title = "Number of distinct fish taxa observed"
  ) +
  theme_classic() +
  theme(legend.position = "none")

obs_plot&
  theme(
    text = element_text(size = 36),
    axis.title = element_text(size = 36),
    axis.text = element_text(size = 34),
    plot.title = element_text(size = 36),
    legend.title = element_text(size = 34),
    legend.text = element_text(size = 34))


ggsave(
  "Deliverables/12S/alphadiv/OBS_host-ps.norep.png",
  plot = obs_plot,
  width = 8,
  height = 3,
  units = "in",
  dpi = 300)
