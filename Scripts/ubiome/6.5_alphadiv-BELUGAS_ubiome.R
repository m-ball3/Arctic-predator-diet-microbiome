# ------------------------------------------------------------------------------
# COMPUTES AND INTERPRETS ALPHA DIVERSITY METRICS ON UBIOME DATA
# THIS IS THE FIRST STATISTICAL INVESTIGATION 
# 1_rownames_match_ubiome.R, 2_decontam_ubiome.R, 
# 3_replicates_ubiome.R, 4_phyloseq_ubiome.R should all be run before this
## ALL P VALUES REPORTED ARE THE ADJUSTED P!!
# ------------------------------------------------------------------------------

# install.packages(
#   "rbiom",
#   type = "binary",
#   repos = "https://cran.rstudio.com"
# )

## Sets up the Environment and Loads Libraries
library(tidyverse)
library(dplyr)
library(ggpubr)
library(tibble)
library(stringr)
library(phyloseq)
library(car)
library(vegan)
library(rstatix)
library(Hmisc)
library(rbiom)
library(mia) # via bioconductor
library(patchwork)

getwd()
load("./Scripts/12s/rdata/ps.12s.dietdat.Rdata")
load("./Scripts/ubiome/rdata/ubiome.ps.Rdata")

# gets the otu table
asv_mat <- as(otu_table(ps.norep), "matrix")

# ------------------------------------------------------------------------------
# Formats data for downstream analysis
# ------------------------------------------------------------------------------

# formatting for metadata
metadata <- data.frame(sample_data(ps.norep))

class(metadata)

# removes negs and mocks
metadata <- metadata %>% 
  dplyr::filter(Predator == "beluga whale") %>%
  dplyr::filter(Location != "")

# separates beluga samples into stranded and harvested
metadata <- metadata %>%
  dplyr::mutate(
    Predator = dplyr::case_when(
      Predator == "beluga whale" & Location == "Cook Inlet" ~
        "beluga whale - stranded",
      Predator == "beluga whale" ~
        "beluga whale - harvested",
      TRUE ~ as.character(Predator)))

# subsets asv_mat to match metadata
asv_mat <- as.data.frame(asv_mat) %>%
  rownames_to_column(var = "LabID") %>%
  dplyr::filter(LabID %in% metadata$LabID) %>%
  column_to_rownames(var = "LabID")%>%
  as.matrix()

# sets host colors
host_colors <- c(
  "beluga whale - stranded" = "#006769",
  "beluga whale - harvested" = "#00b9bc")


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

# adds alpha_div metrics to the metadata tables
metadata <- metadata %>%
  dplyr::left_join(alpha_div, by = "LabID")

# leftjoin diet alphadiv info to metadata

metadata_12s <- metadata_12s%>%
  dplyr::rename(diet_observed = Observed)%>%
  dplyr::rename(diet_bp = Berger_Parker)%>%
  dplyr::rename(diet_shan = Shannon)


metadata <- metadata %>%
  dplyr::left_join(
    metadata_12s %>%
      dplyr::select(LabID, diet_observed),
    by = "LabID"
  )

# ------------------------------------------------------------------------------
# Richness
# ------------------------------------------------------------------------------

# Robbins
## the ratio of singletons to total taxa


# Observed 
## the number of ASVs present

hist(metadata$Observed)

## wondering if I should run a Kruskal-Wallis test to test for actual differences here

# test for normalcy
norm <- shapiro.test(metadata$Observed)
norm # p-value = 1.755e-06 (significant - not normally distributed)

# test homogeneity of variance FOR HOST
#?leveneTest()
var <- leveneTest(Observed ~ Predator, metadata)
var # p-value = 4.613e-08 (significant - non-homonegeous variance)
# Does not meet assumptions for parametric tests

# tests for correlations between library depth and observed richness
cor.test(
  metadata$Observed,
  metadata$n_reads,
  method = "spearman",
  exact = FALSE
)

ggplot(metadata, aes(x = n_reads, y = Observed, color = Predator)) +
  geom_point(alpha = 0.75) +
  scale_x_log10() +
  theme_classic() +
  labs(
    x = "Retained reads per sample (log10 scale)",
    y = "Observed ASVs"
  )

# p-value = 0.5969; though there is a slightly positive trend, there is no evidence
# that the read depth is highly correlated with the observed richness
### interpretation = it's okay not to rarefy (which I don't want to do anyway!)



# BY PREDATOR----------------------------------------------------------------------------
# Kruskall-Wallis test
obs_test_host <- kruskal.test(Observed.x ~ Predator, data = metadata)
obs_test_host #  p-value = 1.472e-08 (significant)

# Dunn test to determine which groups are significantly different
#?dunn_test()
obs_dunn_results_host <- metadata %>%
  dunn_test(
    Observed.x ~ Predator,
    p.adjust.method = "hochberg"
  )
obs_dunn_results_host

# Add x- and y-coordinates for the comparison brackets
obs_dunn_plot_host <- obs_dunn_results_host %>%
  add_xy_position(x = "Predator")

# Inspect the table used for plotting
obs_dunn_plot_host

# Box-and-whisker plot, with individual samples overlaid
# BY PREDATOR
obs_plot_host <- ggplot(
  metadata,
  aes(x = Predator, y = Observed.x, fill = Predator)
) +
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
    y = "Number of ASVs per sample",
    title = "Number of distinct microbial taxa observed"
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  theme_classic() +
  theme(legend.position = "none")

obs_plot_host&
  theme(
    text = element_text(size = 24),
    axis.title = element_text(size = 24),
    axis.text = element_text(size = 22),
    plot.title = element_text(size = 26),
    plot.subtitle = element_text(size = 20),
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22)
  )

ggsave(
  "Deliverables/ubiome/alphadiv/OBS_ps.norep-stranded-harvested-belugas.png",
  plot = obs_plot_host,
  width = 5,
  height = 3,
  units = "in",
  dpi = 300)



# Matching text settings for the two MAIN plots only
main_text_theme <- theme(
  text = element_text(size = 24),
  axis.title = element_text(size = 24),
  axis.text = element_text(size = 22),
  plot.title = element_text(size = 26),
  plot.subtitle = element_text(size = 20),
  legend.title = element_text(size = 22),
  legend.text = element_text(size = 22)
)

# Apply and save the theme to each main plot
obs_plot_host <- obs_plot_host + main_text_theme
p_source_main <- p_source_main + main_text_theme

# Rebuild the inset plot, keeping its smaller text unchanged
p_beluga_inset <- p_source_main +
  patchwork::inset_element(
    p_location_inset,
    left = 0,
    bottom = 0,
    right = .55,
    top = 0.32,
    align_to = "panel",
    on_top = TRUE)

# Combine WITHOUT applying another global text theme
plots <- obs_plot_host | p_beluga_inset

plots

ggsave(
  "Deliverables/ubiome/belugas/OBS_ps.norep-stranded-harvested-belugasPLUS_betadiv_belugas_inset.png",
  plot = plots,
  width = 20,
  height = 7,
  units = "in",
  dpi = 300)

## PATCHWORK
plots <- obs_plot_host | p_beluga_inset
plots <- plots&theme(
  text = element_text(size = 24),
  axis.title = element_text(size = 24),
  axis.text = element_text(size = 22),
  plot.title = element_text(size = 26),
  plot.subtitle = element_text(size = 20),
  legend.title = element_text(size = 22),
  legend.text = element_text(size = 22)
)

ggsave(
  "Deliverables/ubiome/belugas/OBS_ps.norep-stranded-harvested-belugasPLUS_betadiv_belugas_inset.png",
  plot = plots,
  width = 20,
  height = 6,
  units = "in",
  dpi = 300)
