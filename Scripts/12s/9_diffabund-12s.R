# ------------------------------------------------------------------------------
# COMPUTES AND INTERPRETS DIFFERENTIAL ABUNDANCE METRICS ON UBIOME DATA
# THIS IS THE SECOND STATISTICAL INVESTIGATION 
# 1_rownames_match_ubiome.R, 2_decontam_ubiome.R, 
# 3_replicates_ubiome.R, 4_phyloseq_ubiome.R should all be run before this
# ------------------------------------------------------------------------------
## radEmu: Using Relative Abundance Data to Estimate of Multiplicative Differences in Mean Absolute Abundance

# sets up the environment
library(radEmu) 
library(phyloseq)
library(tidyverse)
library(patchwork)

# pulls up the tutorial vignettes for radEmu
??radEmu

# loads in the data
load("./Scripts/12s/rdata/ps.12s.dietdat.Rdata")

# ------------------------------------------------------------------------------
# FORMATS PS OBJECT TO REMOVE SAMPLES WITH 0 SUMS IN THE OTU TABLE AND NAS IN RELEVANT COVARIATE COLUMNS
# ------------------------------------------------------------------------------
# Inspect sample counts before filtering
phyloseq::nsamples(ps.12s.merged)

# Extract metadata as a plain data frame, ordered by phyloseq sample names
meta <- data.frame(sample_data(ps.12s.merged)) %>%
  tibble::rownames_to_column("samp") %>%
  dplyr::arrange(match(samp, sample_names(ps.12s.merged)))

# Define samples to retain
keep_samples <- (
  phyloseq::sample_sums(ps.12s.merged) > 0 &
    !is.na(meta$Sample_type) &
    !is.na(meta$Predator)
)

# Verify alignment before pruning
stopifnot(
  identical(meta$samp, sample_names(ps.12s.merged)),
  length(keep_samples) == phyloseq::nsamples(ps.12s.merged)
)

# Apply all filters simultaneously
ps.12s.merged <- prune_samples(keep_samples, ps.12s.merged)

# Remove any ASVs that now have zero abundance across all retained samples
ps.12s.merged <- prune_taxa(
  phyloseq::taxa_sums(ps.12s.merged) > 0,
  ps.12s.merged
)

# Confirm outcome
phyloseq::nsamples(ps.12s.merged)
phyloseq::ntaxa(ps.12s.merged)

# ------------------------------------------------------------------------------
# CREATE READABLE ASV LABELS FOR radEmu PLOTS
# ------------------------------------------------------------------------------

# Preserve the actual ASV IDs used by the phyloseq object / radEmu model.
# Do NOT do: colnames(asv_mat) <- tax_table(ps.major)$Class
# Classes repeat across multiple ASVs and are not unique identifiers.

tax_df <- as.data.frame(phyloseq::tax_table(ps.12s.merged)) %>%
  tibble::rownames_to_column("category") %>%
  dplyr::mutate(
    category = as.character(category),
    
    ASV_short = dplyr::case_when(
      grepl("^ASV[0-9]+$", category) ~ category,
      TRUE ~ substr(category, 1, 12)
    ),
    
    cat_small = dplyr::case_when(
      !is.na(Species) &
        Species != "" &
        !tolower(Species) %in% c(
          "na", "unknown", "unclassified", "uncultured"
        ) ~ paste0("s__ ", Species, " | ", ASV_short),
      
      !is.na(Genus) &
        Genus != "" &
        !tolower(Genus) %in% c(
          "na", "unknown", "unclassified", "uncultured"
        ) ~ paste0("g__ ", Genus, " | ", ASV_short),
      
      !is.na(Family) &
        Family != "" &
        !tolower(Family) %in% c(
          "na", "unknown", "unclassified", "uncultured"
        ) ~ paste0("f__ ", Family, " | ", ASV_short),
      
      !is.na(Order) &
        Order != "" &
        !tolower(Order) %in% c(
          "na", "unknown", "unclassified", "uncultured"
        ) ~ paste0("o__ ", Order, " | ", ASV_short),
      
      !is.na(Class) &
        Class != "" &
        !tolower(Class) %in% c(
          "na", "unknown", "unclassified", "uncultured"
        ) ~ paste0("c__ ", Class, " | ", ASV_short),
      
      !is.na(Phylum) &
        Phylum != "" &
        Phylum != "" &
        !tolower(Phylum) %in% c(
          "na", "unknown", "unclassified", "uncultured"
        ) ~ paste0("p__ ", Phylum, " | ", ASV_short),
      
      TRUE ~ paste0("Unclassified | ", ASV_short)
    )
  ) %>%
  dplyr::select(category, cat_small)


# ---------------------------------------------------------------------------------------
# MODELING
# ---------------------------------------------------------------------------------------

# FITTING A MODEL FOR PREDATOR---------------------------------------------------------------

# sets the predator groups as factors
## beluga whale is the reference group in this case (change the order in levels to  change this)
phyloseq::sample_data(ps.12s.merged)$Predator <- factor(phyloseq::sample_data(ps.12s.merged)$Predator, levels = c("beluga whale","bearded seal", "ringed seal"))

# Fit the seasonal radEmu model once
ch_fit <- emuFit(
  formula = ~ Predator,
  Y = ps.12s.merged,
  run_score_tests = FALSE
)

# Identify which model-matrix columns are season contrasts
Predator_meta <- data.frame(phyloseq::sample_data(ps.12s.merged))

X_Predator <- model.matrix(
  ~ Predator,
  data = Predator_meta
)

Predator_k <- grep("^Predator", colnames(X_Predator))

# Specify every predator-coefficient × ASV test
test_kj_Predator <- expand.grid(
  k = Predator_k,
  j = seq_len(phyloseq::ntaxa(ps.12s.merged))
)

# Run score tests using the model fit

## when this runs, we get some convergence messages. 
## the first constraint sandwich algorithm for estimation did not converge, 
## so it tried an augmented Lagrangian algorith. This also did not converge. 
### it retried the Lagrangian with a smaller penalty score (tau) and a larger inner maxit (?)
## this can happen either because
# (A) sparse ASVs - taxa with many 0 counts or low prevalence
# (B) high separation by parameter (ASVs that occur in one predator do not occur in another)
# (C) small/imbalanced parameter sample sizes
# (D) high dimension in the model that the data cannot balance (small sample size, many parameters?)

test_all_Predator <- emuFit(
  formula = ~ Predator,
  Y = ps.12s.merged,
  B = ch_fit$B,
  run_score_tests = TRUE,
  test_kj = test_kj_Predator
)

test_all_Predator

# plots
p1 <- plot(
  ch_fit,
  taxon_names = tax_df,
  display_taxon_names = TRUE
)$plots

p1

p2 <- plot(
  test_all_Predator,
  taxon_names = tax_df, 
  display_taxon_names = TRUE)$plots
p2

# SAVES PLOTS--------------------------------------------------------------------------

# Generate the radEmu plot list
p2 <- plot(
  test_all_Predator,
  taxon_names = tax_df,
  display_taxon_names = TRUE
)$plots

# Check the plot names and confirm there are three
names(p2)
length(p2)

# Combine all plots into one horizontal figure
Predator_plot_panels <- patchwork::wrap_plots(
  p2,
  ncol = 1
)

# View in RStudio
Predator_plot_panels <- Predator_plot_panels&
  theme(
    text = element_text(size = 24),
    axis.title = element_text(size = 24),
    axis.text = element_text(size = 22),
    plot.title = element_text(size = 25),
    plot.subtitle = element_text(size = 21),
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 21)
  )

# Save as a high-resolution presentation/publication figure
ggsave(
  filename = "Deliverables/12S/diffabund/pod_radEmu_panels.png",
  plot = Predator_plot_panels,
  width = 20,
  height = 15,
  units = "in",
  dpi = 300,
  bg = "white"
)




# # FITTING A MODEL FOR POD---------------------------------------------------------------
# 
# # sets the season groups as factors
# ## beluga whale is the reference group in this case (change the order in levels to  change this)
# phyloseq::sample_data(ps.16s.major)$pod_from_id<- factor(phyloseq::sample_data(ps.16s.major)$pod_from_id, levels = c("J","K", "L"))
# 
# # Fit the seasonal radEmu model once
# ch_fit_pod <- emuFit(
#   formula = ~ pod_from_id,
#   Y = ps.16s.major,
#   run_score_tests = FALSE
# )
# 
# # Identify which model-matrix columns are season contrasts
# pod_meta <- data.frame(phyloseq::sample_data(ps.16s.major))
# 
# X_pod <- model.matrix(
#   ~ pod_from_id,
#   data = pod_meta
# )
# 
# pod_k <- grep("^pod_from_id", colnames(X_pod))
# 
# # Specify every season-coefficient × ASV test
# test_kj_pod <- expand.grid(
#   k = pod_k,
#   j = seq_len(phyloseq::ntaxa(ps.16s.major))
# )
# 
# # Run score tests using the model fit
# test_all_pod <- emuFit(
#   formula = ~ pod_from_id,
#   Y = ps.16s.major,
#   B = ch_fit_pod$B,
#   run_score_tests = TRUE,
#   test_kj = test_kj_pod
# )
# 
# test_all_pod
# 
# # plots
# p1 <- plot(
#   ch_fit_pod,
#   taxon_names = tax_df,
#   display_taxon_names = TRUE
# )$plots
# 
# p1
# 
# p2 <- plot(
#   test_all_pod,
#   taxon_names = tax_df, 
#   display_taxon_names = TRUE)$plots
# p2
# 
# # SAVES PLOTS--------------------------------------------------------------------------
# library(patchwork)
# 
# # Generate the radEmu plot list
# p2 <- plot(
#   test_all_pod,
#   taxon_names = tax_df,
#   display_taxon_names = TRUE
# )$plots
# 
# # Check the plot names and confirm there are three
# names(p2)
# length(p2)
# 
# # Combine all plots into one horizontal figure
# pod_plot_panels <- patchwork::wrap_plots(
#   p2,
#   ncol = 1
# )
# 
# # View in RStudio
# pod_plot_panels <- pod_plot_panels&
#   theme(
#     text = element_text(size = 24),
#     axis.title = element_text(size = 24),
#     axis.text = element_text(size = 22),
#     plot.title = element_text(size = 25),
#     plot.subtitle = element_text(size = 21),
#     legend.title = element_text(size = 22),
#     legend.text = element_text(size = 21)
#   )
# 
# # Save as a high-resolution presentation/publication figure
# ggsave(
#   filename = "Deliverables/12S/diffabund/radEmu_panels.png",
#   plot = pod_plot_panels,
#   width = 20,
#   height = 15,
#   units = "in",
#   dpi = 300,
#   bg = "white"
# )

getwd()
save.image(
  file = "./Scripts/12s/rdata/12s-radEmu_workspace.RData"
)
