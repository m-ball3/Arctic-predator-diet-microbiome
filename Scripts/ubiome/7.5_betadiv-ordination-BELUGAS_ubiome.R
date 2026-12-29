# ------------------------------------------------------------------------------
# COMPUTES AND INTERPRETS BETA DIVERSITY METRICS ON UBIOME DATA FOR BELUGAS
# THIS IS THE SECOND STATISTICAL INVESTIGATION 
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

head(rownames(asv_mat))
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

# Adds a column identifying Cook Inlet animals as stranded
# and all other locations as harvested
metadata <- metadata %>%
  mutate(sample_source = if_else(
    Location == "Cook Inlet", "Stranded",
    "Harvested"))

# Combines Scammon Bay and Hooper Bay; preserves all other locations
metadata <- metadata %>%
  mutate(Location = if_else(
    Location %in% c("Scammon Bay", "Hooper Bay"),
    "Scammon/Hooper Bay",
    Location))

# fixes Utqiagvik
metadata <- metadata %>%
  mutate(Location = if_else(
    Location %in% "Utqia?vik",
    "Utqiagvik",
    Location))

# subsets asv_mat to match metadata

asv_mat <- as.data.frame(asv_mat) %>%
  rownames_to_column(var = "LabID") %>%
  dplyr::filter(LabID %in% metadata$LabID) %>%
  column_to_rownames(var = "LabID")%>%
  as.matrix()

# ------------------------------------------------------------------------------
# Aitchison Distances
# ------------------------------------------------------------------------------
# # STATS : AITCHISON PERMANOVA ON RELATIVE ABUNDANCES 
# # NOT RAREFIED; USED CLR METHOD PER GLOOR ET AL., 2017
# FROM WIKIPEDIA: The null hypothesis states that the centroids (averages) and/or the dispersion (spread) of the groups are equivalent in the multivariate space.
## H0 - there is no difference in the pre samples vs post samples
## HA - there is a difference in the pre samples vs post samples

# Robust Aitchison distance
## Robust method only log-ratio tranforms non-zeros
## thus, avoiding the need to create data + 1 
### therefore, it avoids biasing by creating "pseudocounts"
robust_aitch_dist <- vegdist(asv_mat, method = "robust.aitchison")

metadata <- metadata%>%
  dplyr::arrange(match(LabID, labels(robust_aitch_dist)))

stopifnot(identical(metadata$LabID, labels(robust_aitch_dist)))

# Run the PERMANOVA-------------------------------------------------------------

# BY LOCATION
permanova_aitch <- adonis2(robust_aitch_dist ~ Location, 
                                data = metadata, 
                                permutations = 999)

print(permanova_aitch) # p-value = 0.001

pairwise_permanova <- function(dist_obj, metadata, group_var,
                               sample_id = "LabID",
                               permutations = 999,
                               p_adjust = "BH") {
  
  # Ensure metadata and distance labels are identically ordered
  metadata <- metadata %>%
    dplyr::filter(.data[[sample_id]] %in% labels(dist_obj)) %>%
    dplyr::arrange(match(.data[[sample_id]], labels(dist_obj)))
  
  stopifnot(identical(metadata[[sample_id]], labels(dist_obj)))
  
  groups <- sort(unique(metadata[[group_var]]))
  pairs <- combn(groups, 2, simplify = FALSE)
  
  purrr::map_dfr(pairs, function(pair) {
    
    meta_sub <- metadata %>%
      dplyr::filter(.data[[group_var]] %in% pair)
    
    dist_sub <- as.dist(
      as.matrix(dist_obj)[meta_sub[[sample_id]], meta_sub[[sample_id]]]
    )
    
    model <- vegan::adonis2(
      dist_sub ~ group,
      data = data.frame(group = meta_sub[[group_var]]),
      permutations = permutations
    )
    
    tibble::tibble(
      group1 = pair[1],
      group2 = pair[2],
      n1 = sum(meta_sub[[group_var]] == pair[1]),
      n2 = sum(meta_sub[[group_var]] == pair[2]),
      pseudo_F = model$F[1],
      R2 = model$R2[1],
      p = model$`Pr(>F)`[1]
    )
  }) %>%
    dplyr::mutate(
      p_BH = p.adjust(p, method = p_adjust),
      significance = dplyr::case_when(
        p_BH < 0.001 ~ "***",
        p_BH < 0.01 ~ "**",
        p_BH < 0.05 ~ "*",
        TRUE ~ "ns"
      )
    ) %>%
    dplyr::arrange(p_BH, p)
}


set.seed(123)

pairwise_aitch <- pairwise_permanova(
  dist_obj = robust_aitch_dist,
  metadata = metadata,
  group_var = "Location",
  sample_id = "LabID",
  permutations = 9999,
  p_adjust = "BH"
)

pairwise_aitch


# # Host palette: retains your established ggplot default host colors
location_colors <- c(
  "Cook Inlet"  = "#006769",  
  "Nome"        = "deepskyblue",  
  "Scammon/Hooper Bay" = "blueviolet", 
  "Utqiagvik"   = "palevioletred",  
  "Kotzebue"    = "tan"  
)



# ------------------------------------------------------------------------------
# FUNCTION: CREATE PCoA SCORES FROM A DISTANCE MATRIX
# ------------------------------------------------------------------------------

make_pcoa_df <- function(dist_obj, metadata_df, grouping_var, sample_id = "LabID") {
  
  # Make sample ID a plain character vector
  metadata_df <- metadata_df %>%
    dplyr::mutate(
      "{sample_id}" := as.character(.data[[sample_id]])
    ) %>%
    dplyr::filter(.data[[sample_id]] %in% labels(dist_obj)) %>%
    dplyr::arrange(match(.data[[sample_id]], labels(dist_obj)))
  
  # Ensure exact alignment between metadata and distance labels
  stopifnot(
    identical(
      as.character(metadata_df[[sample_id]]),
      labels(dist_obj)
    )
  )
  
  # PCoA / classical multidimensional scaling
  # add = TRUE applies a correction if the distance produces negative eigenvalues.
  pcoa_out <- cmdscale(
    dist_obj,
    k = 2,
    eig = TRUE,
    add = TRUE
  )
  
  # Calculate explained variation from positive eigenvalues only.
  eig_positive <- pcoa_out$eig[pcoa_out$eig > 0]
  
  axis1_pct <- round(
    100 * eig_positive[1] / sum(eig_positive),
    1
  )
  
  axis2_pct <- round(
    100 * eig_positive[2] / sum(eig_positive),
    1
  )
  
  # Construct an ordination data frame and join relevant metadata.
  pcoa_df <- as.data.frame(pcoa_out$points) %>%
    tibble::rownames_to_column(var = sample_id) %>%
    dplyr::rename(
      PCoA1 = V1,
      PCoA2 = V2
    ) %>%
    dplyr::left_join(
      metadata_df,
      by = sample_id
    )
  
  list(
    data = pcoa_df,
    axis1_pct = axis1_pct,
    axis2_pct = axis2_pct,
    grouping_var = grouping_var
  )
}

# ------------------------------------------------------------------------------
# FUNCTION: CREATE A PCoA PLOT
# ------------------------------------------------------------------------------

plot_pcoa <- function(
    pcoa_list,
    grouping_var,
    colors,
    legend_title,
    title,
    subtitle = NULL,
    ellipse = TRUE
) {
  
  grouping_var <- rlang::ensym(grouping_var)
  
  p <- ggplot(
    pcoa_list$data,
    aes(
      x = PCoA1,
      y = PCoA2,
      fill = !!grouping_var
    )
  )
  
  # Ellipses require at least three samples per group. They are descriptive only.
  if (ellipse) {
    p <- p +
      stat_ellipse(
        aes(colour = !!grouping_var),
        type = "t",
        level = 0.95,
        linewidth = 0.7,
        show.legend = FALSE
      )
  }
  
  p +
    geom_point(
      shape = 21,
      colour = "black",
      stroke = 0.35,
      size = 3,
      alpha = 0.85
    ) +
    scale_fill_manual(
      values = colors,
      drop = FALSE,
      na.value = "grey70"
    ) +
    scale_colour_manual(
      values = colors,
      drop = FALSE,
      na.value = "grey70"
    ) +
    labs(
      x = paste0("PCoA 1 (", pcoa_list$axis1_pct, "%)"),
      y = paste0("PCoA 2 (", pcoa_list$axis2_pct, "%)"),
      fill = legend_title,
      title = title,
      subtitle = subtitle
    ) +
    theme_classic() +
    theme(
      legend.position = "bottom",
      panel.grid = element_blank()
    )
}

# ==============================================================================
# PCoA BY HOST
# ==============================================================================

# metadata is already aligned to robust_aitch_dist after your stopifnot above.
# Re-align defensively in case you re-ran earlier chunks out of order.

metadata_pcoa <- metadata %>%
  dplyr::filter(LabID %in% labels(robust_aitch_dist)) %>%
  dplyr::mutate(
    LabID = as.character(LabID),
    Location = factor(
      Location,
      levels = c("Cook Inlet", "Nome", "Scammon/Hooper Bay", "Utqiagvik", "Kotzebue")
    )
  ) %>%
  dplyr::arrange(match(LabID, labels(robust_aitch_dist)))

stopifnot(
  identical(
    metadata_pcoa$LabID,
    labels(robust_aitch_dist)
  )
)

pcoa <- make_pcoa_df(
  dist_obj = robust_aitch_dist,
  metadata_df = metadata_pcoa,
  grouping_var = "Location"
)

p_pcoa <- plot_pcoa(
  pcoa_list = pcoa,
  grouping_var = Location,
  colors = location_colors,
  legend_title = "Location",
  title = "Robust Aitchison PCoA by Location",
  subtitle = "PERMANOVA: R² =0.32556, p = 0.001"
)

p_pcoa



# Optional centroid overlay for host plot
centroids <- pcoa$data %>%
  dplyr::group_by(Location) %>%
  dplyr::summarise(
    PCoA1 = mean(PCoA1),
    PCoA2 = mean(PCoA2),
    .groups = "drop"
  )

p_pcoa <- p_pcoa +
  geom_point(
    data = centroids,
    aes(
      x = PCoA1,
      y = PCoA2,
      fill = Location
    ),
    inherit.aes = FALSE,
    shape = 23,
    colour = "black",
    stroke = 0.9,
    size = 5
  )

p_pcoa


ggsave(
  "Deliverables/ubiome/betadiv/AITCH_PCoA_by-location-BELUGAS.png",
  plot = p_pcoa,
  width = 18,
  height = 6,
  units = "in",
  dpi = 300
)


# ------------------------------------------------------------------------------
# STRANDED VS HARVESTED
# ------------------------------------------------------------------------------

permanova_aitch2 <- adonis2(robust_aitch_dist ~ sample_source, 
                           data = metadata, 
                           permutations = 999)

print(permanova_aitch2) # p-value = 0.001

set.seed(123)

pairwise_aitch2 <- pairwise_permanova(
  dist_obj = robust_aitch_dist,
  metadata = metadata,
  group_var = "sample_source",
  sample_id = "LabID",
  permutations = 9999,
  p_adjust = "BH"
)

pairwise_aitch2


# # Host palette: retains your established ggplot default host colors
source_colors <- c(
  "Stranded"  = "#006769",
  "Harvested"        = "#00b9bc")

# ==============================================================================
# PCoA BY HOST
# ==============================================================================

# metadata is already aligned to robust_aitch_dist after your stopifnot above.
# Re-align defensively in case you re-ran earlier chunks out of order.

metadata_pcoa2 <- metadata %>%
  dplyr::filter(LabID %in% labels(robust_aitch_dist)) %>%
  dplyr::mutate(
    LabID = as.character(LabID),
    sample_source = factor(
      sample_source,
      levels = c("Stranded", "Harvested")
  )) %>%
  dplyr::arrange(match(LabID, labels(robust_aitch_dist)))

stopifnot(
  identical(
    metadata_pcoa2$LabID,
    labels(robust_aitch_dist)
  )
)

pcoa2 <- make_pcoa_df(
  dist_obj = robust_aitch_dist,
  metadata_df = metadata_pcoa2,
  grouping_var = "sample_source"
)

p_pcoa2 <- plot_pcoa(
  pcoa_list = pcoa,
  grouping_var = sample_source,
  colors = source_colors,
  legend_title = "Sample Source",
  title = "BELUGA MICROBIOME - Robust Aitchison PCoA by collection type",
  # subtitle = "PERMANOVA: R² =0.17897, p = 0.0003"
)

p_pcoa2



# Optional centroid overlay for host plot
centroids2 <- pcoa$data %>%
  dplyr::group_by(sample_source) %>%
  dplyr::summarise(
    PCoA1 = mean(PCoA1),
    PCoA2 = mean(PCoA2),
    .groups = "drop"
  )

p_pcoa2 <- p_pcoa2 +
  geom_point(
    data = centroids2,
    aes(
      x = PCoA1,
      y = PCoA2,
      fill = sample_source
    ),
    inherit.aes = FALSE,
    shape = 23,
    colour = "black",
    stroke = 0.9,
    size = 5
  )

p_pcoa2&
  theme(
    text = element_text(size = 36),
    axis.title = element_text(size = 36),
    axis.text = element_text(size = 34),
    plot.title = element_text(size = 36),
    legend.position = "none",
    legend.title = element_text(size = 34),
    legend.text = element_text(size = 34)
  )



ggsave(
  "Deliverables/ubiome/betadiv/AITCH_PCoA_by-source-BELUGAS.png",
  plot = p_pcoa2,
  width = 7,
  height = 3,
  units = "in",
  dpi = 300)



# Main plot: collection type
p_source_main <- p_pcoa2 +
  labs(
    title = "Inter-sample microbiome similarity by type of sample",
    fill = "Collection type"
  ) +
  theme(
    text = element_text(size = 24),
    axis.title = element_text(size = 24),
    axis.text = element_text(size = 22),
    plot.title = element_text(size = 26),
    plot.subtitle = element_text(size = 20),
    legend.position = "none",
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22)
  )

# Smaller location plot for the inset
p_location_inset <- p_pcoa +
  labs(
    title = "by location",
    subtitle = NULL
  ) +
  guides(
    fill = guide_legend(
      ncol = 3,
      override.aes = list(size = 3)
    )
  ) +
  theme(
    text = element_text(size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    plot.title = element_text(size = 14, face = "bold"),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.position = "none",
    legend.key.size = grid::unit(0.35, "cm"),
    legend.spacing.y = grid::unit(0, "cm"),
    plot.background = element_rect(
      fill = scales::alpha("white", 0.5),
      colour = "grey60",
      linewidth = 0.5
    ),
    panel.background = element_rect(
      fill = scales::alpha("white", 0.00),
      colour = NA
    ),
    plot.margin = margin(6, 6, 6, 6)
  )

# Place the location plot in the upper-right corner
p_beluga_inset <- p_source_main +
  patchwork::inset_element(
    p_location_inset,
    left = 0,
    bottom = 0,
    right = .4,
    top = 0.5,
    align_to = "panel",
    on_top = TRUE
  )

p_beluga_inset

# Save the combined plot
ggplot2::ggsave(
  "Deliverables/ubiome/betadiv/AITCH_PCoA_by-source-location-inset-BELUGAS.png",
  plot = p_beluga_inset,
  width = 14,
  height = 9,
  units = "in",
  dpi = 300)
















# Main plot: collection type
p_source_main <- p_pcoa2 +
  labs(
    title = "Beluga microbiome",
    fill = "Collection type"
  ) +
  theme(
    text = element_text(size = 24),
    axis.title = element_text(size = 24),
    axis.text = element_text(size = 22),
    plot.title = element_text(size = 26),
    plot.subtitle = element_text(size = 20),
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22)
  )

# Smaller location plot for the inset
p_location_inset <- p_pcoa +
  labs(
    title = "By location",
    subtitle = NULL
  ) +
  guides(
    fill = guide_legend(
      ncol = 2,
      override.aes = list(size = 3)
    )
  ) +
  theme(
    text = element_text(size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    plot.title = element_text(size = 14, face = "bold"),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.position = "bottom",
    legend.key.size = grid::unit(0.35, "cm"),
    legend.spacing.y = grid::unit(0, "cm"),
    plot.background = element_rect(
      fill = "white",
      colour = "grey60",
      linewidth = 0.5
    ),
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    plot.margin = margin(6, 6, 6, 6)
  )

# Place the location plot in the upper-right corner
p_beluga_inset <- p_source_main +
  patchwork::inset_element(
    p_location_inset,
    left = 0.56,
    bottom = 0.52,
    right = 0.99,
    top = 0.99,
    align_to = "panel",
    on_top = TRUE
  )

p_beluga_inset

# Save the combined plot
ggplot2::ggsave(
  "Deliverables/ubiome/betadiv/AITCH_PCoA_by-source-location-inset-BELUGAS.png",
  plot = p_beluga_inset,
  width = 14,
  height = 9,
  units = "in",
  dpi = 300
)