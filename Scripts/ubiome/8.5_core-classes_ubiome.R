
# gets the otu table
asv_mat <- as(otu_table(ps.major), "matrix")

head(rownames(asv_mat))
# ------------------------------------------------------------------------------
# Formats data for downstream analysis
# ------------------------------------------------------------------------------
# formatting for metadata
metadata <- data.frame(sample_data(ps.major))

class(metadata)

# removes negs and mocks
metadata <- metadata %>% drop_na(Predator) 

asv_mat <- as.data.frame(asv_mat) %>% 
  rownames_to_column(var = "row_id") %>% 
  dplyr::filter(!row_id %in% c("WADE-003-150-A", "WADE-003-150-B",
                               "neg1","mock1-782D", "mock2-783D", "neg2","neg2-2" )) %>% 
  column_to_rownames(var = "row_id")



#subsets to an asv_mat per predator

# separates by host
bearded_metadata <- metadata %>%
  dplyr::filter(Predator == "bearded seal")
asv_mat_bearded <- asv_mat %>%
  rownames_to_column(var = "LabID") %>%
  dplyr::filter(LabID %in% bearded_metadata$LabID) %>%
  column_to_rownames(var = "LabID")


beluga_metadata <- metadata %>%
  dplyr::filter(Predator == "beluga whale")
asv_mat_beluga <- asv_mat %>%
  rownames_to_column(var = "LabID") %>%
  dplyr::filter(LabID %in% beluga_metadata$LabID) %>%
  column_to_rownames(var = "LabID")

ringed_metadata <- metadata %>%
  dplyr::filter(Predator == "ringed seal")
asv_mat_ringed <- asv_mat %>%
  rownames_to_column(var = "LabID") %>%
  dplyr::filter(LabID %in% ringed_metadata$LabID) %>%
  column_to_rownames(var = "LabID")

# which microbes are in every sample?

asv_mats <- list(
  bearded = asv_mat_bearded,
  beluga  = asv_mat_beluga,
  ringed  = asv_mat_ringed
)

# ASVs present in every sample within each matrix
asvs_every_sample <- lapply(asv_mats, function(mat) {
  present <- !is.na(mat) & mat > 0
  colnames(mat)[colSums(present) == nrow(mat)]
})

# ASVs present in every sample across all three matrices
shared_asvs_every_sample <- Reduce(intersect, asvs_every_sample)

shared_asvs_every_sample
length(shared_asvs_every_sample)

# ASVs present in at least 90% of samples within each matrix
asvs_90pct <- lapply(asv_mats, function(mat) {
  present <- !is.na(mat) & mat > 0
  colnames(mat)[colSums(present) / nrow(mat) >= 0.90]
})

# ASVs meeting the 90% threshold in all three matrices
shared_asvs_90pct <- Reduce(intersect, asvs_90pct)

shared_asvs_90pct
length(shared_asvs_90pct)

# View ASVs separately for each species
asvs_90pct




# Extract taxonomy, keeping ASV IDs as a column
taxonomy <- as(phyloseq::tax_table(ps.major), "matrix") %>%
  as.data.frame() %>%
  tibble::rownames_to_column(var = "ASV")

# Taxonomy of ASVs present in every sample across all three hosts
shared_taxonomy_every_sample <- tibble::tibble(
  ASV = shared_asvs_every_sample
) %>%
  dplyr::left_join(taxonomy, by = "ASV")

shared_taxonomy_every_sample

# Taxonomy of ASVs present in >=90% of samples within all three hosts
shared_taxonomy_90pct <- tibble::tibble(
  ASV = shared_asvs_90pct
) %>%
  dplyr::left_join(taxonomy, by = "ASV")

shared_taxonomy_90pct

# Taxonomy of the >=90% ASVs separately for each host
taxonomy_90pct_by_host <- lapply(asvs_90pct, function(asv_ids) {
  tibble::tibble(ASV = asv_ids) %>%
    dplyr::left_join(taxonomy, by = "ASV")
})

taxonomy_90pct_by_host$bearded
taxonomy_90pct_by_host$beluga
taxonomy_90pct_by_host$ringed