# ------------------------------------------------------------------------------
# COMPUTES AND INTERPRETS DIFFERENTIAL ABUNDANCE METRICS ON UBIOME DATA FOR BELUGAS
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
# ??radEmu

# loads in the data
load("./Scripts/12s/rdata/ps.12s.dietdat.Rdata")
load("./Scripts/ubiome/rdata/ubiome.ps.Rdata")

# gets the otu table
asv_mat <- as(otu_table(ps.norep), "matrix")

# ------------------------------------------------------------------------------
# Formats data for downstream analysis
# ------------------------------------------------------------------------------

metadata <- data.frame(sample_data(ps.norep)) %>%
  dplyr::filter(Predator == "beluga whale", Location != "") %>%
  dplyr::mutate(LabID = as.character(LabID), sample_source = dplyr::if_else(
      Location == "Cook Inlet","Stranded","Harvested"),
    Location = factor(Location,
                      levels = c("Cook Inlet","Nome", "Scammon Bay","Utqia?vik",
                                  "Hooper Bay", "Kotzebue")),
    sample_source = factor(sample_source,
                           levels = c("Stranded", "Harvested"))) 

# Replace the sample metadata in the phyloseq object
sample_data(ps.norep) <- sample_data(metadata)

# ------------------------------------------------------------------------------
# FORMATS PS OBJECT TO REMOVE SAMPLES WITH 0 SUMS IN THE OTU TABLE AND NAS IN RELEVANT COVARIATE COLUMNS
# ------------------------------------------------------------------------------

## MERGE TO SPECIES HERE (TAX GLOM)
ps.beluga = tax_glom(ps.norep, "Genus", NArm = FALSE)

# Inspect sample counts before filtering
phyloseq::nsamples(ps.norep)

# finds samples thaps.norep# finds samples that have zero abundance
zero_count_pred <- phyloseq::sample_names(ps.norep)[
  phyloseq::sample_sums(ps.norep) == 0]

zero_count_pred

# Removes samples in zero_count_pred
# Remove samples with zero counts across all ASVs
ps.norep <- phyloseq::prune_samples(
  phyloseq::sample_sums(ps.norep) > 0, ps.norep)

# Now remove ASVs with zero counts across the retained samples
ps.norep <- phyloseq::prune_taxa(
  phyloseq::taxa_sums(ps.norep) > 0, ps.norep)

# Confirm outcome
phyloseq::nsamples(ps.norep)
phyloseq::ntaxa(ps.norep)

# ------------------------------------------------------------------------------
# CREATE READABLE ASV LABELS FOR radEmu PLOTS
# ------------------------------------------------------------------------------

# Preserve the actual ASV IDs used by the phyloseq object / radEmu model.
# Do NOT do: colnames(asv_mat) <- tax_table(ps.major)$Class
# Classes repeat across multiple ASVs and are not unique identifiers.

tax_df <- as.data.frame(phyloseq::tax_table(ps.norep)) %>%
  tibble::rownames_to_column("category") %>%
  dplyr::mutate(
    category = as.character(category),
    
    ASV_short = dplyr::case_when(
      grepl("^ASV[0-9]+$", category) ~ category,
      TRUE ~ substr(category, 1, 12)),
    
    cat_small = dplyr::case_when(
      !is.na(Species) &
        Species != "" &
        !tolower(Species) %in% c(
          "na", "unknown", "unclassified", "uncultured") 
      ~ paste0("s__ ", Species, " | ", ASV_short),
      
      !is.na(Genus) &
        Genus != "" &
        !tolower(Genus) %in% c(
          "na", "unknown", "unclassified", "uncultured")
      ~ paste0("g__ ", Genus, " | ", ASV_short),
      
      !is.na(Family) &
        Family != "" &
        !tolower(Family) %in% c(
          "na", "unknown", "unclassified", "uncultured") 
      ~ paste0("f__ ", Family, " | ", ASV_short),
      
      !is.na(Order) &
        Order != "" &
        !tolower(Order) %in% c(
          "na", "unknown", "unclassified", "uncultured") 
      ~ paste0("o__ ", Order, " | ", ASV_short),
      
      !is.na(Class) &
        Class != "" &
        !tolower(Class) %in% c(
          "na", "unknown", "unclassified", "uncultured") 
      ~ paste0("c__ ", Class, " | ", ASV_short),
      
      !is.na(Phylum) &
        Phylum != "" &
        Phylum != "" &
        !tolower(Phylum) %in% c(
          "na", "unknown", "unclassified", "uncultured") 
      ~ paste0("p__ ", Phylum, " | ", ASV_short),
      
      TRUE ~ paste0("Unclassified | ", ASV_short))) %>%
  dplyr::select(category, cat_small)


# ---------------------------------------------------------------------------------------
# MODELING
# ---------------------------------------------------------------------------------------

# FITTING A MODEL FOR season---------------------------------------------------------------

# sets the season groups as factors
## stranded is the reference group in this case (change the order in levels to  change this)
phyloseq::sample_data(ps.norep)$sample_source <- factor(phyloseq::sample_data(ps.norep)$sample_source, levels = c("Stranded", "Harvested"))

# Fit the seasonal radEmu model once
ch_fit <- emuFit(
  formula = ~ sample_source,
  Y = ps.norep,
  run_score_tests = FALSE)

# plots
p1 <- plot(
  ch_fit,
  taxon_names = tax_df,
  display_taxon_names = TRUE)$plots
p1


df <- ch_fit[["coef"]]

df <- left_join(df, tax_df, by = "category")

write.csv(df, "./Deliverables/ubiome/diffabund/P1_ONLY/Perplexity Summary/DIFF_ABUND-genuslist_BELUGAS.csv", row.names = TRUE)

# FITTING THE MODEL WITH TEST SCORES---------------------------------------------------------------

# Fit the stranded vs harvested radEmu model for all taxa with test scores

# Identify which model-matrix columns are host contrasts
meta <- data.frame(phyloseq::sample_data(ps.norep))

X <- model.matrix( ~ sample_source,data = meta)

k <- grep("^sample_source", colnames(X))

# Specify every season-coefficient × ASV test
test_kj <- expand.grid(
  k = k,
  j = seq_len(phyloseq::ntaxa(ps.norep)))

# Run score tests using the model fit
test_all <- emuFit(
  formula = ~ sample_source,
  Y = ps.norep,
  B = ch_fit$B,
  run_score_tests = TRUE,
  test_kj = test_kj)

test_all

save.image(file = "belugas_TEST_ALL.RData")

sp2 <- plot(
  test_all,
  taxon_names = tax_df, 
  display_taxon_names = TRUE)$plots
p2

ggsave("Deliverables/ubiome/belugas/ubiome-beluga-diffabund_WITHSCORETESTS.png", plot = p1, width = 15, height =40, units = "in", dpi = 300)

df <- test_all[["coef"]]

df <- left_join(df, tax_df, by = "category")

write.csv(df, "./Deliverables/ubiome/diffabund/P1_ONLY/Perplexity Summary/DIFF_ABUND-genuslist_BELUGASWITHSCORETESTS.csv", row.names = TRUE)
