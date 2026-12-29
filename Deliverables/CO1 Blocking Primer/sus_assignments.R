# Gets more information about the suspicious assignments for CO1

# Loads environment
library(phyloseq)
library(tidyverse)
library(microbiome)

# Reads in the data
getwd()
load("./Deliverables/CO1 Blocking Primer/ADFG_CO1blocktest_psObjects.Rdata")

# inspects read count summaries across
microbiome::summarize_phyloseq(ps)

# subsets the raw ps object to just the samples that contain sus assignments
samples_to_keep <- c("WADE-003-002", "WADE-003-024", "WADE-003-026", "WADE-003-039", "WADE-003-042", 
                     "WADE-003-043", "WADE-003-105", "WADE-003-107", "WADE-003-110", "WADE-003-111")

ps.sus <- phyloseq::prune_samples(samples_to_keep, ps)

# Retains only ASVs with at least one read across the selected samples
ps.sus.present <- phyloseq::prune_taxa(
  phyloseq::taxa_sums(ps.sus) > 0,
  ps.sus
)

# takes a look at the tax table
taxa <- as.data.frame(phyloseq::tax_table(ps.sus.present)) %>%
  rownames_to_column("Sequence")

# makes a list of all the taxa to double check
## these are marked as sus because they do not occu[y Alaskan waters
sus_assignments <- c("Euchlanis dilatata", "Lepeophtheirus cuneifer", "Resseliella odai", 
                     "Pterophyllum altum", "Uranoscopus japonicus", "Liopsetta pinnifasciata", 
                     "Crangon hakodatei", "Neomysis orientalis")


# Count ASVs assigned to each species in sus_assignments 
sus_asv_counts <- data.frame(
  Species = sus_assignments,
  n_ASVs = vapply(
    sus_assignments,
    function(x) sum(taxa$Species == x, na.rm = TRUE),
    integer(1)
  )
)

sus_asv_counts

# ------------------------------------------------------------------------------
# creates a table with all info needed to BLAST sus assignments
# ------------------------------------------------------------------------------
# Total reads for each ASV across the retained samples
asv_total_reads <- phyloseq::taxa_sums(ps.sus.present)

sus_asv_summary <- taxa[
  !is.na(taxa$Species) & taxa$Species %in% sus_assignments,
  ,
  drop = FALSE
]

sus_asv_summary$Total_reads <- unname(
  asv_total_reads[match(sus_asv_summary$Sequence, names(asv_total_reads))]
)

sus_asv_summary <- sus_asv_summary[, c(
  "Total_reads",
  "Sequence",
  setdiff(colnames(sus_asv_summary), c("Total_reads", "Sequence"))
)]

rownames(sus_asv_summary) <- NULL

sus_asv_summary

## sanity checks

# Expected: 0
sum(is.na(sus_asv_summary$Total_reads))

# Expected: TRUE
all(sus_asv_summary$Sequence %in% names(asv_total_reads))

# Confirm totals correspond to the retained samples
sum(sus_asv_summary$Total_reads)

# saves for investigation (e.g. in BLAST)
write.csv(
  sus_asv_summary,
  file = "./Deliverables/CO1 Blocking Primer/sus_assignments.csv",
  row.names = FALSE,
  quote = TRUE
)
