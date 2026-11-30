#Comparison of MEGARes v2.0 accessions to v3.0 for manuscript revision



# Find the annotation files
list.files("Annotations")

# Read the CSV files
files <- list.files("Annotations", pattern = "\\.csv$",
                    full.names = TRUE)

# Check filenames
files

# Load both annotation tables
meg2 <- read.csv("Annotations/megares_full_annotations_v2.00.csv",
                 check.names = FALSE)

meg3 <- read.csv("Annotations/megares_annotations_v3.00.csv",
                 check.names = FALSE)

# Check dimensions (rows and columns)
dim(meg2)
dim(meg3)

# Look at column names
colnames(meg2)
colnames(meg3)

# Look at the first few rows
head(meg2, 3)
head(meg3, 3)




# Extract MEGARes accession IDs
meg2$accession <- sub("\\|.*", "", meg2$header)
meg3$accession <- sub("\\|.*", "", meg3$header)

# Check for duplicate accession IDs
sum(duplicated(meg2$accession))
sum(duplicated(meg3$accession))

# Identify accession differences
v2_only <- setdiff(meg2$accession, meg3$accession)
v3_only <- setdiff(meg3$accession, meg2$accession)
shared <- intersect(meg2$accession, meg3$accession)

# Print summary
cat("V2 total:", nrow(meg2), "\n")
cat("V3 total:", nrow(meg3), "\n")
cat("Shared accessions:", length(shared), "\n")
cat("V2-only accessions:", length(v2_only), "\n")
cat("V3-only accessions:", length(v3_only), "\n")



# Create tables of new and removed accessions
new_v3 <- meg3[meg3$accession %in% v3_only, ]
removed_v2 <- meg2[meg2$accession %in% v2_only, ]

# Count new accessions by resistance type
table(new_v3$type)

# Count new accessions by drug class or other class
sort(table(new_v3$class), decreasing = TRUE)

# Identify groups that are entirely new in v3
new_groups <- setdiff(unique(meg3$group),
                      unique(meg2$group))

# Count and display new groups
length(new_groups)
new_groups

# Check how many new accessions belong to new groups
sum(new_v3$group %in% new_groups)

# Export the accession lists
write.csv(new_v3,
          "Annotations/MEGARes_v3_NEW_accessions.csv",
          row.names = FALSE)

write.csv(removed_v2,
          "Annotations/MEGARes_v2_REMOVED_accessions.csv",
          row.names = FALSE)



# Compare annotations for shared accession IDs
shared_v2 <- meg2[match(shared, meg2$accession), ]
shared_v3 <- meg3[match(shared, meg3$accession), ]

fields <- c("type", "class", "mechanism", "group")

# Check which shared accessions changed annotations
changed <- Reduce(
  `|`,
  lapply(fields, function(f) {
    shared_v2[[f]] != shared_v3[[f]]
  })
)

cat("Shared accessions:", length(shared), "\n")
cat("Accessions with changed annotations:",
    sum(changed), "\n")

# Count changes by annotation field
for (f in fields) {
  cat(f, ":",
      sum(shared_v2[[f]] != shared_v3[[f]]),
      "\n")
}

# Export changes for inspection
annotation_changes <- data.frame(
  accession = shared_v2$accession[changed],
  shared_v2[changed, fields],
  shared_v3[changed, fields]
)

names(annotation_changes) <- c(
  "accession",
  paste0(fields, "_v2"),
  paste0(fields, "_v3")
)

write.csv(
  annotation_changes,
  "Annotations/MEGARes_shared_annotation_changes.csv",
  row.names = FALSE
)





# New beta-lactam accessions by gene group
beta_new <- new_v3[
  tolower(new_v3$class) == "betalactams",
]

# Count accessions in each group
beta_groups <- sort(
  table(beta_new$group),
  decreasing = TRUE
)

# Show the 20 largest groups
head(beta_groups, 20)

# Count how many distinct beta-lactam groups
length(beta_groups)

# Determine how many beta-lactam accessions
# belong to groups that existed in v2
sum(beta_new$group %in% meg2$group)

# Determine how many belong to entirely new groups
sum(!(beta_new$group %in% meg2$group))



# Look for candidate AMR count matrices
list.files(
  recursive = TRUE,
  pattern = "analytic_matrix|gene.*count|AMR.*matrix",
  ignore.case = TRUE
)

# Load both matrices
amr_raw <- read.csv(
  "AMR/deduped_AMR_analytic_matrix.csv",
  check.names = FALSE
)

amr_snp <- read.csv(
  "AMR/deduped_SNPconfirmed_AMR_analytic_matrix.csv",
  check.names = FALSE
)

# Check dimensions
dim(amr_raw)
dim(amr_snp)

# Check the first five column names
head(colnames(amr_raw), 5)
head(colnames(amr_snp), 5)

# Check the first five entries in the first column
head(amr_raw[[1]], 5)
head(amr_snp[[1]], 5)



# Extract accession IDs from the HFT matrix
amr_snp$accession <- sub("\\|.*", "",
                         amr_snp$gene_accession)

# Identify v3-only accessions represented in HFT
hft_v3_new <- amr_snp[
  amr_snp$accession %in% v3_only,
]

# Count the results
cat("Total accessions in HFT matrix:",
    nrow(amr_snp), "\n")

cat("V3-only accessions in HFT matrix:",
    nrow(hft_v3_new), "\n")

cat("V3-only accessions not in HFT matrix:",
    length(setdiff(v3_only, amr_snp$accession)),
    "\n")

# Check their resistance classes
hft_v3_new_ann <- merge(
  hft_v3_new[, c("accession", "gene_accession")],
  new_v3[, c("accession", "type", "class",
             "mechanism", "group")],
  by = "accession"
)

# Summarize by resistance class
sort(table(hft_v3_new_ann$class),
     decreasing = TRUE)




# Identify sample columns (exclude identifier columns)
sample_cols <- setdiff(
  names(amr_snp),
  c("gene_accession", "accession")
)

# Convert counts to numeric matrix
counts <- as.matrix(
  amr_snp[, sample_cols]
)
storage.mode(counts) <- "numeric"

# Identify rows corresponding to v3-only accessions
new_rows <- amr_snp$accession %in% v3_only

# Count how many v3-only accessions have any reads
detected_new <- rowSums(
  counts[new_rows, , drop = FALSE] > 0,
  na.rm = TRUE
) > 0

cat("V3-only accessions with nonzero counts:",
    sum(detected_new), "\n")

# Count total reads assigned to v3-only accessions
new_counts <- sum(
  counts[new_rows, , drop = FALSE],
  na.rm = TRUE
)

# Total counts across all ARG accessions
all_counts <- sum(counts, na.rm = TRUE)

cat("Total v3-only ARG counts:", new_counts, "\n")
cat("Total ARG counts:", all_counts, "\n")

cat("Percent of ARG counts from v3-only accessions:",
    round(100 * new_counts / all_counts, 3),
    "%\n")




# Total counts for each v3-only accession
new_accession_counts <- rowSums(
  counts[new_rows, , drop = FALSE],
  na.rm = TRUE
)

# Create a summary table
new_summary <- data.frame(
  accession = amr_snp$accession[new_rows],
  total_counts = new_accession_counts,
  samples_detected = rowSums(
    counts[new_rows, , drop = FALSE] > 0,
    na.rm = TRUE
  )
)

# Add annotations
new_summary <- merge(
  new_summary,
  new_v3[, c("accession", "type", "class",
             "mechanism", "group")],
  by = "accession"
)

# Sort by total counts
new_summary <- new_summary[
  order(-new_summary$total_counts),
]

# Show top 15
head(new_summary, 15)



# Look at the full annotation headers for the top 15
top15_ids <- head(new_summary$accession, 15)

amr_snp[
  amr_snp$accession %in% top15_ids,
  c("accession", "gene_accession")
]






# Identify accessions that do NOT require SNP confirmation
no_snp <- !grepl(
  "RequiresSNPConfirmation",
  amr_snp$gene_accession,
  fixed = TRUE
)

# Keep only accessions without that annotation
counts_no_snp <- counts[no_snp, , drop = FALSE]

# Identify v3-only accessions in this filtered matrix
new_no_snp <- amr_snp$accession[no_snp] %in% v3_only

# Calculate totals
new_counts_no_snp <- sum(
  counts_no_snp[new_no_snp, , drop = FALSE],
  na.rm = TRUE
)

all_counts_no_snp <- sum(
  counts_no_snp,
  na.rm = TRUE
)

cat("V3-only accessions without SNP flag:",
    sum(new_no_snp), "\n")

cat("V3-only counts without SNP flag:",
    new_counts_no_snp, "\n")

cat("Total ARG counts without SNP flag:",
    all_counts_no_snp, "\n")

cat("Percent contributed by v3-only accessions:",
    round(100 * new_counts_no_snp / all_counts_no_snp, 3),
    "%\n")






# Identify the 119 accessions in newly introduced groups
new_group_accessions <- new_v3[
  new_v3$group %in% new_groups,
]

# Which of those were detected in the HFT matrix?
detected_119 <- new_group_accessions[
  new_group_accessions$accession %in% amr_snp$accession,
]

cat("Accessions in new v3 groups:",
    nrow(new_group_accessions), "\n")

cat("Detected in HFT:",
    nrow(detected_119), "\n")

cat("Not detected in HFT:",
    nrow(new_group_accessions) - nrow(detected_119), "\n")

cat("Distinct new groups detected:",
    length(unique(detected_119$group)), "\n")

# Show which accessions and groups were detected
detected_119[, c("accession", "class", "group")]

#Now, what is the normalized read count?
library(metagenomeSeq)
library(phyloseq)

# CSS-normalize the phyloseq object
mgs <- phyloseq_to_metagenomeSeq(data_noSNP)

p <- cumNormStatFast(mgs)
mgs <- cumNorm(mgs, p = p)

# Extract CSS-normalized abundance matrix
css_counts <- MRcounts(mgs, norm = TRUE, log = FALSE)
head(rownames(css_counts))




# Full SNP-confirmed dataset, excluding final washout
ps_full <- subset_samples(
  AMR_data.ps,
  Combined_order != "Final_Washout"
)

# CSS normalization
mgs_full <- phyloseq_to_metagenomeSeq(ps_full)
p_full <- cumNormStatFast(mgs_full)
mgs_full <- cumNorm(mgs_full, p = p_full)

css_full <- MRcounts(mgs_full, norm = TRUE, log = FALSE)

# Match the 13 new-group accessions
css_ids <- sub("\\|.*", "", rownames(css_full))
idx <- match(detected_119$accession, css_ids)

cat("Accessions matched:", sum(!is.na(idx)), "of 13\n")

# Extract and summarize normalized counts
x <- css_full[idx[!is.na(idx)], , drop = FALSE]

css_summary_full <- data.frame(
  accession = detected_119$accession[!is.na(idx)],
  group = detected_119$group[!is.na(idx)],
  samples_detected = rowSums(x > 0),
  median_all = apply(x, 1, median),
  median_detected = apply(x, 1, function(z)
    if (any(z > 0)) median(z[z > 0]) else NA_real_),
  min_detected = apply(x, 1, function(z)
    if (any(z > 0)) min(z[z > 0]) else NA_real_),
  max = apply(x, 1, max)
)

print(css_summary_full, row.names = FALSE