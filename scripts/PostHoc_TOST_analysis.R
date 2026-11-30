#!/usr/bin/env Rscript
#
# Equivalence (TOST) analysis of RWA vs No-Claim beef, DIRECT (end-of-period)
#
#
# WHAT IS COMPARED (one number per participant, n = 19)
#   Richness, Shannon, drug-type ARG reads: log(End No-Claim / End RWA)
#   Bray-Curtis: log[ BC(End NC, End RWA) / BC(Start NC, Start RWA) ]
#     A dissimilarity is non-zero even without a diet effect, so the distance
#     between the two end samples is expressed relative to the distance between
#     the two start samples (same interval, before either period's diet).
#     This is why participants still need all four samples.
#   exp(mean log ratio) = average No-Claim/RWA ratio; 1 = no difference.
#
# EQUIVALENCE MARGINS: +/-10%, 20%, 30% = ratio bounds 0.90-1.11, 0.80-1.25, 0.70-1.43
# PACKAGES: vegan
# =============================================================================

library(vegan)

## ---- 0. Settings ----------------------------------------------------------------
OUT_DIR <- "scripts_revision/TOST_figures"
AMR_DIR <- "AMR"

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)   # create the output folder if needed

## ---- 1. Read and prepare the data directly from the AMR files ------------------
# Same steps as the authors' workflow (and the reviewer's code): non-SNP genes,
# MEGARes gene groups, fecal samples assigned to a study stage.
clean_names <- function(x) gsub("[^A-Za-z0-9_]", "_", x)   # makes sample names match across files

# 1a. Gene x sample read counts
gene_counts <- read.csv(file.path(AMR_DIR, "deduped_SNPconfirmed_AMR_analytic_matrix.csv"),
                        row.names = 1, check.names = FALSE)
colnames(gene_counts) <- clean_names(colnames(gene_counts))

# 1b. MEGARes annotation for each gene, in the same row order
annot <- read.csv(file.path(AMR_DIR, "megares_annotations_v3.00.csv"), row.names = 1,
                  check.names = FALSE, na.strings = c("NA", ""), stringsAsFactors = FALSE)
annot <- annot[rownames(gene_counts), ]

# 1c. Remove genes that require SNP confirmation
keep <- is.na(annot$snp) | annot$snp != "RequiresSNPConfirmation"
gene_counts <- gene_counts[keep, ]
annot       <- annot[keep, ]

# 1d. Sample metadata, with 5 sample names corrected to match the count matrix
meta <- read.delim(file.path(AMR_DIR, "HFT_Metadata_2025.txt"), check.names = FALSE,
                   na.strings = c("NA", ""), stringsAsFactors = FALSE)
fix <- c("HFT-F-101A_S3" = "HFTF_TE_101A_S1", "HFT-F-101B_S4" = "HFTF_TE_101B_S2",
         "HFT-F-101C_S5" = "HFTF_TE_101C_S3", "HFT-F-101D_S6" = "HFTF_TE_101D_S4",
         "HFT-F-102A_S7" = "HFTF_TE_102A_S5")
to_fix <- meta$Sample %in% names(fix)
meta$Sample[to_fix] <- fix[meta$Sample[to_fix]]
meta$Sample <- clean_names(meta$Sample)

# 1e. Keep fecal samples that belong to a study stage and are in the count matrix
meta <- meta[meta$Sample_Type %in% "Fecal" & !is.na(meta$Combined_order) &
               meta$Sample %in% colnames(gene_counts), ]
rownames(meta) <- meta$Sample
gene_counts <- as.matrix(gene_counts[, meta$Sample])

# 1f. Sum genes into MEGARes gene groups (counts: groups x samples)
group_label <- ifelse(is.na(annot$group), "nan", annot$group)
counts <- rowsum(gene_counts, group = group_label)

# 1g. Per-sample table: study design + richness, Shannon, drug-type ARG reads
metrics <- meta[, c("Participant_ID", "Combined_order", "treatment_order")]
metrics$Participant_ID <- as.integer(metrics$Participant_ID)
metrics$Observed <- colSums(counts > 0)                                   # ARG groups detected
p <- t(counts) / colSums(counts)                                          # relative abundance
metrics$Shannon <- -rowSums(ifelse(p > 0, p * log(p), 0))                 # Shannon diversity
is_drug <- !is.na(annot$type) & annot$type == "Drugs"
metrics$TotalARG_drug <- colSums(gene_counts[is_drug, ])                  # reads from Drug-type genes
cat("Fecal samples:", nrow(metrics), " participants:", length(unique(metrics$Participant_ID)), "\n")

## ---- 2. Drug-type ARG reads per million raw reads ------------------------------
# Raw read pairs per sample come from the trimming log (NumberOfInputReads).
trim <- read.delim(file.path(AMR_DIR, "trimmomatic.stats"), check.names = FALSE)
trim$Sample <- clean_names(trim$Sample)                               # same name cleaning as above
metrics$Raw_reads <- trim$NumberOfInputReads[match(rownames(metrics), trim$Sample)]
metrics$DrugARG_per_million_raw <- metrics$TotalARG_drug / metrics$Raw_reads * 1e6

## ---- 3. Bray-Curtis dissimilarity on relative abundance ------------------------
rel_abund <- t(counts) / colSums(counts)                 # each sample's groups sum to 1
bc <- as.matrix(vegdist(rel_abund, method = "bray"))      # sample x sample matrix

## ---- 4. One row per participant with their four sample names ------------------
start_NC  <- metrics[metrics$Combined_order == "Start_No_Claim", ]
end_NC    <- metrics[metrics$Combined_order == "End_No_Claim", ]
start_RWA <- metrics[metrics$Combined_order == "Start_RWA", ]
end_RWA   <- metrics[metrics$Combined_order == "End_RWA", ]

wide <- data.frame(Participant_ID = sort(unique(metrics$Participant_ID)))
wide$sequence      <- metrics$treatment_order[match(wide$Participant_ID, metrics$Participant_ID)]
wide$s_start_NC    <- rownames(start_NC)[match(wide$Participant_ID, start_NC$Participant_ID)]
wide$s_end_NC      <- rownames(end_NC)[match(wide$Participant_ID, end_NC$Participant_ID)]
wide$s_start_RWA   <- rownames(start_RWA)[match(wide$Participant_ID, start_RWA$Participant_ID)]
wide$s_end_RWA     <- rownames(end_RWA)[match(wide$Participant_ID, end_RWA$Participant_ID)]

# Inclusion table: who has all four samples, and what is missing for the others
# (Start samples are needed for the Bray-Curtis reference distance.)
wide$included <- complete.cases(wide[, c("s_start_NC", "s_end_NC", "s_start_RWA", "s_end_RWA")])
write.csv(wide, file.path(OUT_DIR, "02_participant_inclusion.csv"), row.names = FALSE)
print(wide[!wide$included, ], row.names = FALSE)

wide <- wide[wide$included, ]
cat("Participants with all four samples:", nrow(wide), "\n")

## ---- 5. TOST helper (used by every metric below) -------------------------------
# d = one log ratio per participant. Returns the ratio, its 90% CI, the ordinary
# test p (ratio = 1?) and the TOST p at each margin (larger of two one-sided tests).
run_tost <- function(d) {
  ci <- t.test(d, conf.level = 0.90)$conf.int                    # 90% CI of the mean log ratio
  tost_p <- function(x) max(t.test(d, mu = log(1 - x),  alternative = "greater")$p.value,
                            t.test(d, mu = -log(1 - x), alternative = "less")$p.value)
  data.frame(n = length(d), ratio = exp(mean(d)), CI90_low = exp(ci[1]), CI90_high = exp(ci[2]),
             p_difference = t.test(d)$p.value,
             TOST_p_10 = tost_p(0.10), TOST_p_20 = tost_p(0.20), TOST_p_30 = tost_p(0.30),
             smallest_equiv_margin_pct = 100 * (1 - exp(-max(abs(ci)))),   # narrowest margin passed
             SD_log_ratio = sd(d), shapiro_p = shapiro.test(d)$p.value)
}

## ---- 6A. ARG richness -------------------------------------------------------------
rich_end_NC  <- metrics[wide$s_end_NC,  "Observed"]
rich_end_RWA <- metrics[wide$s_end_RWA, "Observed"]
wide$richness_direct <- log(rich_end_NC / rich_end_RWA)
res_richness <- run_tost(wide$richness_direct)

## ---- 6B. Shannon diversity --------------------------------------------------------
shan_end_NC  <- metrics[wide$s_end_NC,  "Shannon"]
shan_end_RWA <- metrics[wide$s_end_RWA, "Shannon"]
wide$shannon_direct <- log(shan_end_NC / shan_end_RWA)
res_shannon <- run_tost(wide$shannon_direct)

## ---- 6C. Drug-type ARG reads (per million raw reads) ------------------------------
drug_end_NC  <- metrics[wide$s_end_NC,  "DrugARG_per_million_raw"]
drug_end_RWA <- metrics[wide$s_end_RWA, "DrugARG_per_million_raw"]
wide$drugARG_direct <- log(drug_end_NC / drug_end_RWA)
res_drugARG <- run_tost(wide$drugARG_direct)

## ---- 6D. Bray-Curtis (relative abundance) -----------------------------------------
bc_end_NC_vs_end_RWA     <- bc[cbind(wide$s_end_NC,   wide$s_end_RWA)]    # how far apart the diets ended
bc_start_NC_vs_start_RWA <- bc[cbind(wide$s_start_NC, wide$s_start_RWA)]  # how far apart the periods started
wide$braycurtis_direct <- log(bc_end_NC_vs_end_RWA / bc_start_NC_vs_start_RWA)
res_braycurtis <- run_tost(wide$braycurtis_direct)

## ---- 7. Collect and save results -------------------------------------------------
results <- rbind(
  data.frame(endpoint = "ARG richness",        res_richness),
  data.frame(endpoint = "Shannon diversity",   res_shannon),
  data.frame(endpoint = "Drug-type ARG reads", res_drugARG),
  data.frame(endpoint = "Bray-Curtis",         res_braycurtis))
write.csv(results, file.path(OUT_DIR, "02_TOST_summary_Direct.csv"), row.names = FALSE)
print(format(results, digits = 3), row.names = FALSE)

write.csv(wide[, c("Participant_ID", "sequence", "richness_direct", "shannon_direct",
                   "drugARG_direct", "braycurtis_direct")],
          file.path(OUT_DIR, "02_per_participant_log_ratios_Direct.csv"), row.names = FALSE)

## ---- 8. Summary figure -------------------------------------------------------------
# Left: ratio (circle) + 90% CI (bar) against the margins (solid 10%, dashed 20%,
# dotted 30%). Right: the numbers; bold TOST p = equivalent at that margin.
BLUE <- "#2a78d6"; GREY <- "#52514e"; LINE <- "#9a9993"
y <- c(4.4, 3.4, 2.4, 1)                                   # richness, Shannon, drug-type ARG reads, Bray-Curtis
labels <- c("ARG richness", "Shannon diversity", "Drug-type ARG reads\n(per million raw reads)",
            "Bray-Curtis separation\n(relative abundance)")

png(file.path(OUT_DIR, "02_TOST_summary_Direct.png"), 2200, 850, res = 150)
layout(matrix(1:2, 1), widths = c(2.3, 1.2))
par(oma = c(2.2, 0, 4.2, 0), las = 1, col.axis = GREY, col.lab = GREY, fg = GREY, bty = "n")

# forest plot
par(mar = c(4.2, 17, 0.5, 1))
plot(NA, xlim = c(0.5, 1.6), ylim = c(0.4, 5.2), log = "x", xaxt = "n", yaxt = "n",
     xlab = "No-Claim / RWA ratio at end of diet period (90% CI)", ylab = "")
axis(1, at = c(0.5, 0.7, 0.8, 0.9, 1, 1.11, 1.25, 1.43), cex.axis = 0.8)
abline(v = c(0.90, 1 / 0.90), col = LINE, lty = 1)        # +/-10%
abline(v = c(0.80, 1 / 0.80), col = LINE, lty = 2)        # +/-20%
abline(v = c(0.70, 1 / 0.70), col = LINE, lty = 3)        # +/-30%
abline(v = 1, col = GREY)
abline(h = 1.7, col = "#d8d7d2")                          # separates Bray-Curtis from the rest
segments(results$CI90_low, y, results$CI90_high, y, col = BLUE, lwd = 5, lend = 1)
points(results$ratio, y, pch = 21, bg = "white", cex = 1.4)
axis(2, at = y, labels = labels, tick = FALSE, cex.axis = 0.85, col.axis = "black")

# table of numbers
par(mar = c(4.2, 0.5, 0.5, 1))
plot.new(); plot.window(xlim = c(0, 1), ylim = c(0.4, 5.2))
text(0, 4.9, "Ratio (90% CI)", adj = 0, cex = 0.8, col = GREY)
text(0.73, 5.15, "TOST p", cex = 0.8, col = GREY)
text(c(0.51, 0.71, 0.91), 4.9, c("+/-10%", "+/-20%", "+/-30%"), adj = 0, cex = 0.8, col = GREY)
text(0, y, sprintf("%.2f (%.2f-%.2f)", results$ratio, results$CI90_low, results$CI90_high), adj = 0, cex = 0.9)
fmt <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
text(0.51, y, fmt(results$TOST_p_10), adj = 0, cex = 0.9, font = ifelse(results$TOST_p_10 < 0.05, 2, 1))
text(0.71, y, fmt(results$TOST_p_20), adj = 0, cex = 0.9, font = ifelse(results$TOST_p_20 < 0.05, 2, 1))
text(0.91, y, fmt(results$TOST_p_30), adj = 0, cex = 0.9, font = ifelse(results$TOST_p_30 < 0.05, 2, 1))

# titles
mtext(paste0("RWA vs No-Claim beef: equivalence at the end of each diet period (n = ", nrow(wide), ")"),
      side = 3, line = 2.4, outer = TRUE, cex = 1.05)
mtext("Bounds: +/-10% (0.90-1.11, solid), +/-20% (0.80-1.25, dashed), +/-30% (0.70-1.43, dotted). Bold p < 0.05 = equivalent at that margin.",
      side = 3, line = 0.9, outer = TRUE, cex = 0.72, col = GREY)
mtext("Drug-type ARG reads: reads from MEGARes Drugs-type genes per million raw reads. Bray-Curtis: distance End No-Claim to End RWA / distance Start No-Claim to Start RWA (within each participant).",
      side = 1, line = 0.8, outer = TRUE, cex = 0.7, col = GREY)
dev.off()

## ---- 9. Normality check: QQ plot of each set of log ratios ---------------------------
png(file.path(OUT_DIR, "02_qq_log_ratios_Direct.png"), 1700, 450, res = 130)
par(mfrow = c(1, 4), mar = c(4, 4, 3.5, 1), las = 1, bty = "n")
qqnorm(wide$richness_direct,   main = "ARG richness");          qqline(wide$richness_direct)
qqnorm(wide$shannon_direct,    main = "Shannon");               qqline(wide$shannon_direct)
qqnorm(wide$drugARG_direct,    main = "Drug-type ARG reads");   qqline(wide$drugARG_direct)
qqnorm(wide$braycurtis_direct, main = "Bray-Curtis");           qqline(wide$braycurtis_direct)
dev.off()

cat("Outputs written to", normalizePath(OUT_DIR), "\n")