#############################################################################################
#########################################  WASHOUT FIGURE: AMR + MICROBIOME  ###########################
#############################################################################################

library(phyloseq)
library(vegan)
library(ggplot2)
library(cowplot)

#############################################################################################
#####################################   AMR WASHOUT ANALYSIS (PUB STYLE)   ##################
#############################################################################################

# --- RWA WASHOUTS ---
no_beef <- subset_samples(data_noSNP, Sample_Type!="Beef Sample")
RWA_no_beef <- subset_samples(no_beef, trt_id_washout !="No Claim")
RWA_CDFG <- subset_samples(RWA_no_beef, !(Timepoint %in% c("A", "B", "E")))
RWA_CDFG <- prune_taxa(taxa_sums(RWA_CDFG) > 0, RWA_CDFG)
RWA_CDFG.css <- phyloseq_transform_css(RWA_CDFG, log = F)

RWA_wash_ord <- metaMDS(t(otu_table(RWA_CDFG.css)), distance = "bray", try = 10, trymax = 999)

rwa_colors <- c(
  "RWA Start Washout 1" = "#B30059",
  "RWA End Washout 1"   = "#0072B2",
  "RWA Start Washout 2" = "#D55E00",
  "RWA End Washout 2"   = "#009E73"
)

plt_amr_RWA <- plot_ordination(RWA_CDFG.css, RWA_wash_ord, color = "Washout.Arm") +
  theme_bw() +
  labs(title = "Resistome RWA Washouts", color = NULL, x = "NMDS1", y = "NMDS2") +
  stat_ellipse(aes(color = Washout.Arm), lty = 1, size = 1) +
  scale_color_manual(values = rwa_colors) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 5))) +
  theme(
    legend.position = "bottom", legend.direction = "horizontal", legend.key.size = unit(1.5, "cm"),
    legend.text = element_text(size = 24, colour = "black"), legend.title = element_blank(),
    plot.margin = unit(c(0.1,0.5,0.5,0.5), "cm"),
    axis.text.x = element_text(size = 20, colour = "black"), axis.text.y = element_text(size = 20, colour = "black"),
    axis.title = element_text(size = 16), axis.ticks = element_line(colour = "black", size = 0.8),
    panel.border = element_rect(colour = "black", size = 1.2),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    plot.title = element_text(size = 24, hjust = 0.5)
  )

# --- NO CLAIM WASHOUTS ---
NoClaim_no_beef <- subset_samples(no_beef, trt_id_washout != "RWA")
NoClaim_CDFG <- subset_samples(NoClaim_no_beef, !(Timepoint %in% c("A", "B", "E")))
NoClaim_CDFG <- prune_taxa(taxa_sums(NoClaim_CDFG) > 0, NoClaim_CDFG)
NoClaim_CDFG.css <- phyloseq_transform_css(NoClaim_CDFG, log = FALSE)

NoClaim_wash_ord <- metaMDS(t(otu_table(NoClaim_CDFG.css)), distance = "bray", try = 10, trymax = 999)

noclaim_colors <- c(
  "No Claim Start Washout 1" = "#7209B7",
  "No Claim End Washout 1"   = "#5F0F40",
  "No Claim Start Washout 2" = "#FFD166",
  "No Claim End Washout 2"   = "#EF476F"
)

plt_amr_NoClaim <- plot_ordination(NoClaim_CDFG.css, NoClaim_wash_ord, color = "Washout.Arm") +
  theme_bw() +
  labs(title = "Resistome No Claim Washouts", color = NULL, x = "NMDS1", y = "NMDS2") +
  stat_ellipse(aes(color = Washout.Arm), lty = 1, size = 1) +
  scale_color_manual(values = noclaim_colors) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 5))) +
  theme(
    legend.position = "bottom", legend.direction = "horizontal", legend.key.size = unit(1.5, "cm"),
    legend.text = element_text(size = 24, colour = "black"), legend.title = element_blank(),
    plot.margin = unit(c(0.1,0.5,0.5,0.5), "cm"),
    axis.text.x = element_text(size = 20, colour = "black"), axis.text.y = element_text(size = 20, colour = "black"),
    axis.title = element_text(size = 16), axis.ticks = element_line(colour = "black", size = 0.8),
    panel.border = element_rect(colour = "black", size = 1.2),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    plot.title = element_text(size = 24, hjust = 0.5)
  )

# --- COMBINED ---
both_CDFG <- subset_samples(no_beef, !(Timepoint %in% c("A", "B", "E")))
both_CDFG <- prune_taxa(taxa_sums(both_CDFG) > 0, both_CDFG)
both_CDFG.css <- phyloseq_transform_css(both_CDFG, log = FALSE)
both_wash_ord <- metaMDS(t(otu_table(both_CDFG.css)), distance = "bray", try = 10, trymax = 999)

wash_colors <- c(rwa_colors, noclaim_colors)

plt_amr_combined <- plot_ordination(both_CDFG.css, both_wash_ord, color = "Washout.Arm") +
  theme_bw() +
  labs(title = "Combined Resistome Washouts", color = NULL, x = "NMDS1", y = "NMDS2") +
  stat_ellipse(aes(color = Washout.Arm), lty = 1, size = 1) +
  scale_color_manual(values = wash_colors) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 5))) +
  theme(
    legend.position = "bottom", legend.direction = "horizontal", legend.key.size = unit(1.5, "cm"),
    legend.text = element_text(size = 24, colour = "black"), legend.title = element_blank(),
    plot.margin = unit(c(0.1,0.5,0.5,0.5), "cm"),
    axis.text.x = element_text(size = 20, colour = "black"), axis.text.y = element_text(size = 20, colour = "black"),
    axis.title = element_text(size = 16), axis.ticks = element_line(colour = "black", size = 0.8),
    panel.border = element_rect(colour = "black", size = 1.2),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    plot.title = element_text(size = 24, hjust = 0.5)
  )


#############################################################################################
################################### MICROBIOME WASHOUT ANALYSIS (PUB STYLE) #################
#############################################################################################

# ---- Subset & prep ----
no_beef_micro <- subset_samples(data_micro.ps, sample_type != "Meat Rinsate")

#############################################################################################
############################## RAISED WASHOUTS (C, D, F, G, COLORED BY ARM) #################
#############################################################################################

RWA_micro <- subset_samples(no_beef_micro, trt2 == "raised")
RWA_micro_CDFG <- subset_samples(RWA_micro, !(Timepoint %in% c("A", "B", "E")))
RWA_micro_CDFG <- prune_taxa(taxa_sums(RWA_micro_CDFG) > 0, RWA_micro_CDFG)
RWA_micro_CDFG.css <- phyloseq_transform_css(RWA_micro_CDFG, log = F)

RWA_micro_ord <- metaMDS(t(otu_table(RWA_micro_CDFG.css)), distance = "bray", try = 10, trymax = 999)

# Distinct microbiome color palette (for raised)
rwa_micro_colors <- c(
  "RWA Start Washout 1" = "#00B4D8",
  "RWA End Washout 1"   = "#FF33CC",
  "RWA Start Washout 2" = "#560BAD",
  "RWA End Washout 2"   = "#80ED99"
)

plt_micro_RWA <- plot_ordination(RWA_micro_CDFG.css, RWA_micro_ord, color = "Washout.Arm") +
  theme_bw() +
  labs(title = "Microbiome RWA Washouts", color = NULL, x = "NMDS1", y = "NMDS2") +
  stat_ellipse(aes(color = Washout.Arm), lty = 1, size = 1) +
  scale_color_manual(values = rwa_micro_colors) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 5))) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.size = unit(1.5, "cm"),
    legend.text = element_text(size = 24, colour = "black"),
    legend.title = element_blank(),
    plot.margin = unit(c(0.1,0.5,0.5,0.5), "cm"),
    axis.text.x = element_text(size = 20, colour = "black"),
    axis.text.y = element_text(size = 20, colour = "black"),
    axis.title = element_text(size = 16),
    axis.ticks = element_line(colour = "black", size = 0.8),
    panel.border = element_rect(colour = "black", size = 1.2),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 24, hjust = 0.5)
  )
plt_micro_RWA
#############################################################################################
############################## CONVENTIONAL WASHOUTS (C, D, F, G) ###########################
#############################################################################################

CONV_micro <- subset_samples(no_beef_micro, trt2 == "conv")
CONV_micro_CDFG <- subset_samples(CONV_micro, !(Timepoint %in% c("A", "B", "E")))
CONV_micro_CDFG <- prune_taxa(taxa_sums(CONV_micro_CDFG) > 0, CONV_micro_CDFG)
CONV_micro_CDFG.css <- phyloseq_transform_css(CONV_micro_CDFG, log = F)

CONV_micro_ord <- metaMDS(t(otu_table(CONV_micro_CDFG.css)), distance = "bray", try = 10, trymax = 999)

# Distinct colors for conventional
conv_micro_colors <- c(
  "No Claim Start Washout 1" = "#FF7F0E",
  "No Claim End Washout 1"   = "#9C27B0",
  "No Claim Start Washout 2" = "#39FF14",
  "No Claim End Washout 2"   = "#00BBF9"
)

plt_micro_CONV <- plot_ordination(CONV_micro_CDFG.css, CONV_micro_ord, color = "Washout.Arm") +
  theme_bw() +
  labs(title = "Microbiome No Claim Washouts", color = NULL, x = "NMDS1", y = "NMDS2") +
  stat_ellipse(aes(color = Washout.Arm), lty = 1, size = 1) +
  scale_color_manual(values = conv_micro_colors) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 5))) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.size = unit(1.5, "cm"),
    legend.text = element_text(size = 24, colour = "black"),
    legend.title = element_blank(),
    plot.margin = unit(c(0.1,0.5,0.5,0.5), "cm"),
    axis.text.x = element_text(size = 20, colour = "black"),
    axis.text.y = element_text(size = 20, colour = "black"),
    axis.title = element_text(size = 16),
    axis.ticks = element_line(colour = "black", size = 0.8),
    panel.border = element_rect(colour = "black", size = 1.2),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 24, hjust = 0.5)
  )
plt_micro_CONV
#############################################################################################
############################## COMBINED MICROBIOME (RAISED + CONVENTIONAL) ##################
#############################################################################################

both_micro_CDFG <- subset_samples(no_beef_micro, !(Timepoint %in% c("A", "B", "E")))
both_micro_CDFG <- prune_taxa(taxa_sums(both_micro_CDFG) > 0, both_micro_CDFG)
both_micro_CDFG.css <- phyloseq_transform_css(both_micro_CDFG, log = F)
both_micro_ord <- metaMDS(t(otu_table(both_micro_CDFG.css)), distance = "bray", try = 10, trymax = 999)

# Combined colors
wash_micro_colors <- c(rwa_micro_colors, conv_micro_colors)

plt_micro_combined <- plot_ordination(both_micro_CDFG.css, both_micro_ord, color = "Washout.Arm") +
  theme_bw() +
  labs(title = "Combined Microbiome Washouts", color = NULL, x = "NMDS1", y = "NMDS2") +
  stat_ellipse(aes(color = Washout.Arm), lty = 1, size = 1) +
  scale_color_manual(values = wash_micro_colors) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 5))) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.size = unit(1.5, "cm"),
    legend.text = element_text(size = 24, colour = "black"),
    legend.title = element_blank(),
    plot.margin = unit(c(0.1,0.5,0.5,0.5), "cm"),
    axis.text.x = element_text(size = 20, colour = "black"),
    axis.text.y = element_text(size = 20, colour = "black"),
    axis.title = element_text(size = 16),
    axis.ticks = element_line(colour = "black", size = 0.8),
    panel.border = element_rect(colour = "black", size = 1.2),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 24, hjust = 0.5)
  )

#############################################################################################
############################## FINAL 6-PANEL (AMR + MICROBIOME) PANEL #######################
#############################################################################################

# =====================================================================
# UNIVERSAL THEME UPDATE FOR ALL SIX PLOTS
# =====================================================================

# =====================================================================
# UNIVERSAL THEME UPDATE (unchanged except legend key fix)
# =====================================================================

big_theme <- theme(
  text = element_text(size = 28),
  axis.text = element_text(size = 26, color = "black"),
  axis.title = element_text(size = 30, face = "bold"),
  legend.title = element_text(size = 30, face = "bold"),
  legend.text = element_text(size = 26),
  legend.box = "horizontal",
    legend.key.size = unit(2.2, "cm"),
  legend.spacing.y = unit(1.0, "cm"),
  legend.spacing.x = unit(1.0, "cm"),
  legend.key = element_rect(fill = "white", color = NA),
  legend.background = element_rect(fill = "white", color = NA),
  legend.box.background = element_rect(fill = "white", color = NA),
  plot.title = element_text(size = 34, face = "bold"),
  plot.margin = margin(20, 20, 20, 20)
)

# =====================================================================
# TRUE circle-only override for legend keys
# =====================================================================

circle_guides <- guides(
  color = guide_legend(
    ncol = 2,
    byrow = TRUE,
    override.aes = list(
      shape = 16,
      size = 10,
      fill = NA,
      stroke = 0,
      linetype = 0
    )
  ),
  fill = guide_legend(
    ncol =  2,
    byrow = TRUE,
    override.aes = list(
      shape = 16,
      size = 10,
      stroke = 0,
      linetype = 0
    )
  )
)


# Apply to all six plots
plt_amr_RWA        <- plt_amr_RWA        + big_theme + circle_guides
plt_amr_NoClaim    <- plt_amr_NoClaim    + big_theme + circle_guides
plt_amr_combined   <- plt_amr_combined   + big_theme + circle_guides
plt_micro_RWA      <- plt_micro_RWA      + big_theme + circle_guides
plt_micro_CONV     <- plt_micro_CONV     + big_theme + circle_guides
plt_micro_combined <- plt_micro_combined + big_theme + circle_guides


#Make sample dots bigger
plt_amr_RWA        <- plt_amr_RWA        + geom_point(size = 5)
plt_amr_NoClaim    <- plt_amr_NoClaim    + geom_point(size = 5)
plt_amr_combined   <- plt_amr_combined   + geom_point(size = 5)

plt_micro_RWA      <- plt_micro_RWA      + geom_point(size = 5)
plt_micro_CONV     <- plt_micro_CONV     + geom_point(size = 5)
plt_micro_combined <- plt_micro_combined + geom_point(size = 5)


# =====================================================================
# PANEL LETTER ADJUSTMENTS (KEEP SIZE 32 — ONLY POSITION CHANGES)
# =====================================================================

label_y_nudge <- 0.05
label_x_nudge <- 0.04

amr_panel <- plot_grid(
  plt_amr_RWA, plt_amr_NoClaim, plt_amr_combined,
  nrow = 1,
  labels = c("A", "B", "C"),
  label_size = 32,          # unchanged per your request
  label_fontface = "bold",
  label_y = c(1 - label_y_nudge, 1 - label_y_nudge, 1 - label_y_nudge),
  label_x = c(0 + label_x_nudge, 0 + label_x_nudge, 0 + label_x_nudge),
  align = "hv"
)

micro_panel <- plot_grid(
  plt_micro_RWA, plt_micro_CONV, plt_micro_combined,
  nrow = 1,
  labels = c("D", "E", "F"),
  label_size = 32,          # unchanged
  label_fontface = "bold",
  label_y = c(1 - label_y_nudge, 1 - label_y_nudge, 1 - label_y_nudge),
  label_x = c(0 + label_x_nudge, 0 + label_x_nudge, 0 + label_x_nudge),
  align = "hv"
)

final_panel <- plot_grid(
  amr_panel,
  micro_panel,
  ncol = 1,
  rel_heights = c(1, 1)
)

final_panel_spaced <- ggdraw(final_panel) +
  theme(
    plot.margin = margin(t = 40, r = 60, b = 60, l = 60, unit = "pt"),
    panel.background = element_rect(fill = "white", colour = NA)
  )

ggsave(
  "Figures/CDFG.png",
  final_panel_spaced,
  width = 36,
  height = 30,
  dpi = 600,
  bg = "white"
)


#############################################################################################
#########################################   WASHOUT STATS   #################################
#############################################################################################

#########################################   AMR ANALYSIS   ##################################
#############################################################################################

################################################################################
#                           WASHOUT STATS — AMR
################################################################################

# --- Build distance matrix ---
both_amr_dist <- vegdist(t(otu_table(both_CDFG.css)), method = "bray")

# --- Metadata dataframe ---
both_amr_df <- as(sample_data(both_CDFG.css), "data.frame")

# --- Full model: global test ---
adonis2(
  both_amr_dist ~ Washout.Arm * Timepoint * treatment_order,
  data   = both_amr_df,
  strata = both_amr_df$Participant_ID,
  permutations = 9999,
  by = NULL
)

# --- Full model: by margin ---
adonis2(
  both_amr_dist ~ Washout.Arm * Timepoint * treatment_order,
  data   = both_amr_df,
  strata = both_amr_df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

# --- Remove 3-way interaction ---
adonis2(
  both_amr_dist ~ Washout.Arm + Timepoint + treatment_order +
    Washout.Arm:Timepoint + Washout.Arm:treatment_order + Timepoint:treatment_order,
  data   = both_amr_df,
  strata = both_amr_df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

# --- Only Washout.Arm × Timepoint interaction ---
adonis2(
  both_amr_dist ~ Washout.Arm + Timepoint + treatment_order +
    Washout.Arm:Timepoint,
  data   = both_amr_df,
  strata = both_amr_df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

# --- Fixed effects only ---
adonis2(
  both_amr_dist ~ Washout.Arm + Timepoint + treatment_order,
  data   = both_amr_df,
  strata = both_amr_df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

# --- Minimal model ---
adonis2(
  both_amr_dist ~ Washout.Arm + Timepoint,
  data   = both_amr_df,
  strata = both_amr_df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

# --- Pairwise PERMANOVA ---
pairwise_amr <- pairwise.adonis(
  both_amr_dist,
  both_amr_df$Washout.Arm,
  perm = 9999,
  p.adjust.m = "BH"
)
pairwise_amr

################################################################################
#               AMR WASHOUT — CLEAN GROUPING + SAFE PERMDISP
################################################################################

# 1. Build Bray-Curtis distance
both_amr_dist <- vegdist(t(otu_table(both_CDFG.css)), method = "bray")

# 2. Convert metadata
both_amr_df <- as(sample_data(both_CDFG.css), "data.frame")

# 3. Clean the grouping variable (Washout.Arm)
#    - trim whitespace
#    - convert blank strings to NA
both_amr_df$Washout.Arm <- trimws(both_amr_df$Washout.Arm)
both_amr_df$Washout.Arm[both_amr_df$Washout.Arm == ""] <- NA

# 4. Drop samples with NA Washout.Arm
keep_ids <- rownames(both_amr_df)[!is.na(both_amr_df$Washout.Arm)]
both_amr_df <- both_amr_df[keep_ids, , drop = FALSE]

# 5. Align distance matrix to filtered metadata
both_amr_dist <- as.dist(as.matrix(both_amr_dist)[keep_ids, keep_ids])

# 6. Drop unused factor levels
both_amr_df$Washout.Arm <- droplevels(factor(both_amr_df$Washout.Arm))

# 7. Verify alignment (must be TRUE)
stopifnot(all(rownames(both_amr_df) == labels(both_amr_dist)))

# 8. Run PERMDISP safely
disp_amr <- betadisper(both_amr_dist, both_amr_df$Washout.Arm)
permdisp_amr <- permutest(disp_amr, permutations = 9999, pairwise = TRUE)
permdisp_amr



################################################################################
#                        WASHOUT STATS — MICROBIOME
################################################################################

# --- Build distance matrix ---
both_micro_dist <- vegdist(t(otu_table(both_micro_CDFG.css)), method = "bray")

# --- Metadata dataframe ---
both_micro_df <- as(sample_data(both_micro_CDFG.css), "data.frame")

# --- Full model: global test ---
adonis2(
  both_micro_dist ~ Washout.Arm * Timepoint * treatment_order,
  data   = both_micro_df,
  strata = both_micro_df$participant_id,
  permutations = 9999,
  by = NULL
)

# --- PERMDISP ---
# Washout.Arm
disp_micro_Washout <- betadisper(both_micro_dist, both_micro_df$Washout.Arm)
permdisp_micro_Washout <- permutest(disp_micro_Washout, permutations = 9999, pairwise = TRUE)
permdisp_micro_Washout

# Timepoint
disp_micro_Timepoint <- betadisper(both_micro_dist, both_micro_df$Timepoint)
permdisp_micro_Timepoint <- permutest(disp_micro_Timepoint, permutations = 9999, pairwise = TRUE)
permdisp_micro_Timepoint

# Global (interaction of all grouping vars)
both_micro_df$Washout_Time <- interaction(
  both_micro_df$Washout.Arm,
  both_micro_df$Timepoint,
  both_micro_df$treatment_order,
  drop = TRUE
)
disp_micro_global <- betadisper(both_micro_dist, both_micro_df$Washout_Time)
permdisp_micro_global <- permutest(disp_micro_global, permutations = 9999)
permdisp_micro_global

# --- Full model: by margin ---
adonis2(
  both_micro_dist ~ Washout.Arm * Timepoint * treatment_order,
  data   = both_micro_df,
  strata = both_micro_df$participant_id,
  permutations = 9999,
  by = "margin"
)

# --- Remove 3-way interaction ---
adonis2(
  both_micro_dist ~ Washout.Arm + Timepoint + treatment_order +
    Washout.Arm:Timepoint + Washout.Arm:treatment_order + Timepoint:treatment_order,
  data   = both_micro_df,
  strata = both_micro_df$participant_id,
  permutations = 9999,
  by = "margin"
)

# --- Only Washout.Arm × Timepoint interaction ---
adonis2(
  both_micro_dist ~ Washout.Arm + Timepoint + treatment_order +
    Washout.Arm:Timepoint,
  data   = both_micro_df,
  strata = both_micro_df$participant_id,
  permutations = 9999,
  by = "margin"
)

# --- Fixed effects only ---
adonis2(
  both_micro_dist ~ Washout.Arm + Timepoint + treatment_order,
  data   = both_micro_df,
  strata = both_micro_df$participant_id,
  permutations = 9999,
  by = "margin"
)

# --- Minimal model ---
adonis2(
  both_micro_dist ~ Washout.Arm + Timepoint,
  data   = both_micro_df,
  strata = both_micro_df$participant_id,
  permutations = 9999,
  by = "margin"
)

# --- Pairwise PERMANOVA ---
pairwise_micro <- pairwise.adonis(
  both_micro_dist,
  both_micro_df$Washout.Arm,
  perm = 9999,
  p.adjust.m = "BH"
)
pairwise_micro

# --- PERMDISP (Washout.Arm only for manuscript) ---
disp_micro_final <- betadisper(both_micro_dist, both_micro_df$Washout.Arm)
permdisp_micro_final <- permutest(disp_micro_final, permutations = 9999, pairwise = TRUE)
permdisp_micro_final
