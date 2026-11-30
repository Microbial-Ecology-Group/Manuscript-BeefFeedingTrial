#############################################################################################
##############################   ALPHA DIVERSITY (RESISTOME + MICROBIOME)   ##############################
#############################################################################################

alpha_data_noSNP <- data_noSNP
alpha_data_noSNP_noWashout.ps <- subset_samples(alpha_data_noSNP, Combined_order != "Final_washout")
alpha_data_noSNP_noWashout.ps <- prune_taxa(taxa_sums(alpha_data_noSNP_noWashout.ps) > 0,
                                            alpha_data_noSNP_noWashout.ps)

alpha_ra_group <- tax_glom(alpha_data_noSNP_noWashout.ps, taxrank = "group")

AMR_alpha_div <- estimate_richness(alpha_ra_group, measures = c("Observed","Shannon"))
AMR_alpha_div.df <- as(sample_data(alpha_ra_group), "data.frame")
AMR_alpha_div_meta <- cbind(AMR_alpha_div, AMR_alpha_div.df)

AMR_alpha_div_meta$Combined_order <- dplyr::recode(
  as.character(AMR_alpha_div_meta$Combined_order),
  "Start_No_Claim"     = "Start No Claim Fecal",
  "Midpoint_No_Claim"  = "Midpoint No Claim Fecal",
  "End_No_Claim"       = "End No Claim Fecal",
  "Start_RWA"          = "Start RWA Fecal",
  "Midpoint_RWA"       = "Midpoint RWA Fecal",
  "End_RWA"            = "End RWA Fecal",
  "No Claim Beef"      = "No Claim Beef",
  "RWA Beef"           = "RWA Beef"
)

AMR_alpha_div_meta$Combined_order <- factor(
  AMR_alpha_div_meta$Combined_order,
  levels = c(
    "No Claim Beef","RWA Beef",
    "Start No Claim Fecal","Midpoint No Claim Fecal","End No Claim Fecal",
    "Start RWA Fecal","Midpoint RWA Fecal","End RWA Fecal"
  )
)

amr_colors <- c(
  "No Claim Beef" = "#FFD700",
  "RWA Beef" = "#117744",
  "Start No Claim Fecal" = "#990000",
  "Midpoint No Claim Fecal" = "#CC0066",
  "End No Claim Fecal" = "#FF9999",
  "Start RWA Fecal" = "#000066",
  "Midpoint RWA Fecal" = "#0000ff",
  "End RWA Fecal" = "#3366ff"
)

alpha_richness_all <- ggplot(AMR_alpha_div_meta,
                             aes(x = Combined_order, y = Observed, fill = Combined_order)) +
  theme_bw() +
  labs(y = "Observed ASVs", x = "") +
  geom_boxplot(alpha = 0.5, aes(colour = Combined_order),
               linewidth = 1.1, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.18),
             size = 3.5, shape = 21, stroke = 0.9, colour = "black") +
  scale_fill_manual(values = amr_colors) +
  scale_colour_manual(values = amr_colors) +
  theme(
    legend.position = "none",
    plot.margin = unit(c(0.3,0.8,0.8,0.8), "cm"),
    axis.title.y = element_text(size = 32, face = "plain"),    # BIGGER
    axis.text.y  = element_text(size = 24, colour = "black"),
    axis.text.x  = element_text(size = 22, colour = "black", angle = 45, hjust = 1),
    axis.ticks = element_line(colour = "black", linewidth = 1.0),
    panel.border = element_rect(colour = "black", linewidth = 1.5),
    panel.grid = element_blank()
  )

alpha_shannons_all <- ggplot(AMR_alpha_div_meta,
                             aes(x = Combined_order, y = Shannon, fill = Combined_order)) +
  theme_bw() +
  labs(y = "Shannon's diversity", x = "") +
  geom_boxplot(alpha = 0.5, aes(colour = Combined_order),
               linewidth = 1.1, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.18),
             size = 3.5, shape = 21, stroke = 0.9, colour = "black") +
  scale_fill_manual(values = amr_colors) +
  scale_colour_manual(values = amr_colors) +
  theme(
    legend.position = "none",
    plot.margin = unit(c(0.3,0.8,0.8,0.8), "cm"),
    axis.title.y = element_text(size = 32, face = "plain"),    # BIGGER
    axis.text.y  = element_text(size = 24, colour = "black"),
    axis.text.x  = element_text(size = 22, colour = "black", angle = 45, hjust = 1),
    axis.ticks = element_line(colour = "black", linewidth = 1.0),
    panel.border = element_rect(colour = "black", linewidth = 1.5),
    panel.grid = element_blank()
  )

#############################################################################################
##############################   MICROBIOME ALPHA DIVERSITY   ##############################
#############################################################################################

alpha_micro.ps <- subset_samples(data_micro.ps, Combined_order_ext != "Final_Washout")
alpha_micro.ps <- prune_taxa(taxa_sums(alpha_micro.ps) > 0, alpha_micro.ps)

micro_alpha_div <- estimate_richness(alpha_micro.ps, measures = c("Observed","Shannon"))
micro_alpha_div.df <- as(sample_data(alpha_micro.ps), "data.frame")
micro_alpha_div_meta <- cbind(micro_alpha_div, micro_alpha_div.df)

micro_alpha_div_meta$Combined_order_ext <- factor(
  as.character(micro_alpha_div_meta$Combined_order_ext),
  levels = c(
    "No Claim Beef","RWA Beef",
    "Start No Claim Fecal","Midpoint No Claim Fecal","End No Claim Fecal",
    "Start RWA Fecal","Midpoint RWA Fecal","End RWA Fecal"
  )
)

micro_colors <- c(
  "No Claim Beef" = "#cc0033",
  "RWA Beef" = "#000099",
  "Start No Claim Fecal" = "#660066",
  "Midpoint No Claim Fecal" = "#990099",
  "End No Claim Fecal" = "#cc00ff",
  "Start RWA Fecal" = "#006699",
  "Midpoint RWA Fecal" = "#00ccdd",
  "End RWA Fecal" = "#99ffff"
)

micro_alpha_richness <- ggplot(micro_alpha_div_meta,
                               aes(x = Combined_order_ext, y = Observed, fill = Combined_order_ext)) +
  theme_bw() +
  labs(y = "Observed ASVs", x = "") +   # FIX prevents "Combined_order_ext" label
  geom_boxplot(alpha = 0.5, aes(colour = Combined_order_ext),
               linewidth = 1.1, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.18),
             size = 3.5, shape = 21, stroke = 0.9, colour = "black") +
  scale_fill_manual(values = micro_colors) +
  scale_colour_manual(values = micro_colors) +
  theme(
    legend.position = "none",
    plot.margin = unit(c(0.3,0.8,0.8,0.8), "cm"),
    axis.title.y = element_text(size = 32, face = "plain"),    # BIGGER
    axis.text.y  = element_text(size = 24, colour="black"),
    axis.text.x  = element_text(size = 22, colour="black", angle = 45, hjust = 1),
    axis.ticks = element_line(colour = "black", linewidth = 1.0),
    panel.border = element_rect(colour = "black", linewidth = 1.5),
    panel.grid = element_blank()
  )

micro_alpha_shannons <- ggplot(micro_alpha_div_meta,
                               aes(x = Combined_order_ext, y = Shannon, fill = Combined_order_ext)) +
  theme_bw() +
  labs(y = "Shannon's diversity", x = "") +   # FIX prevents label showing up under plot
  geom_boxplot(alpha = 0.5, aes(colour = Combined_order_ext),
               linewidth = 1.1, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.18),
             size = 3.5, shape = 21, stroke = 0.9, colour = "black") +
  scale_fill_manual(values = micro_colors) +
  scale_colour_manual(values = micro_colors) +
  theme(
    legend.position = "none",
    plot.margin = unit(c(0.3,0.8,0.8,0.8), "cm"),
    axis.title.y = element_text(size = 32, face = "plain"),    # BIGGER
    axis.text.y  = element_text(size = 24, colour="black"),
    axis.text.x  = element_text(size = 22, colour="black", angle = 45, hjust = 1),
    axis.ticks = element_line(colour = "black", linewidth = 1.0),
    panel.border = element_rect(colour = "black", linewidth = 1.5),
    panel.grid = element_blank()
  )

###############################################
###############   AMR ALPHA R2   ##############
###############################################

# Create a simple Beef vs Fecal factor
AMR_alpha_div_meta$Sample_type_AMR <- ifelse(grepl("Fecal", AMR_alpha_div_meta$Combined_order),
                                             "Fecal", "Beef")
AMR_alpha_div_meta$Sample_type_AMR <- factor(AMR_alpha_div_meta$Sample_type_AMR,
                                             levels = c("Beef","Fecal"))

# Helper
get_r2 <- function(model) summary(model)$r.squared

### ---- AMR ALPHA: SAMPLE TYPE (BEEF vs FECAL) ---- ###

# Observed richness
lm_amr_obs <- lm(Observed ~ Sample_type_AMR, data = AMR_alpha_div_meta)
R2_amr_obs <- get_r2(lm_amr_obs)

# Shannon diversity
lm_amr_shan <- lm(Shannon ~ Sample_type_AMR, data = AMR_alpha_div_meta)
R2_amr_shan <- get_r2(lm_amr_shan)

AMR_R2_results <- data.frame(
  Measure = c("Observed", "Shannon"),
  R2 = c(R2_amr_obs, R2_amr_shan)
)

AMR_R2_results

# RESISTOME: BEEF AND FECAL R2

beef_amr <- subset(AMR_alpha_div_meta, Sample_type_AMR == "Beef")
fecal_amr <- subset(AMR_alpha_div_meta, Sample_type_AMR == "Fecal")

# Confirm group labels
table(beef_amr$Combined_order)
table(fecal_amr$Combined_order)

# Beef comparisons
data.frame(
  Measure = c("Observed", "Shannon"),
  R2 = c(
    summary(lm(Observed ~ Combined_order, data = beef_amr))$r.squared,
    summary(lm(Shannon ~ Combined_order, data = beef_amr))$r.squared
  )
)

# Fecal comparisons
data.frame(
  Measure = c("Observed", "Shannon"),
  R2 = c(
    summary(lm(Observed ~ Combined_order, data = fecal_amr))$r.squared,
    summary(lm(Shannon ~ Combined_order, data = fecal_amr))$r.squared
  )
)