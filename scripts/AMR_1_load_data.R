#############################################################################################
##############################     MICROBIOME INDIVIDUAL ORDINATION (FACETED)     ##########
#############################################################################################

# ---- Subset to remove beef samples ----
micro_fecal.ps <- subset_samples(data_micro.ps, sample_type != "Meat Rinsate")
micro_fecal.ps <- prune_taxa(taxa_sums(micro_fecal.ps) > 0, micro_fecal.ps)

# ---- Normalize with CSS ----
micro_fecal.ps.css <- phyloseq_transform_css(micro_fecal.ps, log = FALSE)

# ---- Compute Bray-Curtis distance ----
micro_dist <- phyloseq::distance(micro_fecal.ps.css, method = "bray")

# ---- Run NMDS ----
micro_ord <- ordinate(micro_fecal.ps.css, method = "NMDS", distance = micro_dist, trymax = 999)

# ---- Extract ordination data ----
ord_micro_df <- plot_ordination(micro_fecal.ps.css, micro_ord, type = "samples", color = "participant_id")
ord_micro_df$data$participant_id <- as.factor(ord_micro_df$data$participant_id)

# ---- ADD CENTROIDS FOR SPIDER PLOT ----
micro_centroids <- ord_micro_df$data %>%
  dplyr::group_by(participant_id) %>%
  dplyr::summarise(
    centroid_NMDS1 = mean(NMDS1),
    centroid_NMDS2 = mean(NMDS2),
    .groups = "drop"
  )

ord_micro_df$data <- ord_micro_df$data %>%
  left_join(micro_centroids, by = "participant_id")

# ---- Bright contrasting color palette (35 colors) ----
bright_palette_35 <- c(
  "#E6194B","#006600","#FFE119","#0082C8","#Ff3399","#911EB4","#46F0F0","#F032E6",
  "#D2F53C","#00ff00","#ff4500","#E6BEFF","#AA6E28","#800000","#808000","#000080",
  "#808080","#FFD8B1","#000000","#A9A9A9","#ff00cc","#9FE2BF","#40E0D0","#6495ED",
  "#CCCCFF","#FF69B4","#CD5C5C","#FFB6C1","#20B2AA","#87CEEB","#B0E0E6","#9932CC",
  "#FFD700","#FF4500","#ADFF2F"
)

# ---- Ordination by individual (participant_id), single plot ----
plt_micro_individuals <- ggplot(ord_micro_df$data, 
                                aes(x = NMDS1, y = NMDS2, fill = participant_id)) +
  
  # ---- SPIDER LINES ----
geom_segment(aes(x = centroid_NMDS1,
                 y = centroid_NMDS2,
                 xend = NMDS1,
                 yend = NMDS2,
                 colour = participant_id),
             alpha = 0.5,
             linewidth = 0.8) +
  
  geom_point(shape = 21, colour = "black", size = 3.5, stroke = 0.8) +
  
  scale_fill_manual(values = bright_palette_35, drop = FALSE, name = "Microbiome (Participant)") +
  scale_color_manual(values = bright_palette_35, drop = FALSE) +
  
  guides(
    fill = guide_legend(
      ncol = 6,
      byrow = TRUE,
      title.position = "top",
      override.aes = list(shape = 21, size = 6, colour = "black"),
      title.theme = element_text(size = 16, face = "bold", hjust = 0.5),
      label.theme = element_text(size = 18)
    ),
    color = "none"
  ) +
  
  labs(x = "NMDS1", y = "NMDS2") +
  
  theme_bw() +
  
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(t = 10, b = 10),
    legend.key.size = unit(1.4, "cm"),
    legend.text = element_text(size = 18, colour = "black"),
    legend.title = element_text(size = 16, face = "bold"),
    axis.text = element_text(size = 16, colour = "black"),
    axis.title = element_text(size = 20),
    axis.ticks = element_line(colour = "black", size = 0.9),
    panel.border = element_rect(colour = "black", size = 1.2),
    panel.grid = element_blank(),
    plot.margin = unit(c(0.4, 0.6, 0.6, 0.6), "cm")
  )

plt_micro_individuals


#############################################################################################
##############################        RESISTOME (AMR) INDIVIDUAL ORDINATION        ##########
#############################################################################################

# ---- Subset to remove beef samples ----
amr_fecal.ps <- subset_samples(AMR_data.ps, specific_sample_type == "Fecal")
amr_fecal.ps <- prune_taxa(taxa_sums(amr_fecal.ps) > 0, amr_fecal.ps)

# ---- Normalize with CSS ----
amr_fecal.ps.css <- phyloseq_transform_css(amr_fecal.ps, log = FALSE)

# ---- Compute Bray-Curtis distance ----
amr_dist <- phyloseq::distance(amr_fecal.ps.css, method = "bray")

# ---- Run NMDS ----
amr_ord <- ordinate(
  amr_fecal.ps.css,
  method = "NMDS",
  distance = amr_dist,
  trymax = 999
)

# ---- Extract ordination coordinates directly ----
ord_amr_df <- as.data.frame(scores(amr_ord, display = "sites"))

# ---- Add sample IDs ----
ord_amr_df$SampleID <- rownames(ord_amr_df)

# ---- Pull metadata ----
amr_metadata <- as(sample_data(amr_fecal.ps.css), "data.frame")
amr_metadata$SampleID <- rownames(amr_metadata)

# ---- Merge ordination + metadata ----
ord_amr_df <- left_join(
  ord_amr_df,
  amr_metadata,
  by = "SampleID"
)

# ---- Ensure participant IDs are factors ----
ord_amr_df$Participant_ID <- as.factor(ord_amr_df$Participant_ID)

# ---- Calculate participant centroids ----
amr_centroids <- ord_amr_df %>%
  dplyr::group_by(Participant_ID) %>%
  dplyr::summarise(
    centroid_NMDS1 = mean(NMDS1),
    centroid_NMDS2 = mean(NMDS2),
    .groups = "drop"
  )

# ---- Join centroid coordinates back to samples ----
ord_amr_spider <- ord_amr_df %>%
  left_join(amr_centroids, by = "Participant_ID")

# ---- Spider plot ----
plt_amr_individuals <- ggplot(
  ord_amr_spider,
  aes(x = NMDS1, y = NMDS2, fill = Participant_ID)
) +
  
  # ---- SPIDER LINES ----
geom_segment(
  aes(
    x = centroid_NMDS1,
    y = centroid_NMDS2,
    xend = NMDS1,
    yend = NMDS2,
    colour = Participant_ID
  ),
  alpha = 0.5,
  linewidth = 0.8
) +
  
  # ---- POINTS ----
geom_point(
  shape = 21,
  colour = "black",
  size = 3.5,
  stroke = 0.8,
  position = position_jitter(width = 0.015, height = 0.015)
) +
  
  # ---- COLORS ----
scale_fill_manual(
  values = bright_palette_35,
  drop = FALSE,
  name = "Resistome (Participant)"
) +
  
  scale_color_manual(
    values = bright_palette_35,
    drop = FALSE
  ) +
  
  # ---- LEGEND ----
guides(
  fill = guide_legend(
    ncol = 6,
    byrow = TRUE,
    title.position = "top",
    override.aes = list(
      shape = 21,
      size = 6,
      colour = "black"
    ),
    title.theme = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5
    ),
    label.theme = element_text(size = 18)
  ),
  color = "none"
) +
  
  # ---- LABELS ----
labs(
  x = "NMDS1",
  y = "NMDS2"
) +
  
  # ---- THEME ----
theme_bw() +
  
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(t = 10, b = 10),
    legend.key.size = unit(1.4, "cm"),
    legend.text = element_text(size = 18, colour = "black"),
    legend.title = element_text(size = 16, face = "bold"),
    axis.text = element_text(size = 16, colour = "black"),
    axis.title = element_text(size = 20),
    axis.ticks = element_line(colour = "black", size = 0.9),
    panel.border = element_rect(colour = "black", size = 1.2),
    panel.grid = element_blank(),
    plot.margin = unit(c(0.4, 0.6, 0.6, 0.6), "cm")
  )

plt_amr_individuals

#cOMBINE PLOTS
combined_individual_panel <- plot_grid(
  plt_amr_individuals,
  plt_micro_individuals,
  ncol = 2,
  labels = c("A", "B"),
  label_size = 18,
  label_fontface = "bold",
  align = "hv",
  axis = "tb",
  rel_widths = c(1, 1)
)

combined_individual_panel


ggsave("Figures/Participant_Panel_Supp_with_Spiders.png", 
       combined_individual_panel,
       width = 18, height = 10, dpi = 600, bg = "white")

