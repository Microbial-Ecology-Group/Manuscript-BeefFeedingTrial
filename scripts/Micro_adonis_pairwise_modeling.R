################################################################################
# FECAL AMR PERMANOVA — GROUP LEVEL, RELATIVE ABUNDANCE
################################################################################

# SNP genes excluded
Fecal_AMR_data.ps <- subset_samples(
  data_noSNP,
  Sample_Type == "Fecal" & col_time != "Washout"
)


Fecal_AMR_data.ps <- prune_taxa(
  taxa_sums(Fecal_AMR_data.ps) > 0,
  Fecal_AMR_data.ps
)

# Agglomerate 
Fecal_AMR_data.ps <- tax_glom(
  Fecal_AMR_data.ps,
  taxrank = "group",
  NArm = TRUE
)


Fecal_AMR_data.ps <- prune_samples(
  sample_sums(Fecal_AMR_data.ps) > 0,
  Fecal_AMR_data.ps
)

# Transform group-level counts to relative abundance
Fecal_AMR_data.ps <- transform_sample_counts(
  Fecal_AMR_data.ps,
  function(x) x / sum(x)
)

# Extract metadata
Fecal_AMR_data.ps.df <- as(
  sample_data(Fecal_AMR_data.ps),
  "data.frame"
)

# Calculate Bray-Curtis distances
Fecal_AMR_data.ps.dist <- phyloseq::distance(
  Fecal_AMR_data.ps,
  method = "bray"
)

# NMDS ordination
Fecal_AMR_data.ps.ord <- vegan::metaMDS(
  Fecal_AMR_data.ps.dist,
  try = 10,
  trymax = 100
) 

# permanova test of beta diversity, by Combined_order
Fecal_AMR_data.ps.adonis <- adonis2(Fecal_AMR_data.ps.dist ~Combined_order, data = Fecal_AMR_data.ps.df, permutations = 9999)
Fecal_AMR_data.ps.adonis #


#adonis2(Fecal_AMR_data.ps.dist ~ (trt_id * col_time): treatment_order, strata=Fecal_AMR_data.ps.df$Participant_ID , data = Fecal_AMR_data.ps.df, permutations = 9999)

#We tested whether or not there was a difference in rsponse depending on the order in which the subjects received the treatments (3 way interaction - not significant.)

# Full model, global test
adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id * col_time * treatment_order,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = NULL
)
# Full model, by margin
adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id * col_time * treatment_order,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

# no significance in three way interaction
# now specify each term individually without the three way interaction
# Global test
adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id + col_time + treatment_order + trt_id:col_time + trt_id:treatment_order + col_time:treatment_order,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = NULL
)
# By margin
adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id + col_time + treatment_order + trt_id:col_time + trt_id:treatment_order + col_time:treatment_order,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

# trt_id:treatment_order was nearly significant, reduce further to only include fixed effects and interaction between trt_id and col_time
adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id + col_time + treatment_order + trt_id:col_time + trt_id:treatment_order,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

# no Significance, but "trt_id:treatment_order" was close to significant (p = 0.07)
adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id + col_time + treatment_order + treatment_order:trt_id,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = "margin"
)
adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id + col_time + treatment_order + treatment_order:col_time,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = "margin"
)


# 
# Now we can remove the two way interactions
adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id + col_time + treatment_order,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = NULL
)

adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id + col_time + treatment_order,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

#  try to use just two fixed effects
adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id + col_time ,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = NULL
)

adonis2(
  Fecal_AMR_data.ps.dist ~ trt_id + col_time ,
  data   = Fecal_AMR_data.ps.df,
  strata = Fecal_AMR_data.ps.df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

adonis2(
  both_amr_dist ~ Washout.Arm + Timepoint,
  data = both_amr_df,
  strata = both_amr_df$Participant_ID,
  permutations = 9999,
  by = "terms"
)
adonis2(
  both_micro_dist ~ Washout.Arm + Timepoint,
  data = both_micro_df,
  strata = both_micro_df$participant_id,
  permutations = 9999,
  by = "terms"
)

adonis2(
  both_amr_dist ~ trt_id_washout + Timepoint,
  data = both_amr_df,
  strata = both_amr_df$Participant_ID,
  permutations = 9999,
  by = "margin"
)

adonis2(
  both_micro_dist ~ trt2 + Timepoint,
  data = both_micro_df,
  strata = both_micro_df$participant_id,
  permutations = 9999,
  by = "margin"
)

colnames(sample_data(AMR_data.ps))
colnames(sample_data(data_micro.ps))

table(sample_data(AMR_data.ps)$Pre_Collapse, useNA = "ifany")
table(sample_data(data_micro.ps)$timepoint, useNA = "ifany")
library(phyloseq)
library(dplyr)

count_participants <- function(ps) {
  data.frame(phyloseq::sample_data(ps)) %>%
    dplyr::group_by(Timepoint) %>%
    dplyr::summarise(
      Samples = dplyr::n(),
      Participants = dplyr::n_distinct(Participant_ID),
      .groups = "drop"
    )
}

count_participants(AMR_data.ps)
count_participants(data_noSNP)
count_participants(data_micro.ps)

# AMR
data.frame(sample_data(AMR_data.ps)) %>%
  dplyr::group_by(Pre_Collapse) %>%
  dplyr::summarise(
    Samples = dplyr::n(),
    Participants = dplyr::n_distinct(Participant_ID),
    .groups = "drop"
  ) %>%
  print(n = Inf)

# Microbiome
data.frame(sample_data(data_micro.ps)) %>%
  dplyr::group_by(timepoint) %>%
  dplyr::summarise(
    Samples = dplyr::n(),
    Participants = dplyr::n_distinct(participant_id),
    .groups = "drop"
  )
amr <- data.frame(phyloseq::sample_data(AMR_data.ps))


micro <- data.frame(phyloseq::sample_data(data_micro.ps))

micro %>%
  dplyr::filter(
    sample_type == "Fecal",
    !is.na(participant_id)
  ) %>%
  dplyr::group_by(participant_id) %>%
  dplyr::summarise(
    Timepoints = paste(sort(unique(as.character(Timepoint))), collapse = ", "),
    n_samples = dplyr::n(),
    .groups = "drop"
  ) %>%
  print(n = Inf)

amr %>%
  dplyr::filter(
    Sample_Type == "Fecal",
    !is.na(Participant_ID),
    Participant_ID != ""
  ) %>%
  dplyr::group_by(Participant_ID) %>%
  dplyr::summarise(
    Timepoints = paste(sort(unique(as.character(Timepoint))), collapse = ", "),
    n_samples = dplyr::n(),
    .groups = "drop"
  ) %>%
  print(n = Inf)



micro <- data.frame(phyloseq::sample_data(data_micro.ps))

micro %>%
  dplyr::filter(
    sample_type == "Fecal",
    !is.na(participant_id)
  ) %>%
  dplyr::group_by(participant_id) %>%
  dplyr::summarise(
    Timepoints = paste(sort(unique(as.character(Timepoint))), collapse = ", "),
    n_samples = dplyr::n(),
    .groups = "drop"
  ) %>%
  print(n = Inf)

