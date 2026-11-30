
#Fecal RWA vs No Claim at Start only
#Subset
no_beef <- subset_samples(data_noSNP, Sample_Type!="Beef Sample")

#RWA_no_beef <- subset_samples(no_beef, trt_id_washout !="No Claim")
All_Start <- subset_samples(no_beef, (Combined_order %in% c("Start_RWA", "Start_No_Claim")))
All_Start <- prune_taxa(taxa_sums(All_Start) > 0, All_Start)
All_Start.css <- phyloseq_transform_css(All_Start, log = F)

All_Start.dist <- vegdist(t(otu_table(All_Start.css)), method = "bray")
All_Start.df <- as(sample_data(All_Start.css), "data.frame")


# Pairwise PERMANOVA
all.start.permanova_AMR <- pairwise.adonis(All_Start.dist, All_Start.df$Combined_order, perm = 9999,p.adjust.m = "BH")
all.start.permanova_AMR

# (PERMDISP) ---
all.start.disper_AMR <- betadisper(All_Start.dist, All_Start.df$Combined_order)
all.start.permdisp_AMR <- permutest(all.start.disper_AMR, permutations = 9999, pairwise = TRUE)
all.start.permdisp_AMR


##### FECAL vs BEEF####
#######################
# fecal + beef samples
fecal_beef <- subset_samples(data_noSNP, Sample_Type %in% c("Fecal", "Beef Sample"))
fecal_beef <- prune_taxa(taxa_sums(fecal_beef) > 0, fecal_beef)
fecal_beef.css <- phyloseq_transform_css(fecal_beef, log = FALSE)

# Distance and metadata
fecal_beef.dist <- vegdist(t(otu_table(fecal_beef.css)), method = "bray")
fecal_beef.df <- as(sample_data(fecal_beef.css), "data.frame")

# Global PERMANOVA
adonis2(fecal_beef.dist ~ Sample_Type, data = fecal_beef.df, permutations = 9999)

# PERMDISP (variance homogeneity)
fecal_beef.disp <- betadisper(fecal_beef.dist, fecal_beef.df$Sample_Type)
permutest(fecal_beef.disp, permutations = 9999)


####Specific Meat Types####
###########################


# Subset to beef only
beef_only <- subset_samples(data_noSNP, Sample_Type == "Beef Sample")
beef_only <- prune_taxa(taxa_sums(beef_only) > 0, beef_only)
beef_only.css <- phyloseq_transform_css(beef_only, log = FALSE)

# Distance + metadata
beef_only.dist <- vegdist(t(otu_table(beef_only.css)), method = "bray")
beef_only.df <- as(sample_data(beef_only.css), "data.frame")


# --- 1. Full model, global test ---
adonis2(
  beef_only.dist ~ specific_sample_type * pool_timepoint,
  data   = beef_only.df,
  permutations = 9999,
  by = NULL
)


# --- 2. Full model, by margin ---
adonis2(
  beef_only.dist ~ specific_sample_type * pool_timepoint,
  data   = beef_only.df,
  permutations = 9999,
  by = "margin"
)


# --- 3. Reduced model: remove 2-way interaction ---
adonis2(
  beef_only.dist ~ specific_sample_type + pool_timepoint + specific_sample_type:pool_timepoint,
  data   = beef_only.df,
  permutations = 9999,
  by = "margin"
)


# --- 4. Fixed effects only (no interactions) ---
adonis2(
  beef_only.dist ~ specific_sample_type + pool_timepoint,
  data   = beef_only.df,
  permutations = 9999,
  by = "margin"
)


# --- 5. Pairwise PERMANOVA (9999 permutations, BH correction) ---
all.groups.permanova_beef <- pairwise.adonis(
  beef_only.dist,
  beef_only.df$specific_sample_type,
  perm = 9999,
  p.adjust.m = "BH"
)
all.groups.permanova_beef


# --- 6. Test homogeneity of dispersion (PERMDISP) ---
all.groups.disper_beef <- betadisper(beef_only.dist, beef_only.df$specific_sample_type)
all.groups.permdisp_beef <- permutest(all.groups.disper_beef, permutations = 9999, pairwise = TRUE)
all.groups.permdisp_beef







#############################################################################################
#####################################   MICROBIOME STATS   ##################################
#############################################################################################

#Fecal RWA vs No Claim at Start only
#Subset
no_beef_micro <- subset_samples(data_micro.ps, sample_type!="Beef Sample")

All_Start_micro <- subset_samples(no_beef_micro, (Combined_order %in% c("Start_RWA", "Start_No_Claim")))
All_Start_micro <- prune_taxa(taxa_sums(All_Start_micro) > 0, All_Start_micro)
All_Start_micro.css <- phyloseq_transform_css(All_Start_micro, log = F)

All_Start_micro.dist <- vegdist(t(otu_table(All_Start_micro.css)), method = "bray")
All_Start_micro.df <- as(sample_data(All_Start_micro.css), "data.frame")


# Pairwise PERMANOVA
all.start.permanova_micro <- pairwise.adonis(All_Start_micro.dist, All_Start_micro.df$Combined_order, perm = 9999, p.adjust.m = "BH")
all.start.permanova_micro

# (PERMDISP) ---
all.start.disper_micro <- betadisper(All_Start_micro.dist, All_Start_micro.df$Combined_order)
all.start.permdisp_micro <- permutest(all.start.disper_micro, permutations = 9999, pairwise = TRUE)
all.start.permdisp_micro


##### FECAL vs BEEF####
#######################
# fecal + beef samples
fecal_beef_micro <- subset_samples(data_micro.ps, sample_type %in% c("Fecal", "Meat Rinsate"))
fecal_beef_micro <- prune_taxa(taxa_sums(fecal_beef_micro) > 0, fecal_beef_micro)
fecal_beef_micro.css <- phyloseq_transform_css(fecal_beef_micro, log = FALSE)

# Distance and metadata
fecal_beef_micro.dist <- vegdist(t(otu_table(fecal_beef_micro.css)), method = "bray")
fecal_beef_micro.df <- as(sample_data(fecal_beef_micro.css), "data.frame")

# Global PERMANOVA
adonis2(fecal_beef_micro.dist ~ sample_type, data = fecal_beef_micro.df, permutations = 9999)

# PERMDISP (variance homogeneity)
fecal_beef_micro.disp <- betadisper(fecal_beef_micro.dist, fecal_beef_micro.df$sample_type)
permutest(fecal_beef_micro.disp, permutations = 9999)


####Specific Meat Types####
###########################

# Subset to beef only
beef_only_micro <- subset_samples(data_micro.ps, sample_type == "Meat Rinsate")
beef_only_micro <- prune_taxa(taxa_sums(beef_only_micro) > 0, beef_only_micro)
beef_only_micro.css <- phyloseq_transform_css(beef_only_micro, log = FALSE)

# Distance + metadata
beef_only_micro.dist <- vegdist(t(otu_table(beef_only_micro.css)), method = "bray")
beef_only_micro.df <- as(sample_data(beef_only_micro.css), "data.frame")


# --- 1. Full model, global test ---
adonis2(
  beef_only_micro.dist ~ specific_sample_type * pool_timepoint,
  data   = beef_only_micro.df,
  permutations = 9999,
  by = NULL
)


# --- 2. Full model, by margin ---
adonis2(
  beef_only_micro.dist ~ specific_sample_type * pool_timepoint,
  data   = beef_only_micro.df,
  permutations = 9999,
  by = "margin"
)


# --- 3. Reduced model: remove 2-way interaction ---
adonis2(
  beef_only_micro.dist ~ specific_sample_type + pool_timepoint + specific_sample_type:pool_timepoint,
  data   = beef_only_micro.df,
  permutations = 9999,
  by = "margin"
)


# --- 4. Fixed effects only (no interactions) ---
adonis2(
  beef_only_micro.dist ~ specific_sample_type + pool_timepoint,
  data   = beef_only_micro.df,
  permutations = 9999,
  by = "margin"
)


# --- 5. Pairwise PERMANOVA (9999 permutations, BH correction) ---
all.groups.permanova_beef_micro <- pairwise.adonis(
  beef_only_micro.dist,
  beef_only_micro.df$specific_sample_type,
  perm = 9999,
  p.adjust.m = "BH"
)
all.groups.permanova_beef_micro


# --- 6. Test homogeneity of dispersion (PERMDISP) ---
all.groups.disper_beef_micro <- betadisper(beef_only_micro.dist, beef_only_micro.df$specific_sample_type)
all.groups.permdisp_beef_micro <- permutest(all.groups.disper_beef_micro, permutations = 9999, pairwise = TRUE)
all.groups.permdisp_beef_micro




####RWA VS CONV BEEF####

#Subset
no_fecal <- subset_samples(data_noSNP, Sample_Type!="Fecal")
no_fecal <- prune_taxa(taxa_sums(no_fecal) > 0, no_fecal)
no_fecal.css <- phyloseq_transform_css(no_fecal, log = F)

no_fecal.dist <- vegdist(t(otu_table(no_fecal.css)), method = "bray")
no_fecal.df <- as(sample_data(no_fecal.css), "data.frame")


# --- 1. Full model, global test ---
adonis2(
  no_fecal.dist ~ treatment * pool_timepoint,
  data   = no_fecal.df,
  permutations = 9999,
  by = NULL
)


# --- 2. Full model, by margin ---
adonis2(
  no_fecal.dist ~ treatment * pool_timepoint,
  data   = no_fecal.df,
  permutations = 9999,
  by = "margin"
)


# --- 3. Reduced model: remove 2-way interaction ---
adonis2(
  no_fecal.dist ~ treatment + pool_timepoint + treatment:pool_timepoint,
  data   = no_fecal.df,
  permutations = 9999,
  by = "margin"
)


# --- 4. Fixed effects only (no interactions) ---
adonis2(
  no_fecal.dist ~ treatment + pool_timepoint,
  data   = no_fecal.df,
  permutations = 9999,
  by = "margin"
)


# --- 5. Pairwise PERMANOVA (9999 permutations, BH correction) ---
all.groups.permanova_beef_micro <- pairwise.adonis(
  no_fecal.dist,
  no_fecal.df$treatment,
  perm = 9999,
  p.adjust.m = "BH"
)
all.groups.permanova_beef_micro


# --- 6. Test homogeneity of dispersion (PERMDISP) ---
all.groups.disper_beef_micro <- betadisper(no_fecal.dist, no_fecal.df$treatment)
all.groups.permdisp_beef_micro <- permutest(all.groups.disper_beef_micro, permutations = 9999, pairwise = TRUE)
all.groups.permdisp_beef_micro










#MICROBIOME
####RWA VS CONV BEEF####

# Subset
no_fecal_micro <- subset_samples(data_micro.ps, sample_type != "Fecal")
no_fecal_micro <- prune_taxa(taxa_sums(no_fecal_micro) > 0, no_fecal_micro)
no_fecal_micro.css <- phyloseq_transform_css(no_fecal_micro, log = FALSE)

no_fecal_micro.dist <- vegdist(t(otu_table(no_fecal_micro.css)), method = "bray")
no_fecal_micro.df <- as(sample_data(no_fecal_micro.css), "data.frame")

# --- 1. Full model, global test ---
adonis2(
  no_fecal_micro.dist ~ treatment * pool_timepoint,
  data   = no_fecal_micro.df,
  permutations = 9999,
  by = NULL
)

# --- 2. Full model, by margin ---
adonis2(
  no_fecal_micro.dist ~ treatment * pool_timepoint,
  data   = no_fecal_micro.df,
  permutations = 9999,
  by = "margin"
)

# --- 3. Reduced model: remove 2-way interaction ---
adonis2(
  no_fecal_micro.dist ~ treatment + pool_timepoint + treatment:pool_timepoint,
  data   = no_fecal_micro.df,
  permutations = 9999,
  by = "margin"
)

# --- 4. Fixed effects only (no interactions) ---
adonis2(
  no_fecal_micro.dist ~ treatment + pool_timepoint,
  data   = no_fecal_micro.df,
  permutations = 9999,
  by = "margin"
)

# --- 5. Pairwise PERMANOVA (9999 permutations, BH correction) ---
all.groups.permanova_beef_micro <- pairwise.adonis(
  no_fecal_micro.dist,
  no_fecal_micro.df$treatment,
  perm = 9999,
  p.adjust.m = "BH"
)
all.groups.permanova_beef_micro

# --- 6. Test homogeneity of dispersion (PERMDISP) ---
all.groups.disper_beef_micro <- betadisper(no_fecal_micro.dist, no_fecal_micro.df$treatment)
all.groups.permdisp_beef_micro <- permutest(all.groups.disper_beef_micro, permutations = 9999, pairwise = TRUE)
all.groups.permdisp_beef_micro











#Feb 9 2026


# Subset (same samples as pairwise.adonis)
ps_start <- subset_samples(
  data_micro.ps,
  sample_type == "Fecal" &
    Combined_order %in% c("Start_RWA", "Start_No_Claim")
)

ps_start <- prune_taxa(taxa_sums(ps_start) > 0, ps_start)
ps_start.css <- phyloseq_transform_css(ps_start, log = FALSE)

# Distance + metadata
dist_start <- vegdist(t(otu_table(ps_start.css)), method = "bray")
meta_start <- as(sample_data(ps_start.css), "data.frame")
meta_start$Combined_order <- factor(meta_start$Combined_order)

# PERMANOVA (this gives p AND R2)
adon_start <- adonis2(
  dist_start ~ Combined_order,
  data = meta_start,
  permutations = 9999
)

adon_start



# Start vs End (representative nonsignificant comparison)
ps_SE <- subset_samples(
  data_micro.ps,
  sample_type == "Fecal" &
    timepoint %in% c("Start", "End")
)

ps_SE <- prune_taxa(taxa_sums(ps_SE) > 0, ps_SE)
ps_SE.css <- phyloseq_transform_css(ps_SE, log = FALSE)

dist_SE <- vegdist(t(otu_table(ps_SE.css)), method = "bray")
meta_SE <- as(sample_data(ps_SE.css), "data.frame")
meta_SE$timepoint <- factor(meta_SE$timepoint)

adon_SE <- adonis2(
  dist_SE ~ timepoint,
  data = meta_SE,
  permutations = 9999
)

R2_SE <- adon_SE$R2[1]
R2_SE


