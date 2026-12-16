###########################################################################
####                        CHAPTER I                                   ####
####                    Reanalyses 2026                                 ####
####       Alpha and Beta diversity analyses — prob dataset (>=2/3 PCR) ####
####                                                                   ####
###########################################################################

# 1. Set directory ####
setwd("C:/Users/jguenat/OneDrive - Université de Lausanne/PhD_Analyses/Chapter_1_Effect_of_treat_on_div")

# 2. Packages ####
library(tidyverse)
library(glmmTMB)
library(DHARMa)
library(vegan)
library(car)
library(broom.mixed)
library(flextable)
library(officer)
library(patchwork)
library(ggrepel)
library(performance)
library(effects)
library(cowplot)
library(MuMIn)
library(permute)
library(emmeans)

################################################################################
####       beta div        #####################################################
################################################################################
# 1. LOAD PRES/ABS DATA and METADATA ####

rm(list = ls())
pa        <- read.csv("../Cleaning_data/final_datasets/pres_abs_prob_mergedrep_euka_DNA.csv",
                      header = T, sep = ",")
samp        <- read.csv("../Cleaning_data/final_datasets/sample_mapping_names.csv",
                        header = T, sep = ";")
samples_pla <- read.csv("../Cleaning_data/sample_names.csv",
                        sep = ";", header = T)
metadata    <- read.csv("../Cleaning_data/Samples_info_Planaqua.csv",
                        header = T, sep = ";", dec = ",", encoding = "latin1")
load("../Graph_settings.RData")


#Biplot function 
# Labels and colours are matched by row name (predator0, nutrients1, interaction),
# so each arrow always gets its own label AND its own colour.
make_cca_biplot <- function(cca_result, title, var_exp) {
  sp_scores  <- as.data.frame(scores(cca_result, display = "species"))
  env_scores <- as.data.frame(scores(cca_result, display = "bp"))
  env_scores$Variable <- case_when(
    rownames(env_scores) == "predator0"            ~ "Predator absence",
    rownames(env_scores) == "nutrients1"           ~ "Nutrient addition",
    rownames(env_scores) == "predator0:nutrients1" ~ "Interaction"
  )
  env_scores$Color <- case_when(
    rownames(env_scores) == "predator0"            ~ "#9BA447",
    rownames(env_scores) == "nutrients1"           ~ "#E66100",
    rownames(env_scores) == "predator0:nutrients1" ~ "#B01D8C"
  )
  
  ggplot() +
    geom_point(data = sp_scores, aes(x = CCA1, y = CCA2),
               color = "black", alpha = 0.5, size = 4) +
    geom_segment(data = env_scores,
                 aes(x = 0, y = 0, xend = CCA1, yend = CCA2, color = Color),
                 arrow = arrow(length = unit(1, "cm")), linewidth = 3) +
    geom_text(data = env_scores,
              aes(x = CCA1 * 1.1, y = CCA2 * 1.2, label = Variable, color = Color),
              size = 8, fontface = "bold") +
    scale_color_identity() +
    coord_fixed(xlim = c(-1.2, 1.2), ylim = c(-1.2, 1.2)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey11") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey11") +
    labs(title = title,
         x = paste0("CCA1 (", round(var_exp[1], 1), "%)"),
         y = paste0("CCA2 (", round(var_exp[2], 1), "%)")) +
    theme_minimal() +
    theme(axis.title = element_text(size = 22),
          axis.text  = element_text(size = 20),
          plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
}


#########################################################
# 2. CCA on GENUS threshold comparison ##################
## 2.1 Build genus matrix ####
genus_all <- pa %>%
  dplyr::select(c(9, 11:ncol(.))) %>%
  group_by(genus) %>%
  summarize(across(where(is.numeric), sum, na.rm = TRUE)) %>%
  mutate(across(where(is.numeric), ~ ifelse(. > 0, 1, 0))) %>%
  filter(!is.na(genus) & genus != "NA")

genus_all            <- as.data.frame(genus_all)
row.names(genus_all) <- genus_all$genus
genus_all            <- genus_all[, -1]
genus_all            <- t(genus_all)
genus_all            <- as.data.frame(genus_all)
genus_all            <- genus_all %>% rownames_to_column("sample_ID")

## 2.2 Adding the metadata ####
samp_unique <- samp[!duplicated(samp$Simplified_Name), ]
genus_all   <- merge(samp_unique, genus_all, by.x = "Simplified_Name", by.y = "sample_ID")
genus_all   <- merge(genus_all, samples_pla[, c("X", "Samples_names")],
                     by.x = "Sample_ID", by.y = "X", all.x = TRUE)
genus_metadat <- merge(metadata, genus_all, by.x = "Samples_ID", by.y = "Samples_names")

## 2.3 Selecting monthly data only ####
genus_metadat <- genus_metadat %>%
  filter(Sampling_type == "Monthly")

## 2.4 Column predators and nutrients ####
genus_metadat_prednutr <- genus_metadat %>%
  mutate(
    predator = case_when(
      Treatment %in% c("NP", "P") ~ 1,
      Treatment %in% c("none", "N") ~ 0
    ),
    nutrients = case_when(
      Treatment %in% c("NP", "N") ~ 1,
      Treatment %in% c("none", "P") ~ 0
    )
  )

genus_metadat_prednutr$predator  <- factor(genus_metadat_prednutr$predator,  levels = c(1, 0))
genus_metadat_prednutr$nutrients <- factor(genus_metadat_prednutr$nutrients, levels = c(0, 1))

rm(genus_all, genus_metadat, samp_unique)

## 2.5 Extract genus matrix and env matrix ####
genus_data   <- genus_metadat_prednutr[, 27:(ncol(genus_metadat_prednutr) - 2)]
genus_matrix <- as.matrix(genus_data)
dim(genus_matrix)

# Check: the matrix contains only genera (no metadata columns slipped in)
stopifnot(!any(c("predator", "nutrients", "Lake_ID", "Collection_month") %in% colnames(genus_matrix)))

genus_metadat_prednutr <- genus_metadat_prednutr %>%
  mutate(Collection_month = case_when(
    Collection_month == "April22"   ~ "April22",
    Collection_month == "May"       ~ "May22",
    Collection_month == "June"      ~ "June22",
    Collection_month == "July"      ~ "July22",
    Collection_month == "August"    ~ "Aug22",
    Collection_month == "September" ~ "Sept22",
    Collection_month == "October"   ~ "Oct22",
    Collection_month == "November"  ~ "Nov22",
    Collection_month == "December"  ~ "Dec22",
    Collection_month == "January"   ~ "Janv23",
    Collection_month == "February"  ~ "Feb23",
    Collection_month == "March"     ~ "March23",
    Collection_month == "April23"   ~ "April23"
  ))

env_data_genus <- genus_metadat_prednutr[, c("Collection_month", "Lake_ID", "predator", "nutrients")]
summary(env_data_genus)


## 2.6 Presence distribution ####
#We first compute the frequence of occurence of genera through all the samples (full dataset, 149 samples).
genus_presence <- colSums(genus_matrix > 0) / nrow(genus_matrix) * 100

presence_df_genus <- data.frame(
  genus    = names(genus_presence),
  presence = genus_presence
)

presence_plot_genus <- ggplot(presence_df_genus, aes(x = presence)) +
  geom_histogram(binwidth = 1, fill = "#196971", color = "white", alpha = 0.8) +
  scale_x_continuous(breaks = seq(0, 100, by = 1)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(title = "Distribution of Genus Presence in Samples",
       x = "Presence (%)", y = "Number of Genera") +
  theme_jg_bottom
presence_plot_genus

thresholds <- c(0, 1, 5, 10)

for (thresh in thresholds) {
  cat(sprintf("Genera present in <= %d%%: %d\n", thresh, sum(genus_presence <= thresh)))
}

# Full dataset (149 samples) — the CCAs use the balanced dataset
#Genera present in <= 0%: 42
#Genera present in <= 1%: 103
#Genera present in <= 5%: 208
#Genera present in <= 10%: 262

## 2.7 Check where the missing samples fall ####
# we have some missing data, so first we need to check where they fall. 

# Lake x month table: 1 = sampled, 0 = missing
sampling_table <- table(env_data_genus$Lake_ID, env_data_genus$Collection_month)
sampling_table

# One row per lake with its treatment (12 rows)
lake_trt <- env_data_genus %>% distinct(Lake_ID, predator, nutrients)
lake_trt
table(env_data_genus$Lake_ID)     

# List of missing lake-month combinations, with their treatment
missing_samples <- as.data.frame(sampling_table)
colnames(missing_samples) <- c("Lake_ID", "Collection_month", "Freq")
missing_samples <- missing_samples %>%
  filter(Freq == 0) %>%
  mutate(Lake_ID = as.character(Lake_ID)) %>%
  left_join(lake_trt, by = "Lake_ID")
missing_samples

# Number of lakes sampled per month (max 12)
table(env_data_genus$Collection_month)

# Number of lakes sampled per treatment combination and month (max 3)
table(paste0("Pred", env_data_genus$predator, "_Nutr", env_data_genus$nutrients),
      env_data_genus$Collection_month)

#here we can identify that there is 1 month that are problematic 
#Dec22 missing 1 Pred-/Nutr- (L2)

#--> here our main focus isn't the time, so we will subsample the dataset to keep 
#only the month for which we have all the samples. SO we have 108 samples. 

## 2.8 Balanced dataset: months where all 12 lakes were sampled ####
complete_months <- names(which(table(env_data_genus$Collection_month) == 12))
complete_months                                  # should be 9 months

keep_bal         <- env_data_genus$Collection_month %in% complete_months
env_bal          <- env_data_genus[keep_bal, ]
genus_matrix_bal <- genus_matrix[keep_bal, ]

# Sort by lake, then month (whole-plot permutations move blocks of rows)
ord_bal          <- order(env_bal$Lake_ID, env_bal$Collection_month)
env_bal          <- env_bal[ord_bal, ]
genus_matrix_bal <- genus_matrix_bal[ord_bal, ]
env_bal$Collection_month <- as.factor(env_bal$Collection_month)
env_bal$Collection_month <- droplevels(env_bal$Collection_month)

dim(genus_matrix_bal)                            # 108 x 354
table(env_bal$Lake_ID)                           # 9 for every lake
table(env_bal$predator, env_bal$nutrients)       # 27 in each cell

# Check: balanced design (every lake has the same 9 months)
stopifnot(all(table(env_bal$Lake_ID) == 12))

# Presence recomputed on the balanced dataset
genus_presence_bal <- colSums(genus_matrix_bal > 0) / nrow(genus_matrix_bal) * 100

## 2.9 Permutation scheme: swap whole lakes, keep each time series intact ####
h <- how(within = Within(type = "none"),
         plots  = Plots(strata = env_bal$Lake_ID, type = "free"),
         nperm  = 999)



## 2.10 CCA — 0% threshold ####
genus_matrix_0 <- genus_matrix_bal[, genus_presence_bal > 0]
dim(genus_matrix_0)

# Full model: inertia partition + biplot
cca_genus_0 <- vegan::cca(genus_matrix_0 ~ predator * nutrients +      # CHANGED: predator * nutrients (interaction label in the biplot)
                            Condition(Collection_month),
                          data = env_bal)
print(cca_genus_0)

#do the 4 treatements differs: 
set.seed(1)
anova_0 <- anova.cca(cca_genus_0, permutations = h)
print(anova_0)

#they don't differ 

# by terms --> not used 
set.seed(1)
anova_terms_0 <- anova.cca(cca_genus_0, by = "terms", permutations = h)
print(anova_terms_0)

# Interaction: marginal test in the full model
set.seed(1)
anova_inter_0 <- anova.cca(cca_genus_0, by = "margin", permutations = h)
print(anova_inter_0)

# Main effects: marginal tests in the additive model
cca_main_0 <- vegan::cca(genus_matrix_0 ~ predator + nutrients +
                           Condition(Collection_month),
                         data = env_bal)
set.seed(1)
anova_main_0 <- anova.cca(cca_main_0, by = "margin", permutations = h)
print(anova_main_0)

# One table: predator, nutrients, interaction, residual (for section 12)
anova_genus_0 <- rbind(as.data.frame(anova_main_0)[1:2, ],
                       as.data.frame(anova_inter_0))
print(anova_genus_0)

var_exp_genus_0 <- summary(cca_genus_0)$cont$importance[2, 1:2] * 100
biplot_genus_0  <- make_cca_biplot(cca_genus_0, "CCA Genus — 0% threshold", var_exp_genus_0)
print(biplot_genus_0)

## 2.11 CCA — 1% threshold ####
genus_matrix_1 <- genus_matrix_bal[, genus_presence_bal > 1]
dim(genus_matrix_1)

# Full model: inertia partition + biplot
cca_genus_1 <- vegan::cca(genus_matrix_1 ~ predator * nutrients +
                            Condition(Collection_month),
                          data = env_bal)
print(cca_genus_1)

#do the 4 treatements differs: 
set.seed(1)
anova_1 <- anova.cca(cca_genus_1, permutations = h)
print(anova_1)

#they don't differ 

# by terms
set.seed(1)
anova_terms_1 <- anova.cca(cca_genus_1, by = "terms", permutations = h)
print(anova_terms_1)

# Interaction: marginal test in the full model
set.seed(1)
anova_inter_1 <- anova.cca(cca_genus_1, by = "margin", permutations = h)
print(anova_inter_1)

# Main effects: marginal tests in the additive model
cca_main_1 <- vegan::cca(genus_matrix_1 ~ predator + nutrients +
                           Condition(Collection_month),
                         data = env_bal)
set.seed(1)
anova_main_1 <- anova.cca(cca_main_1, by = "margin", permutations = h)
print(anova_main_1)

# One table: predator, nutrients, interaction, residual (for section 12)
anova_genus_1 <- rbind(as.data.frame(anova_main_1)[1:2, ],
                       as.data.frame(anova_inter_1))
print(anova_genus_1)

var_exp_genus_1 <- summary(cca_genus_1)$cont$importance[2, 1:2] * 100
biplot_genus_1  <- make_cca_biplot(cca_genus_1, "CCA Genus — 1% threshold", var_exp_genus_1)
print(biplot_genus_1)


## 2.12 CCA — 5% threshold (MAIN ANALYSIS) ####
genus_matrix_5 <- genus_matrix_bal[, genus_presence_bal > 5]
dim(genus_matrix_5)

# Full model: inertia partition + biplot
cca_genus_5 <- vegan::cca(genus_matrix_5 ~ predator * nutrients +
                            Condition(Collection_month),
                          data = env_bal)
print(cca_genus_5)

#do the 4 treatements differs: 
set.seed(1)
anova_5 <- anova.cca(cca_genus_5, permutations = h)
print(anova_5)

#no sig. : p = 0.256

#by terms --> not used (not working)
set.seed(1)
anova_terms_5 <- anova.cca(cca_genus_5, by = "terms", permutations = h)
print(anova_terms_5)

# Interaction: marginal test in the full model
set.seed(1)
anova_inter_5 <- anova.cca(cca_genus_5, by = "margin", permutations = h)
print(anova_inter_5)

# Main effects: marginal tests in the additive model
cca_main_5 <- vegan::cca(genus_matrix_5 ~ predator + nutrients +
                           Condition(Collection_month),
                         data = env_bal)
set.seed(1)
anova_main_5 <- anova.cca(cca_main_5, by = "margin", permutations = h)
print(anova_main_5)

# One table: predator, nutrients, interaction, residual (for section 12)
anova_genus_5 <- rbind(as.data.frame(anova_main_5)[1:2, ],
                       as.data.frame(anova_inter_5))
print(anova_genus_5)

var_exp_genus_5 <- summary(cca_genus_5)$cont$importance[2, 1:2] * 100
biplot_genus_5  <- make_cca_biplot(cca_genus_5, "CCA Genus — 5% threshold", var_exp_genus_5)
print(biplot_genus_5)

## 2.13 CCA — 10% threshold ####
genus_matrix_10 <- genus_matrix_bal[, genus_presence_bal > 10]
dim(genus_matrix_10)

# Full model: inertia partition + biplot
cca_genus_10 <- vegan::cca(genus_matrix_10 ~ predator * nutrients +
                             Condition(Collection_month),
                           data = env_bal)
print(cca_genus_10)

#do the 4 treatements differs: 
set.seed(1)
anova_10 <- anova.cca(cca_genus_10, permutations = h)
print(anova_10)

#marginally p = 0.053

# by terms 
set.seed(1)
anova_terms_10 <- anova.cca(cca_genus_10, by = "terms", permutations = h)
print(anova_terms_10)

# Interaction: marginal test in the full model
set.seed(1)
anova_inter_10 <- anova.cca(cca_genus_10, by = "margin", permutations = h)
print(anova_inter_10)

# Main effects: marginal tests in the additive model
cca_main_10 <- vegan::cca(genus_matrix_10 ~ predator + nutrients +
                            Condition(Collection_month),
                          data = env_bal)
set.seed(1)
anova_main_10 <- anova.cca(cca_main_10, by = "margin", permutations = h)
print(anova_main_10)

# One table: predator, nutrients, interaction, residual (for section 12)
anova_genus_10 <- rbind(as.data.frame(anova_main_10)[1:2, ],
                        as.data.frame(anova_inter_10))
print(anova_genus_10)

var_exp_genus_10 <- summary(cca_genus_10)$cont$importance[2, 1:2] * 100
biplot_genus_10  <- make_cca_biplot(cca_genus_10, "CCA Genus — 10% threshold", var_exp_genus_10)
print(biplot_genus_10)

## 2.14 2×2 biplot comparison panel ####
# Reusable mini-biplot for threshold panels (labels and colours matched by row name)
make_threshold_biplot <- function(cca_res, title_str, var_exp) {
  sp_df  <- as.data.frame(scores(cca_res, display = "species"))
  env_df <- as.data.frame(scores(cca_res, display = "bp"))
  env_df$Variable <- case_when(
    rownames(env_df) == "predator0"            ~ "Pred-",
    rownames(env_df) == "nutrients1"           ~ "Nutr+",
    rownames(env_df) == "predator0:nutrients1" ~ "Pred- × Nutr+"
  )
  env_df$Color <- case_when(
    rownames(env_df) == "predator0"            ~ "#9BA447",
    rownames(env_df) == "nutrients1"           ~ "#E66100",
    rownames(env_df) == "predator0:nutrients1" ~ "#B01D8C"
  )
  
  ggplot() +
    geom_point(data = sp_df, aes(x = CCA1, y = CCA2),
               color = "black", alpha = 0.4, size = 1.5) +
    geom_segment(data = env_df,
                 aes(x = 0, y = 0, xend = CCA1, yend = CCA2, color = Color),
                 arrow = arrow(length = unit(0.4, "cm")), linewidth = 1) +
    geom_text(data = env_df,
              aes(x = CCA1 * 1.1, y = CCA2 * 1.15, label = Variable, color = Color),
              size = 3.5, fontface = "bold") +
    scale_color_identity() +
    coord_fixed(xlim = c(-1.3, 1.3), ylim = c(-1.3, 1.3)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    labs(title = title_str,
         x = paste0("CCA1 (", round(var_exp[1], 1), "%)"),
         y = paste0("CCA2 (", round(var_exp[2], 1), "%)")) +
    theme_minimal() +
    theme(plot.title = element_text(size = 10, face = "bold"),
          axis.title = element_text(size = 9),
          axis.text  = element_text(size = 8))
}


gen_threshold_panel <- gridExtra::grid.arrange(
  make_threshold_biplot(cca_genus_0,  "Genus — 0% threshold",  var_exp_genus_0),
  make_threshold_biplot(cca_genus_1,  "Genus — 1% threshold",  var_exp_genus_1),
  make_threshold_biplot(cca_genus_5,  "Genus — 5% threshold",  var_exp_genus_5),
  make_threshold_biplot(cca_genus_10, "Genus — 10% threshold", var_exp_genus_10),
  ncol = 2,
  top  = grid::textGrob("CCA Genus — sparse taxon removal comparison",
                        gp = grid::gpar(fontsize = 13, fontface = "bold"))
)

ggsave("figures/FigS9_gen_threshold_comparison.png",
       plot = gen_threshold_panel, width = 8, height = 8, dpi = 300, bg = "white")


#########################################################
# 3. Final CCA on GENUS 5% ##################
## 3.1 CCA -5% threshold ####
genus_matrix_5 <- genus_matrix_bal[, genus_presence_bal > 5]
dim(genus_matrix_5)

# Full model: inertia partition
ccaFULL_genus_5 <- vegan::cca(genus_matrix_5 ~ predator * nutrients +
                                Condition(Collection_month),
                              data = env_bal)
print(ccaFULL_genus_5)

# Additive model
ccaADD_genus_5 <- vegan::cca(genus_matrix_5 ~ predator + nutrients +
                               Condition(Collection_month),
                             data = env_bal)
print(ccaADD_genus_5)

## 3.2 Analysis PERMANOVA ####
h <- how(within = Within(type = "none"),
         plots  = Plots(strata = env_bal$Lake_ID, type = "free"),
         nperm  = 999)

#do the 4 treatements differs: 
set.seed(1)
anova_5 <- anova.cca(ccaFULL_genus_5, permutations = h)
print(anova_5)
#no sig. : p = 0.256

# Interaction: marginal test in the full model
set.seed(1)
anova_inter_5 <- anova.cca(ccaFULL_genus_5, by = "margin", permutations = h)
print(anova_inter_5)

# Main effects: marginal tests in the additive model
set.seed(1)
anova_main_5 <- anova.cca(ccaADD_genus_5, by = "margin", permutations = h)
print(anova_main_5)


# One table: predator, nutrients, interaction, residual (for section 12)
anova_genus_5 <- rbind(as.data.frame(anova_main_5)[1:2, ],
                       as.data.frame(anova_inter_5))
print(anova_genus_5)

var_exp_genus_5 <- summary(ccaFULL_genus_5)$cont$importance[2, 1:2] * 100


## 3.3 Tables S5 to S7 — genus (5% threshold) ####

# Helper function — convert vegan anova to clean data frame
make_anova_df <- function(anova_result, threshold_label) {
  df <- as.data.frame(anova_result)
  df$Effect <- rownames(df)
  rownames(df) <- NULL
  df$Threshold <- threshold_label
  
  names(df)[names(df) == "Pr(>F)"] <- "p_value"
  
  df$Significance <- case_when(
    df$p_value <= 0.001 ~ "***",
    df$p_value <= 0.01  ~ "**",
    df$p_value <= 0.05  ~ "*",
    df$p_value <= 0.1   ~ ".",
    TRUE ~ ""
  )
  
  df$ChiSquare <- round(df$ChiSquare, 3)
  df$F         <- round(df$F,       3)
  df$p_value   <- round(df$p_value, 3)
  
  df$`p-value` <- ifelse(is.na(df$p_value), "",
                         paste0(sprintf("%.3f", df$p_value), " ", df$Significance))
  
  df <- df[, c("Threshold", "Effect", "Df", "ChiSquare", "F", "p-value")]
  
  return(df)
}

### 3.3.1 CCA tables ####
tot_5      <- ccaFULL_genus_5$tot.chi
cond_5     <- ccaFULL_genus_5$pCCA$tot.chi
constr_5   <- ccaFULL_genus_5$CCA$tot.chi
unconstr_5 <- ccaFULL_genus_5$CA$tot.chi
nomonth_5  <- constr_5 + unconstr_5          # inertia after removing collection month

# Inertia partition
cca_inertia_gen5_df <- data.frame(
  Component = c("Total",
                "Conditional (collection month)",
                "Constrained (predator × nutrients)",
                "Unconstrained (residual)"),
  Inertia   = c(tot_5, cond_5, constr_5, unconstr_5),
  `% total` = c(tot_5, cond_5, constr_5, unconstr_5) / tot_5 * 100,
  `% after month removed` = c(NA, NA, constr_5, unconstr_5) / nomonth_5 * 100,
  check.names = FALSE
)

# Eigenvalues: all constrained axes + first 3 unconstrained
ev_c_5 <- eigenvals(ccaFULL_genus_5, model = "constrained")
ev_u_5 <- eigenvals(ccaFULL_genus_5, model = "unconstrained")[1:3]

cca_eigen_gen5_df <- data.frame(
  Axis       = c(names(ev_c_5), names(ev_u_5)),
  Eigenvalue = c(ev_c_5, ev_u_5),
  `% total`  = c(ev_c_5, ev_u_5) / tot_5 * 100,
  `% after month removed` = c(ev_c_5, ev_u_5) / nomonth_5 * 100,
  check.names = FALSE
)

ft_cca_inertia_gen5 <- flextable(cca_inertia_gen5_df) %>%
  colformat_double(j = "Inertia", digits = 3) %>%
  colformat_double(j = c("% total", "% after month removed"), digits = 2) %>%
  theme_vanilla() %>%
  add_header_lines("CCA inertia partition — Genus (>5% threshold)") %>%
  add_footer_lines(paste0("n = ", nrow(genus_matrix_5), " samples, ",
                          ncol(genus_matrix_5), " genera. ",
                          "Collection month included as conditioning variable.")) %>%
  autofit()

ft_cca_eigen_gen5 <- flextable(cca_eigen_gen5_df) %>%
  colformat_double(j = "Eigenvalue", digits = 3) %>%
  colformat_double(j = c("% total", "% after month removed"), digits = 2) %>%
  theme_vanilla() %>%
  add_header_lines("CCA eigenvalues — Genus (>5% threshold)") %>%
  add_footer_lines("CCA: constrained axes; CA: first unconstrained axes.") %>%
  autofit()

doc_cca5 <- read_docx() %>%
  body_add_flextable(ft_cca_inertia_gen5) %>%
  body_add_par("") %>%
  body_add_flextable(ft_cca_eigen_gen5)
print(doc_cca5, target = "table/TableS5&6_CCA_genus_5pct.docx")

### 3.3.2 PERMANOVA table ####
overall_5 <- make_anova_df(anova_5, ">5%")[1, ]
overall_5$Effect <- "Overall (4 treatments)"

cca_anova_gen5_df <- rbind(overall_5,
                           make_anova_df(anova_genus_5, ">5%"))
colnames(cca_anova_gen5_df) <- c("Threshold", "Effect", "df", "Inertia", "F value", "p-value")

cca_anova_gen5_df$Effect <- dplyr::recode(cca_anova_gen5_df$Effect,
                                          "predator"           = "Pred-",
                                          "nutrients"          = "Nutr+",
                                          "predator:nutrients" = "Pred- × Nutr+")

ft_cca_anova_gen5 <- flextable(cca_anova_gen5_df) %>%
  colformat_double(j = c("Inertia", "F value"), digits = 3) %>%
  bold(i = grepl("\\*", cca_anova_gen5_df$`p-value`), j = "p-value") %>%
  theme_vanilla() %>%
  add_header_lines("PERMANOVA on the CCA — Genus (>5% threshold)") %>%
  add_footer_lines(paste0(
    "Main effects: marginal tests in the additive model (residual df = 97); ",
    "interaction: marginal test in the full model (residual df = 96). ",
    "Collection month as conditioning variable; 999 permutations of whole lakes.")) %>%
  autofit()

doc_perm5 <- read_docx() %>%
  body_add_flextable(ft_cca_anova_gen5)
print(doc_perm5, target = "table/TableS7_PERMANOVA_genus_5pct.docx")

## 3.4 BIPLOTS ####
### 3.4.1 Figure 2 - bIPLOT TREATMENTS ####
# Treatment label for each sample (same row order as the CCA)
treat_lab_gen5 <- case_when(
  env_bal$predator == 1 & env_bal$nutrients == 0 ~ "Pred+/Nutr-",
  env_bal$predator == 1 & env_bal$nutrients == 1 ~ "Pred+/Nutr+",
  env_bal$predator == 0 & env_bal$nutrients == 0 ~ "Pred-/Nutr-",
  env_bal$predator == 0 & env_bal$nutrients == 1 ~ "Pred-/Nutr+"
)
table(treat_lab_gen5)      # 27 in each

site_df_genus5 <- as.data.frame(scores(ccaFULL_genus_5, display = "sites"))
site_df_genus5$Treatment <- factor(treat_lab_gen5,
                                   levels = c("Pred+/Nutr-", "Pred+/Nutr+",
                                              "Pred-/Nutr-", "Pred-/Nutr+"))

treatment_shapes <- c(
  "Pred+/Nutr-" = 16,
  "Pred+/Nutr+" = 17,
  "Pred-/Nutr-" = 15,
  "Pred-/Nutr+" = 18
)

env_df_gen5 <- as.data.frame(scores(ccaFULL_genus_5, display = "bp"))
env_df_gen5$Variable <- case_when(
  rownames(env_df_gen5) == "predator0"            ~ "Pred-",
  rownames(env_df_gen5) == "nutrients1"           ~ "Nutr+",
  rownames(env_df_gen5) == "predator0:nutrients1" ~ "Pred- × Nutr+",
  TRUE                                             ~ rownames(env_df_gen5)
)

arrow_scale_sites <- 0.9 * max(abs(site_df_genus5[, c("CCA1", "CCA2")])) /
  max(abs(env_df_gen5[, c("CCA1", "CCA2")]))

# Axis %: inertia after removing collection month (same as Table S6)
Fig2_CCA_treat <- ggplot() +
  geom_point(data = site_df_genus5,
             aes(x = CCA1, y = CCA2, color = Treatment, shape = Treatment),
             size = 3, alpha = 0.75) +
  stat_ellipse(data = site_df_genus5,
               aes(x = CCA1, y = CCA2, color = Treatment),
               type = "t", level = 0.75,
               linetype = "dashed", linewidth = 0.6, alpha = 0.6) +
  geom_segment(data = env_df_gen5,
               aes(x = 0, y = 0,
                   xend = CCA1 * arrow_scale_sites * 0.8,
                   yend = CCA2 * arrow_scale_sites * 0.8),
               arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
               linewidth = 1.2, color = "black", alpha = 0.9) +
  geom_text(data = env_df_gen5,
            aes(x = CCA1 * arrow_scale_sites * 0.95,
                y = CCA2 * arrow_scale_sites * 0.95,
                label = Variable),
            size = 4, fontface = "bold", color = "black") +
  scale_color_manual(values = custom_colors, name = "Treatment") +
  scale_shape_manual(values = treatment_shapes, name = "Treatment") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80", alpha = 0.7, linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray80", alpha = 0.7, linewidth = 0.5) +
  coord_fixed(xlim = c(-11, 11)) +
  labs(x = paste0("CCA1 (", round(var_exp_genus_5[1], 1), "%)"),
       y = paste0("CCA2 (", round(var_exp_genus_5[2], 1), "%)"),
       title = "") +
  theme_jg_right +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        legend.position  = "right")

print(Fig2_CCA_treat)

ggsave("figures/M2-Fig2_CCA_treatments.png",  Fig2_CCA_treat, width = 7, height = 5, dpi = 700, units = "in", bg = "white")
ggsave("figures/M2-Fig2_CCA_treatments.pdf",  Fig2_CCA_treat, width = 7, height = 5, dpi = 600, units = "in", bg = "white")
ggsave("figures/M2-Fig2_CCA_treatments.tiff", Fig2_CCA_treat, width = 7, height = 5, dpi = 600, units = "in", bg = "white")

### 3.4.2 Figure S11 -BIPLOT genus ####
# Treatment centroids in the constrained space (all 3 axes)
lc_scores_gen5   <- scores(ccaFULL_genus_5, display = "lc",      choices = 1:3)
sp_scores_gen5_3 <- scores(ccaFULL_genus_5, display = "species", choices = 1:3)

lc_df_gen5 <- as.data.frame(lc_scores_gen5)
lc_df_gen5$Treatment <- treat_lab_gen5

centroids_gen5 <- lc_df_gen5 %>%
  group_by(Treatment) %>%
  summarise(CCA1 = mean(CCA1), CCA2 = mean(CCA2), CCA3 = mean(CCA3))
centroids_gen5

# Score of each genus for each treatment combination
cent_PpNm <- unlist(centroids_gen5[centroids_gen5$Treatment == "Pred+/Nutr-", c("CCA1", "CCA2", "CCA3")])
cent_PpNp <- unlist(centroids_gen5[centroids_gen5$Treatment == "Pred+/Nutr+", c("CCA1", "CCA2", "CCA3")])
cent_PmNm <- unlist(centroids_gen5[centroids_gen5$Treatment == "Pred-/Nutr-", c("CCA1", "CCA2", "CCA3")])
cent_PmNp <- unlist(centroids_gen5[centroids_gen5$Treatment == "Pred-/Nutr+", c("CCA1", "CCA2", "CCA3")])

treat_scores_gen <- data.frame(
  Genus      = rownames(sp_scores_gen5_3),
  Score_PpNm = as.numeric(sp_scores_gen5_3 %*% cent_PpNm),
  Score_PpNp = as.numeric(sp_scores_gen5_3 %*% cent_PpNp),
  Score_PmNm = as.numeric(sp_scores_gen5_3 %*% cent_PmNm),
  Score_PmNp = as.numeric(sp_scores_gen5_3 %*% cent_PmNp),
  stringsAsFactors = FALSE
)

# Top 3 / bottom 3 genera per treatment combination
PpNm_effects <- treat_scores_gen %>% arrange(desc(Score_PpNm))
PpNp_effects <- treat_scores_gen %>% arrange(desc(Score_PpNp))
PmNm_effects <- treat_scores_gen %>% arrange(desc(Score_PmNm))
PmNp_effects <- treat_scores_gen %>% arrange(desc(Score_PmNp))

cat("\nPred+/Nutr- — top 3:\n");    print(head(PpNm_effects[, c("Genus", "Score_PpNm")], 3))
cat("Pred+/Nutr- — bottom 3:\n");   print(tail(PpNm_effects[, c("Genus", "Score_PpNm")], 3))
cat("\nPred+/Nutr+ — top 3:\n");    print(head(PpNp_effects[, c("Genus", "Score_PpNp")], 3))
cat("Pred+/Nutr+ — bottom 3:\n");   print(tail(PpNp_effects[, c("Genus", "Score_PpNp")], 3))
cat("\nPred-/Nutr- — top 3:\n");    print(head(PmNm_effects[, c("Genus", "Score_PmNm")], 3))
cat("Pred-/Nutr- — bottom 3:\n");   print(tail(PmNm_effects[, c("Genus", "Score_PmNm")], 3))
cat("\nPred-/Nutr+ — top 3:\n");    print(head(PmNp_effects[, c("Genus", "Score_PmNp")], 3))
cat("Pred-/Nutr+ — bottom 3:\n");   print(tail(PmNp_effects[, c("Genus", "Score_PmNp")], 3))

PpNm_gen <- c(head(PpNm_effects$Genus, 3), tail(PpNm_effects$Genus, 3))
PpNp_gen <- c(head(PpNp_effects$Genus, 3), tail(PpNp_effects$Genus, 3))
PmNm_gen <- c(head(PmNm_effects$Genus, 3), tail(PmNm_effects$Genus, 3))
PmNp_gen <- c(head(PmNp_effects$Genus, 3), tail(PmNp_effects$Genus, 3))

all_highlighted_treat <- unique(c(PpNm_gen, PpNp_gen, PmNm_gen, PmNp_gen))
length(all_highlighted_treat)

# Trophic groups (filled by hand, see 3.5.2) and palette (also used in Fig. 3)
trophic_treat <- read.csv("FINALaffected_genera_treat.csv",
                          header = TRUE, sep = ";", stringsAsFactors = FALSE)
table(trophic_treat$grp_trophic, useNA = "ifany")    # no empty / NA
setdiff(all_highlighted_treat, trophic_treat$Genus)  # must be character(0)

trophic_colors <- c(
  "Primary Producer"   = "#9cbe53",
  "Mixotroph"          = "#5f86b4",
  "Primary Consumer"   = "#ff9400",
  "Secondary Consumer" = "#ff3f31",
  "Decomposer"         = "#8c6d46",
  "Parasite"           = "#7a5195"
)

# Biplot: highlighted genera = same as Fig. 3; arrows = the 4 treatment centroids
sp_df_gen5 <- as.data.frame(scores(ccaFULL_genus_5, display = "species", choices = 1:2))
sp_df_gen5$Genus <- rownames(sp_df_gen5)
sp_df_gen5 <- sp_df_gen5 %>%
  left_join(trophic_treat %>% dplyr::select(Genus, grp_trophic), by = "Genus") %>%
  mutate(is_highlighted = Genus %in% all_highlighted_treat)

sp_df_gen5$grp_trophic <- factor(sp_df_gen5$grp_trophic,
                                 levels = c("primary_producer", "mixotroph", "primary_consumer",
                                            "secondary_consumer", "decomposer", "parasite"),
                                 labels = c("Primary Producer", "Mixotroph", "Primary Consumer",
                                            "Secondary Consumer", "Decomposer", "Parasite"))

cent_df_gen5 <- as.data.frame(centroids_gen5)
arrow_scale_cent <- 0.9 * max(abs(sp_df_gen5[, c("CCA1", "CCA2")])) /
  max(abs(cent_df_gen5[, c("CCA1", "CCA2")]))

FigS10_CCA_genus <- ggplot() +
  geom_point(data = sp_df_gen5 %>% filter(!is_highlighted),
             aes(x = CCA1, y = CCA2),
             color = "gray50", alpha = 0.5, size = 2, shape = 16) +
  geom_point(data = sp_df_gen5 %>% filter(is_highlighted),
             aes(x = CCA1, y = CCA2, color = grp_trophic),
             alpha = 0.9, size = 3.5, shape = 16) +
  geom_text_repel(data = sp_df_gen5 %>% filter(is_highlighted),
                  aes(x = CCA1, y = CCA2, label = Genus, color = grp_trophic),
                  size = 3.5, max.overlaps = Inf, show.legend = FALSE, fontface = "bold.italic",
                  box.padding = 1.2, point.padding = 1, force = 4, min.segment.length = 0) +
  geom_segment(data = cent_df_gen5,
               aes(x = 0, y = 0,
                   xend = CCA1 * arrow_scale_cent * 0.8,
                   yend = CCA2 * arrow_scale_cent * 0.8),
               arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
               linewidth = 1.2, alpha = 0.9, color = "black") +
  geom_text(data = cent_df_gen5,
            aes(x = CCA1 * arrow_scale_cent * 0.9,
                y = CCA2 * arrow_scale_cent * 0.9,
                label = Treatment),
            size = 4, fontface = "bold", color = "black") +
  scale_color_manual(values = trophic_colors, name = "", drop = TRUE) +
  coord_fixed(xlim = c(-2, 2), ylim = c(-1.5, 1.5)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80", alpha = 0.7, linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray80", alpha = 0.7, linewidth = 0.5) +
  theme_jg_right +
  labs(x = paste0("CCA1 (", round(var_exp_genus_5[1], 1), "%)"),
       y = paste0("CCA2 (", round(var_exp_genus_5[2], 1), "%)"),
       title = "") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3))

print(FigS10_CCA_genus)

ggsave("figures/FigS10_CCA_genus.png",  FigS10_CCA_genus, width = 8, height = 5, dpi = 700, units = "in", bg = "white")
ggsave("figures/FigS10_CCA_genus.pdf",  FigS10_CCA_genus, width = 8, height = 5, dpi = 600, units = "in", bg = "white")
ggsave("figures/FigS10_CCA_genus.tiff", FigS10_CCA_genus, width = 8, height = 5, dpi = 600, units = "in", bg = "white")


## 3.5 Classification of genera affected ####
### 3.5.1 Check on the raw data: % of samples where each genus occurs, per treatment ####
genus_matrix_5_check <- genus_matrix_5[, all_highlighted_treat]
occ_treat <- aggregate(genus_matrix_5_check > 0,
                       by = list(Treatment = treat_lab_gen5), FUN = mean)
occ_treat[, -1] <- round(occ_treat[, -1] * 100, 1)
t(occ_treat)       # high score should = higher occurrence in that treatment

### 3.5.2 Template for the trophic groups (run once) ####
affected_genera_treat <- treat_scores_gen %>%
  filter(Genus %in% all_highlighted_treat) %>%
  mutate(
    in_PpNm     = Genus %in% PpNm_gen,
    in_PpNp     = Genus %in% PpNp_gen,
    in_PmNm     = Genus %in% PmNm_gen,
    in_PmNp     = Genus %in% PmNp_gen,
    grp_trophic = ""
  ) %>%
  arrange(Genus)

print(affected_genera_treat)

# Fill grp_trophic by hand and save as FINALaffected_genera_treat.csv (read in 3.4.2)
# Allowed values: primary_producer, mixotroph, primary_consumer,
#                 secondary_consumer, decomposer, parasite
#write.csv2(affected_genera_treat,
#           "FINALaffected_genera_treat_TEMPLATE.csv",
#           row.names = FALSE)

### 3.5.3 Figure 3 — genera affected by each treatment combination ####
treat_scores_long <- treat_scores_gen %>%
  filter(Genus %in% all_highlighted_treat) %>%
  pivot_longer(cols = c(Score_PpNm, Score_PpNp, Score_PmNm, Score_PmNp),
               names_to  = "Treatment",
               values_to = "Score") %>%
  mutate(
    Treatment = case_when(
      Treatment == "Score_PpNm" ~ "Pred+/Nutr-",
      Treatment == "Score_PpNp" ~ "Pred+/Nutr+",
      Treatment == "Score_PmNm" ~ "Pred-/Nutr-",
      Treatment == "Score_PmNp" ~ "Pred-/Nutr+"
    ),
    Treatment = factor(Treatment, levels = c("Pred+/Nutr-", "Pred+/Nutr+",
                                             "Pred-/Nutr-", "Pred-/Nutr+"))
  )

treat_tg <- left_join(treat_scores_long,
                      trophic_treat %>% dplyr::select(Genus, grp_trophic),
                      by = "Genus")

# Full colour for the top 3 / bottom 3 of each column
top_genera_per_treat <- treat_tg %>%
  group_by(Treatment) %>%
  arrange(desc(Score)) %>%
  slice(c(1:3, (n()-2):n())) %>%
  ungroup() %>%
  dplyr::select(Genus, Treatment) %>%
  mutate(is_top_affected = TRUE)

treat_tg_plot <- treat_tg %>%
  left_join(top_genera_per_treat, by = c("Genus", "Treatment")) %>%
  mutate(
    is_top_affected = ifelse(is.na(is_top_affected), FALSE, is_top_affected),
    alpha_level     = ifelse(is_top_affected, 1.0, 0.3)
  )

treat_tg_plot$grp_trophic <- factor(treat_tg_plot$grp_trophic,
                                    levels = c("primary_producer", "mixotroph", "primary_consumer",
                                               "secondary_consumer", "decomposer", "parasite"),
                                    labels = c("Primary Producer", "Mixotroph", "Primary Consumer",
                                               "Secondary Consumer", "Decomposer", "Parasite"))

# Order genera by the predator contrast: genera favoured by predator absence at the top
genus_order_treat <- treat_scores_gen %>%
  filter(Genus %in% all_highlighted_treat) %>%
  arrange(Score_PmNm + Score_PmNp - Score_PpNm - Score_PpNp) %>%
  pull(Genus)
treat_tg_plot$Genus <- factor(treat_tg_plot$Genus, levels = genus_order_treat)

max_score_treat <- max(abs(treat_tg_plot$Score))

Fig3_genus <- ggplot(treat_tg_plot, aes(x = Score, y = Genus,
                                        fill = grp_trophic, alpha = I(alpha_level))) +
  geom_col(position = "identity", width = 0.7) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.5, alpha = 0.8) +
  facet_wrap(~ Treatment, ncol = 4) +
  xlim(c(-max_score_treat, max_score_treat)) +
  scale_fill_manual(values = trophic_colors, name = "", drop = TRUE) +
  theme_jg_right +
  labs(x = "Genus score for the treatment combination", y = "") +
  theme(strip.text = element_text(size = 16), 
        axis.text.y = element_text(face = "italic")) +
  guides(fill = guide_legend(override.aes = list(alpha = 1)))

Fig3_genus

ggsave("figures/M3-Fig3_genus_treatment_combination.png", plot = Fig3_genus,
       width = 10, height = 6, dpi = 700, units = "in", bg = "white")
ggsave("figures/M3-Fig3_genus_treatment_combination.pdf", plot = Fig3_genus,
       width = 10, height = 6, dpi = 600, units = "in", bg = "white")
ggsave("figures/M3-Fig3_genus_treatment_combination.tiff", plot = Fig3_genus,
       width = 10, height = 6, dpi = 600, units = "in", bg = "white")

### 3.5.4 Table S8 — scores and trophic groups of the 18 genera ####
genera_tab <- affected_genera_treat %>%
  dplyr::select(-grp_trophic) %>%
  left_join(trophic_treat %>% dplyr::select(Genus, grp_trophic), by = "Genus") %>%
  mutate(grp_trophic = dplyr::recode(grp_trophic,
                                     primary_producer   = "Primary producer",
                                     mixotroph          = "Mixotroph",
                                     primary_consumer   = "Primary consumer",
                                     secondary_consumer = "Secondary consumer",
                                     decomposer         = "Decomposer"))

ft_genera <- flextable(genera_tab,
                       col_keys = c("Genus", "grp_trophic", "Score_PpNm",
                                    "Score_PpNp", "Score_PmNm", "Score_PmNp")) %>%
  set_header_labels(Genus = "Genus", grp_trophic = "Trophic group",
                    Score_PpNm = "Pred+/Nutr-", Score_PpNp = "Pred+/Nutr+",
                    Score_PmNm = "Pred-/Nutr-", Score_PmNp = "Pred-/Nutr+") %>%
  colformat_double(digits = 2) %>%
  bold(i = genera_tab$in_PpNm, j = "Score_PpNm") %>%
  bold(i = genera_tab$in_PpNp, j = "Score_PpNp") %>%
  bold(i = genera_tab$in_PmNm, j = "Score_PmNm") %>%
  bold(i = genera_tab$in_PmNp, j = "Score_PmNp") %>%
  italic(j = "Genus", part = "body") %>%
  theme_vanilla() %>%
  autofit()

doc_genera <- read_docx() %>%
  body_add_flextable(ft_genera)
print(doc_genera, target = "table/TableS8_affected_genera.docx")


#########################################################
#  4. DISSIMILARITY ANALYSIS (5% threshold)  ######
## 4.1 Sørensen dissimilarity GLMM — genus ####
### 4.1.1 Prepare community matrix at 5% threshold ####

# Same 142 genera as the CCA
genus_matrix_diss <- genus_matrix[, colnames(genus_matrix_5)]
dim(genus_matrix_diss)    # 155 x 142

metadata_diss_gen <- genus_metadat_prednutr %>%
  dplyr::select(Collection_month, Treatment, Lake_ID)            # CHANGED: dplyr::

### 4.1.2 Pairwise Sørensen ####
results_list_gen <- list()
counter_gen <- 1

for (month in unique(metadata_diss_gen$Collection_month)) {
  for (treat in unique(metadata_diss_gen$Treatment)) {
    indices <- which(metadata_diss_gen$Collection_month == month &
                       metadata_diss_gen$Treatment == treat)
    if (length(indices) >= 2) {            # keep groups with 2 or 3 lakes
      dissim   <- vegdist(genus_matrix_diss[indices, ], method = "bray", binary = TRUE)
      lk_pairs <- t(combn(metadata_diss_gen$Lake_ID[indices], 2))
      results_list_gen[[counter_gen]] <- data.frame(
        Collection_month = month,
        Treatment        = treat,
        # CHANGED: lake names sorted so the same pair always has the same label
        Lake_pair        = paste(pmin(lk_pairs[, 1], lk_pairs[, 2]),
                                 pmax(lk_pairs[, 1], lk_pairs[, 2]), sep = "_"),
        Dissimilarity    = as.vector(dissim)
      )
      counter_gen <- counter_gen + 1
    }
  }
}

dissimilarity_results_gen <- do.call(rbind, results_list_gen)
nrow(dissimilarity_results_gen)              # 154

### 4.1.3 Add treatment binary columns ####
dissimilarity_results_gen <- dissimilarity_results_gen %>%
  mutate(
    predator  = factor(ifelse(Treatment %in% c("NP", "P"), 1, 0), levels = c(1, 0)),
    nutrients = factor(ifelse(Treatment %in% c("NP", "N"), 1, 0), levels = c(0, 1)),
    Lake_pair = factor(Lake_pair)
  )

month_levels <- c("April22","May22","June22","July22","Aug22","Sept22",
                  "Oct22","Nov22","Dec22","Janv23","Feb23","March23","April23")
dissimilarity_results_gen$Collection_month <- factor(as.character(dissimilarity_results_gen$Collection_month),
                                                     levels = month_levels)
levels(dissimilarity_results_gen$Collection_month)       # check: chronological
sum(is.na(dissimilarity_results_gen$Collection_month))   # must be 0

table(dissimilarity_results_gen$Lake_pair)       # CHANGED check: exactly 12 pairs
range(dissimilarity_results_gen$Dissimilarity)   # must be strictly > 0 and < 1

### 4.1.4 MAIN MODEL: GLMM, 12 complete months ####
complete_months <- c("April22","May22","June22","July22","Aug22","Sept22",
                     "Oct22","Nov22", "Janv23", "Feb23","March23","April23")

# NB: do not droplevels() Collection_month: the 13 levels keep the true monthly
# spacing in the AR1 structure (Oct22 -> March23 = 5 steps)
diss_bal <- dissimilarity_results_gen %>%
  filter(Collection_month %in% complete_months)
nrow(diss_bal)                     # 144 = 9 months x 12 pairs
table(diss_bal$Lake_pair)          # CHANGED check: 9 values for each of the 12 pairs

range(diss_bal$Dissimilarity)

# Smithson & Verkuilen (2006): squeezes [0,1] into (0,1) for beta GLMMs
diss_bal$Dissimilarity <- (diss_bal$Dissimilarity * (nrow(diss_bal) - 1) + 0.5) / nrow(diss_bal)
range(diss_bal$Dissimilarity)   # now strictly between 0 and 1

model_gen_diss_ar1_bal <- glmmTMB(Dissimilarity ~ predator * nutrients +      # CHANGED: name
                                    (1 | Collection_month) +
                                    ar1(Collection_month + 0 | Lake_pair),
                                  family = beta_family(),
                                  data = diss_bal)
simulateResiduals(model_gen_diss_ar1_bal, plot = TRUE)
summary(model_gen_diss_ar1_bal)
Anova(model_gen_diss_ar1_bal)
# NB: in summary(), nutrients1 = nutrient effect within Pred+ only (because of the interaction).
# The treatment tests to report are the Type II Wald chi-square tests from Anova().

# Is the month intercept needed?
model_gen_diss_ar1_bal2 <- glmmTMB(Dissimilarity ~ predator * nutrients +
                                     ar1(Collection_month + 0 | Lake_pair),
                                   family = beta_family(),
                                   data = diss_bal)
simulateResiduals(model_gen_diss_ar1_bal2, plot = TRUE)
anova(model_gen_diss_ar1_bal, model_gen_diss_ar1_bal2)
# month intercept needed --> keep model_gen_diss_ar1_bal

### 4.1.5 Sensitivity: all 13 months (144 pairs) ####
range(dissimilarity_results_gen$Dissimilarity)
# Smithson & Verkuilen (2006): squeezes [0,1] into (0,1) for beta GLMMs
dissimilarity_results_gen$Dissimilarity <- (dissimilarity_results_gen$Dissimilarity * (nrow(dissimilarity_results_gen) - 1) + 0.5) / nrow(dissimilarity_results_gen)
range(dissimilarity_results_gen$Dissimilarity)   # now strictly between 0 and 1

model_gen_diss_ar1 <- glmmTMB(Dissimilarity ~ predator * nutrients +
                                (1 | Collection_month) +
                                ar1(Collection_month + 0 | Lake_pair),
                              family = beta_family(),
                              data = dissimilarity_results_gen)
simulateResiduals(model_gen_diss_ar1, plot = TRUE)
summary(model_gen_diss_ar1)
Anova(model_gen_diss_ar1)

model_gen_diss_ar1_2 <- glmmTMB(Dissimilarity ~ predator * nutrients +
                                  ar1(Collection_month + 0 | Lake_pair),
                                family = beta_family(),
                                data = dissimilarity_results_gen)
anova(model_gen_diss_ar1_2, model_gen_diss_ar1)
# month intercept needed --> model_gen_diss_ar1 is the sensitivity model (13 months)

### 4.1.6 Estimated means + Figure 4 ####
emm_gen    <- emmeans(model_gen_diss_ar1_bal, ~ predator * nutrients, type = "response")
emm_gen_df <- as.data.frame(emm_gen)
emm_gen_df

# Effect of nutrient addition within each predator level, on the dissimilarity scale
pairs_nutr_gen <- pairs(regrid(emm_gen), by = "predator")
pairs_nutr_gen
confint(pairs_nutr_gen)

emm_gen_df$predator_label <- predator_labels[as.character(emm_gen_df$predator)]
emm_gen_df$predator_label <- factor(emm_gen_df$predator_label, levels = c("Pred+", "Pred-"))

diss_bal$predator_label <- predator_labels[as.character(diss_bal$predator)]
diss_bal$predator_label <- factor(diss_bal$predator_label, levels = c("Pred+", "Pred-"))
table(diss_bal$predator_label)     # check: Pred+ 54, Pred- 54 (no NA)

dodge <- position_dodge(width = 0.3)                                         # CHANGED: same as raw points

Fig4_genus <- ggplot() +
  geom_point(data = diss_bal,
             aes(x = predator_label, y = Dissimilarity, color = nutrients),
             position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.3),
             alpha = 0.3, size = 1.8) +
  geom_line(data = emm_gen_df,
            aes(x = predator_label, y = response, color = nutrients, group = nutrients),
            linewidth = 1.2) +
  geom_point(data = emm_gen_df,
             aes(x = predator_label, y = response, color = nutrients),
             size = 4) +
  geom_errorbar(data = emm_gen_df,
                aes(x = predator_label, ymin = asymp.LCL, ymax = asymp.UCL,
                    color = nutrients),
            width = 0.15, linewidth = 1.2) +
  scale_color_manual(values = nutrient_colors, labels = nutrient_labels, name = "") +
  labs(x = "", y = "Sørensen dissimilarity (genus)") +
  theme_jg_right +
  theme(legend.position = c(1.02, 1.02),
        legend.justification = c("right", "top"))

print(Fig4_genus)

ggsave("figures/M4-Fig4_sorensen_genus.png",  Fig4_genus, width = 6, height = 6, dpi = 700, bg = "white")   
ggsave("figures/M4-Fig4_sorensen_genus.pdf",  Fig4_genus, width = 6, height = 6, dpi = 600, bg = "white")
ggsave("figures/M4-Fig4_sorensen_genus.tiff", Fig4_genus, width = 6, height = 6, dpi = 600, bg = "white")

### 4.1.7 GLMM & Wald tables (main model) ####
gen_diss_tidy <- broom.mixed::tidy(model_gen_diss_ar1_bal, effects = "fixed", conf.int = TRUE) %>%
  mutate(
    term = case_when(
      term == "(Intercept)"          ~ "Intercept (Pred+, no nutrients)",    # CHANGED: explicit labels
      term == "predator0"            ~ "Pred- (without nutrients)",
      term == "nutrients1"           ~ "Nutr+ (with predators)",
      term == "predator0:nutrients1" ~ "Pred- × Nutr+",
      TRUE ~ term
    ),
    Sig       = ifelse(p.value < 0.001, "***", ifelse(p.value < 0.01, "**",
                                                      ifelse(p.value < 0.05,  "*",   ifelse(p.value < 0.1,  ".", "")))),
    `p-value` = paste0(sprintf("%.3f", p.value), " ", Sig)
  ) %>%
  dplyr::select(term, estimate, std.error, statistic, conf.low, conf.high, `p-value`) %>%   # CHANGED: dplyr::
  dplyr::rename(Term = term, Estimate = estimate, `Std. Error` = std.error,
                `z value` = statistic, `Lower CI` = conf.low, `Upper CI` = conf.high)

gen_diss_anova_df <- as.data.frame(Anova(model_gen_diss_ar1_bal)) %>%
  rownames_to_column("Effect") %>%
  mutate(
    Effect = case_when(
      Effect == "predator"           ~ "Pred-",
      Effect == "nutrients"          ~ "Nutr+",
      Effect == "predator:nutrients" ~ "Pred- × Nutr+",
      TRUE ~ Effect
    ),
    Sig       = ifelse(`Pr(>Chisq)` < 0.001, "***", ifelse(`Pr(>Chisq)` < 0.01, "**",
                                                           ifelse(`Pr(>Chisq)` < 0.05,  "*",   ifelse(`Pr(>Chisq)` < 0.1,  ".", "")))),
    `p-value` = paste0(sprintf("%.3f", `Pr(>Chisq)`), " ", Sig)
  ) %>%
  dplyr::select(Effect, Chisq, Df, `p-value`) %>%
  dplyr::rename(`Chi-square` = Chisq)

# CHANGED: added — Wald tests of the sensitivity model (13 months)
gen_diss_sens_df <- as.data.frame(Anova(model_gen_diss_ar1)) %>%
  rownames_to_column("Effect") %>%
  mutate(
    Effect = case_when(
      Effect == "predator"           ~ "Pred-",
      Effect == "nutrients"          ~ "Nutr+",
      Effect == "predator:nutrients" ~ "Pred- × Nutr+",
      TRUE ~ Effect
    ),
    Sig       = ifelse(`Pr(>Chisq)` < 0.001, "***", ifelse(`Pr(>Chisq)` < 0.01, "**",
                                                           ifelse(`Pr(>Chisq)` < 0.05,  "*",   ifelse(`Pr(>Chisq)` < 0.1,  ".", "")))),
    `p-value` = paste0(sprintf("%.3f", `Pr(>Chisq)`), " ", Sig)
  ) %>%
  dplyr::select(Effect, Chisq, Df, `p-value`) %>%
  dplyr::rename(`Chi-square` = Chisq)

ft_gen_diss_glmm <- flextable(gen_diss_tidy) %>%
  colformat_double(j = c("Estimate", "Std. Error", "z value", "Lower CI", "Upper CI"), digits = 3) %>%
  bold(i = grepl("\\*", gen_diss_tidy$`p-value`), j = "p-value") %>%
  theme_vanilla() %>%
  add_header_lines("GLMM fixed effects — Sørensen dissimilarity (genus, >5%)") %>%
  add_footer_lines("Estimates on the logit scale (beta family).") %>%            # CHANGED
  autofit()

ft_gen_diss_anova <- flextable(gen_diss_anova_df) %>%
  colformat_double(j = "Chi-square", digits = 3) %>%
  bold(i = grepl("\\*", gen_diss_anova_df$`p-value`), j = "p-value") %>%
  theme_vanilla() %>%
  add_header_lines("Type II Wald χ² tests — Sørensen dissimilarity (genus, >5%)") %>%
  autofit()

# CHANGED: added — sensitivity model table
ft_gen_diss_sens <- flextable(gen_diss_sens_df) %>%
  colformat_double(j = "Chi-square", digits = 3) %>%
  bold(i = grepl("\\*", gen_diss_sens_df$`p-value`), j = "p-value") %>%
  theme_vanilla() %>%
  add_header_lines("Type II Wald χ² tests — Sørensen dissimilarity, sensitivity model (13 months)") %>%
  autofit()

doc_diss <- read_docx() %>%
  body_add_flextable(ft_gen_diss_glmm) %>%
  body_add_par("") %>%
  body_add_flextable(ft_gen_diss_anova) %>%
  body_add_par("") %>%                                                      # CHANGED: added
  body_add_flextable(ft_gen_diss_sens)                                      # CHANGED: added
print(doc_diss, target = "table/TableS8_dissimilarity_genus.docx")             # CHANGED: numbering

rm(genus_matrix_diss)


################################################################################
####       RICHNESS        #####################################################
################################################################################

# 5. Load data + metadata ####
data     <- read.csv("../Cleaning_data/final_datasets/pres_abs_prob_mergedrep_euka_DNA.csv", header = T, sep = ",")
metadata <- read.csv("../Cleaning_data/Samples_info_Planaqua.csv", header = T, sep = ";", dec = ",", encoding = "latin1")
samp     <- read.csv("../Cleaning_data/final_datasets/sample_mapping_names.csv", header = T, sep = ";")
samples_pla <- read.csv("../Cleaning_data/sample_names.csv", sep = ";", header = T)


# 6. COMPUTE RICHNESS ####

tax_cols <- c("taxo_path", "taxid", "clade", "kingdom", "phylum",
              "class", "order", "family", "genus", "species")
sample_cols <- colnames(data)[!colnames(data) %in% tax_cols]

## 6.1 MOTU richness ####
MOTU_rich <- as.data.frame(colSums(data[, sample_cols]))
colnames(MOTU_rich) <- "MOTU_rich"
MOTU_rich$sample_id <- rownames(MOTU_rich)

## 6.2 Phylum richness ####
phylum <- data %>%
  select(phylum, all_of(sample_cols)) %>%
  filter(!is.na(phylum) & phylum != "NA") %>%
  group_by(phylum) %>%
  summarise(across(everything(), sum, na.rm = TRUE)) %>%
  mutate(across(where(is.numeric), ~ ifelse(. > 0, 1, 0)))

Phylum_rich <- as.data.frame(colSums(phylum[, sample_cols]))
colnames(Phylum_rich) <- "Phylum_rich"
Phylum_rich$sample_id <- rownames(Phylum_rich)

rm(phylum)

## 6.3 Class richness ####
class_df <- data %>%
  select(class, all_of(sample_cols)) %>%
  filter(!is.na(class) & class != "NA") %>%
  group_by(class) %>%
  summarise(across(everything(), sum, na.rm = TRUE)) %>%
  mutate(across(where(is.numeric), ~ ifelse(. > 0, 1, 0)))

Class_rich <- as.data.frame(colSums(class_df[, sample_cols]))
colnames(Class_rich) <- "Class_rich"
Class_rich$sample_id <- rownames(Class_rich)

rm(class_df)

## 6.4 Order richness ####
order_df <- data %>%
  select(order, all_of(sample_cols)) %>%
  filter(!is.na(order) & order != "NA") %>%
  group_by(order) %>%
  summarise(across(everything(), sum, na.rm = TRUE)) %>%
  mutate(across(where(is.numeric), ~ ifelse(. > 0, 1, 0)))

Order_rich <- as.data.frame(colSums(order_df[, sample_cols]))
colnames(Order_rich) <- "Order_rich"
Order_rich$sample_id <- rownames(Order_rich)

rm(order_df)

## 6.5 Family richness ####
family_df <- data %>%
  select(family, all_of(sample_cols)) %>%
  filter(!is.na(family) & family != "NA") %>%
  group_by(family) %>%
  summarise(across(everything(), sum, na.rm = TRUE)) %>%
  mutate(across(where(is.numeric), ~ ifelse(. > 0, 1, 0)))

Family_rich <- as.data.frame(colSums(family_df[, sample_cols]))
colnames(Family_rich) <- "Family_rich"
Family_rich$sample_id <- rownames(Family_rich)

rm(family_df)

## 6.6 Genus richness ####
genus_df <- data %>%
  select(genus, all_of(sample_cols)) %>%
  filter(!is.na(genus) & genus != "NA") %>%
  group_by(genus) %>%
  summarise(across(everything(), sum, na.rm = TRUE)) %>%
  mutate(across(where(is.numeric), ~ ifelse(. > 0, 1, 0)))

Genus_rich <- as.data.frame(colSums(genus_df[, sample_cols]))
colnames(Genus_rich) <- "Genus_rich"
Genus_rich$sample_id <- rownames(Genus_rich)

rm(genus_df)

## 6.7 Merge all richness ####
Richness <- Reduce(function(x, y) merge(x, y, by = "sample_id", all = TRUE),
                   list(MOTU_rich, Phylum_rich, Class_rich, Order_rich, Family_rich, Genus_rich))

rm(MOTU_rich, Phylum_rich, Class_rich, Order_rich, Family_rich, Genus_rich)

##############################
# 7. MERGE RICHNESS + METADATA ####

## 7.1 Add simplified sample names ####
samp_unique <- samp[!duplicated(samp$Simplified_Name), ]
Richness_ID <- merge(samp_unique, Richness, by.x = "Simplified_Name", by.y = "sample_id") %>%
  group_by(Simplified_Name) %>%
  slice(1)

## 7.2 Add sample names ####
Richness_ID_Plana <- merge(Richness_ID, samples_pla[, c("X", "Samples_names")],
                           by.x = "Sample_ID", by.y = "X",
                           all.x = TRUE)

## 7.3 Add metadata ####
Richness_metadata <- merge(metadata, Richness_ID_Plana,
                           by.x = "Samples_ID", by.y = "Samples_names")

rm(Richness, Richness_ID, Richness_ID_Plana)

## 7.4 Filter Monthly samples only ####
Richness_metadata <- Richness_metadata %>%
  filter(Sampling_type == "Monthly")

## 7.5 Add treatment variables ####
df <- Richness_metadata %>%
  mutate(
    predator = case_when(
      Treatment %in% c("NP", "P") ~ 1,
      Treatment %in% c("none", "N") ~ 0
    ),
    nutrients = case_when(
      Treatment %in% c("NP", "N") ~ 1,
      Treatment %in% c("none", "P") ~ 0
    )
  )

df$predator  <- factor(df$predator,  levels = c(1, 0))
df$nutrients <- factor(df$nutrients, levels = c(0, 1))

df <- df %>%
  mutate(Collection_month = case_when(
    Collection_month == "April22"   ~ "April22",
    Collection_month == "May"       ~ "May22",
    Collection_month == "June"      ~ "June22",
    Collection_month == "July"      ~ "July22",
    Collection_month == "August"    ~ "Aug22",
    Collection_month == "September" ~ "Sept22",
    Collection_month == "October"   ~ "Oct22",
    Collection_month == "November"  ~ "Nov22",
    Collection_month == "December"  ~ "Dec22",
    Collection_month == "January"   ~ "Janv23",
    Collection_month == "February"  ~ "Feb23",
    Collection_month == "March"     ~ "March23",
    Collection_month == "April23"   ~ "April23"
  ))

df$Collection_month <- factor(df$Collection_month,
                              levels = c("April22", "May22", "June22", "July22",
                                         "Aug22", "Sept22", "Oct22", "Nov22",
                                         "Dec22", "Janv23", "Feb23", "March23", "April23"))

rm(Richness_metadata, samp_unique)

## Quick check 
dim(df)
head(df[, c("Samples_ID", "predator", "nutrients", "Collection_month",
            "MOTU_rich", "Family_rich")])

##############################
# 8. RAW DATA VISUALISATION ####

## 8.1 Reshape richness data for plotting ####
df_long <- df %>%
  select(Samples_ID, predator, nutrients, Collection_month,
         MOTU_rich, Phylum_rich, Class_rich, Order_rich, Family_rich, Genus_rich) %>%
  pivot_longer(cols = c(MOTU_rich, Phylum_rich, Class_rich, Order_rich, Family_rich, Genus_rich),
               names_to = "Taxonomic_level", values_to = "Richness") %>%
  mutate(
    Taxonomic_level = factor(Taxonomic_level,
                             levels = c("Phylum_rich", "Class_rich", "Order_rich",
                                        "Family_rich", "Genus_rich", "MOTU_rich"),
                             labels = c("Phylum", "Class", "Order", "Family", "Genus", "MOTU")),
    Treatment_combo = case_when(
      predator == 1 & nutrients == 0 ~ "Pred+/Nutr-",
      predator == 1 & nutrients == 1 ~ "Pred+/Nutr+",
      predator == 0 & nutrients == 0 ~ "Pred-/Nutr-",
      predator == 0 & nutrients == 1 ~ "Pred-/Nutr+"
    ),
    Treatment_combo = factor(Treatment_combo,
                             levels = c("Pred+/Nutr-", "Pred+/Nutr+",
                                        "Pred-/Nutr-", "Pred-/Nutr+"))
  )

## 8.2 Boxplot richness ~ treatment per taxonomic level ####

figS11 <- ggplot(df_long, aes(x = Treatment_combo, y = Richness,
                             fill = Treatment_combo)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.4, size = 1.5) +
  facet_wrap(~Taxonomic_level, scales = "free_y") +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "", y = "Richness") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "bold"))

figS11


ggsave("figures/FigS11_richness_treatment_prob.png", 
       figS11, width = 10, height = 8, dpi = 300)



##############################
# 9. GLMM MODELS ####

## 9.0 Balanced dataset: 9 complete months (same samples as the CCA) ####
complete_months <- c("April22","May22","June22","July22","Aug22","Sept22",
                     "Oct22","Nov22", "Janv23", "Feb23","March23","April23")

df_bal <- df %>% filter(Collection_month %in% complete_months)
dim(df_bal)                         # 108 rows
table(df_bal$Lake_ID)               # 9 per lake
levels(df_bal$Collection_month)     # still 13 chronological levels (no droplevels!)

## 9.1 Phylum richness ####
### 9.1a Model 1: lake intercept + ar1 ####
#Lake intercept means that it captures permanent diff between the 12 lakes. 12 values, 
#fixed over the whole year. 

m_Phylum <- glmmTMB(Phylum_rich ~ predator * nutrients +
                      (1 | Lake_ID) + ar1(Collection_month + 0 | Lake_ID),
                    data = df_bal, family = poisson())
simulateResiduals(m_Phylum, plot = TRUE)
summary(m_Phylum)
Anova(m_Phylum)

### 9.1b Model 2: ar1 only ####
#one number per lake and per month, correlated in time.
#Each lake has its own trajectory. Consecutive months are 
#correlated with strength ρ, months two apart with ρ², and so on. This term 
#handles the repeated measures: the samples from the same lake aren't independent.

m_Phylum1 <- glmmTMB(Phylum_rich ~ predator * nutrients +
                       ar1(Collection_month + 0 | Lake_ID),
                     data = df_bal, family = poisson())
simulateResiduals(m_Phylum1, plot = TRUE)
summary(m_Phylum1)
Anova(m_Phylum1)

### 9.1c Model 3: month intercept + ar1 ####
#one number per month, shared by all 12 lakes.
#It's the common seasonal signal: the same value for every lake in a given month.

m_Phylum2 <- glmmTMB(Phylum_rich ~ predator * nutrients +
                       (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                     data = df_bal, family = poisson())
simulateResiduals(m_Phylum2, plot = TRUE)
summary(m_Phylum2)
Anova(m_Phylum2)

### 9.1d Model comparison ####
anova(m_Phylum1, m_Phylum)     # is the lake intercept needed? no 
anova(m_Phylum1, m_Phylum2)    # is the shared month intercept needed? no
AIC(m_Phylum, m_Phylum1, m_Phylum2)

# Selected model == m_Phylum2 --> can justify this choice because we did chose this model
# at the other taxo levels. 

## 9.2 Class richness ####

### 9.2a Model 1: lake intercept + ar1 ####
m_Class <- glmmTMB(Class_rich ~ predator * nutrients +
                     (1 | Lake_ID) + ar1(Collection_month + 0 | Lake_ID),
                   data = df_bal, family = poisson())
simulateResiduals(m_Class, plot = TRUE)
summary(m_Class)
Anova(m_Class)

### 9.2b Model 2: ar1 only ####
m_Class1 <- glmmTMB(Class_rich ~ predator * nutrients +
                      ar1(Collection_month + 0 | Lake_ID),
                    data = df_bal, family = poisson())
simulateResiduals(m_Class1, plot = TRUE)
summary(m_Class1)
Anova(m_Class1)

### 9.2c Model 3: month intercept + ar1 ####
m_Class2 <- glmmTMB(Class_rich ~ predator * nutrients +
                      (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                    data = df_bal, family = poisson())
simulateResiduals(m_Class2, plot = TRUE)
summary(m_Class2)
Anova(m_Class2)

### 9.2d Model comparison ####
anova(m_Class1, m_Class)     # is the lake intercept needed? No
anova(m_Class1, m_Class2)    # is the shared month intercept needed? slightly
AIC(m_Class, m_Class1, m_Class2)

# Selected model == m_Class2 ok ?

## 9.3 Order richness ####
### 9.3a Model 1: lake intercept + ar1 ####
m_Order <- glmmTMB(Order_rich ~ predator * nutrients +
                     (1 | Lake_ID) + ar1(Collection_month + 0 | Lake_ID),
                   data = df_bal, family = poisson())
simulateResiduals(m_Order, plot = TRUE)
summary(m_Order)
Anova(m_Order)

### 9.3b Model 2: ar1 only ####
m_Order1 <- glmmTMB(Order_rich ~ predator * nutrients +
                      ar1(Collection_month + 0 | Lake_ID),
                    data = df_bal, family = poisson())
simulateResiduals(m_Order1, plot = TRUE)
summary(m_Order1)
Anova(m_Order1)

### 9.3c Model 3: month intercept + ar1 ####
m_Order2 <- glmmTMB(Order_rich ~ predator * nutrients +
                      (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                    data = df_bal, family = poisson())
simulateResiduals(m_Order2, plot = TRUE)
summary(m_Order2)
Anova(m_Order2)

### 9.3d Model comparison ####
anova(m_Order1, m_Order)     # is the lake intercept needed? no 
anova(m_Order1, m_Order2)    # is the shared month intercept needed? not really
AIC(m_Order, m_Order1, m_Order2)

# Selected model == m_Order2 --> mmmmh same than for phylum, not convinced ! 

## 9.4 Family richness ####

### 9.4a Model 1: lake intercept + ar1 ####
m_Family <- glmmTMB(Family_rich ~ predator * nutrients +
                      (1 | Lake_ID) + ar1(Collection_month + 0 | Lake_ID),
                    data = df_bal, family = poisson())
simulateResiduals(m_Family, plot = TRUE)
summary(m_Family)
Anova(m_Family)

### 9.4b Model 2: ar1 only ####
m_Family1 <- glmmTMB(Family_rich ~ predator * nutrients +
                       ar1(Collection_month + 0 | Lake_ID),
                     data = df_bal, family = poisson())
simulateResiduals(m_Family1, plot = TRUE)
summary(m_Family1)
Anova(m_Family1)

### 9.4c Model 3: month intercept + ar1 ####
m_Family2 <- glmmTMB(Family_rich ~ predator * nutrients +
                       (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                     data = df_bal, family = poisson())
simulateResiduals(m_Family2, plot = TRUE)
summary(m_Family2)
Anova(m_Family2)

### 9.4d Model comparison ####
anova(m_Family1, m_Family)     # is the lake intercept needed? no
anova(m_Family1, m_Family2)    # is the shared month intercept needed? no really
AIC(m_Family, m_Family1, m_Family2)

# Selected model == m_Family2

## 9.5 Genus richness ####

### 9.5a Model 1: lake intercept + ar1 ####
m_Genus <- glmmTMB(Genus_rich ~ predator * nutrients +
                     (1 | Lake_ID) + ar1(Collection_month + 0 | Lake_ID),
                   data = df_bal, family = poisson())
simulateResiduals(m_Genus, plot = TRUE)
summary(m_Genus)
Anova(m_Genus)

### 9.5b Model 2: ar1 only ####
m_Genus1 <- glmmTMB(Genus_rich ~ predator * nutrients +
                      ar1(Collection_month + 0 | Lake_ID),
                    data = df_bal, family = poisson())
simulateResiduals(m_Genus1, plot = TRUE)
summary(m_Genus1)
Anova(m_Genus1)

### 9.5c Model 3: month intercept + ar1 ####
m_Genus2 <- glmmTMB(Genus_rich ~ predator * nutrients +
                      (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                    data = df_bal, family = poisson())
simulateResiduals(m_Genus2, plot = TRUE)
summary(m_Genus2)
Anova(m_Genus2)

### 9.5d Model comparison ####
anova(m_Genus1, m_Genus)     # is the lake intercept needed?
anova(m_Genus1, m_Genus2)    # is the shared month intercept needed?
AIC(m_Genus, m_Genus1, m_Genus2)

# Selected model == m_Genus2

## 9.6 MOTU richness ####

### 9.6a Model 1: lake intercept + ar1 ####
m_MOTU <- glmmTMB(MOTU_rich ~ predator * nutrients +
                    (1 | Lake_ID) + ar1(Collection_month + 0 | Lake_ID),
                  data = df_bal, family = poisson())
simulateResiduals(m_MOTU, plot = TRUE)
summary(m_MOTU)
Anova(m_MOTU)

### 9.6b Model 2: ar1 only ####
m_MOTU1 <- glmmTMB(MOTU_rich ~ predator * nutrients +
                     ar1(Collection_month + 0 | Lake_ID),
                   data = df_bal, family = poisson())
simulateResiduals(m_MOTU1, plot = TRUE)
summary(m_MOTU1)
Anova(m_MOTU1)

### 9.6c Model 3: month intercept + ar1 ####
m_MOTU2 <- glmmTMB(MOTU_rich ~ predator * nutrients +
                     (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                   data = df_bal, family = poisson())
simulateResiduals(m_MOTU2, plot = TRUE)
summary(m_MOTU2)
Anova(m_MOTU2)

### 9.6d Model comparison ####
anova(m_MOTU1, m_MOTU)     # is the lake intercept needed?
anova(m_MOTU1, m_MOTU2)    # is the shared month intercept needed?
AIC(m_MOTU, m_MOTU1, m_MOTU2)

# Selected model == m_MOTU2

## 9.7 Final models used for tables and Figure 5 ####
model_list <- list(
  Phylum = m_Phylum2,
  Class  = m_Class2,
  Order  = m_Order2,
  Family = m_Family2,
  Genus  = m_Genus2,
  MOTU   = m_MOTU2
)

## 9.8 Sensitivity: selected models on all 13 months ####

### 9.8.1 Phylum ####
m_Phylum_all <- glmmTMB(Phylum_rich ~ predator * nutrients +
                          (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                        data = df, family = poisson())
simulateResiduals(m_Phylum_all, plot = TRUE)
summary(m_Phylum_all)
Anova(m_Phylum_all)

### 9.8.2 Class ####
m_Class_all <- glmmTMB(Class_rich ~ predator * nutrients +
                         (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                       data = df, family = poisson())
simulateResiduals(m_Class_all, plot = TRUE)
summary(m_Class_all)
Anova(m_Class_all)

### 9.8.3 Order ####
m_Order_all <- glmmTMB(Order_rich ~ predator * nutrients +
                         (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                       data = df, family = poisson())
simulateResiduals(m_Order_all, plot = TRUE)
summary(m_Order_all)
Anova(m_Order_all)

### 9.8.4 Family ####
m_Family_all <- glmmTMB(Family_rich ~ predator * nutrients +
                          (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                        data = df, family = poisson())
simulateResiduals(m_Family_all, plot = TRUE)
summary(m_Family_all)
Anova(m_Family_all)

### 9.8.5 Genus ####
m_Genus_all <- glmmTMB(Genus_rich ~ predator * nutrients +
                         (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                       data = df, family = poisson())
simulateResiduals(m_Genus_all, plot = TRUE)
summary(m_Genus_all)
Anova(m_Genus_all)

### 9.8.6 MOTU ####
m_MOTU_all <- glmmTMB(MOTU_rich ~ predator * nutrients +
                        (1 | Collection_month) + ar1(Collection_month + 0 | Lake_ID),
                      data = df, family = poisson())
simulateResiduals(m_MOTU_all, plot = TRUE)
summary(m_MOTU_all)
Anova(m_MOTU_all)



##############################
# 10. RESULTS VISUALIZATION ####
## 10.1 Extract predicted means from all models ####
interaction_effect_MOTU   <- as.data.frame(allEffects(m_MOTU2)$`predator:nutrients`)
interaction_effect_Phylum <- as.data.frame(allEffects(m_Phylum2)$`predator:nutrients`)
interaction_effect_Class  <- as.data.frame(allEffects(m_Class2)$`predator:nutrients`)
interaction_effect_Order  <- as.data.frame(allEffects(m_Order2)$`predator:nutrients`)
interaction_effect_Family <- as.data.frame(allEffects(m_Family2)$`predator:nutrients`)
interaction_effect_Genus  <- as.data.frame(allEffects(m_Genus2)$`predator:nutrients`)

## 10.2 Plot function with raw data overlay ####
make_interaction_plot <- function(df, raw_data, richness_col, title, y_label = "") {
  
  df$predator_label <- factor(predator_labels[as.character(df$predator)],
                              levels = c("Pred+", "Pred-"))
  
  # Prepare raw data
  raw_data$predator_label <- factor(predator_labels[as.character(raw_data$predator)],
                                    levels = c("Pred+", "Pred-"))
  raw_data$nutrients_label <- raw_data$nutrients
  
  ggplot() +
    # Raw data points (jittered, semi-transparent)
    geom_jitter(data = raw_data,
                aes(x = predator_label, 
                    y = .data[[richness_col]], 
                    color = nutrients_label),
                width = 0.08, height = 0, 
                alpha = 0.25, size = 2,
                show.legend = FALSE) +
    # Model predicted means
    geom_line(data = df,
              aes(x = predator_label, y = fit, 
                  color = nutrients, group = nutrients),
              linewidth = 1.2) +
    geom_point(data = df,
               aes(x = predator_label, y = fit, color = nutrients),
               size = 4) +
    geom_errorbar(data = df,
                  aes(x = predator_label, 
                      ymin = lower, ymax = upper,
                      color = nutrients),
                  width = 0.15, linewidth = 1.2) +
    scale_color_manual(values = nutrient_colors, 
                       labels = nutrient_labels, name = "") +
    labs(title = title, x = "", y = y_label) +
    theme_jg_right +
    theme(
      legend.position = c(1.02, 1.2),
      legend.justification = c("right", "top")
    )
}

## 10.3 Individual plots ####
# CHANGED: raw data = df_bal (the 9 months the models are fitted on)
fig_Phylum <- make_interaction_plot(interaction_effect_Phylum, df_bal, "Phylum_rich", "Phylum", "Taxonomic richness")
fig_Class  <- make_interaction_plot(interaction_effect_Class,  df_bal, "Class_rich",  "Class")
fig_Order  <- make_interaction_plot(interaction_effect_Order,  df_bal, "Order_rich",  "Order", "Taxonomic richness")
fig_Family <- make_interaction_plot(interaction_effect_Family, df_bal, "Family_rich", "Family")
fig_Genus  <- make_interaction_plot(interaction_effect_Genus,  df_bal, "Genus_rich",  "Genus", "Taxonomic richness")
fig_MOTU   <- make_interaction_plot(interaction_effect_MOTU,   df_bal, "MOTU_rich",   "MOTU")

## 10.4 Combined Figure 5 ####                                  
Fig5 <- cowplot::plot_grid(fig_Order, fig_Family, fig_Genus, fig_MOTU, ncol = 2)
Fig5

ggsave("figures/M5-Fig5_predicted_richness_prob.png",          
       Fig5, width = 8, height = 8, dpi = 600, bg = "white")
ggsave("figures/M5-Fig5_predicted_richness_prob.pdf",          
       Fig5, width = 8, height = 8, dpi = 600, bg = "white")


## 10.5 Coefficient plot (FigS12) ####                         
model_list_named <- list(
  Phylum = m_Phylum2,
  Class  = m_Class2,
  Order  = m_Order2,
  Family = m_Family2,
  Genus  = m_Genus2,
  MOTU   = m_MOTU2
)

results_df <- map_dfr(names(model_list_named), function(model_name) {
  tidy(model_list_named[[model_name]], effects = "fixed") %>%
    mutate(Taxonomical_Level = model_name)
})

results_df$Taxonomical_Level <- factor(results_df$Taxonomical_Level,
                                       levels = c("Phylum", "Class", "Order",
                                                  "Family", "Genus", "MOTU"))

results_df$term <- factor(results_df$term,
                          levels = c("(Intercept)", "predator0:nutrients1",
                                     "nutrients1", "predator0"),
                          labels = c("Intercept",
                                     paste0(predator_labels["0"], " × ", nutrient_labels["1"]),
                                     nutrient_labels["1"],
                                     predator_labels["0"]))

results_df$stars <- case_when(
  results_df$p.value < 0.001 ~ "***",
  results_df$p.value < 0.01  ~ "**",
  results_df$p.value < 0.05  ~ "*",
  TRUE ~ ""
)

custom_colors_tax <- c("Phylum" = "#563B53",
                       "Class"  = "#91B3B8",
                       "Order"  = "#BFC66E",
                       "Family" = "#BD974C",
                       "Genus"  = "#6B8E6B",
                       "MOTU"   = "#9E6969")

FigS12 <- ggplot(results_df %>% filter(term != "Intercept"),
                 aes(x = estimate, y = term,
                     xmin = estimate - 1.96 * std.error,
                     xmax = estimate + 1.96 * std.error,
                     color = Taxonomical_Level)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray9") +
  geom_pointrange(position = position_dodge(width = 0.5),
                  size = 1.2, fatten = 1.2) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_text(aes(label = stars), color = "grey9",
            position = position_dodge(width = 0.5),
            hjust = -0.3, vjust = 0.5, size = 5) +
  facet_wrap(~Taxonomical_Level, scales = "free_x", nrow = 1) +
  scale_color_manual(values = custom_colors_tax, guide = "none") +
  theme_jg_bottom +
  theme(axis.title.y = element_blank(),
        strip.text = element_text(size = 14),
        panel.spacing = unit(2, "lines")) +
  labs(x = "Estimate") +
  coord_cartesian(clip = "off")

FigS12                                                         

ggsave("figures/FigS12_coef_plot_prob.png",                    
       FigS12, width = 10, height = 6, dpi = 300, bg = "white")


##############################
# 11. TABLES ####

model_list <- list(
  "Phylum"    = m_Phylum2,
  "Class"     = m_Class2,
  "Order"     = m_Order2,
  "Family"    = m_Family2,
  "Genus"     = m_Genus2,
  "MOTUs"     = m_MOTU2
)

## 11.1 GLMM results table S10 ####                             

create_glmm_table <- function(model_list) {
  
  model_results <- map_dfr(names(model_list), function(model_name) {
    model <- model_list[[model_name]]
    tidy_result <- tidy(model, effects = "fixed", conf.int = TRUE)
    tidy_result$model <- model_name
    return(tidy_result)
  })
  
  model_results <- model_results %>%
    select(model, term, estimate, std.error, statistic, conf.low, conf.high, p.value) %>%
    rename(
      `Taxonomic Level` = model,
      Term              = term,
      Estimate          = estimate,
      `Std. Error`      = std.error,
      `Lower 95% CI`    = conf.low,
      `Upper 95% CI`    = conf.high,
      `z value`         = statistic,
      `p-value`         = p.value
    ) %>%
    mutate(
      Term = case_when(
        Term == "(Intercept)"          ~ "Intercept",
        Term == "predator0"            ~ "Pred-",
        Term == "nutrients1"           ~ "Nutr+",
        Term == "predator0:nutrients1" ~ "Pred- × Nutr+",
        TRUE ~ Term
      ),
      Significance = case_when(
        `p-value` < 0.001 ~ "***",
        `p-value` < 0.01  ~ "**",
        `p-value` < 0.05  ~ "*",
        `p-value` < 0.1   ~ ".",
        TRUE ~ ""
      ),
      `p-value` = paste0(sprintf("%.3f", `p-value`), " ", Significance)
    ) %>%
    select(-Significance)
  
  # Bold rows where p < 0.05 (before formatting p-value, so check on numeric)
  # We need to flag significant rows before merging p-value + stars
  sig_rows <- which(
    as.numeric(sub(" .*", "", model_results$`p-value`)) < 0.05
  )
  
  ft <- flextable(model_results) %>%
    colformat_double(
      j = c("Estimate", "Std. Error", "Lower 95% CI", "Upper 95% CI", "z value"),
      digits = 3
    ) %>%
    bold(i = sig_rows, j = "p-value") %>%
    # Merge cells in "Taxonomic Level" column for readability
    merge_v(j = "Taxonomic Level") %>%
    theme_vanilla() %>%
    add_header_lines(
      "Table S10. Fixed effects from GLMMs analysing α-diversity across taxonomic levels."   # CHANGED: numbering (was S4)
    ) %>%
    width(j = "Taxonomic Level", width = 1.8) %>%
    width(j = "Term",            width = 1.3) %>%
    width(j = "p-value",         width = 1.0) %>%
    autofit()
  
  doc <- read_docx() %>% body_add_flextable(ft)
  print(doc, target = "table/TableS10_GLMM_richness_AR1.docx")                  # CHANGED: numbering (was S4)
  cat("Table S10 exported to table/TableS10_GLMM_richness_AR1.docx\n")           # CHANGED: numbering (was S4/S3)
  
  return(ft)
}


glmm_table <- create_glmm_table(model_list)


## 11.2 ANOVA table S11 ####                                   

create_anova_table <- function(model_list) {
  
  anova_results <- map_dfr(names(model_list), function(model_name) {
    model <- model_list[[model_name]]
    anova_result <- car::Anova(model)
    anova_df <- as.data.frame(anova_result) %>%
      rownames_to_column("Effect") %>%
      mutate(`Taxonomic Level` = model_name)
    return(anova_df)
  })
  
  anova_results <- anova_results %>%
    rename(
      `Chi-square` = Chisq,
      `p-value`    = `Pr(>Chisq)`
    ) %>%
    select(`Taxonomic Level`, Effect, `Chi-square`, Df, `p-value`) %>%
    mutate(
      Effect = case_when(
        Effect == "predator"           ~ "Pred-",
        Effect == "nutrients"          ~ "Nutr+",
        Effect == "predator:nutrients" ~ "Pred- × Nutr+",
        TRUE ~ Effect
      ),
      Significance = case_when(
        `p-value` < 0.001 ~ "***",
        `p-value` < 0.01  ~ "**",
        `p-value` < 0.05  ~ "*",
        `p-value` < 0.1   ~ ".",
        TRUE ~ ""
      ),
      `p-value` = paste0(sprintf("%.3f", `p-value`), " ", Significance)
    ) %>%
    select(-Significance)
  
  sig_rows <- which(
    as.numeric(sub(" .*", "", anova_results$`p-value`)) < 0.05
  )
  
  ft <- flextable(anova_results) %>%
    colformat_double(j = "Chi-square", digits = 3) %>%
    colformat_int(j = "Df") %>%
    bold(i = sig_rows, j = "p-value") %>%
    merge_v(j = "Taxonomic Level") %>%
    theme_vanilla() %>%
    add_header_lines(
      "Table S11. Type II Wald χ² tests from GLMMs analysing taxonomic richness (α-diversity) across taxonomic levels."   # CHANGED: numbering (was S6) + "taxonomic"
    ) %>%
    footnote(
      i = 1, j = 1, part = "header",
      value = as_paragraph(
        "χ² statistics from car::Anova() (Type II tests). ",                                 
        "Significance: *** p<0.001, ** p<0.01, * p<0.05, . p<0.1."
      ),
      ref_symbols = "a"
    ) %>%
    width(j = "Taxonomic Level", width = 1.8) %>%
    width(j = "Effect",          width = 1.3) %>%
    width(j = "p-value",         width = 1.0) %>%
    autofit()
  
  doc <- read_docx() %>% body_add_flextable(ft)
  print(doc, target = "table/TableS11_ANOVA_richness_AR1.docx")               
  cat("Table S11 exported to table/TableS11_ANOVA_richness_AR1.docx\n")       
  
  return(ft)
}

anova_table <- create_anova_table(model_list)
