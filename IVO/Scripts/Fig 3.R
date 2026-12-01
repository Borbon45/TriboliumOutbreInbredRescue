# ==============================================================================
# SECTION 1: ENVIRONMENT SETUP & DIRECTORY DEFINITION
# ==============================================================================

# Clear the R environment
rm(list=ls()) 

# Load packages for data Wrangling, GLMMs, Diagnostics, and Patchwork plotting
library(ggpubr)
library(tidyverse)     # Core data tools
library(DHARMa)        # For assessing GLMM residual diagnostics (simulateResiduals)
library(Rmisc)         # For general data summary tools
library(multcomp)      # For simultaneous inference / multiple comparisons
library(emmeans)       # Post-hoc pairwise evaluations
library(glmmTMB)       # For Beta and Negative Binomial mixed models
library(patchwork)     # To compile compound plots using syntax like '/' or '+'

# ==============================================================================
# SECTION 2: FILE INTAKE & INNER-JOIN MUTATION
# ==============================================================================

# Load baseline SNP descriptive files and functional annotation summary files (e.g., SIFT scores)
allsnp <- read.table("psc_snps_stats.txt")
siftsnp <- read.table("psc_output_confident.txt")

# Merge dataframes by matching on column 3 (V3: Likely containing the baseline Sample Key)
merged_snps <- allsnp %>%
  inner_join(siftsnp, by = "V3")

# Strip redundant or unneeded metadata tracking columns
merged_snps <- merged_snps %>% dplyr::select(-1, -2, -15, -16)

# Provide clean, descriptive names replacing V3-V14 indexing defaults for clarity
# Note: '.x' stems from the base allsnp dataframe, '.y' stems from the siftsnp file
merged_snps <- merged_snps %>% dplyr::rename(
  Sample = V3,
  allRefHom = V4.x,         allAltHom = V5.x,         allHet = V6.x,
  allTransitions = V7.x,    allTransversions = V8.x,  allIndels = V9.x,
  allAverageDepth = V10.x,  allSingletons = V11.x,    allHapref = V12.x,
  allHapalt = V13.x,        allMissing = V14.x,
  
  delRefHom = V4.y,         delAltHom = V5.y,         delHet = V6.y,
  delTransitions = V7.y,    delTransversions = V8.y,  delIndels = V9.y,
  delAverageDepth = V10.y,  delSingletons = V11.y,    delHapref = V12.y,
  delHapalt = V13.y,        delMissing = V14.y
)

# ==============================================================================
# SECTION 3: REGEX TREATMENT, POPULATION TRACKING, & OUTLIER STRIPPING
# ==============================================================================

# Group rows into treatment clusters based on Sample string patterns
Treatment <- rep(NA, length(merged_snps$Sample))
Treatment[grep("O", merged_snps$Sample)]   <- "Outbred"
Treatment[grep("ISO", merged_snps$Sample)] <- "ISO"
Treatment[grep("L", merged_snps$Sample)]   <- "Inbred"
Treatment[grep("H", merged_snps$Sample)]   <- "Inbred"
Treatment[grep("C", merged_snps$Sample)]   <- "Control"
Treatment[grep("KSS", merged_snps$Sample)] <- "KSS"
merged_snps$Treatment <- Treatment

# Map individuals back to their historical source population backgrounds
population <- rep(NA, length(merged_snps$Sample))
population[grep("01C", merged_snps$Sample)]   <- "01"
population[grep("02H", merged_snps$Sample)]   <- "02"
population[grep("03O", merged_snps$Sample)]   <- "03"
population[grep("04", merged_snps$Sample)] <- "04"
population[grep("05", merged_snps$Sample)] <- "05"
population[grep("06", merged_snps$Sample)] <- "06"
population[grep("07", merged_snps$Sample)] <- "07"
population[grep("08", merged_snps$Sample)] <- "08"
population[grep("09", merged_snps$Sample)] <- "09"
population[grep("10", merged_snps$Sample)] <- "10"
population[grep("11", merged_snps$Sample)] <- "11"
population[grep("12", merged_snps$Sample)] <- "12"
population[grep("13", merged_snps$Sample)] <- "13"
population[grep("14", merged_snps$Sample)] <- "14"
population[grep("15", merged_snps$Sample)] <- "15"
population[grep("16", merged_snps$Sample)] <- "16"
population[grep("17", merged_snps$Sample)] <- "17"
population[grep("18", merged_snps$Sample)] <- "18"
population[grep("19", merged_snps$Sample)] <- "19"
population[grep("20", merged_snps$Sample)] <- "20"
population[grep("21", merged_snps$Sample)] <- "21"
population[grep("22", merged_snps$Sample)] <- "22"
population[grep("23", merged_snps$Sample)] <- "23"
population[grep("24", merged_snps$Sample)] <- "24"
population[grep("25", merged_snps$Sample)] <- "25"
population[grep("26", merged_snps$Sample)] <- "26"
population[grep("27", merged_snps$Sample)] <- "27"
population[grep("28", merged_snps$Sample)] <- "28"
population[grep("29", merged_snps$Sample)] <- "29"
population[grep("30", merged_snps$Sample)] <- "30"
population[grep("31", merged_snps$Sample)] <- "31"
population[grep("32", merged_snps$Sample)] <- "32"
population[grep("33", merged_snps$Sample)] <- "33"
population[grep("34", merged_snps$Sample)] <- "34"
population[grep("35", merged_snps$Sample)] <- "35"
population[grep("36", merged_snps$Sample)] <- "36"
population[grep("37", merged_snps$Sample)] <- "37"
population[grep("38", merged_snps$Sample)] <- "38"
population[grep("39", merged_snps$Sample)] <- "39"
population[grep("40", merged_snps$Sample)] <- "40"
population[grep("41", merged_snps$Sample)] <- "41"
population[grep("42", merged_snps$Sample)] <- "42"
population[grep("43", merged_snps$Sample)] <- "43"
population[grep("44", merged_snps$Sample)] <- "44"
population[grep("45", merged_snps$Sample)] <- "45"
population[grep("46", merged_snps$Sample)] <- "46"
population[grep("47", merged_snps$Sample)] <- "47"
population[grep("48", merged_snps$Sample)] <- "48"
population[grep("KSS", merged_snps$Sample)]   <- "KSS"
population[grep("01ISO", merged_snps$Sample)] <- "01ISO"
population[grep("03ISO", merged_snps$Sample)] <- "03ISO"
population[grep("05ISO", merged_snps$Sample)] <- "05ISO"
population[grep("08ISO", merged_snps$Sample)] <- "08ISO"
population[grep("12ISO", merged_snps$Sample)] <- "12ISO"
population[grep("13ISO", merged_snps$Sample)] <- "13ISO"
population[grep("14ISO", merged_snps$Sample)] <- "14ISO"
population[grep("15ISO", merged_snps$Sample)] <- "15ISO"
population[grep("16ISO", merged_snps$Sample)] <- "16ISO"
population[grep("20ISO", merged_snps$Sample)] <- "20ISO"
population[grep("21ISO", merged_snps$Sample)] <- "21ISO"
population[grep("23ISO", merged_snps$Sample)] <- "23ISO"
merged_snps$population <- population

# Drop low-quality/failed samples and strip tail trailing strings from sample entries
merged_snps <- merged_snps %>%
  filter(!(Sample %in% c("10O03", "11H02"))) %>%
  mutate(Sample = str_remove(Sample, "_.*")) %>%
  filter(!grepl("m", Sample)) # Purge males to restrict data exclusively to females

# Load independent coverage/depth summary metadata
coverage <- read.table("genetic_rescue_samplenames_bam_files.depth.av.sort") %>%
  dplyr::rename(Sample = V1, indvcover = V2) %>%
  filter(!(Sample %in% c("10O03", "11H02"))) %>%
  filter(!grepl("m", Sample))

# Integrate individual sample coverage depths back into the primary dataframe
merged_snps <- merged_snps %>%
  inner_join(coverage, by = "Sample") %>%
  mutate(Treatment = fct_relevel(Treatment, "KSS", "ISO", "Control", "Inbred", "Outbred"))

# ==============================================================================
# SECTION 4: GENOMIC FORMULA CONSTRAINTS
# ==============================================================================

merged_snps <- merged_snps %>%
  mutate(
    Totalpositions = allAltHom + allHet + allRefHom, # Calculates every surveyed site
    TotalSNPS      = allAltHom + allHet,             # Sums non-reference site variations
    Total_Del_SNPs = delHet + delAltHom,             # Total variants structurally tagged as deleterious
    Propdelsnps    = Total_Del_SNPs / TotalSNPS,     # Rate of variant load that is harmful
    Prophomdelsnps = delAltHom / Total_Del_SNPs,     # Rate of variant load fixed to homozygosity
    prophomdel     = delAltHom / Total_Del_SNPs      # Equivalent assignment duplicate
  )

# Palette variable setup
selected_colours1 <- c("#1B9E77FF", "#D95F02FF", "#000000", "#0072B2", "#E69F00")

# ==============================================================================
# SECTION 5: ANALYSIS BLOCK 1 — HOMOZYGOUS DELETERIOUS RATIO (BETA GLMM)
# ==============================================================================

# Build base boxplot tracking the proportions
Prophom <- merged_snps %>%
  ggplot(aes(y = prophomdel, x = Treatment, fill = Treatment)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  scale_x_discrete(labels = c("KSS" = "Outbred Stock", "ISO" = "Inbred Stock", "Control" = "No Rescue", "Inbred" = "Inbred Rescue", "Outbred" = "Outbred Rescue")) +
  geom_jitter(width = 0.1, alpha = 0.6, show.legend = FALSE) +
  scale_fill_manual(values = selected_colours1) +
  geom_vline(xintercept = 2.5, linetype = "dashed") +
  theme_classic() + xlab("Treatment") + ylab("Proportion of homozygous deleterious SNPs") +
  theme(axis.title = element_text(face = "bold", size = 20), axis.text.x = element_text(face = "bold", size = 16), axis.text.y = element_text(face = "bold", size = 20), legend.position = "right") +
  ggplot2::annotate(geom = "text", x = 1.5, y = 0.75, label = "Stock", color = "black", size = 8) +
  ggplot2::annotate(geom = "text", x = 4.5, y = 0.75, label = "Experimental", color = "black", size = 8)

# Fit Beta Generalized Linear Mixed Model (Ideal for continuous proportions bounded between 0 and 1)
model_beta2 <- glmmTMB(
  prophomdel ~ Treatment + indvcover + (1 | population),
  data = merged_snps,
  family = beta_family(link = "logit")
)
summary(model_beta2)

# Diagnostic generation via DHARMa (Checks for overdispersion or severe deviations in residuals)
fitbeta2 <- simulateResiduals(fittedModel = model_beta2, plot = TRUE)

# Post-Hoc Marginal Evaluations
emm2 <- emmeans(model_beta2, ~ Treatment)
pairwise_comparisons2 <- pairs(emm2)
summary(pairwise_comparisons2)

# Overlay p-value brackets onto raw metric visualization
Prophom <- Prophom + geom_signif(
  comparisons = list(c("Outbred", "Inbred"), c("Outbred", "Control"), c("Control", "Inbred")),
  annotations = c("p < 0.001", "p < 0.001", "N.S"),
  y_position = c(0.24, 0.2, 0.35), tip_length = -0.03, textsize = 5, vjust = 0.5
)

# ==============================================================================
# SECTION 6: ANALYSIS BLOCK 2 — TOTAL DELETERIOUS COUNTS (NEGATIVE BINOMIAL)
# ==============================================================================

# Build base boxplot tracking total absolute counts
Countdel <- merged_snps %>%
  ggplot(aes(y = Total_Del_SNPs, x = Treatment, fill = Treatment)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  scale_x_discrete(labels = c("KSS" = "Outbred Stock", "ISO" = "Inbred Stock", "Control" = "No Rescue", "Inbred" = "Inbred Rescue", "Outbred" = "Outbred Rescue")) +
  geom_jitter(width = 0.1, alpha = 0.6, show.legend = FALSE) +
  scale_fill_manual(values = selected_colours1) +
  geom_vline(xintercept = 2.5, linetype = "dashed") +
  theme_classic() + xlab("Treatment") + ylab("Count of deleterious SNPs") +
  ggplot2::annotate(geom = "text", x = 1.5, y = 3200, label = "Stock", color = "black", size = 8) +
  ggplot2::annotate(geom = "text", x = 4.5, y = 3200, label = "Experimental", color = "black", size = 8)

# Fit Count-Based GLMM (Negative Binomial family handles overdispersed count parameters)
model_count <- glmmTMB(Total_Del_SNPs ~ Treatment + indvcover + (1 | population), family = nbinom1, data = merged_snps)
summary(model_count)

# Verify count residuals and dispersion levels
fitmodel_count <- simulateResiduals(fittedModel = model_count, plot = TRUE)
testDispersion(fitmodel_count)

# Pairwise comparisons
emm3 <- emmeans(model_count, ~ Treatment)
pairwise_comparisons3 <- pairs(emm3)
summary(pairwise_comparisons3)

# Overlay p-value brackets onto raw count visualization
Countdel <- Countdel + geom_signif(
  comparisons = list(c("Outbred", "Inbred"), c("Outbred", "Control"), c("Control", "Inbred")),
  annotations = c("p < 0.001", "p < 0.001", "N.S"),
  y_position = c(2900, 3000, 2800), tip_length = 0.03, textsize = 5, vjust = 0
)

# ==============================================================================
# SECTION 7: STACKED PANEL ASSEMBLAGE (PATCHWORK syntax)
# ==============================================================================
Prophom <- Prophom + theme(legend.position = "none") + annotate("text", x = -Inf, y = Inf, label = "B", hjust = -0.1, vjust = 1.1, size = 15)
Countdel <- Countdel + annotate("text", x = -Inf, y = Inf, label = "A", hjust = -0.1, vjust = 1.1, size = 15)

# The "/" slash stacks Countdel (Panel A) directly above Prophom (Panel B)
combined_plot <- Countdel / Prophom
combined_plot

# ==============================================================================
# SECTION 8: COV-ADJUSTED PREDICTION VISUALIZATIONS
# ==============================================================================
# This final segment builds alternative variations of plots A & B. 
# Instead of charting raw data values, it extracts the model predictions. 
# This isolates the biological treatment signals by computationally holding sequencing coverage constant.

# Extract scale-corrected count projections
model_count_predict <- predict(model_count, newdata = merged_snps)
model_count_predict <- exp(model_count_predict) # Converts back from log-link scale to absolute SNP count scale

merged_snps_p <- merged_snps %>%
  mutate(Predicted_transformed = model_count_predict)

# Plot Coverage-Adjusted Count Metrics
Countdel_p <- merged_snps_p %>%
  ggplot(aes(y = Predicted_transformed, x = Treatment, fill = Treatment)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  scale_x_discrete(labels = c("KSS" = "Outbred Stock", "ISO" = "Inbred Stock", "Control" = "No Rescue", "Inbred" = "Inbred Rescue", "Outbred" = "Outbred Rescue")) +
  geom_jitter(width = 0.1, alpha = 0.6, show.legend = FALSE) +
  scale_fill_manual(values = selected_colours1) +
  geom_vline(xintercept = 2.5, linetype = "dashed") + theme_classic() +
  xlab("Treatment") + ylab("Count of deleterious SNPs") +
  ggplot2::annotate(geom = "text", x = 1.5, y = 3200, label = "Stock", color = "black", size = 8) +
  ggplot2::annotate(geom = "text", x = 4.5, y = 3200, label = "Experimental", color = "black", size = 8) +
  geom_signif(comparisons = list(c("Outbred", "Inbred"), c("Outbred", "Control"), c("Control", "Inbred")), annotations = c("p < 0.001", "p < 0.001", "N.S"), y_position = c(2900, 3000, 2800), tip_length = 0.03, textsize = 5, vjust = 0)

# Extract scale-corrected proportion projections
merged_snps_p <- merged_snps_p %>%
  mutate(adj_prop = predict(model_beta2, type = "response")) # Converts back from logit link to clear probability scale

# Plot Coverage-Adjusted Proportion Metrics
Prophom_p <- merged_snps_p %>%
  ggplot(aes(y = adj_prop, x = Treatment, fill = Treatment)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  scale_x_discrete(labels = c("KSS" = "Outbred Stock", "ISO" = "Inbred Stock", "Control" = "No Rescue", "Inbred" = "Inbred Rescue", "Outbred" = "Outbred Rescue")) +
  geom_jitter(width = 0.1, alpha = 0.6, show.legend = FALSE) +
  scale_fill_manual(values = selected_colours1) +
  geom_vline(xintercept = 2.5, linetype = "dashed") + theme_classic() +
  xlab("Treatment") + ylab("Proportion of homozygous deleterious SNPs") +
  ggplot2::annotate(geom = "text", x = 1.5, y = 0.75, label = "Stock", color = "black", size = 8) +
  ggplot2::annotate(geom = "text", x = 4.5, y = 0.75, label = "Experimental", color = "black", size = 8) +
  geom_signif(comparisons = list(c("Outbred", "Inbred"), c("Outbred", "Control"), c("Control", "Inbred")), annotations = c("p < 0.001", "p < 0.001", "N.S"), y_position = c(0.24, 0.2, 0.35), tip_length = -0.03, textsize = 5, vjust = 0.5)

# Render unified panel plot containing the adjusted modeling data profiles
Prophom_p <- Prophom_p + theme(legend.position = "none") + annotate("text", x = -Inf, y = Inf, label = "B", hjust = -0.1, vjust = 1.1, size = 15)
Countdel_p <- Countdel_p + annotate("text", x = -Inf, y = Inf, label = "A", hjust = -0.1, vjust = 1.1, size = 15)
combined_plot_p <- Countdel_p / Prophom_p
combined_plot_p

# ==============================================================================
# SECTION 9: SENSITIVITY CHECK — SOURCE ISOLINE & DONOR LINE RANDOM EFFECTS
# ==============================================================================
# Test whether adding source_isoline and donor_line as random intercepts improves
# model fit or alters treatment estimates for deleterious SNP counts and proportions.

# Build population -> source_isoline & donor_line lookup from IvO.csv
ivo <- read.csv("IvO.csv", stringsAsFactors = FALSE)

pop_map <- ivo %>%
  distinct(ID, Isoline, Treatment, Rescuer, Rescue) %>%
  mutate(
    pop_num = sprintf("%02d", ID),
    donor_line = case_when(
      !is.na(Rescuer) ~ Rescuer,
      Treatment == "C" ~ paste0("NoDonor_pop", pop_num),
      TRUE ~ paste0("Other_", pop_num)
    )
  ) %>%
  dplyr::select(pop_num, source_isoline = Isoline, donor_line)

# Join source_isoline and donor_line onto merged_snps
merged_snps_chk <- merged_snps %>%
  left_join(pop_map, by = c("population" = "pop_num")) %>%
  mutate(
    source_isoline = ifelse(is.na(source_isoline), as.character(population), source_isoline),
    donor_line     = ifelse(is.na(donor_line),     as.character(population), donor_line),
    population     = factor(population),
    source_isoline = factor(source_isoline),
    donor_line     = factor(donor_line)
  )

# Compare count models (nbinom1) with and without source_isoline and donor_line
m_cnt_0 <- glmmTMB(
  Total_Del_SNPs ~ Treatment + indvcover + (1 | population),
  family = nbinom1,
  data = merged_snps_chk
)

m_cnt_1 <- glmmTMB(
  Total_Del_SNPs ~ Treatment + indvcover + (1 | population) +
    (1 | source_isoline) + (1 | donor_line),
  family = nbinom1,
  data = merged_snps_chk
)

anova(m_cnt_0, m_cnt_1)
VarCorr(m_cnt_1)
summary(m_cnt_1)$coefficients$cond
pairs(emmeans(m_cnt_1, ~ Treatment))

# Compare homozygous deleterious proportion models (Beta) with and without random effects
m_prop_0 <- glmmTMB(
  prophomdel ~ Treatment + indvcover + (1 | population),
  family = beta_family(link = "logit"),
  data = merged_snps_chk
)

m_prop_1 <- glmmTMB(
  prophomdel ~ Treatment + indvcover + (1 | population) +
    (1 | source_isoline) + (1 | donor_line),
  family = beta_family(link = "logit"),
  data = merged_snps_chk
)

anova(m_prop_0, m_prop_1)
VarCorr(m_prop_1)
summary(m_prop_1)$coefficients$cond
pairs(emmeans(m_prop_1, ~ Treatment))
