# =============================================================================
# Supplementary Statistical Code
# Manuscript: "Venous excess ultrasound (VExUS) scoring in mechanically
#              ventilated children: An evaluation of feasibility"
# DOI: 10.5826/TUJ.2026.19074
# =============================================================================
#
# REQUIRED INPUT FILES (place in working directory):
#   1. "VEXUS correlation table.xlsx"
#        - Sheet "Post-intubation"  : primary analysis dataset (n = 22 patients
#                                     with complete VExUS D scores at the
#                                     post-intubation timepoint)
#        - Sheet "Post-extubation"  : secondary analysis dataset (post-extubation
#                                     timepoint)
#   2. "Inter-rater_D.xlsx"
#        - Two-column dataset of independently assigned VExUS D scores
#          (First_Score, Second_Score) from two raters across a subset of
#          stored ultrasound images. Scores were obtained independently prior
#          to any consensus review.
#
# NOTE ON INTER-RATER FILE: The original supplementary transcript referenced
#   this file as "Intra-rater_D.xlsx". This was a labelling error; the analysis
#   described in the manuscript and reproduced below is an INTER-rater
#   reliability analysis. The file has been renamed "Inter-rater_D.xlsx" to
#   reflect this.
#
# PACKAGES REQUIRED:
#   ggplot2, dplyr, ggpubr, readxl, FSA, rstatix, ggalluvial, psych
#
# To install all required packages, uncomment and run the line below:
# install.packages(c("ggplot2", "dplyr", "ggpubr", "readxl",
#                    "FSA", "rstatix", "ggalluvial", "psych"))
# =============================================================================


# -----------------------------------------------------------------------------
# 0. LOAD PACKAGES
# -----------------------------------------------------------------------------

library(ggplot2)
library(dplyr)
library(ggpubr)
library(readxl)
library(FSA)
library(rstatix)
library(ggalluvial)
library(psych)


# =============================================================================
# SECTION 1: VExUS D SCORE vs. CUMULATIVE FLUID BALANCE
#             PRIMARY ANALYSIS — POST-INTUBATION TIMEPOINT
#             Reproduces Figure 4A: Kruskal-Wallis chi-sq(2) = 7.31, p = 0.026
# =============================================================================

# -----------------------------------------------------------------------------
# 1a. Load and prepare post-intubation data
# -----------------------------------------------------------------------------

df_postint <- read_excel("VEXUS correlation table.xlsx", sheet = "Post-intubation")

df_postint_clean <- df_postint %>%
  filter(!is.na(`%FB`) & !is.na(VEXUS_D)) %>%
  mutate(VEXUS_D = as.factor(VEXUS_D)) %>%
  rename(FB_percent = `%FB`)

# -----------------------------------------------------------------------------
# 1b. Kruskal-Wallis test: VExUS D score vs. % cumulative fluid balance
#     (primary significant finding; reproduces Figure 4A)
# -----------------------------------------------------------------------------

kruskal_test_postint <- kruskal.test(FB_percent ~ VEXUS_D, data = df_postint_clean)
print(kruskal_test_postint)
# Expected output: Kruskal-Wallis chi-squared = 7.31, df = 2, p-value = 0.026

# -----------------------------------------------------------------------------
# 1c. Epsilon-squared effect size (overall Kruskal-Wallis)
# -----------------------------------------------------------------------------

kw_effsize_postint <- df_postint_clean %>%
  kruskal_effsize(FB_percent ~ VEXUS_D)
print(kw_effsize_postint)
# Expected output: epsilon-squared = 0.279 (large effect)

# -----------------------------------------------------------------------------
# 1d. Median and IQR for each VExUS D score group
# -----------------------------------------------------------------------------

summary_stats_postint <- df_postint_clean %>%
  group_by(VEXUS_D) %>%
  summarise(
    n          = sum(!is.na(FB_percent)),
    median_FB  = median(FB_percent, na.rm = TRUE),
    Q1         = quantile(FB_percent, 0.25, na.rm = TRUE),
    Q3         = quantile(FB_percent, 0.75, na.rm = TRUE),
    IQR        = IQR(FB_percent, na.rm = TRUE)
  )
print(summary_stats_postint)

# -----------------------------------------------------------------------------
# 1e. Dunn's post-hoc test (pairwise comparisons, Bonferroni correction)
#     Reproduces: adjusted p = 0.037 for grades 1 vs. 2
# -----------------------------------------------------------------------------

dunn_postint <- dunnTest(FB_percent ~ VEXUS_D,
                         data   = df_postint_clean,
                         method = "bonferroni")
print(dunn_postint)

# Pairwise comparisons with effect size r (rstatix)
dunn_postint_rstatix <- df_postint_clean %>%
  dunn_test(FB_percent ~ VEXUS_D, p.adjust.method = "bonferroni") %>%
  mutate(effect_size_r = statistic / sqrt(n1 + n2))
print(dunn_postint_rstatix)

# Prepare annotation labels
dunn_results_postint <- dunn_postint$res %>%
  mutate(comparison = paste(Comparison, "p =", signif(P.adj, 2)))

# -----------------------------------------------------------------------------
# 1f. Box plot — VExUS D score vs. % fluid balance (post-intubation)
#     Reproduces Figure 4A
# -----------------------------------------------------------------------------

p_postint <- ggplot(df_postint_clean,
                    aes(x = VEXUS_D, y = FB_percent, fill = VEXUS_D)) +
  geom_boxplot() +
  stat_summary(fun   = median,
               geom  = "point",
               shape = 20,
               size  = 3,
               color = "red",
               fill  = "red") +
  ylab("% Cumulative Fluid Balance") +
  xlab("VExUS D Score") +
  ggtitle("Variation of % Fluid Balance by VExUS D Score (Post-intubation)") +
  theme_minimal()

# Annotate with overall Kruskal-Wallis result
p_postint <- p_postint +
  annotate("text",
           x     = 1.5,
           y     = max(df_postint_clean$FB_percent, na.rm = TRUE) + 2,
           label = paste("Kruskal-Wallis: H =",
                         round(kruskal_test_postint$statistic, 2),
                         ", p =",
                         signif(kruskal_test_postint$p.value, 2)),
           size  = 4)

# Annotate with pairwise Dunn p-values
p_postint <- p_postint +
  annotate("text",
           x     = c(1, 2, 3),
           y     = c(max(df_postint_clean$FB_percent, na.rm = TRUE) + 1.0,
                     max(df_postint_clean$FB_percent, na.rm = TRUE) + 1.5,
                     max(df_postint_clean$FB_percent, na.rm = TRUE) + 1.0),
           label = dunn_results_postint$comparison,
           size  = 3.5)

print(p_postint)


# =============================================================================
# SECTION 2: VExUS D SCORE vs. CUMULATIVE FLUID BALANCE
#             SECONDARY ANALYSIS — POST-EXTUBATION TIMEPOINT
# =============================================================================

# -----------------------------------------------------------------------------
# 2a. Load and prepare post-extubation data
# -----------------------------------------------------------------------------

df_postext <- read_excel("VEXUS correlation table.xlsx", sheet = "Post-extubation")

df_postext_clean <- df_postext %>%
  filter(!is.na(`%FB`) & !is.na(VEXUS_D)) %>%
  mutate(VEXUS_D = as.factor(VEXUS_D)) %>%
  rename(FB_percent = `%FB`)

# -----------------------------------------------------------------------------
# 2b. Kruskal-Wallis test (post-extubation; non-significant)
# -----------------------------------------------------------------------------

kruskal_test_postext <- kruskal.test(FB_percent ~ VEXUS_D, data = df_postext_clean)
print(kruskal_test_postext)
# Expected output: Kruskal-Wallis chi-squared = 0.628, df = 1, p-value = 0.428

# -----------------------------------------------------------------------------
# 2c. Dunn's post-hoc test (post-extubation)
# -----------------------------------------------------------------------------

dunn_postext <- dunnTest(FB_percent ~ VEXUS_D,
                         data   = df_postext_clean,
                         method = "bonferroni")
print(dunn_postext)

dunn_results_postext <- dunn_postext$res %>%
  mutate(comparison = paste(Comparison, "p =", signif(P.adj, 2)))

# -----------------------------------------------------------------------------
# 2d. Box plot — VExUS D score vs. % fluid balance (post-extubation)
# -----------------------------------------------------------------------------

p_postext_kw <- ggplot(df_postext_clean,
                       aes(x = VEXUS_D, y = FB_percent, fill = VEXUS_D)) +
  geom_boxplot() +
  stat_summary(fun   = median,
               geom  = "point",
               shape = 20,
               size  = 3,
               color = "red",
               fill  = "red") +
  ylab("Percentage Fluid Balance") +
  xlab("VExUS D Score") +
  ggtitle("Variation of % Fluid Balance by VExUS D Score (Post-extubation)") +
  theme_minimal() +
  annotate("text",
           x     = 1.5,
           y     = max(df_postext_clean$FB_percent, na.rm = TRUE) + 2,
           label = paste("Kruskal-Wallis: H =",
                         round(kruskal_test_postext$statistic, 2),
                         ", p =",
                         signif(kruskal_test_postext$p.value, 2)),
           size  = 4) +
  annotate("text",
           x     = c(1.5, 2, 2.5),
           y     = c(max(df_postext_clean$FB_percent, na.rm = TRUE) + 1.0,
                     max(df_postext_clean$FB_percent, na.rm = TRUE) + 1.5,
                     max(df_postext_clean$FB_percent, na.rm = TRUE) + 2.0),
           label = dunn_results_postext$comparison,
           size  = 3.5)

print(p_postext_kw)

# -----------------------------------------------------------------------------
# 2e. Wilcoxon rank-sum test (post-extubation; two-group comparison)
# -----------------------------------------------------------------------------

wilcox_test_postext <- wilcox.test(FB_percent ~ VEXUS_D, data = df_postext_clean)
print(wilcox_test_postext)
# Expected output: W = 19, p-value = 0.477

p_postext_wx <- ggplot(df_postext_clean,
                       aes(x = VEXUS_D, y = FB_percent, fill = VEXUS_D)) +
  geom_boxplot() +
  stat_summary(fun   = median,
               geom  = "point",
               shape = 20,
               size  = 3,
               color = "red",
               fill  = "red") +
  ylab("Percentage Fluid Balance (%)") +
  xlab("VExUS D Score") +
  ggtitle("Variation of % Fluid Balance by VExUS D Score (Post-extubation, Wilcoxon)") +
  theme_minimal() +
  annotate("text",
           x     = 1.5,
           y     = max(df_postext_clean$FB_percent, na.rm = TRUE) + 2,
           label = paste("Wilcoxon rank-sum: W =",
                         round(wilcox_test_postext$statistic, 2),
                         ", p =",
                         signif(wilcox_test_postext$p.value, 2)),
           size  = 4)

print(p_postext_wx)


# =============================================================================
# SECTION 3: HEPATIC VEIN DOPPLER (HVD) GRADE vs. CUMULATIVE FLUID BALANCE
#             POST-INTUBATION TIMEPOINT
# =============================================================================

# -----------------------------------------------------------------------------
# 3a. Load and prepare data
# -----------------------------------------------------------------------------

df_hvd <- read_excel("VEXUS correlation table.xlsx", sheet = "Post-intubation")

df_hvd_clean <- df_hvd %>%
  filter(!is.na(`%FB`) & !is.na(HVD)) %>%
  mutate(HVD = as.factor(HVD)) %>%
  rename(FB_percent = `%FB`)

# Specify ordered factor levels for HVD
df_hvd_clean$HVD <- factor(df_hvd_clean$HVD,
                            levels = c("normal", "mild-moderate", "severe"))

# -----------------------------------------------------------------------------
# 3b. Kruskal-Wallis test: HVD grade vs. % cumulative fluid balance
# -----------------------------------------------------------------------------

kruskal_test_hvd <- kruskal.test(FB_percent ~ HVD, data = df_hvd_clean)
print(kruskal_test_hvd)
# Expected output: Kruskal-Wallis chi-squared = 0.199, df = 2, p-value = 0.905

# -----------------------------------------------------------------------------
# 3c. Dunn's post-hoc test
# -----------------------------------------------------------------------------

dunn_hvd <- dunnTest(FB_percent ~ HVD,
                     data   = df_hvd_clean,
                     method = "bonferroni")
print(dunn_hvd)

dunn_results_hvd <- dunn_hvd$res %>%
  mutate(comparison = paste(Comparison, "p =", signif(P.adj, 2)))

# -----------------------------------------------------------------------------
# 3d. Box plot — HVD grade vs. % fluid balance (post-intubation)
# -----------------------------------------------------------------------------

p_hvd <- ggplot(df_hvd_clean,
                aes(x = HVD, y = FB_percent, fill = HVD)) +
  geom_boxplot() +
  stat_summary(fun   = median,
               geom  = "point",
               shape = 20,
               size  = 3,
               color = "red",
               fill  = "red") +
  ylab("Percentage Fluid Balance (%)") +
  xlab("Hepatic Vein Doppler Grade") +
  ggtitle("Variation of % Fluid Balance by Hepatic Vein Doppler Grade (Post-intubation)") +
  theme_minimal() +
  annotate("text",
           x     = 1.5,
           y     = max(df_hvd_clean$FB_percent, na.rm = TRUE) + 2,
           label = paste("Kruskal-Wallis: H =",
                         round(kruskal_test_hvd$statistic, 2),
                         ", p =",
                         signif(kruskal_test_hvd$p.value, 2)),
           size  = 4) +
  annotate("text",
           x     = c(1.5, 2.0, 2.5),
           y     = c(max(df_hvd_clean$FB_percent, na.rm = TRUE) + 1.0,
                     max(df_hvd_clean$FB_percent, na.rm = TRUE) + 1.5,
                     max(df_hvd_clean$FB_percent, na.rm = TRUE) + 1.0),
           label = dunn_results_hvd$comparison,
           size  = 3.5)

print(p_hvd)


# =============================================================================
# SECTION 4: ALLUVIAL PLOT
#             VExUS D Score changes from post-intubation to post-extubation
# =============================================================================

alluvial_data <- data.frame(
  postintubation  = c("3", "3", "2", "2", "1", "1"),
  postextubation  = c("2", "1", "2", "1", "2", "1"),
  count           = c(2, 3, 1, 3, 1, 7)
)

p_alluvial <- ggplot(data = alluvial_data,
                     aes(axis1 = postintubation,
                         axis2 = postextubation,
                         y     = count)) +
  geom_alluvium(aes(fill = postintubation)) +
  geom_stratum() +
  geom_text(stat = "stratum", aes(label = after_stat(stratum))) +
  scale_x_discrete(limits  = c("Post-intubation", "Post-extubation"),
                   expand  = c(0.15, 0.05)) +
  scale_fill_brewer(type = "qual", palette = "Set1") +
  theme_minimal() +
  labs(title = "VExUS D Score Changes from Post-intubation to Post-extubation",
       x     = "Timepoint",
       y     = "Count",
       fill  = "VExUS D Score (post-intubation)")

print(p_alluvial)


# =============================================================================
# SECTION 5: INTER-RATER RELIABILITY
#             Bland-Altman plot and weighted Cohen's kappa
#             Reproduces Figure 2B: kappa = 0.82 (95% CI 0.59-1.00),
#             mean difference = -0.20, 95% LoA = -1.03 to 0.63
#
# NOTE: Scores were obtained independently by two raters prior to any
#       consensus review. See manuscript Methods for the number of paired
#       observations and the weighting scheme applied.
# =============================================================================

# -----------------------------------------------------------------------------
# 5a. Load inter-rater data
# -----------------------------------------------------------------------------

data_irr <- read_excel("Inter-rater_D.xlsx")
# Expected columns: Subject_ID, First_Score, Second_Score

# -----------------------------------------------------------------------------
# 5b. Compute Bland-Altman statistics
# -----------------------------------------------------------------------------

data_irr$Mean       <- rowMeans(data_irr[, c("First_Score", "Second_Score")])
data_irr$Difference <- data_irr$First_Score - data_irr$Second_Score

mean_diff <- mean(data_irr$Difference)
sd_diff   <- sd(data_irr$Difference)
loa_upper <- mean_diff + 1.96 * sd_diff
loa_lower <- mean_diff - 1.96 * sd_diff

cat("\n--- Bland-Altman statistics ---\n")
cat("Mean difference:      ", round(mean_diff, 3), "\n")
cat("95% LoA (upper):      ", round(loa_upper, 3), "\n")
cat("95% LoA (lower):      ", round(loa_lower, 3), "\n")

# -----------------------------------------------------------------------------
# 5c. Bland-Altman plot (reproduces Figure 2B)
# -----------------------------------------------------------------------------

p_ba <- ggplot(data_irr, aes(x = Mean, y = Difference)) +
  geom_point(size = 2) +
  geom_hline(yintercept = mean_diff, color = "blue",  linetype = "dashed") +
  geom_hline(yintercept = loa_upper, color = "red",   linetype = "dotted") +
  geom_hline(yintercept = loa_lower, color = "red",   linetype = "dotted") +
  labs(title = "Bland-Altman Plot: Inter-rater Variability of VExUS D Scores",
       x     = "Mean of Scores",
       y     = "Difference between Scores") +
  # Caption note: blue line = mean difference; red lines = 95% limits of agreement
  theme_minimal()

print(p_ba)

# -----------------------------------------------------------------------------
# 5d. Weighted Cohen's kappa (quadratic weights)
# -----------------------------------------------------------------------------

first_score  <- factor(data_irr$First_Score,  ordered = TRUE)
second_score <- factor(data_irr$Second_Score, ordered = TRUE)

kappa_result_D <- cohen.kappa(cbind(first_score, second_score))
print(kappa_result_D)
# Expected output: weighted kappa = 0.82 (95% CI 0.59-1.00)

# =============================================================================
# END OF SCRIPT
# =============================================================================
