#### BEFORE YOU START ####

# Download the Source Data workbook from the published manuscript.
# Extract the data table from the corresponding figure panel worksheet
# and save it as a CSV file, excluding statistical and summary tables.
# Update the working directory and data file names in the code accordingly.
# Where sequencing data are used, these are available through the NCBI
# BioProject accession numbers provided in the Data Availability statement.

# Prepare RStudio
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Set the working directory
setwd("LOCATION OF SOURCE DATA")

# Load libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(emmeans)

# Colours
timepoint_colours <- c(
  "1FirstTrimester"   = "#4477AA",
  "2SecondTrimester"  = "#66CCEE",
  "3ThirdTrimester"   = "#228833",
  "4Postpartum_1to6M" = "#CCBB44"
)

sample_colours <- c(
  "Maternal stool" = "#CCBB44",
  "Milk"           = "#EE8866",
  "Infant stool"   = "#AA3377"
)



#### Extended Data Fig. 4A: Maternal stool 16S gene copy concentrations across pregnancy and postpartum ####
# Load data
data <- read.csv("SOURCE DATA.csv")
# N = 174 samples from 63 mothers

# Order timepoints and define mother identity as a factor
data$Timepoint <- factor(
  data$Timepoint,
  levels = c(
    "1FirstTrimester",
    "2SecondTrimester",
    "3ThirdTrimester",
    "4Postpartum_1to6M"
  )
)

data$MotherID <- factor(data$MotherID)

# Check sample sizes and data completeness
stopifnot(
  nrow(data) == 174,
  n_distinct(data$MotherID) == 63,
  n_distinct(data$SampleID) == 174,
  !anyNA(data$MotherID),
  !anyNA(data$SampleID),
  !anyNA(data$Timepoint),
  all(is.finite(data$Log10_16SCopies_per_uL_DNAEluate)),
  all(data$DatasetID == "NJKS"),
  all(data$SampleType == "Maternal stool"),
  all(table(data$Timepoint) == c(14, 34, 63, 63)),
  !anyDuplicated(data[c("MotherID", "Timepoint")])
)

# Assign central x-axis positions without jitter
data <- data %>%
  mutate(X_Position = as.numeric(Timepoint)) %>%
  arrange(MotherID, Timepoint)

# Visualise
edfig4a_plot <- ggplot(
  data,
  aes(
    x = X_Position,
    y = Log10_16SCopies_per_uL_DNAEluate
  )
) +
  geom_line(
    aes(group = MotherID),
    colour = "grey70",
    alpha = 0.50,
    linewidth = 0.45
  ) +
  geom_boxplot(
    aes(
      group = Timepoint,
      fill = Timepoint
    ),
    width = 0.55,
    alpha = 0.60,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.4
  ) +
  geom_point(
    aes(colour = Timepoint),
    position = "identity",
    size = 2,
    alpha = 0.80
  ) +
  scale_fill_manual(values = timepoint_colours) +
  scale_colour_manual(values = timepoint_colours) +
  scale_x_continuous(
    breaks = 1:4,
    labels = c(
      "T1\n(n = 14)",
      "T2\n(n = 34)",
      "T3\n(n = 63)",
      "PN\n(n = 63)"
    )
  ) +
  labs(
    x = "Timepoint",
    y = expression(Log[10]~"16S copies per µL DNA eluate")
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "none",
    axis.text.x = element_text(size = 20),
    text = element_text(family = "Arial", size = 20)
  )

print(edfig4a_plot)

# Save figure
ggsave(
  filename = "Extended Data Fig. 4A.pdf",
  plot = edfig4a_plot,
  device = grDevices::cairo_pdf,
  width = 600 / 72,
  height = 600 / 72,
  units = "in",
  dpi = 600,
  bg = "white"
)

# Descriptive statistics and boxplot parameters
edfig4a_descriptive <- data %>%
  group_by(Timepoint) %>%
  summarise(
    N = n_distinct(MotherID),
    Mean = mean(Log10_16SCopies_per_uL_DNAEluate),
    SD = sd(Log10_16SCopies_per_uL_DNAEluate),
    SEM = SD / sqrt(N),
    Minimum = min(Log10_16SCopies_per_uL_DNAEluate),
    Q1 = quantile(Log10_16SCopies_per_uL_DNAEluate, 0.25),
    Median = median(Log10_16SCopies_per_uL_DNAEluate),
    Q3 = quantile(Log10_16SCopies_per_uL_DNAEluate, 0.75),
    Maximum = max(Log10_16SCopies_per_uL_DNAEluate),
    IQR = Q3 - Q1,
    LowerWhisker = min(
      Log10_16SCopies_per_uL_DNAEluate[
        Log10_16SCopies_per_uL_DNAEluate >= Q1 - 1.5 * IQR
      ]
    ),
    UpperWhisker = max(
      Log10_16SCopies_per_uL_DNAEluate[
        Log10_16SCopies_per_uL_DNAEluate <= Q3 + 1.5 * IQR
      ]
    ),
    .groups = "drop"
  )

print(as.data.frame(edfig4a_descriptive), digits = 10)

# Statistical analysis
# Linear mixed-effects model with timepoint as a fixed effect
# and mother identity as a random intercept.
# Include all available observations regardless of whether
# mothers contributed samples at all four timepoints.

# Set sum-to-zero contrasts for Type III inference
contrasts(data$Timepoint) <- contr.sum(
  nlevels(data$Timepoint)
)

lmm_model <- lmerTest::lmer(
  Log10_16SCopies_per_uL_DNAEluate ~ Timepoint + (1 | MotherID),
  data = data,
  REML = TRUE
)

summary(lmm_model)

# Model diagnostics
# Check for singularity and convergence
lme4::isSingular(lmm_model)
lmm_model@optinfo$conv

# Check conditional residual distribution
shapiro.test(residuals(lmm_model))

# Q-Q plot of conditional residuals
qqnorm(residuals(lmm_model))
qqline(residuals(lmm_model), col = "red")

# Q-Q plot of estimated mother-level random intercepts
qqnorm(ranef(lmm_model)$MotherID[, "(Intercept)"])
qqline(ranef(lmm_model)$MotherID[, "(Intercept)"], col = "red")

# Assess residual variance
plot(
  fitted(lmm_model),
  residuals(lmm_model),
  xlab = "Fitted values",
  ylab = "Conditional residuals"
)

abline(h = 0, lty = 2)

boxplot(
  residuals(lmm_model) ~ data$Timepoint,
  xlab = "Timepoint",
  ylab = "Conditional residuals"
)

# Type III ANOVA with Satterthwaite degrees of freedom
edfig4a_anova <- anova(
  lmm_model,
  type = 3,
  ddf = "Satterthwaite"
)

print(edfig4a_anova, digits = 10)

# Estimated marginal means
emm <- emmeans(
  lmm_model,
  specs = ~ Timepoint,
  lmer.df = "satterthwaite"
)

# Tukey-adjusted pairwise comparisons
pairwise_results <- pairs(
  emm,
  adjust = "tukey"
)

# Extract estimates, test statistics, adjusted P-values
# and Tukey-adjusted simultaneous 95% confidence intervals
edfig4a_pairwise <- as.data.frame(
  summary(
    pairwise_results,
    infer = c(TRUE, TRUE),
    level = 0.95,
    adjust = "tukey"
  )
)

# Extract corresponding unadjusted P-values
pairwise_raw <- as.data.frame(
  summary(
    pairwise_results,
    infer = c(FALSE, TRUE),
    adjust = "none"
  )
)

# Combine raw and adjusted P-values
edfig4a_pairwise <- edfig4a_pairwise %>%
  dplyr::rename(P_Tukey = p.value) %>%
  left_join(
    pairwise_raw %>%
      transmute(
        contrast,
        P_raw = p.value
      ),
    by = "contrast"
  ) %>%
  separate(
    contrast,
    into = c("Group1", "Group2"),
    sep = " - "
  ) %>%
  dplyr::rename(
    Estimate = estimate,
    DF = df,
    CI95_Lower = lower.CL,
    CI95_Upper = upper.CL,
    t = t.ratio
  ) %>%
  dplyr::select(
    Group1,
    Group2,
    Estimate,
    SE,
    CI95_Lower,
    CI95_Upper,
    t,
    DF,
    P_raw,
    P_Tukey
  )

print(edfig4a_pairwise, digits = 10)

# No significant differences were detected across timepoints
# in the omnibus test or Tukey-adjusted pairwise comparisons.



#### Extended Data Fig. 4B: Bacterial 16S gene copy concentrations in matched maternal stool, milk and infant stool ####
# Load data
data <- read.csv("SOURCE DATA.csv")
# N = 189 samples from 63 mother–infant dyads

# Order sample types and define family unit identity as a factor
data$SampleType <- factor(
  data$SampleType,
  levels = c(
    "Maternal stool",
    "Milk",
    "Infant stool"
  )
)

data$FamilyUnitID <- factor(data$FamilyUnitID)

# Check sample sizes and data completeness
stopifnot(
  nrow(data) == 189,
  n_distinct(data$FamilyUnitID) == 63,
  n_distinct(data$SampleID) == 189,
  !anyNA(data$FamilyUnitID),
  !anyNA(data$SampleID),
  !anyNA(data$SampleType),
  all(is.finite(data$Log10_16SCopies_per_uL_DNAEluate)),
  all(data$DatasetID == "NJKS"),
  all(data$Timepoint == "4Postpartum_1to6M"),
  all(table(data$SampleType) == 63),
  all(table(data$FamilyUnitID) == 3),
  !anyDuplicated(data[c("FamilyUnitID", "SampleType")])
)

# Assign central x-axis positions without jitter
data <- data %>%
  mutate(X_Position = as.numeric(SampleType)) %>%
  arrange(FamilyUnitID, SampleType)

# Descriptive statistics and boxplot parameters
edfig4b_descriptive <- data %>%
  group_by(SampleType) %>%
  summarise(
    N = n_distinct(FamilyUnitID),
    Mean = mean(Log10_16SCopies_per_uL_DNAEluate),
    SD = sd(Log10_16SCopies_per_uL_DNAEluate),
    SEM = SD / sqrt(N),
    Minimum = min(Log10_16SCopies_per_uL_DNAEluate),
    Q1 = quantile(Log10_16SCopies_per_uL_DNAEluate, 0.25),
    Median = median(Log10_16SCopies_per_uL_DNAEluate),
    Q3 = quantile(Log10_16SCopies_per_uL_DNAEluate, 0.75),
    Maximum = max(Log10_16SCopies_per_uL_DNAEluate),
    IQR = Q3 - Q1,
    LowerWhisker = min(
      Log10_16SCopies_per_uL_DNAEluate[
        Log10_16SCopies_per_uL_DNAEluate >= Q1 - 1.5 * IQR
      ]
    ),
    UpperWhisker = max(
      Log10_16SCopies_per_uL_DNAEluate[
        Log10_16SCopies_per_uL_DNAEluate <= Q3 + 1.5 * IQR
      ]
    ),
    .groups = "drop"
  )

print(as.data.frame(edfig4b_descriptive), digits = 10)

# Statistical analysis
# Friedman test with sample type as the grouping variable
# and family unit identity as the blocking variable.
friedman_result <- friedman.test(
  Log10_16SCopies_per_uL_DNAEluate ~ SampleType | FamilyUnitID,
  data = data
)

print(friedman_result)

# Extract test statistic, degrees of freedom and P-value
edfig4b_friedman <- data.frame(
  Test = "Friedman test",
  N_Dyads = n_distinct(data$FamilyUnitID),
  N_Samples = nrow(data),
  ChiSquare = unname(friedman_result$statistic),
  DF = unname(friedman_result$parameter),
  P_value = friedman_result$p.value
)

print(edfig4b_friedman, digits = 10)

# Convert to wide format to ensure correct pairing
data_wide <- data %>%
  dplyr::select(
    FamilyUnitID,
    SampleType,
    Log10_16SCopies_per_uL_DNAEluate
  ) %>%
  pivot_wider(
    names_from = SampleType,
    values_from = Log10_16SCopies_per_uL_DNAEluate
  ) %>%
  arrange(FamilyUnitID)

stopifnot(
  nrow(data_wide) == 63,
  !anyNA(data_wide)
)

# Define pairwise comparisons
comparisons <- list(
  c("Maternal stool", "Milk"),
  c("Maternal stool", "Infant stool"),
  c("Milk", "Infant stool")
)

# Two-sided paired Wilcoxon signed-rank tests
# using the normal approximation with continuity correction.
edfig4b_pairwise <- bind_rows(
  lapply(comparisons, function(groups) {
    
    x <- data_wide[[groups[1]]]
    y <- data_wide[[groups[2]]]
    
    test <- wilcox.test(
      x,
      y,
      paired = TRUE,
      alternative = "two.sided",
      exact = FALSE,
      correct = TRUE
    )
    
    data.frame(
      Group1 = groups[1],
      Group2 = groups[2],
      N_Pairs = length(x),
      Median_Group1 = median(x),
      Median_Group2 = median(y),
      Median_PairedDifference = median(x - y),
      V = unname(test$statistic),
      P_raw = test$p.value
    )
  })
)

# Holm correction across all three pairwise comparisons
edfig4b_pairwise <- edfig4b_pairwise %>%
  mutate(
    P_Holm = p.adjust(P_raw, method = "holm")
  )

print(edfig4b_pairwise, digits = 10)

# Significant differences were detected in the Friedman test
# and all three Holm-adjusted pairwise comparisons.

# Statistical significance letters
# Confirm that all three pairwise comparisons are significant
# following Holm correction before assigning distinct letters.
stopifnot(all(edfig4b_pairwise$P_Holm < 0.05))

# Assign letters in descending order of median 16S gene copy concentration
significance_labels <- edfig4b_descriptive %>%
  arrange(desc(Median)) %>%
  mutate(
    Label = letters[seq_len(n())],
    X_Position = as.numeric(SampleType),
    Y_Position = max(
      data$Log10_16SCopies_per_uL_DNAEluate
    ) + 0.25
  )

# Visualise
edfig4b_plot <- ggplot(
  data,
  aes(
    x = X_Position,
    y = Log10_16SCopies_per_uL_DNAEluate
  )
) +
  geom_line(
    aes(group = FamilyUnitID),
    colour = "grey70",
    alpha = 0.40,
    linewidth = 0.45
  ) +
  geom_boxplot(
    aes(
      group = SampleType,
      fill = SampleType
    ),
    width = 0.55,
    alpha = 0.60,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.4
  ) +
  geom_point(
    aes(colour = SampleType),
    position = "identity",
    size = 2,
    alpha = 0.80
  ) +
  geom_text(
    data = significance_labels,
    aes(
      x = X_Position,
      y = Y_Position,
      label = Label
    ),
    inherit.aes = FALSE,
    family = "Arial",
    size = 6
  ) +
  scale_fill_manual(values = sample_colours) +
  scale_colour_manual(values = sample_colours) +
  scale_x_continuous(
    breaks = 1:3,
    labels = c(
      "Maternal\nstool\n(n = 63)",
      "Milk\n(n = 63)",
      "Infant\nstool\n(n = 63)"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.10))
  ) +
  labs(
    x = NULL,
    y = expression(Log[10]~"16S copies per µL DNA eluate")
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "none",
    axis.text.x = element_text(size = 20),
    text = element_text(family = "Arial", size = 20)
  )

print(edfig4b_plot)

# Save figure
ggsave(
  filename = "Extended Data Fig. 4B.pdf",
  plot = edfig4b_plot,
  device = grDevices::cairo_pdf,
  width = 400 / 72,
  height = 600 / 72,
  units = "in",
  dpi = 600,
  bg = "white"
)



#### Extended Data Fig. 4C: Bacterial 16S gene copy concentrations in USA-1 milk samples ####
# Load data
data <- read.csv("SOURCE DATA.csv")
# N = 38 milk samples from 38 mothers

# Define sample order to match Extended Data Fig. 4D and 4E
sample_order <- c(
  "037_HS_LV_15",
  "047_HS_LV_25",
  "026_HS_LV_4",
  "050_HS_LV_28",
  "031_HS_LV_9",
  "032_HS_LV_10",
  "043_HS_LV_21",
  "036_HS_LV_14",
  "056_HS_LV_34",
  "039_HS_LV_17",
  "030_HS_LV_8",
  "052_HS_LV_30",
  "048_HS_LV_26",
  "057_HS_LV_35",
  "058_HS_LV_36",
  "044_HS_LV_22",
  "049_HS_LV_27",
  "027_HS_LV_5",
  "038_HS_LV_16",
  "034_HS_LV_12",
  "042_HS_LV_20",
  "046_HS_LV_24",
  "029_HS_LV_7",
  "023_HS_LV_1",
  "055_HS_LV_33",
  "024_HS_LV_2",
  "059_HS_LV_37",
  "028_HS_LV_6",
  "045_HS_LV_23",
  "033_HS_LV_11",
  "054_HS_LV_32",
  "060_HS_LV_38",
  "025_HS_LV_3",
  "035_HS_LV_13",
  "053_HS_LV_31",
  "040_HS_LV_18",
  "041_HS_LV_19",
  "051_HS_LV_29"
)

# Check sample sizes and data completeness
stopifnot(
  nrow(data) == 38,
  n_distinct(data$MotherID) == 38,
  n_distinct(data$SampleID) == 38,
  !anyNA(data),
  all(data$DatasetID == "USA-1"),
  all(data$SampleType == "Milk"),
  all(is.finite(data$Log10_16SCopies_per_uL_DNAEluate)),
  setequal(data$SampleID, sample_order),
  !anyDuplicated(sample_order)
)

# Order samples
data$SampleID <- factor(
  data$SampleID,
  levels = sample_order
)

data <- data %>%
  arrange(SampleID)

# Confirm sample order
stopifnot(
  identical(as.character(data$SampleID), sample_order)
)

# Sample IDs highlighted in red
red_ids <- c(
  "025_HS_LV_3",
  "035_HS_LV_13",
  "053_HS_LV_31",
  "040_HS_LV_18",
  "041_HS_LV_19",
  "051_HS_LV_29"
)

# X-axis label colours
label_colours <- ifelse(
  sample_order %in% red_ids,
  "red",
  "black"
)

# Visualise
# The 16S gene copy concentrations are already log10-transformed
# in the Source Data.
edfig4c_plot <- ggplot(
  data,
  aes(
    x = SampleID,
    y = Log10_16SCopies_per_uL_DNAEluate
  )
) +
  geom_col(
    fill = "grey35",
    width = 0.95
  ) +
  scale_x_discrete(
    limits = sample_order,
    expand = expansion(add = 0.5)
  ) +
  scale_y_continuous(
    breaks = 0:5,
    limits = c(0, 5),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = expression(Log[10]~"16S copies per µL DNA eluate")
  ) +
  theme_classic(base_family = "Arial") +
  theme(
    text = element_text(size = 20),
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      colour = label_colours,
      size = 12
    ),
    axis.text.y = element_text(colour = "black"),
    panel.grid = element_blank()
  )

print(edfig4c_plot)

# Save figure
ggsave(
  filename = "Extended Data Fig. 4C.pdf",
  plot = edfig4c_plot,
  device = grDevices::cairo_pdf,
  width = 300 / 72,
  height = 600 / 72,
  units = "in",
  dpi = 600,
  bg = "white"
)

# Descriptive statistics
edfig4c_descriptive <- data %>%
  group_by(DatasetID, SampleType) %>%
  summarise(
    N = n_distinct(MotherID),
    Mean = mean(Log10_16SCopies_per_uL_DNAEluate),
    SD = sd(Log10_16SCopies_per_uL_DNAEluate),
    SEM = SD / sqrt(N),
    Minimum = min(Log10_16SCopies_per_uL_DNAEluate),
    Q1 = quantile(Log10_16SCopies_per_uL_DNAEluate, 0.25),
    Median = median(Log10_16SCopies_per_uL_DNAEluate),
    Q3 = quantile(Log10_16SCopies_per_uL_DNAEluate, 0.75),
    Maximum = max(Log10_16SCopies_per_uL_DNAEluate),
    IQR = Q3 - Q1,
    .groups = "drop"
  )

print(as.data.frame(edfig4c_descriptive), digits = 10)