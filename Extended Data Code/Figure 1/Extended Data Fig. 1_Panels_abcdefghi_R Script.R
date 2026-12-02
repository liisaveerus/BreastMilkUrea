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
library(ggbeeswarm)
library(car)
library(segmented)

# Colours
age_colours <- c(
  "1First"  = "#4dbbd5",
  "2Second" = "#dc0000",
  "3Third"  = "#00a087",
  "4Fourth" = "#3C5488"
)



#### Extended Data Fig. 1A: USA-1 infant age (categorical) effect on protein-standardised milk urea levels ####
# Load data
data <- read.csv("SOURCE DATA.csv")
# N = 38 samples from 38 mothers

# Order infant age groups
data$InfantAgeFourGroupsOrdered <- factor(
  data$InfantAgeFourGroupsOrdered,
  levels = c("1First", "2Second", "3Third", "4Fourth")
)

# Check sample sizes
stopifnot(
  nrow(data) == 38,
  n_distinct(data$MotherID) == 38,
  !anyNA(data$InfantAgeFourGroupsOrdered),
  !anyNA(data$StandardisedUreatimes1000_ugpermg),
  all(data$StandardisedUreatimes1000_ugpermg > 0),
  all(table(data$InfantAgeFourGroupsOrdered) == c(9, 15, 5, 9))
)

# Visualise
ggplot(
  data,
  aes(
    x = InfantAgeFourGroupsOrdered,
    y = StandardisedUreatimes1000_ugpermg,
    color = InfantAgeFourGroupsOrdered
  )
) +
  geom_boxplot(lwd = 1, outlier.shape = NA) +
  geom_beeswarm(size = 2.5, alpha = 0.5) +
  scale_x_discrete(labels = c(
    "1First"  = "1 w\n(n = 9)",
    "2Second" = "1–4 m\n(n = 15)",
    "3Third"  = "5–7 m\n(n = 5)",
    "4Fourth" = "8–12 m\n(n = 9)"
  )) +
  scale_color_manual(values = age_colours) +
  labs(
    x = "Infant age group",
    y = "Milk urea (µg/mg protein)"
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

# Statistical analysis
# Check normality within each infant age group
data %>%
  group_by(InfantAgeFourGroupsOrdered) %>%
  summarise(
    n = n(),
    W = shapiro.test(StandardisedUreatimes1000_ugpermg)$statistic,
    P = shapiro.test(StandardisedUreatimes1000_ugpermg)$p.value
  )

# Test homogeneity of variances
car::leveneTest(
  StandardisedUreatimes1000_ugpermg ~ InfantAgeFourGroupsOrdered,
  data = data
)

# One-way ANOVA
anova_model <- aov(
  StandardisedUreatimes1000_ugpermg ~ InfantAgeFourGroupsOrdered,
  data = data
)

summary(anova_model)

# Tukey's HSD multiple-comparison test
TukeyHSD(anova_model, conf.level = 0.95)

# Figure annotations based on Tukey-adjusted P-values:
# 1 week      = a
# 1–4 months  = b
# 5–7 months  = c
# 8–12 months = c



#### Extended Data Fig. 1B: USA-1 infant age (continuous) effect on protein-standardised milk urea levels ####
#Prepare the environment
set.seed(1234)

# Load data (identical to Extended Data Fig. 1A Source Data)
data <- read.csv("SOURCE DATA.csv")
data$InfantAgeinWeeks <- as.numeric(data$InfantAgeinWeeks)

# Fit segmented regression
lm_full <- lm(
  StandardisedUreatimes1000_ugpermg ~ InfantAgeinWeeks,
  data = data
)

seg_model <- segmented(
  lm_full,
  seg.Z = ~ InfantAgeinWeeks,
  control = seg.control(K = 1, quant = TRUE)
)

# Extract estimated breakpoint
breakpoint <- as.numeric(seg_model$psi[1, 2])
breakpoint

# Generate predictions
newdata <- data.frame(
  InfantAgeinWeeks = seq(
    min(data$InfantAgeinWeeks),
    max(data$InfantAgeinWeeks),
    length.out = 100
  )
)

pred <- predict(
  seg_model,
  newdata = newdata,
  se.fit = TRUE
)

# Calculate pointwise 95% confidence intervals
newdata <- newdata %>%
  mutate(
    fitted = as.numeric(pred$fit),
    ymin = fitted - 1.96 * as.numeric(pred$se.fit),
    ymax = fitted + 1.96 * as.numeric(pred$se.fit)
  )

# Visualise
ggplot() +
  geom_ribbon(
    data = newdata,
    aes(
      x = InfantAgeinWeeks,
      ymin = ymin,
      ymax = ymax
    ),
    fill = "black",
    alpha = 0.2
  ) +
  geom_point(
    data = data,
    aes(
      x = InfantAgeinWeeks,
      y = StandardisedUreatimes1000_ugpermg,
      color = InfantAgeFourGroupsOrdered
    ),
    size = 2.5,
    alpha = 0.5
  ) +
  geom_line(
    data = newdata,
    aes(
      x = InfantAgeinWeeks,
      y = fitted
    ),
    linewidth = 1.2
  ) +
  geom_vline(
    xintercept = breakpoint,
    linetype = "dotted",
    linewidth = 1
  ) +
  scale_color_manual(values = age_colours) +
  labs(
    x = "Infant age (weeks)",
    y = "Milk urea (µg/mg protein)"
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "none",
    text = element_text(family = "Arial", size = 20)
  )

# Statistical analysis
# Segmented-model results
summary(seg_model)
confint(seg_model)

# Extract fitted values and 95% confidence intervals
edfig1b_predictions <- newdata %>%
  dplyr::select(
    InfantAgeinWeeks,
    fitted,
    ymin,
    ymax
  ) %>%
  dplyr::rename(
    Predicted_StandardisedUrea_ugpermg = fitted,
    CI95_Lower = ymin,
    CI95_Upper = ymax
  )

# View predictions
edfig1b_predictions

# Extract slope estimates and statistical results
slope.results <- as.data.frame(
  segmented::slope(seg_model)$InfantAgeinWeeks
)

slope.results$df <- df.residual(seg_model)

# Calculate two-sided P-values for the segment-specific slopes
slope.results$P <- 2 * pt(
  -abs(slope.results[[1]] / slope.results[[2]]),
  df = slope.results$df
)

print(slope.results, digits = 10)



#### Extended Data Fig. 1C: USA-1 sequential month protein-standardised milk urea levels ####

# Load data
data <- read.csv("SOURCE DATA.csv")

# Order infant age groups
data$InfantAgeThreeGroupsOrdered_atSecondCollection <- factor(
  data$InfantAgeThreeGroupsOrdered_atSecondCollection,
  levels = c("2Second", "3Third")
)

# Check sample sizes
stopifnot(
  nrow(data) == 22,
  n_distinct(data$MotherID) == 22,
  !anyNA(data$InfantAgeThreeGroupsOrdered_atSecondCollection),
  all(is.finite(data$SequentialMonth_log2FoldChange)),
  all(
    table(data$InfantAgeThreeGroupsOrdered_atSecondCollection) ==
      c(10, 12)
  )
)

table(data$InfantAgeThreeGroupsOrdered_atSecondCollection)
# 1–4 months: N = 10
# 5–12 months: N = 12

# Visualise
ggplot(
  data,
  aes(
    x = InfantAgeThreeGroupsOrdered_atSecondCollection,
    y = SequentialMonth_log2FoldChange,
    color = InfantAgeThreeGroupsOrdered_atSecondCollection
  )
) +
  geom_boxplot(lwd = 1, outlier.shape = NA) +
  geom_beeswarm(size = 2.5, alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_x_discrete(labels = c(
    "2Second" = "1–4 m\n(n = 10)",
    "3Third"  = "5–12 m\n(n = 12)"
  )) +
  scale_color_manual(values = c(
    "2Second" = "#dc0000",
    "3Third"  = "#3C5488"
  )) +
  labs(
    x = "Infant age at second collection",
    y = expression(log[2]~"fold change in milk urea")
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

# Statistical analysis

# Test within each infant age group against no change
# Two-sided one-sample t-tests
data %>%
  group_by(InfantAgeThreeGroupsOrdered_atSecondCollection) %>%
  group_modify(~{
    x <- .x$SequentialMonth_log2FoldChange
    
    test <- t.test(
      x,
      mu = 0,
      alternative = "two.sided",
      conf.level = 0.95
    )
    
    tibble(
      N = length(x),
      Mean_log2FC = unname(test$estimate),
      CI95_Lower = test$conf.int[1],
      CI95_Upper = test$conf.int[2],
      t = unname(test$statistic),
      df = unname(test$parameter),
      P = test$p.value
    )
  }) %>%
  as.data.frame() %>%
  print(digits = 10)

# Test for differences between infant age groups
# Check normality within each group
data %>%
  group_by(InfantAgeThreeGroupsOrdered_atSecondCollection) %>%
  summarise(
    n = n(),
    W = shapiro.test(SequentialMonth_log2FoldChange)$statistic,
    P = shapiro.test(SequentialMonth_log2FoldChange)$p.value
  )

# Test homogeneity of variances
car::leveneTest(
  SequentialMonth_log2FoldChange ~
    InfantAgeThreeGroupsOrdered_atSecondCollection,
  data = data
)

# Two-sided two-sample Student's t-test
t.test(
  SequentialMonth_log2FoldChange ~
    InfantAgeThreeGroupsOrdered_atSecondCollection,
  data = data,
  var.equal = TRUE,
  alternative = "two.sided",
  conf.level = 0.95
)

# Figure annotations based on the between-group comparison:
# 1–4 months  = a
# 5–12 months = b



#### Extended Data Fig. 1D: USA-1 diurnal variation in protein-standardised milk urea levels ####

# Load data
data <- read.csv("SOURCE DATA.csv") %>%
  arrange(MotherID, TimeofDayOrdered)

# N = 152 milk samples from 38 mothers
# Four samples per mother: 06:00, 12:00, 18:00 and 24:00
stopifnot(
  nrow(data) == 152,
  n_distinct(data$MotherID) == 38,
  all(is.finite(data$StandardisedUreatimes1000_ugpermg)),
  all(data$StandardisedUreatimes1000_ugpermg > 0)
)

# Order infant age groups
data$InfantAgeThreeGroupsOrdered <- factor(
  data$InfantAgeThreeGroupsOrdered,
  levels = c("1First", "2Second", "3Third")
)

# Check sampling design
sample_check <- data %>%
  group_by(MotherID) %>%
  summarise(
    N = n(),
    Timepoints = n_distinct(TimeofDayOrdered),
    AgeGroups = n_distinct(InfantAgeThreeGroupsOrdered),
    .groups = "drop"
  )

stopifnot(
  all(sample_check$N == 4),
  all(sample_check$Timepoints == 4),
  all(sample_check$AgeGroups == 1),
  !anyNA(data$InfantAgeThreeGroupsOrdered)
)

# Calculate within-mother log2 fold change relative to 06:00
data <- data %>%
  group_by(MotherID) %>%
  mutate(
    Baselineat600 = StandardisedUreatimes1000_ugpermg[
      TimeofDayOrdered == "1First"
    ],
    Diurnal_log2FoldChange = log2(
      StandardisedUreatimes1000_ugpermg / Baselineat600
    )
  ) %>%
  ungroup()

# Define sampling timepoints
time_labels <- c(
  "1First"  = "06:00",
  "2Second" = "12:00",
  "3Third"  = "18:00",
  "4Fourth" = "24:00"
)

diurnal_colours <- c(
  "1First"  = "#4dbbd5",
  "2Second" = "#dc0000",
  "3Third"  = "#3C5488"
)

# Calculate group means and 95% confidence intervals
data <- data %>%
  mutate(
    TimeIndex = match(TimeofDayOrdered, names(time_labels))
  )

stopifnot(!anyNA(data$TimeIndex))

diurnal_summary <- data %>%
  group_by(
    InfantAgeThreeGroupsOrdered,
    TimeIndex
  ) %>%
  summarise(
    N = n_distinct(MotherID),
    Mean_log2fold = mean(Diurnal_log2FoldChange),
    SD = sd(Diurnal_log2FoldChange),
    .groups = "drop"
  ) %>%
  mutate(
    SE = SD / sqrt(N),
    CI95_Lower = Mean_log2fold - qt(0.975, N - 1) * SE,
    CI95_Upper = Mean_log2fold + qt(0.975, N - 1) * SE
  )

print(as.data.frame(diurnal_summary), digits = 10)

# Visualise
ggplot() +
  geom_ribbon(
    data = diurnal_summary,
    aes(
      x = TimeIndex,
      ymin = CI95_Lower,
      ymax = CI95_Upper,
      fill = InfantAgeThreeGroupsOrdered,
      group = InfantAgeThreeGroupsOrdered
    ),
    alpha = 0.2
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  geom_jitter(
    data = data,
    aes(
      x = TimeIndex,
      y = Diurnal_log2FoldChange,
      color = InfantAgeThreeGroupsOrdered
    ),
    size = 2.5,
    alpha = 0.5,
    width = 0.2,
    height = 0
  ) +
  geom_line(
    data = diurnal_summary,
    aes(
      x = TimeIndex,
      y = Mean_log2fold,
      color = InfantAgeThreeGroupsOrdered,
      group = InfantAgeThreeGroupsOrdered
    ),
    linewidth = 1
  ) +
  scale_color_manual(values = diurnal_colours) +
  scale_fill_manual(values = diurnal_colours) +
  scale_x_continuous(
    breaks = 1:4,
    labels = unname(time_labels)
  ) +
  labs(
    x = "Time of day",
    y = expression(log[2]~"fold change in milk urea")
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "none",
    text = element_text(family = "Arial", size = 20)
  )

# Statistical analysis

# Calculate mean later-timepoint change per mother
# Average the 12:00, 18:00 and 24:00 log2 fold changes
# Exclude the 06:00 reference timepoint
later <- data %>%
  filter(TimeofDayOrdered != "1First") %>%
  group_by(
    MotherID,
    InfantAgeThreeGroupsOrdered
  ) %>%
  summarise(
    Baselineat600 = first(Baselineat600),
    MeanDiurnal_log2FoldChange = mean(Diurnal_log2FoldChange),
    .groups = "drop"
  ) %>%
  arrange(InfantAgeThreeGroupsOrdered, MotherID)

# Check sample sizes
stopifnot(
  nrow(later) == 38,
  n_distinct(later$MotherID) == 38,
  all(
    table(later$InfantAgeThreeGroupsOrdered) == c(9, 15, 14)
  )
)

table(later$InfantAgeThreeGroupsOrdered)
# 1 week: N = 9
# 1–4 months: N = 15
# 5–12 months: N = 14

# Display individual mother-level measurements
print(as.data.frame(later), digits = 10)

# Check normality within each infant age group
later %>%
  group_by(InfantAgeThreeGroupsOrdered) %>%
  summarise(
    N = n(),
    W = unname(shapiro.test(MeanDiurnal_log2FoldChange)$statistic),
    P = shapiro.test(MeanDiurnal_log2FoldChange)$p.value,
    .groups = "drop"
  )

# Test each infant age group against no change
# Two-sided one-sample t-tests
later %>%
  group_by(InfantAgeThreeGroupsOrdered) %>%
  group_modify(~{
    x <- .x$MeanDiurnal_log2FoldChange
    
    test <- t.test(
      x,
      mu = 0,
      alternative = "two.sided",
      conf.level = 0.95
    )
    
    tibble(
      N = length(x),
      Mean_log2FC = unname(test$estimate),
      CI95_Lower = test$conf.int[1],
      CI95_Upper = test$conf.int[2],
      t = unname(test$statistic),
      df = unname(test$parameter),
      P = test$p.value
    )
  }) %>%
  as.data.frame() %>%
  print(digits = 10)



#### Extended Data Fig. 1E: NJKS infant age effect on protein-standardised milk urea levels ####

# Load data
data <- read.csv("SOURCE DATA.csv")

# Restrict to 4–20 weeks of life
data <- data %>%
  filter(
    InfantAgeinWeeks >= 4,
    InfantAgeinWeeks <= 20,
    !is.na(Milk_StandardisedUreatimes1000_ugpermg)
  )

# Check sample size
# N = 63 milk samples from 63 mothers
stopifnot(
  nrow(data) == 63,
  n_distinct(data$MotherID) == 63,
  all(is.finite(data$Milk_StandardisedUreatimes1000_ugpermg)),
  all(data$Milk_StandardisedUreatimes1000_ugpermg > 0)
)

# Visualise
ggplot(
  data,
  aes(
    x = InfantAgeinWeeks,
    y = Milk_StandardisedUreatimes1000_ugpermg
  )
) +
  geom_point(
    shape = 15,
    color = "#dc0000",
    size = 2.5,
    alpha = 0.5
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    color = "black",
    fill = "black",
    alpha = 0.2,
    linewidth = 1.2
  ) +
  scale_x_continuous(
    breaks = seq(4, 20, 4),
    limits = c(4, 20)
  ) +
  labs(
    x = "Infant age (weeks)",
    y = "Milk urea (µg/mg protein)"
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black"),
    axis.text.x = element_text(size = 20, margin = margin(t = 1)),
    axis.title.x = element_text(margin = margin(t = 1)),
    text = element_text(family = "Arial", size = 20)
  )

# Statistical analysis

# Fit linear regression
model <- lm(
  Milk_StandardisedUreatimes1000_ugpermg ~ InfantAgeinWeeks,
  data = data
)

summary(model)

# Check normality of model residuals
shapiro.test(residuals(model))

# Visual inspection of residual normality
qqnorm(residuals(model))
qqline(residuals(model))

# Check residuals versus fitted values
plot(
  fitted(model),
  residuals(model),
  xlab = "Fitted values",
  ylab = "Residuals"
)
abline(h = 0, lty = 2)

# No observations are excluded based on these diagnostic plots.

# Ordinary least-squares regression results
ols.results <- data.frame(
  Parameter = names(coef(model)),
  Estimate = coef(model),
  SE = coef(summary(model))[, 2],
  CI95_Lower = confint(model)[, 1],
  CI95_Upper = confint(model)[, 2],
  t = coef(summary(model))[, 3],
  df = df.residual(model),
  P = coef(summary(model))[, 4],
  row.names = NULL
)

print(ols.results, digits = 10)

# Sensitivity analysis using HC3 heteroskedasticity-robust
# standard errors
library(sandwich)
library(lmtest)

robust.vcov <- sandwich::vcovHC(
  model,
  type = "HC3"
)

robust.test <- lmtest::coeftest(
  model,
  vcov. = robust.vcov
)

robust.ci <- lmtest::coefci(
  model,
  vcov. = robust.vcov,
  level = 0.95
)

# Full HC3 sensitivity analysis results
robust.results <- data.frame(
  Parameter = rownames(robust.test),
  Estimate = robust.test[, 1],
  Robust_SE = robust.test[, 2],
  CI95_Lower = robust.ci[, 1],
  CI95_Upper = robust.ci[, 2],
  t = robust.test[, 3],
  df = df.residual(model),
  P = robust.test[, 4],
  row.names = NULL
)

print(robust.results, digits = 10)



#### Extended Data Fig. 1F: NJKS sequential timepoint protein-standardised milk urea levels ####

# Load data
paired <- read.csv("SOURCE DATA.csv")

# Check paired sample size and age group
stopifnot(
  nrow(paired) == 11,
  dplyr::n_distinct(paired$MotherID) == 11,
  all(paired$InfantAge_atSecondCollection == "9to12months"),
  all(is.finite(paired$FirstCollection_StandardizedUrea)),
  all(is.finite(paired$SecondCollection_StandardizedUrea)),
  all(paired$FirstCollection_StandardizedUrea > 0),
  all(paired$SecondCollection_StandardizedUrea > 0)
)

# Calculate within-mother log2 fold change
paired <- paired %>%
  mutate(
    SequentialTimepoint_log2FoldChange = log2(
      SecondCollection_StandardizedUrea /
        FirstCollection_StandardizedUrea
    )
  )

# Summary statistics
paired %>%
  dplyr::summarise(
    N = dplyr::n(),
    Mean = mean(SequentialTimepoint_log2FoldChange),
    Median = median(SequentialTimepoint_log2FoldChange),
    SD = sd(SequentialTimepoint_log2FoldChange)
  )

# Check normality
shapiro.test(paired$SequentialTimepoint_log2FoldChange)

# Statistical analysis
# Test whether within-mother change differs from zero
t.test(
  paired$SequentialTimepoint_log2FoldChange,
  mu = 0,
  alternative = "two.sided",
  conf.level = 0.95
)

# Visualise
ggplot(
  paired,
  aes(
    x = InfantAge_atSecondCollection,
    y = SequentialTimepoint_log2FoldChange,
    color = InfantAge_atSecondCollection
  )
) +
  geom_boxplot(lwd = 1, outlier.shape = NA) +
  geom_beeswarm(
    shape = 15,
    size = 2.5,
    dodge.width = 1,
    alpha = 0.5
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  scale_x_discrete(
    labels = c(
      "9to12months" = "9–12 m\n(n = 11)"
    )
  ) +
  scale_color_manual(
    values = c(
      "9to12months" = "#3C5488"
    )
  ) +
  labs(
    x = "Infant age at second collection",
    y = expression(log[2]~"fold change in milk urea")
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

# Proportion of mothers with decreased versus increased urea
paired %>%
  dplyr::summarise(
    N = dplyr::n(),
    Decreased = sum(SequentialTimepoint_log2FoldChange < 0),
    Increased = sum(SequentialTimepoint_log2FoldChange > 0),
    Percent_Decreased = 100 * Decreased / N
  )

# Display individual mother-level measurements
paired %>%
  dplyr::select(
    MotherID,
    InfantAge_atSecondCollection,
    FirstCollection_StandardizedUrea,
    SecondCollection_StandardizedUrea,
    SequentialTimepoint_log2FoldChange
  )



#### Extended Data Fig. 1G: South Africa protein-standardised milk urea levels and HIV status ####

# Load data
data <- read.csv("SOURCE DATA.csv")

# Order HIV groups
data$MaternalHIVStatus <- factor(
  data$MaternalHIVStatus,
  levels = c("LivingWithout", "LivingWith")
)

# Check sample sizes
stopifnot(
  nrow(data) == 22,
  n_distinct(data$MotherID) == 22,
  !anyNA(data$MaternalHIVStatus),
  all(is.finite(data$StandardisedUreatimes1000_ugpermg)),
  all(data$StandardisedUreatimes1000_ugpermg > 0),
  all(table(data$MaternalHIVStatus) == c(10, 12))
)

table(data$MaternalHIVStatus)
# Living without HIV: N = 10
# Living with HIV: N = 12

# Visualise
ggplot(
  data,
  aes(
    x = MaternalHIVStatus,
    y = StandardisedUreatimes1000_ugpermg
  )
) +
  geom_boxplot(
    color = "#dc0000",
    lwd = 1,
    outlier.shape = NA
  ) +
  geom_beeswarm(
    aes(fill = MaternalHIVStatus),
    shape = 23,
    color = "#dc0000",
    size = 2.5,
    stroke = 1,
    alpha = 0.5
  ) +
  scale_x_discrete(labels = c(
    "LivingWithout" = "Living without HIV\n(n = 10)",
    "LivingWith" = "Living with HIV\n(n = 12)"
  )) +
  scale_fill_manual(values = c(
    "LivingWithout" = "#dc0000",
    "LivingWith" = "white"
  )) +
  labs(
    x = "Maternal HIV status",
    y = "Milk urea (µg/mg protein)"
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

# Summary statistics
data %>%
  group_by(MaternalHIVStatus) %>%
  summarise(
    N = n(),
    Median = median(StandardisedUreatimes1000_ugpermg),
    Q1 = quantile(StandardisedUreatimes1000_ugpermg, 0.25),
    Q3 = quantile(StandardisedUreatimes1000_ugpermg, 0.75),
    Min = min(StandardisedUreatimes1000_ugpermg),
    Max = max(StandardisedUreatimes1000_ugpermg),
    .groups = "drop"
  )

# Statistical analysis

# Check normality within each HIV group
by(
  data$StandardisedUreatimes1000_ugpermg,
  data$MaternalHIVStatus,
  shapiro.test
)

# Check for tied values
# Use exact inference when no tied values are present
exact_test <- !anyDuplicated(
  data$StandardisedUreatimes1000_ugpermg
)

# Two-sided Wilcoxon rank-sum test
hiv.test <- wilcox.test(
  StandardisedUreatimes1000_ugpermg ~ MaternalHIVStatus,
  data = data,
  alternative = "two.sided",
  exact = exact_test,
  conf.int = TRUE,
  conf.level = 0.95
)

print(hiv.test)

# Full statistical results
hiv.results <- data.frame(
  Group1 = levels(data$MaternalHIVStatus)[1],
  Group2 = levels(data$MaternalHIVStatus)[2],
  N_Group1 = sum(
    data$MaternalHIVStatus == levels(data$MaternalHIVStatus)[1]
  ),
  N_Group2 = sum(
    data$MaternalHIVStatus == levels(data$MaternalHIVStatus)[2]
  ),
  Exact = exact_test,
  Estimate = unname(hiv.test$estimate),
  CI95_Lower = hiv.test$conf.int[1],
  CI95_Upper = hiv.test$conf.int[2],
  W = unname(hiv.test$statistic),
  P = hiv.test$p.value
)

print(hiv.results, digits = 10)

# Figure annotations:
# Living without HIV = a
# Living with HIV    = a



#### Extended Data Fig. 1H: Cross-cohort comparison of protein-standardised milk urea levels ####

# Load data
data <- read.csv("SOURCE DATA.csv")

# Order cohorts
data$DatasetID <- factor(
  data$DatasetID,
  levels = c("USA-1", "NJKS", "SA")
)

# Check sample sizes
stopifnot(
  nrow(data) == 100,
  !anyDuplicated(data[c("DatasetID", "MotherID")]),
  !anyNA(data$DatasetID),
  all(is.finite(data$StandardisedUreatimes1000_ugpermg)),
  all(data$StandardisedUreatimes1000_ugpermg > 0),
  all(table(data$DatasetID) == c(15, 63, 22))
)

table(data$DatasetID)
# USA-1: N = 15
# NJKS:  N = 63
# SA:    N = 22

# Visualise
ggplot(
  data,
  aes(
    x = DatasetID,
    y = StandardisedUreatimes1000_ugpermg,
    shape = DatasetID
  )
) +
  geom_boxplot(
    color = "#dc0000",
    lwd = 1,
    outlier.shape = NA
  ) +
  geom_beeswarm(
    color = "#dc0000",
    fill = "#dc0000",
    size = 2.5,
    stroke = 1,
    alpha = 0.5
  ) +
  scale_shape_manual(values = c(
    "USA-1" = 21,
    "NJKS" = 22,
    "SA" = 23
  )) +
  scale_x_discrete(labels = c(
    "USA-1" = "USA-1\n(n = 15)",
    "NJKS" = "NJKS\n(n = 63)",
    "SA" = "SA\n(n = 22)"
  )) +
  labs(
    x = "Cohort",
    y = "Milk urea (µg/mg protein)"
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

# Summary statistics
data %>%
  group_by(DatasetID) %>%
  summarise(
    N = n(),
    Mean = mean(StandardisedUreatimes1000_ugpermg),
    SD = sd(StandardisedUreatimes1000_ugpermg),
    Median = median(StandardisedUreatimes1000_ugpermg),
    Q1 = quantile(StandardisedUreatimes1000_ugpermg, 0.25),
    Q3 = quantile(StandardisedUreatimes1000_ugpermg, 0.75),
    Min = min(StandardisedUreatimes1000_ugpermg),
    Max = max(StandardisedUreatimes1000_ugpermg),
    .groups = "drop"
  )

# Statistical analysis

# Kruskal-Wallis rank-sum test
kw.test <- kruskal.test(
  StandardisedUreatimes1000_ugpermg ~ DatasetID,
  data = data
)

print(kw.test)

# Full Kruskal-Wallis test results
kw.results <- data.frame(
  N_USA1 = sum(data$DatasetID == "USA-1"),
  N_NJKS = sum(data$DatasetID == "NJKS"),
  N_SA = sum(data$DatasetID == "SA"),
  Chi_squared = unname(kw.test$statistic),
  df = unname(kw.test$parameter),
  P = kw.test$p.value
)

print(kw.results, digits = 10)

# Two-sided pairwise Wilcoxon rank-sum tests
# Use asymptotic inference with continuity correction
# Adjust P-values across all three comparisons using BH correction

cohort.pairs <- combn(
  levels(data$DatasetID),
  2,
  simplify = FALSE
)

pairwise.results <- bind_rows(
  lapply(cohort.pairs, function(groups) {
    
    x <- data$StandardisedUreatimes1000_ugpermg[
      data$DatasetID == groups[1]
    ]
    
    y <- data$StandardisedUreatimes1000_ugpermg[
      data$DatasetID == groups[2]
    ]
    
    test <- wilcox.test(
      x,
      y,
      alternative = "two.sided",
      exact = FALSE,
      correct = TRUE,
      conf.int = TRUE,
      conf.level = 0.95
    )
    
    data.frame(
      Group1 = groups[1],
      Group2 = groups[2],
      N_Group1 = length(x),
      N_Group2 = length(y),
      Estimate = unname(test$estimate),
      CI95_Lower = test$conf.int[1],
      CI95_Upper = test$conf.int[2],
      W = unname(test$statistic),
      P_raw = test$p.value
    )
  })
) %>%
  mutate(
    P_BH = p.adjust(P_raw, method = "BH")
  )

# Report all pairwise comparisons
# Confidence intervals are nominal, unadjusted 95% intervals
print(as.data.frame(pairwise.results), digits = 10)

# Figure annotations:
# USA-1 = a
# NJKS  = b
# SA    = a



#### Extended Data Fig. 1I: Protein-standardised urea in human milk and infant formula ####

# Load data
data <- read.csv("SOURCE DATA.csv")

# Load additional library
library(multcompView)

# Check sample sizes and data completeness
stopifnot(
  nrow(data) == 110,
  n_distinct(data$TubeID) == 110,
  !anyNA(data$Matrix),
  all(is.finite(data$StandardisedUreatimes1000_ugpermg)),
  all(data$StandardisedUreatimes1000_ugpermg > 0),
  sum(data$Source == "Human milk") == 38,
  sum(data$Source == "Infant formula") == 72,
  n_distinct(data$MotherID[data$Source == "Human milk"]) == 38
)

# Order infant formulas by median protein-standardised urea
formula_medians <- data %>%
  filter(Source == "Infant formula") %>%
  group_by(Matrix) %>%
  summarise(
    Median_Urea = median(StandardisedUreatimes1000_ugpermg),
    .groups = "drop"
  ) %>%
  arrange(Median_Urea)

# Set x-axis order
group_order <- c(
  "1 week",
  "1–4 months",
  "5–12 months",
  formula_medians$Matrix
)

data$Matrix <- factor(
  data$Matrix,
  levels = group_order
)

# Verify group sizes
stopifnot(
  nlevels(data$Matrix) == 11,
  !anyNA(data$Matrix),
  all(
    as.integer(table(data$Matrix)) ==
      c(9, 15, 14, rep(9, 8))
  )
)

table(data$Matrix)

# Define plotting colours
data <- data %>%
  mutate(
    ColorGroup = if_else(
      Source == "Infant formula",
      "Formula",
      as.character(Matrix)
    )
  )

color_palette <- c(
  "1 week"      = "#4dbbd5",
  "1–4 months"  = "#dc0000",
  "5–12 months" = "#3C5488",
  "Formula"     = "#00a087"
)

# Define x-axis labels
group_labels <- c(
  "1 week"                        = "1 w (n = 9)",
  "1–4 months"                    = "1–4 m (n = 15)",
  "5–12 months"                   = "5–12 m (n = 14)",
  "EnfamilInfantLiquid"           = "Enfamil Infant Liquid",
  "SimilacProTotal"               = "* Similac Pro-Total",
  "SimilacAlimentumHypoallergenic" = "* Similac Alimentum Hypoallergenic",
  "EnfamilNeuroProEnfaCare"       = "~ Enfamil NeuroPro EnfaCare",
  "AptamilPrematil"               = "~ Aptamil Prematil",
  "AptamilInfantFormula"          = "Aptamil Infant Formula",
  "EnfamilNeuroProInfant"         = "Enfamil NeuroPro Infant",
  "SimilacTotalComfort"           = "Similac Total Comfort"
)


# Statistical analysis

# Descriptive statistics and boxplot parameters
descriptive_stats <- data %>%
  group_by(Matrix) %>%
  summarise(
    N = n(),
    Mean = mean(StandardisedUreatimes1000_ugpermg),
    SD = sd(StandardisedUreatimes1000_ugpermg),
    SEM = SD / sqrt(N),
    Minimum = min(StandardisedUreatimes1000_ugpermg),
    Q1 = quantile(
      StandardisedUreatimes1000_ugpermg,
      0.25,
      type = 7
    ),
    Median = median(StandardisedUreatimes1000_ugpermg),
    Q3 = quantile(
      StandardisedUreatimes1000_ugpermg,
      0.75,
      type = 7
    ),
    Maximum = max(StandardisedUreatimes1000_ugpermg),
    IQR = Q3 - Q1,
    LowerWhisker = min(
      StandardisedUreatimes1000_ugpermg[
        StandardisedUreatimes1000_ugpermg >= Q1 - 1.5 * IQR
      ]
    ),
    UpperWhisker = max(
      StandardisedUreatimes1000_ugpermg[
        StandardisedUreatimes1000_ugpermg <= Q3 + 1.5 * IQR
      ]
    ),
    .groups = "drop"
  )

print(as.data.frame(descriptive_stats), digits = 16)

# Overall Kruskal-Wallis rank-sum test
kruskal_results <- kruskal.test(
  StandardisedUreatimes1000_ugpermg ~ Matrix,
  data = data
)

print(kruskal_results)

# Full Kruskal-Wallis test results
# Calculate rank-based eta-squared using the H statistic
N_total <- nrow(data)
K_groups <- nlevels(data$Matrix)
H <- as.numeric(kruskal_results$statistic)

kruskal_summary <- data.frame(
  Test = "Kruskal-Wallis",
  N = N_total,
  Groups = K_groups,
  H = H,
  DF = as.numeric(kruskal_results$parameter),
  P = kruskal_results$p.value,
  EtaSquared_H = max(
    0,
    (H - K_groups + 1) / (N_total - K_groups)
  )
)

print(kruskal_summary, digits = 16)

# Two-sided pairwise Wilcoxon rank-sum tests
# Use asymptotic inference with continuity correction
group_pairs <- combn(
  group_order,
  2,
  simplify = FALSE
)

pairwise_stats <- bind_rows(
  lapply(group_pairs, function(pair) {
    
    x <- data$StandardisedUreatimes1000_ugpermg[
      data$Matrix == pair[1]
    ]
    
    y <- data$StandardisedUreatimes1000_ugpermg[
      data$Matrix == pair[2]
    ]
    
    test <- wilcox.test(
      x,
      y,
      alternative = "two.sided",
      paired = FALSE,
      exact = FALSE,
      correct = TRUE,
      conf.int = TRUE,
      conf.level = 0.95
    )
    
    W <- as.numeric(test$statistic)
    
    data.frame(
      Matrix1 = pair[1],
      Matrix2 = pair[2],
      N1 = length(x),
      N2 = length(y),
      Median1 = median(x),
      Median2 = median(y),
      MedianDifference = median(x) - median(y),
      W = W,
      RankBiserialCorrelation =
        2 * W / (length(x) * length(y)) - 1,
      HodgesLehmannEstimate = as.numeric(test$estimate),
      CI95_Lower = as.numeric(test$conf.int[1]),
      CI95_Upper = as.numeric(test$conf.int[2]),
      P_raw = test$p.value
    )
  })
)

# Benjamini-Hochberg correction across all 55 comparisons
pairwise_stats$P_BH <- p.adjust(
  pairwise_stats$P_raw,
  method = "BH"
)

pairwise_stats$Significant <- ifelse(
  pairwise_stats$P_BH < 0.05,
  "Yes",
  "No"
)

# Verify completeness of statistical results
stopifnot(
  nrow(pairwise_stats) == 55,
  all(is.finite(pairwise_stats$P_raw)),
  all(is.finite(pairwise_stats$P_BH))
)

# Display all pairwise comparisons
# Effect estimates are expressed as Matrix1 minus Matrix2.
# Confidence intervals are nominal, unadjusted 95% intervals.
print(
  as.data.frame(pairwise_stats),
  digits = 16,
  row.names = FALSE
)

# Number of significant and non-significant comparisons
table(pairwise_stats$Significant)

# Generate compact letter display
# Construct symmetric matrix of BH-adjusted P-values
p_matrix <- matrix(
  1,
  nrow = length(group_order),
  ncol = length(group_order),
  dimnames = list(group_order, group_order)
)

for (i in seq_len(nrow(pairwise_stats))) {
  
  group_1 <- pairwise_stats$Matrix1[i]
  group_2 <- pairwise_stats$Matrix2[i]
  p <- pairwise_stats$P_BH[i]
  
  p_matrix[group_1, group_2] <- p
  p_matrix[group_2, group_1] <- p
}

# Generate significance letters
group_letters <- multcompView::multcompLetters(
  p_matrix,
  threshold = 0.05
)$Letters

significance_summary <- data.frame(
  Matrix = group_order,
  Letter = unname(group_letters[group_order])
)

print(significance_summary, row.names = FALSE)

# Define positions of significance annotations
annotation_data <- data %>%
  group_by(Matrix) %>%
  summarise(
    Y = max(StandardisedUreatimes1000_ugpermg) + 1.5,
    .groups = "drop"
  ) %>%
  left_join(significance_summary, by = "Matrix")

annotation_data$Matrix <- factor(
  annotation_data$Matrix,
  levels = group_order
)

# Visualise
ggplot(
  data,
  aes(
    x = Matrix,
    y = StandardisedUreatimes1000_ugpermg
  )
) +
  geom_boxplot(
    aes(color = ColorGroup),
    fill = "white",
    lwd = 1.2,
    outlier.shape = NA
  ) +
  geom_beeswarm(
    aes(color = ColorGroup),
    shape = 16,
    size = 3,
    alpha = 0.7,
    dodge.width = 0,
    priority = "density"
  ) +
  geom_vline(
    xintercept = 3.5,
    linetype = "dashed",
    color = "black"
  ) +
  geom_text(
    data = annotation_data,
    aes(
      x = Matrix,
      y = Y,
      label = Letter
    ),
    inherit.aes = FALSE,
    family = "Arial",
    color = "black",
    size = 5
  ) +
  scale_color_manual(
    values = color_palette,
    na.translate = FALSE
  ) +
  scale_x_discrete(
    labels = group_labels
  ) +
  scale_y_continuous(
    breaks = seq(0, 40, 10),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "Matrix",
    y = "Urea (µg/mg protein)"
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "none",
    axis.text.x = element_text(
      size = 20,
      angle = 45,
      hjust = 1
    ),
    text = element_text(family = "Arial", size = 20)
  )