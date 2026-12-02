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



#### Fig. 1A: USA-1 infant age (categorical) effect on milk urea levels ####
# Load and subset data
data <- read.csv("SOURCE DATA.csv")
# N = 38 samples from 38 mothers

# Visualise
ggplot(
  data,
  aes(
    x = InfantAgeFourGroupsOrdered,
    y = Urea_mgperdL,
    color = InfantAgeFourGroupsOrdered
  )
) +
  geom_boxplot(lwd = 1) +
  geom_beeswarm(size = 2.5, alpha = 0.5) +
  scale_x_discrete(labels = c(
    "1First"  = "1 w\nN=9",
    "2Second" = "1–4 m\nN=15",
    "3Third"  = "5–7 m\nN=5",
    "4Fourth" = "8–12 m\nN=9"
  )) +
  scale_color_manual(values = age_colours) +
  labs(
    x = "Infant age group",
    y = "Breast milk urea (mg/dL)"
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
data %>%
  group_by(InfantAgeFourGroupsOrdered) %>%
  summarise(
    n = n(),
    W = shapiro.test(Urea_mgperdL)$statistic,
    P = shapiro.test(Urea_mgperdL)$p.value
  )

car::leveneTest(
  Urea_mgperdL ~ InfantAgeFourGroupsOrdered,
  data = data
)

anova_model <- aov(
  Urea_mgperdL ~ InfantAgeFourGroupsOrdered,
  data = data
)

summary(anova_model)
TukeyHSD(anova_model)



#### Fig. 1B: USA-1 infant age (continuous) effect on milk urea levels ####

# Load data (identical to Fig. 1A Source Data)
data <- read.csv("SOURCE DATA.csv")
data$InfantAgeinWeeks <- as.numeric(data$InfantAgeinWeeks)

# Fit segmented regression
lm_full <- lm(
  Urea_mgperdL ~ InfantAgeinWeeks,
  data = data
)

seg_model <- segmented(
  lm_full,
  seg.Z = ~ InfantAgeinWeeks,
  control = seg.control(K = 1, quant = TRUE)
)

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

newdata <- newdata %>%
  mutate(
    fitted = pred$fit,
    ymin = fitted - 1.96 * pred$se.fit,
    ymax = fitted + 1.96 * pred$se.fit
  )

# Visualise
ggplot() +
  geom_point(
    data = data,
    aes(
      x = InfantAgeinWeeks,
      y = Urea_mgperdL,
      color = InfantAgeFourGroupsOrdered
    ),
    size = 2.5,
    alpha = 0.5
  ) +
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
    y = "Breast milk urea (mg/dL)"
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "none",
    text = element_text(family = "Arial", size = 20)
  )

# Segmented-model results
summary(seg_model)
confint(seg_model)

# Extract fitted values and 95% confidence intervals
fig1b_predictions <- newdata %>%
  dplyr::select(
    InfantAgeinWeeks,
    fitted,
    ymin,
    ymax
  ) %>%
  dplyr::rename(
    Predicted_Urea_mgperdL = fitted,
    CI95_Lower = ymin,
    CI95_Upper = ymax
  )

# View predictions
fig1b_predictions

# Extract slope estimates and statistical results
slope.results <- as.data.frame(
  segmented::slope(seg_model)$InfantAgeinWeeks
)

slope.results$df <- df.residual(seg_model)

print(slope.results, digits = 10)



#### Fig. 1C: USA-1 sequential month milk urea levels ####
# Load data
data <- read.csv("SOURCE DATA.csv")

# Order infant age groups
data$InfantAgeThreeGroupsOrdered_atSecondCollection <- factor(
  data$InfantAgeThreeGroupsOrdered_atSecondCollection,
  levels = c("2Second", "3Third")
)

# Check sample sizes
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
  geom_boxplot(lwd = 1) +
  geom_beeswarm(size = 2.5, alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_x_discrete(labels = c(
    "2Second" = "1–4 m\nN=10",
    "3Third"  = "5–12 m\nN=12"
  )) +
  scale_color_manual(values = c(
    "2Second" = "#dc0000",
    "3Third"  = "#3C5488"
  )) +
  labs(
    x = "Infant age group",
    y = expression(log[2]~"fold change in breast milk urea")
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
# Test within each age group against no change
data %>%
  group_by(InfantAgeThreeGroupsOrdered_atSecondCollection) %>%
  group_modify(~{
    x <- .x$SequentialMonth_log2FoldChange
    test <- t.test(x, mu = 0)
    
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

# Test for differences between age groups
data %>%
  group_by(InfantAgeThreeGroupsOrdered_atSecondCollection) %>%
  summarise(
    n = n(),
    W = shapiro.test(SequentialMonth_log2FoldChange)$statistic,
    P = shapiro.test(SequentialMonth_log2FoldChange)$p.value
  )

car::leveneTest(
  SequentialMonth_log2FoldChange ~ InfantAgeThreeGroupsOrdered_atSecondCollection,
  data = data
)

t.test(
  SequentialMonth_log2FoldChange ~ InfantAgeThreeGroupsOrdered_atSecondCollection,
  data = data,
  var.equal = TRUE
)



#### Fig. 1D: USA-1 diurnal milk urea level variation ####
# Load the data
data <- read.csv("SOURCE DATA.csv") %>%
  arrange(MotherID, TimeofDayOrdered)

# N = 152 samples from 38 mothers
# Four samples per mother: 06:00, 12:00, 18:00 and 24:00
stopifnot(nrow(data) == 152, n_distinct(data$MotherID) == 38)

# Calculate within-mother log2 fold change relative to 06:00
data <- data %>%
  group_by(MotherID) %>%
  mutate(
    Baselineat600 = Urea_mgperdL[
      TimeofDayOrdered == "1First"
    ],
    Diurnal_log2FoldChange = log2(Urea_mgperdL / Baselineat600)
  ) %>%
  ungroup()

time_labels <- c(
  "1First"  = "6:00",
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
    y = expression(log[2]~"fold change in breast milk urea")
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
# Mean later-timepoint change per mother
later <- data %>%
  filter(TimeofDayOrdered != "1First") %>%
  group_by(
    MotherID,
    InfantAgeThreeGroupsOrdered
  ) %>%
  summarise(
    mean_log2fold = mean(Diurnal_log2FoldChange),
    .groups = "drop"
  )

# Test each infant-age group against no change
# All observed groups satisfy the Shapiro-Wilk screening criterion.
later %>%
  group_by(InfantAgeThreeGroupsOrdered) %>%
  group_modify(~{
    x <- .x$mean_log2fold
    sh <- shapiro.test(x)
    
    if (sh$p.value > 0.05) {
      test <- t.test(x, mu = 0)
      tibble(
        N = length(x),
        Shapiro_W = unname(sh$statistic),
        Shapiro_P = sh$p.value,
        Test = "One-sample t-test",
        Mean_log2FC = unname(test$estimate),
        CI95_Lower = test$conf.int[1],
        CI95_Upper = test$conf.int[2],
        Statistic = unname(test$statistic),
        df = unname(test$parameter),
        P = test$p.value
      )
    } else {
      test <- wilcox.test(x, mu = 0, exact = FALSE)
      tibble(
        N = length(x),
        Shapiro_W = unname(sh$statistic),
        Shapiro_P = sh$p.value,
        Test = "Wilcoxon signed-rank",
        Mean_log2FC = mean(x),
        CI95_Lower = NA_real_,
        CI95_Upper = NA_real_,
        Statistic = unname(test$statistic),
        df = NA_real_,
        P = test$p.value
      )
    }
  }) %>%
  as.data.frame() %>%
  print(digits = 10)



#### Fig. 1E: New Jersey Kids Study (NJKS) milk urea levels ####
# Load data
data <- read.csv("SOURCE DATA.csv")
head(data)

# Restrict to the first 20 weeks of life
data <- data %>%
  filter(
    InfantAgeinWeeks >= 4,
    InfantAgeinWeeks <= 20,
    !is.na(Urea_mgperdL)
  )

# Check sample size
nrow(data) # Should be N = 63 milk samples from 63 mothers

# Visualise the data
ggplot(
  data,
  aes(
    x = InfantAgeinWeeks,
    y = Urea_mgperdL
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
    y = "Breast milk urea (mg/dL)"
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
  Urea_mgperdL ~ InfantAgeinWeeks,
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

# Sensitivity analysis using heteroskedasticity-robust standard errors
library(sandwich)
library(lmtest)

# Identify potentially influential observations
influence_df <- data.frame(
  Row = as.integer(rownames(model.frame(model))),
  InfantAgeinWeeks = model.frame(model)$InfantAgeinWeeks,
  Urea_mgperdL = model.frame(model)$Urea_mgperdL,
  StudentisedResidual = rstudent(model),
  CooksDistance = cooks.distance(model)
) %>%
  arrange(desc(CooksDistance))

# Display the 10 most influential observations
head(influence_df, 10)

# Visualise influence
plot(model, which = 4) # Nothing will be excluded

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

# Sensitivity analysis using HC3 robust standard errors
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



#### Fig. 1F: NJKS sequential timepoint milk urea levels ####
# Load data
paired <- read.csv("SOURCE DATA.csv")

# Check paired sample size and age group
stopifnot(
  nrow(paired) == 11,
  dplyr::n_distinct(paired$MotherID) == 11,
  all(paired$InfantAge_atSecondCollection == "9to12months")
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

# Test whether within-mother change differs from zero
t.test(
  paired$SequentialTimepoint_log2FoldChange,
  mu = 0,
  alternative = "two.sided"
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
  geom_boxplot(lwd = 1) +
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
      "9to12months" = "9–12 m\nN=11"
    )
  ) +
  scale_color_manual(
    values = c(
      "9to12months" = "#3C5488"
    )
  ) +
  labs(
    x = "Infant age at second collection",
    y = expression(log[2]~"fold change in breast milk urea")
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
    FirstCollection_Urea_mgperdL,
    SecondCollection_Urea_mgperdL,
    SequentialTimepoint_log2FoldChange
  )

# Compare direction of change with USA-1 (Fig. 1C)
data2 <- read.csv("SOURCE DATA.csv") # Fig. 1C Source Data

data2 %>%
  dplyr::filter(
    InfantAgeThreeGroupsOrdered_atSecondCollection == "3Third"
  ) %>%
  dplyr::summarise(
    N = dplyr::n(),
    Decreased = sum(SequentialMonth_log2FoldChange < 0),
    Increased = sum(SequentialMonth_log2FoldChange > 0),
    Percent_Decreased = 100 * Decreased / N
  )



#### Fig. 1G: South Africa breast milk urea levels and HIV status ####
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
  !anyNA(data$Urea_mgperdL),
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
    y = Urea_mgperdL
  )
) +
  geom_boxplot(
    color = "#dc0000",
    lwd = 1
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
    "LivingWithout" = "Living without HIV\nN=10",
    "LivingWith" = "Living with HIV\nN=12"
  )) +
  scale_fill_manual(values = c(
    "LivingWithout" = "#dc0000",
    "LivingWith" = "white"
  )) +
  labs(
    x = "Maternal HIV status",
    y = "Breast milk urea (mg/dL)"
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
    Median = median(Urea_mgperdL),
    Q1 = quantile(Urea_mgperdL, 0.25),
    Q3 = quantile(Urea_mgperdL, 0.75),
    Min = min(Urea_mgperdL),
    Max = max(Urea_mgperdL),
    .groups = "drop"
  )

# Statistical analysis
# Check normality within each HIV group
by(
  data$Urea_mgperdL,
  data$MaternalHIVStatus,
  shapiro.test
)

# Two-sided exact Wilcoxon rank-sum test
hiv.test <- wilcox.test(
  Urea_mgperdL ~ MaternalHIVStatus,
  data = data,
  alternative = "two.sided",
  exact = TRUE,
  conf.int = TRUE,
  conf.level = 0.95
)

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
  Estimate = unname(hiv.test$estimate),
  CI95_Lower = hiv.test$conf.int[1],
  CI95_Upper = hiv.test$conf.int[2],
  W = unname(hiv.test$statistic),
  P = hiv.test$p.value
)

print(hiv.results, digits = 10)



#### Fig. 1H: Cross-cohort comparison of milk urea levels ####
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
  n_distinct(data$DatasetID, data$MotherID) == 100,
  !anyNA(data$DatasetID),
  !anyNA(data$Urea_mgperdL),
  all(table(data$DatasetID) == c(15, 63, 22))
)

table(data$DatasetID)
# USA-1: N = 15
# NJKS: N = 63
# SA: N = 22

shape_mapping <- c(
  "USA-1" = 21,
  "NJKS" = 22,
  "SA" = 23
)

# Visualise
ggplot(
  data,
  aes(
    x = DatasetID,
    y = Urea_mgperdL,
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
  scale_x_discrete(labels = c(
    "USA-1" = "North America\nN=15",
    "NJKS" = "NJKS\nN=63",
    "SA" = "Cape Town\nN=22"
  )) +
  scale_shape_manual(values = shape_mapping) +
  labs(
    x = "Cohort",
    y = "Breast milk urea (mg/dL)"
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
    Median = median(Urea_mgperdL),
    Q1 = quantile(Urea_mgperdL, 0.25),
    Q3 = quantile(Urea_mgperdL, 0.75),
    Min = min(Urea_mgperdL),
    Max = max(Urea_mgperdL),
    .groups = "drop"
  )

# Statistical analysis
# Check normality within each cohort
by(
  data$Urea_mgperdL,
  data$DatasetID,
  shapiro.test
)

# Test homogeneity of variances
car::leveneTest(
  Urea_mgperdL ~ DatasetID,
  data = data
)

# Overall Kruskal-Wallis test
kruskal.test(
  Urea_mgperdL ~ DatasetID,
  data = data
)

# Define pairwise comparisons
comparisons <- combn(
  levels(data$DatasetID),
  2,
  simplify = FALSE
)

# Pairwise Wilcoxon rank-sum tests
cohort.results <- dplyr::bind_rows(
  lapply(comparisons, function(groups) {
    
    x <- data$Urea_mgperdL[
      data$DatasetID == groups[1]
    ]
    
    y <- data$Urea_mgperdL[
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
      Comparison = paste(groups[1], "vs", groups[2]),
      N_Group1 = length(x),
      N_Group2 = length(y),
      Estimate = unname(test$estimate),
      CI95_Lower = test$conf.int[1],
      CI95_Upper = test$conf.int[2],
      W = unname(test$statistic),
      Raw_P = test$p.value
    )
  })
)

# Benjamini-Hochberg adjustment
cohort.results$FDR_P <- p.adjust(
  cohort.results$Raw_P,
  method = "BH"
)

# Print full statistical results
print(cohort.results, digits = 10)



#### Fig. 1I: Murine milk urea ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(dplyr)
library(ggplot2)
library(ggbeeswarm)
library(lme4)
library(car)
library(multcomp)

# Load Source Data
data <- read.csv("SOURCE DATA.csv")

# Define lactation stage order
age_order <- c(
  "1VeryEarly",
  "2Early",
  "3Peak",
  "4Weaning"
)

# Define plotting order
plot_order <- c(
  age_order,
  "Germ-free"
)

# Prepare data
data <- data %>%
  mutate(
    MouseID = factor(MouseID),
    MicrobiomeStatus = factor(
      MicrobiomeStatus,
      levels = c(
        "Conventional",
        "Germ-free"
      )
    ),
    PupAgeCategory = factor(
      PupAgeCategory,
      levels = age_order
    ),
    PlotGroup = factor(
      if_else(
        MicrobiomeStatus == "Germ-free",
        "Germ-free",
        as.character(PupAgeCategory)
      ),
      levels = plot_order
    )
  )

# Filter datasets
data_conv <- data %>%
  filter(MicrobiomeStatus == "Conventional")

data_gf <- data %>%
  filter(MicrobiomeStatus == "Germ-free")

# Define colour palette
color_palette <- c(
  "1VeryEarly" = "#4dbbd5",
  "2Early"     = "#dc0000",
  "3Peak"      = "#00a087",
  "4Weaning"   = "#3C5488",
  "Germ-free"  = "#00a087"
)

# Define x-axis labels
group_labels <- c(
  "1VeryEarly" = "P1",
  "2Early"     = "P7",
  "3Peak"      = "P10–P16",
  "4Weaning"   = "P19",
  "Germ-free"  = "Germ-free"
)

# Calculate sample sizes
sample_sizes <- table(data$PlotGroup)

# Combine group labels with sample sizes
group_labels_with_N <- setNames(
  paste0(
    group_labels[plot_order],
    "\nN=",
    as.integer(sample_sizes[plot_order])
  ),
  plot_order
)

# Inspect sample sizes
print(sample_sizes)

# Visualising the data
# Boxplots with individual observations
p <- ggplot() +
  geom_boxplot(
    data = data_conv,
    aes(
      x = PlotGroup,
      y = Urea_mgperdL,
      color = PlotGroup
    ),
    lwd = 1.2,
    outlier.shape = NA
  ) +
  geom_beeswarm(
    data = data_conv,
    aes(
      x = PlotGroup,
      y = Urea_mgperdL,
      color = PlotGroup
    ),
    size = 2.5,
    alpha = 0.5,
    dodge.width = 1
  ) +
  geom_boxplot(
    data = data_gf,
    aes(
      x = PlotGroup,
      y = Urea_mgperdL
    ),
    color = "#00a087",
    fill = NA,
    lwd = 1.2,
    outlier.shape = NA
  ) +
  geom_beeswarm(
    data = data_gf,
    aes(
      x = PlotGroup,
      y = Urea_mgperdL
    ),
    shape = 21,
    fill = NA,
    color = "#00a087",
    stroke = 1.2,
    size = 2.5,
    dodge.width = 1
  ) +
  geom_vline(
    xintercept = 4.5,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.8
  ) +
  scale_x_discrete(
    limits = plot_order,
    labels = group_labels_with_N
  ) +
  scale_color_manual(
    values = color_palette
  ) +
  labs(
    x = "Pup age group",
    y = "Breast milk urea (mg/dL)"
  ) +
  theme_bw(
    base_family = "Arial"
  ) +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    legend.position = "none",
    axis.text.x = element_text(size = 20),
    text = element_text(
      family = "Arial",
      size = 20
    )
  )

# Display figure
print(p)

# Visualising the data with repeated measures connected
# Identify dams sampled at multiple lactation stages
# Restrict connections to directly collected milk samples
plot_data <- data_conv %>%
  filter(SampleType == "Milk") %>%
  group_by(MouseID) %>%
  filter(n_distinct(PupAgeCategory) > 1) %>%
  ungroup() %>%
  arrange(
    MouseID,
    PlotGroup
  )

# Add longitudinal connections behind the existing plot
p.connected <- p +
  geom_line(
    data = plot_data,
    aes(
      x = PlotGroup,
      y = Urea_mgperdL,
      group = MouseID
    ),
    color = "grey60",
    alpha = 0.5,
    linewidth = 0.8
  )

# Move connecting lines behind the boxplots and observations
p.connected$layers <- c(
  tail(p.connected$layers, 1),
  head(p.connected$layers, -1)
)

# Display figure with longitudinal connections
print(p.connected)

# Statistical analysis
# Use sum contrasts for Type III tests
options(
  contrasts = c(
    "contr.sum",
    "contr.poly"
  )
)

# Prepare data for statistical analysis
data.stats <- data

# 1. Effect of antibiotic treatment
# Test antibiotic treatment across overlapping lactation stages
data.abx <- data.stats %>%
  filter(
    MicrobiomeStatus == "Conventional",
    PupAgeCategory %in% c(
      "2Early",
      "3Peak",
      "4Weaning"
    )
  ) %>%
  mutate(
    PupAgeCategory = droplevels(PupAgeCategory),
    Treatment = factor(
      Treatment,
      levels = c(
        "Control",
        "Neomycin",
        "Vancomycin"
      )
    )
  )

# Check experimental design and sample sizes
print(
  table(
    data.abx$PupAgeCategory,
    data.abx$Treatment
  )
)

# Linear mixed-effects model
# MouseID accounts for repeated measurements
model.abx <- lmer(
  log(Urea_mgperdL) ~
    PupAgeCategory * Treatment +
    (1 | MouseID),
  data = data.abx
)

# Test lactation stage, antibiotic treatment and their interaction
abx.results <- car::Anova(
  model.abx,
  type = "III"
)

print(abx.results)

# 2. Effect of lactation stage 
# Include all conventionally colonized mice
data.conv <- data.stats %>%
  filter(
    MicrobiomeStatus == "Conventional"
  )

# Check sample sizes
print(
  table(data.conv$PupAgeCategory)
)

# Linear mixed-effects model
model.age <- lmer(
  log(Urea_mgperdL) ~
    PupAgeCategory +
    (1 | MouseID),
  data = data.conv
)

# Overall effect of lactation stage
age.overall <- car::Anova(
  model.age,
  type = "II"
)

print(age.overall)

# Tukey contrasts between lactation stages
age.contrasts <- multcomp::glht(
  model.age,
  linfct = multcomp::mcp(
    PupAgeCategory = "Tukey"
  )
)

# Extract unadjusted statistical results
age.pairs <- summary(
  age.contrasts,
  test = multcomp::adjusted("none")
)

# Extract estimates and standard errors
age.estimates <- age.pairs$test$coefficients
age.se <- age.pairs$test$sigma
age.raw.p <- age.pairs$test$pvalues

# Full pairwise statistical results
age.results <- data.frame(
  Contrast = names(age.estimates),
  Estimate = age.estimates,
  SE = age.se,
  CI95_Lower = age.estimates - qnorm(0.975) * age.se,
  CI95_Upper = age.estimates + qnorm(0.975) * age.se,
  z = age.estimates / age.se,
  Raw_P = age.raw.p,
  FDR_P = p.adjust(
    age.raw.p,
    method = "BH"
  ),
  row.names = NULL
)

print(age.results, digits = 10)

# Figure annotation based on pairwise comparisons:
# P1      = a
# P7      = b
# P10–P16 = b
# P19     = c

# 3. Germ-free versus conventional mice

# Restrict comparison to peak lactation
data.peak <- data.stats %>%
  filter(
    PupAgeCategory == "3Peak"
  ) %>%
  mutate(
    MicrobiomeStatus = factor(
      MicrobiomeStatus,
      levels = c(
        "Conventional",
        "Germ-free"
      )
    )
  )

# Check sample sizes
print(
  table(data.peak$MicrobiomeStatus)
)

# Confirm one observation per dam
print(
  table(
    table(
      droplevels(data.peak$MouseID)
    )
  )
)

# Compare germ-free with all age-matched conventional dams
model.gf <- lm(
  log(Urea_mgperdL) ~
    MicrobiomeStatus,
  data = data.peak
)

# Test effect of microbiome status
gf.results <- car::Anova(
  model.gf,
  type = "II"
)

print(gf.results)

# Display model summary
summary(model.gf)

# Figure annotation:
# P10–P16 conventional vs germ-free = ns

# 4. Sensitivity analysis
# Compare germ-free with untreated conventional dams only
data.peak.control <- data.stats %>%
  filter(
    PupAgeCategory == "3Peak",
    MicrobiomeStatus == "Germ-free" |
      (
        MicrobiomeStatus == "Conventional" &
          Treatment == "Control"
      )
  ) %>%
  mutate(
    MicrobiomeStatus = factor(
      MicrobiomeStatus,
      levels = c(
        "Conventional",
        "Germ-free"
      )
    )
  )

# Check sample sizes
print(
  table(data.peak.control$MicrobiomeStatus)
)

# Linear model
model.gf.control <- lm(
  log(Urea_mgperdL) ~
    MicrobiomeStatus,
  data = data.peak.control
)

# Test effect of microbiome status
gf.control.results <- car::Anova(
  model.gf.control,
  type = "II"
)

print(gf.control.results)

# Display model summary
summary(model.gf.control)

# Final figure annotations
# P1 conventional      = a
# P7 conventional      = b
# P10–P16 conventional = b
# P19 conventional     = c

# P10–P16 conventional and germ-free groups
# are connected with a bracket labelled "ns".

# Extract full statistical results for germ-free comparisons
extract_gf_results <- function(model, comparison) {
  
  anova.results <- car::Anova(
    model,
    type = "II"
  )
  
  group.n <- table(
    model.frame(model)$MicrobiomeStatus
  )
  
  new.groups <- data.frame(
    MicrobiomeStatus = factor(
      c("Conventional", "Germ-free"),
      levels = c("Conventional", "Germ-free")
    )
  )
  
  X <- model.matrix(
    delete.response(terms(model)),
    data = new.groups,
    contrasts.arg = model$contrasts
  )
  
  # Calculate germ-free minus conventional
  L <- X[2, ] - X[1, ]
  
  estimate <- as.numeric(
    L %*% coef(model)
  )
  
  se <- sqrt(
    as.numeric(
      L %*% vcov(model) %*% L
    )
  )
  
  df <- df.residual(model)
  critical.value <- qt(0.975, df = df)
  
  data.frame(
    Comparison = comparison,
    N_GF = as.numeric(group.n["Germ-free"]),
    N_Conventional = as.numeric(group.n["Conventional"]),
    Estimate = estimate,
    SE = se,
    CI95_Lower = estimate - critical.value * se,
    CI95_Upper = estimate + critical.value * se,
    t = estimate / se,
    F = anova.results["MicrobiomeStatus", "F value"],
    Numerator_df = anova.results["MicrobiomeStatus", "Df"],
    Denominator_df = df,
    P = anova.results["MicrobiomeStatus", "Pr(>F)"],
    row.names = NULL
  )
}

# Germ-free vs all conventional dams
gf.full.results <- extract_gf_results(
  model.gf,
  "Germ-free vs all conventional"
)

# Germ-free vs untreated conventional dams
gf.control.results <- extract_gf_results(
  model.gf.control,
  "Germ-free vs untreated conventional"
)

# Combine results
gf.complete.results <- dplyr::bind_rows(
  gf.full.results,
  gf.control.results
)

print(gf.complete.results, digits = 10)

# Estimates and confidence intervals are on the natural-log scale.
# Estimates represent germ-free minus conventional.
