#### BEFORE YOU START #### 

# Download the Source Data workbook from the published manuscript.
# Extract the data table from the corresponding figure panel worksheet
# and save it as a CSV file, excluding statistical and summary tables.
# Update the working directory and data file names in the code accordingly.
# The processed sample-level data and sequencing data are available
# through the repositories listed in the Data Availability statement.

#### Fig. 6A: Urea in human milk and infant formula ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(dplyr)
library(ggplot2)
library(ggbeeswarm)
library(multcompView)

# Download the Figure 6 Source Data workbook accompanying the published article.
# Extract columns A-H from worksheet "Fig. 6a", including column headers,
# and save as "SOURCE DATA.csv".
# Each observation represents an independent human milk sample or infant
# formula preparation, with urea concentrations averaged across technical
# duplicates.
data_combined <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

# Prepare data
data_combined <- data_combined %>%
  mutate(
    Source = trimws(Source),
    Matrix = trimws(Matrix),
    Group = Matrix
  )

# Validate data
stopifnot(
  nrow(data_combined) == 110,
  sum(data_combined$Source == "Human milk") == 38,
  sum(data_combined$Source == "Infant formula") == 72,
  length(unique(data_combined$Matrix)) == 11,
  !anyDuplicated(data_combined$TubeID),
  !anyNA(data_combined$Group),
  !anyNA(data_combined$Urea_mgperdL),
  all(is.finite(data_combined$Urea_mgperdL)),
  all(data_combined$Urea_mgperdL >= 0)
)

# Check sample sizes
table(data_combined$Group)

# Order infant formulas by median urea concentration
formula_medians <- data_combined %>%
  filter(Source == "Infant formula") %>%
  group_by(Group) %>%
  summarise(
    Median_Urea = median(Urea_mgperdL),
    .groups = "drop"
  ) %>%
  arrange(Median_Urea)

print(formula_medians)

# Set x-axis order
group_order <- c(
  "1 week",
  "1\u20134 months",
  "5\u201312 months",
  formula_medians$Group
)

data_combined$Group <- factor(
  data_combined$Group,
  levels = group_order
)

# Verify group sizes
stopifnot(
  !anyNA(data_combined$Group),
  all(
    as.integer(table(data_combined$Group)) ==
      c(9, 15, 14, rep(9, 8))
  )
)

# Define x-axis labels
group_labels <- setNames(
  group_order,
  group_order
)

group_labels[c(
  "1 week",
  "1\u20134 months",
  "5\u201312 months"
)] <- c(
  "1 w",
  "1\u20134 m",
  "5\u201312 m"
)

# Define plotting colours
data_combined <- data_combined %>%
  mutate(
    ColorGroup = if_else(
      Source == "Infant formula",
      "Formula",
      as.character(Group)
    )
  )

color_palette <- c(
  "1 week"            = "#4dbbd5",
  "1\u20134 months"   = "#dc0000",
  "5\u201312 months"  = "#3C5488",
  "Formula"           = "#00a087"
)


# Statistical analysis
# Descriptive statistics and boxplot parameters
descriptive_stats <- data_combined %>%
  group_by(Group) %>%
  summarise(
    N = n(),
    Mean = mean(Urea_mgperdL),
    SEM = sd(Urea_mgperdL) / sqrt(N),
    Minimum = min(Urea_mgperdL),
    Q1 = quantile(Urea_mgperdL, 0.25, type = 7),
    Median = median(Urea_mgperdL),
    Q3 = quantile(Urea_mgperdL, 0.75, type = 7),
    Maximum = max(Urea_mgperdL),
    IQR = Q3 - Q1,
    LowerWhisker = min(
      Urea_mgperdL[Urea_mgperdL >= Q1 - 1.5 * IQR]
    ),
    UpperWhisker = max(
      Urea_mgperdL[Urea_mgperdL <= Q3 + 1.5 * IQR]
    ),
    .groups = "drop"
  )

print(as.data.frame(descriptive_stats))

# Overall difference among groups
# Kruskal-Wallis test
kruskal_results <- kruskal.test(
  Urea_mgperdL ~ Group,
  data = data_combined
)

print(kruskal_results)

# H-based eta-squared effect size
N_total <- nrow(data_combined)
K_groups <- nlevels(data_combined$Group)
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

print(kruskal_summary)

# Pairwise two-sided Wilcoxon rank-sum tests
# Asymptotic P values with continuity correction
# Benjamini-Hochberg correction across all pairwise comparisons
pairwise_results <- pairwise.wilcox.test(
  x = data_combined$Urea_mgperdL,
  g = data_combined$Group,
  p.adjust.method = "BH",
  alternative = "two.sided",
  exact = FALSE,
  correct = TRUE
)

print(pairwise_results)


# Pairwise test statistics, effect sizes and confidence intervals
group_pairs <- combn(
  group_order,
  2,
  simplify = FALSE
)

pairwise_stats <- bind_rows(
  lapply(group_pairs, function(pair) {
    
    x <- data_combined$Urea_mgperdL[
      data_combined$Group == pair[1]
    ]
    
    y <- data_combined$Urea_mgperdL[
      data_combined$Group == pair[2]
    ]
    
    # Confidence intervals are nominal, unadjusted 95% CIs
    # for the Hodges-Lehmann location-shift estimates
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

# Adjust P values across all 55 comparisons
pairwise_stats$P_BH <- p.adjust(
  pairwise_stats$P_raw,
  method = "BH"
)

stopifnot(nrow(pairwise_stats) == 55)

print(as.data.frame(pairwise_stats), row.names = FALSE)

# Create symmetric matrix of adjusted P values
p_matrix <- matrix(
  1,
  nrow = length(group_order),
  ncol = length(group_order),
  dimnames = list(
    group_order,
    group_order
  )
)

for (i in seq_len(nrow(pairwise_results$p.value))) {
  for (j in seq_len(ncol(pairwise_results$p.value))) {
    
    p <- pairwise_results$p.value[i, j]
    
    if (!is.na(p)) {
      
      group_1 <- rownames(
        pairwise_results$p.value
      )[i]
      
      group_2 <- colnames(
        pairwise_results$p.value
      )[j]
      
      p_matrix[group_1, group_2] <- p
      p_matrix[group_2, group_1] <- p
    }
  }
}

# Verify agreement between pairwise statistical outputs
adjusted_p <- vapply(
  seq_len(nrow(pairwise_stats)),
  function(i) {
    p_matrix[
      pairwise_stats$Matrix1[i],
      pairwise_stats$Matrix2[i]
    ]
  },
  numeric(1)
)

stopifnot(
  isTRUE(
    all.equal(
      pairwise_stats$P_BH,
      adjusted_p,
      tolerance = 1e-12
    )
  )
)

# Generate compact significance letters
# Groups sharing at least one letter are not significantly different
# at a BH-adjusted P-value threshold of 0.05
group_letters <- multcompLetters(
  p_matrix,
  threshold = 0.05
)$Letters

significance_summary <- data.frame(
  Matrix = group_order,
  Letter = unname(group_letters[group_order])
)

print(significance_summary)


# Position significance letters above individual observations
letter_offset <- 0.08 * diff(
  range(
    data_combined$Urea_mgperdL
  )
)

letter_df <- data_combined %>%
  group_by(Group) %>%
  summarise(
    Y = max(Urea_mgperdL) + letter_offset,
    .groups = "drop"
  ) %>%
  mutate(
    Group = as.character(Group),
    Letter = unname(group_letters[Group]),
    Group = factor(
      Group,
      levels = group_order
    )
  )

# Visualisation
p6a <- ggplot(
  data_combined,
  aes(
    x = Group,
    y = Urea_mgperdL
  )
) +
  geom_boxplot(
    aes(colour = ColorGroup),
    fill = "white",
    linewidth = 1.2,
    outlier.shape = NA,
    coef = 1.5
  ) +
  geom_beeswarm(
    aes(colour = ColorGroup),
    method = "center",
    shape = 16,
    size = 3,
    alpha = 0.7,
    dodge.width = 0
  ) +
  geom_text(
    data = letter_df,
    aes(
      x = Group,
      y = Y,
      label = Letter
    ),
    inherit.aes = FALSE,
    family = "sans",
    size = 5,
    colour = "black",
    vjust = 0
  ) +
  scale_colour_manual(
    values = color_palette,
    guide = "none"
  ) +
  scale_x_discrete(
    labels = group_labels
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0.03, 0.18)
    )
  ) +
  labs(
    x = NULL,
    y = "Urea (mg/dL)"
  ) +
  theme_bw(
    base_family = "sans"
  ) +
  theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(
      colour = "black"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    text = element_text(
      family = "sans",
      size = 20
    )
  )

print(p6a)



#### Fig. 6B: Urea in commercial milks ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(dplyr)
library(ggplot2)
library(ggbeeswarm)
library(multcompView)

# Download the Figure 6 Source Data workbook accompanying the published article.
# Extract columns A-D from worksheet "Fig. 6b", including column headers,
# and save as "SOURCE DATA.csv".
data_milk <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

# Prepare data
data_milk <- data_milk %>%
  mutate(
    MilkType = trimws(MilkType),
    Group = MilkType
  )

# Validate data
stopifnot(
  nrow(data_milk) == 42,
  length(unique(data_milk$Group)) == 7,
  !anyDuplicated(data_milk$SampleID),
  !anyNA(data_milk$Group),
  !anyNA(data_milk$Urea_mgperdL),
  all(is.finite(data_milk$Urea_mgperdL)),
  all(data_milk$Urea_mgperdL >= 0)
)

# Order groups by median urea concentration
group_order <- data_milk %>%
  group_by(Group) %>%
  summarise(
    Median = median(Urea_mgperdL),
    .groups = "drop"
  ) %>%
  arrange(Median) %>%
  pull(Group)

data_milk$Group <- factor(
  data_milk$Group,
  levels = group_order
)

# Check sample sizes
table(data_milk$Group)

stopifnot(
  all(as.integer(table(data_milk$Group)) == 6)
)


# Statistical analysis
# Descriptive statistics and boxplot parameters
descriptive_stats <- data_milk %>%
  group_by(Group) %>%
  summarise(
    N = n(),
    Mean = mean(Urea_mgperdL),
    SEM = sd(Urea_mgperdL) / sqrt(N),
    Minimum = min(Urea_mgperdL),
    Q1 = quantile(Urea_mgperdL, 0.25, type = 7),
    Median = median(Urea_mgperdL),
    Q3 = quantile(Urea_mgperdL, 0.75, type = 7),
    Maximum = max(Urea_mgperdL),
    IQR = Q3 - Q1,
    LowerWhisker = min(
      Urea_mgperdL[Urea_mgperdL >= Q1 - 1.5 * IQR]
    ),
    UpperWhisker = max(
      Urea_mgperdL[Urea_mgperdL <= Q3 + 1.5 * IQR]
    ),
    .groups = "drop"
  )

print(as.data.frame(descriptive_stats), row.names = FALSE)


# Overall difference among groups
# Kruskal-Wallis test
kruskal_results <- kruskal.test(
  Urea_mgperdL ~ Group,
  data = data_milk
)

print(kruskal_results)

# H-based eta-squared effect size
N_total <- nrow(data_milk)
K_groups <- nlevels(data_milk$Group)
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

print(kruskal_summary, row.names = FALSE)

# Pairwise two-sided Wilcoxon rank-sum tests
# Asymptotic P values with continuity correction
# Benjamini-Hochberg correction across all pairwise comparisons
pairwise_results <- pairwise.wilcox.test(
  x = data_milk$Urea_mgperdL,
  g = data_milk$Group,
  p.adjust.method = "BH",
  alternative = "two.sided",
  exact = FALSE,
  correct = TRUE
)

print(pairwise_results)

# Pairwise test statistics, effect sizes and confidence intervals
group_pairs <- combn(
  group_order,
  2,
  simplify = FALSE
)

pairwise_stats <- bind_rows(
  lapply(group_pairs, function(pair) {
    
    x <- data_milk$Urea_mgperdL[
      data_milk$Group == pair[1]
    ]
    
    y <- data_milk$Urea_mgperdL[
      data_milk$Group == pair[2]
    ]
    
    # Confidence intervals are nominal, unadjusted 95% CIs
    # for the Hodges-Lehmann location-shift estimates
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

# Adjust P values across all 21 pairwise comparisons
pairwise_stats$P_BH <- p.adjust(
  pairwise_stats$P_raw,
  method = "BH"
)

stopifnot(nrow(pairwise_stats) == 21)

print(
  as.data.frame(pairwise_stats),
  row.names = FALSE
)

# Create symmetric matrix of adjusted P values
p_matrix <- matrix(
  1,
  nrow = length(group_order),
  ncol = length(group_order),
  dimnames = list(
    group_order,
    group_order
  )
)

for (i in seq_len(nrow(pairwise_results$p.value))) {
  for (j in seq_len(ncol(pairwise_results$p.value))) {
    
    p <- pairwise_results$p.value[i, j]
    
    if (!is.na(p)) {
      
      group_1 <- rownames(
        pairwise_results$p.value
      )[i]
      
      group_2 <- colnames(
        pairwise_results$p.value
      )[j]
      
      p_matrix[group_1, group_2] <- p
      p_matrix[group_2, group_1] <- p
    }
  }
}

# Verify agreement between pairwise statistical outputs
adjusted_p <- vapply(
  seq_len(nrow(pairwise_stats)),
  function(i) {
    p_matrix[
      pairwise_stats$Matrix1[i],
      pairwise_stats$Matrix2[i]
    ]
  },
  numeric(1)
)

stopifnot(
  isTRUE(
    all.equal(
      pairwise_stats$P_BH,
      adjusted_p,
      tolerance = 1e-12
    )
  )
)


# Generate compact significance letters
# Groups sharing at least one letter are not significantly different
# at a BH-adjusted P-value threshold of 0.05
group_letters <- multcompLetters(
  p_matrix,
  threshold = 0.05
)$Letters

significance_summary <- data.frame(
  Matrix = group_order,
  Letter = unname(group_letters[group_order])
)

print(significance_summary, row.names = FALSE)


# Position significance letters above individual observations
letter_offset <- 0.08 * diff(
  range(data_milk$Urea_mgperdL)
)

letter_df <- data_milk %>%
  group_by(Group) %>%
  summarise(
    Y = max(Urea_mgperdL) + letter_offset,
    .groups = "drop"
  ) %>%
  mutate(
    Letter = unname(group_letters[as.character(Group)])
  )


# Visualisation
p6b <- ggplot(
  data_milk,
  aes(
    x = Group,
    y = Urea_mgperdL
  )
) +
  geom_boxplot(
    colour = "#00a087",
    fill = "white",
    linewidth = 1.2,
    outlier.shape = NA,
    coef = 1.5
  ) +
  geom_beeswarm(
    colour = "#00a087",
    method = "center",
    shape = 16,
    size = 3,
    alpha = 0.7
  ) +
  geom_text(
    data = letter_df,
    aes(
      x = Group,
      y = Y,
      label = Letter
    ),
    inherit.aes = FALSE,
    family = "sans",
    size = 5,
    colour = "black",
    vjust = 0
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0.03, 0.18)
    )
  ) +
  labs(
    x = "Milk type",
    y = "Urea (mg/dL)"
  ) +
  theme_bw(
    base_family = "sans"
  ) +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(
      colour = "black"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    text = element_text(
      family = "sans",
      size = 20
    )
  )

print(p6b)



#### Fig. 6C: Thermal stability of urea ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(dplyr)
library(ggplot2)
library(ggbeeswarm)
library(lme4)
library(emmeans)

# Download the Figure 6 Source Data workbook accompanying the published article.
# Extract columns A-G from worksheet "Fig. 6c", including column headers,
# and save as "SOURCE DATA.csv".
data_thermal <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

# Prepare data
data_plot <- data_thermal %>%
  mutate(
    AssayID = factor(
      AssayID,
      levels = paste0("Batch", 1:4)
    ),
    
    SampleID = factor(
      SampleID,
      levels = paste0("Sample", 1:24)
    ),
    
    Matrix = factor(
      Matrix,
      levels = c(
        "AqueousUrea",
        "BreastMilk",
        "CowMilk"
      )
    ),
    
    Temperature = factor(
      Temperature_C,
      levels = c(5, 37, 61, 100)
    ),
    
    # Calculate log2 fold change relative to the matched 20°C reference
    Log2FoldChange = log2(
      VolumeCorrectedFinalUreaConcentration_mgperdL /
        `20CReferenceUreaConcentration_mgperdL`
    )
  )


# Validate data
stopifnot(
  nrow(data_plot) == 93,
  n_distinct(data_plot$AssayID) == 4,
  n_distinct(data_plot$SampleID) == 24,
  n_distinct(data_plot$Matrix) == 3,
  n_distinct(data_plot$Temperature) == 4,
  !anyNA(data_plot$AssayID),
  !anyNA(data_plot$SampleID),
  !anyNA(data_plot$Matrix),
  !anyNA(data_plot$Temperature),
  all(is.finite(data_plot$Log2FoldChange)),
  !anyDuplicated(
    data_plot[, c("SampleID", "Temperature")]
  )
)

# Check sample sizes
print(
  data_plot %>%
    count(Matrix, Temperature)
)

# Verify experimental structure
batch_sample_summary <- data_plot %>%
  distinct(AssayID, SampleID, Matrix) %>%
  count(AssayID, Matrix)

print(batch_sample_summary)

# Verify that each sample belongs to one batch and one matrix
sample_structure <- data_plot %>%
  group_by(SampleID) %>%
  summarise(
    N_Batches = n_distinct(AssayID),
    N_Matrices = n_distinct(Matrix),
    N_Observations = n(),
    .groups = "drop"
  )

stopifnot(
  all(sample_structure$N_Batches == 1),
  all(sample_structure$N_Matrices == 1)
)

# Statistical analysis
# Descriptive statistics and boxplot parameters
descriptive_stats <- data_plot %>%
  group_by(Temperature, Matrix) %>%
  summarise(
    N = n(),
    Mean = mean(Log2FoldChange),
    SEM = sd(Log2FoldChange) / sqrt(N),
    Minimum = min(Log2FoldChange),
    
    Q1 = quantile(
      Log2FoldChange,
      0.25,
      type = 7
    ),
    
    Median = median(Log2FoldChange),
    
    Q3 = quantile(
      Log2FoldChange,
      0.75,
      type = 7
    ),
    
    Maximum = max(Log2FoldChange),
    
    IQR = Q3 - Q1,
    
    LowerWhisker = min(
      Log2FoldChange[
        Log2FoldChange >= Q1 - 1.5 * IQR
      ]
    ),
    
    UpperWhisker = max(
      Log2FoldChange[
        Log2FoldChange <= Q3 + 1.5 * IQR
      ]
    ),
    
    .groups = "drop"
  )

print(
  as.data.frame(descriptive_stats),
  row.names = FALSE
)

# Linear mixed-effects model
# Matrix, temperature, their interaction and assay batch
# are included as fixed effects.
# Sample identity is included as a random intercept
# to account for repeated measurements.
model_6c <- lmer(
  Log2FoldChange ~ Matrix * Temperature +
    AssayID + (1 | SampleID),
  data = data_plot,
  REML = TRUE
)

summary(model_6c)

# Check for singular model fit
cat(
  "\nSingular model fit:",
  isSingular(model_6c),
  "\n"
)

# Extract variance components
variance_components <- as.data.frame(
  VarCorr(model_6c)
)

# Linear mixed-effects model summary
model_summary <- data.frame(
  Model = "Linear mixed-effects model",
  
  N = nobs(model_6c),
  
  N_Batches = n_distinct(
    data_plot$AssayID
  ),
  
  N_Samples = n_distinct(
    data_plot$SampleID
  ),
  
  N_Conditions = n_distinct(
    interaction(
      data_plot$Matrix,
      data_plot$Temperature
    )
  ),
  
  RandomInterceptVariance = variance_components$vcov[
    variance_components$grp == "SampleID"
  ],
  
  ResidualVariance = sigma(model_6c)^2
)

print(
  model_summary,
  row.names = FALSE
)

# Estimated marginal means
# Equal weighting across experimental batches
# Two-sided asymptotic inference
emm_6c <- emmeans(
  model_6c,
  ~ Matrix | Temperature,
  weights = "equal",
  lmer.df = "asymptotic"
)

print(emm_6c)

# Comparisons against the matched 20°C reference
# A log2 fold change of zero indicates no change
# relative to the reference concentration.
# Confidence intervals are nominal, unadjusted 95% CIs.
reference_results <- as.data.frame(
  summary(
    emm_6c,
    by = NULL,
    infer = c(TRUE, TRUE),
    null = 0,
    level = 0.95,
    adjust = "none"
  )
)

reference_stats <- reference_results %>%
  transmute(
    Temperature_C = as.numeric(
      as.character(Temperature)
    ),
    
    Matrix = Matrix,
    Estimate = emmean,
    SE = SE,
    Z = z.ratio,
    CI95_Lower = asymp.LCL,
    CI95_Upper = asymp.UCL,
    P_raw = p.value
  )

# Benjamini-Hochberg correction across all 12 reference comparisons
reference_stats$P_BH <- p.adjust(
  reference_stats$P_raw,
  method = "BH"
)

reference_stats <- reference_stats %>%
  arrange(Temperature_C, Matrix)

stopifnot(
  nrow(reference_stats) == 12
)

print(
  reference_stats,
  row.names = FALSE
)

# Pairwise comparisons between matrices within each temperature
stopifnot(
  identical(
    levels(data_plot$Matrix),
    c("AqueousUrea", "BreastMilk", "CowMilk")
  )
)

contrasts_matrix <- contrast(
  emm_6c,
  method = list(
    "BreastMilk - AqueousUrea" = c(-1, 1, 0),
    "CowMilk - AqueousUrea" = c(-1, 0, 1),
    "CowMilk - BreastMilk" = c(0, -1, 1)
  ),
  by = "Temperature"
)

# Extract pairwise comparison statistics
# Confidence intervals are nominal, unadjusted 95% CIs.
matrix_results <- as.data.frame(
  summary(
    contrasts_matrix,
    by = NULL,
    infer = c(TRUE, TRUE),
    level = 0.95,
    adjust = "none"
  )
)

matrix_stats <- matrix_results %>%
  transmute(
    Temperature_C = as.numeric(
      as.character(Temperature)
    ),
    
    Matrix1 = sub(
      " - .*",
      "",
      contrast
    ),
    
    Matrix2 = sub(
      ".* - ",
      "",
      contrast
    ),
    
    Estimate = estimate,
    SE = SE,
    Z = z.ratio,
    CI95_Lower = asymp.LCL,
    CI95_Upper = asymp.UCL,
    P_raw = p.value
  )

# Benjamini-Hochberg correction across all 12 matrix comparisons
matrix_stats$P_BH <- p.adjust(
  matrix_stats$P_raw,
  method = "BH"
)

stopifnot(
  nrow(matrix_stats) == 12
)

print(
  matrix_stats,
  row.names = FALSE
)

# Verify statistical outputs
stopifnot(
  all(is.finite(reference_stats$Estimate)),
  all(is.finite(reference_stats$SE)),
  all(is.finite(reference_stats$P_raw)),
  all(is.finite(matrix_stats$Estimate)),
  all(is.finite(matrix_stats$SE)),
  all(is.finite(matrix_stats$P_raw))
)

# Visualisation
matrix_colours <- c(
  "AqueousUrea" = "grey70",
  "BreastMilk" = "#dc0000",
  "CowMilk" = "#00a087"
)

p6c <- ggplot(
  data_plot,
  aes(
    x = Temperature,
    y = Log2FoldChange,
    colour = Matrix
  )
) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    fill = "white",
    linewidth = 1.2,
    outlier.shape = NA,
    coef = 1.5
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "black",
    linewidth = 0.8
  ) +
  geom_beeswarm(
    method = "center",
    dodge.width = 0.8,
    shape = 16,
    size = 3,
    alpha = 0.7
  ) +
  scale_colour_manual(
    values = matrix_colours,
    labels = c(
      "Aqueous urea",
      "Breast milk",
      "Cow milk"
    )
  ) +
  labs(
    x = "Temperature (°C)",
    y = "Log2 fold change in urea vs 20°C",
    colour = NULL
  ) +
  theme_bw(
    base_family = "sans"
  ) +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(
      colour = "black"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    text = element_text(
      family = "sans",
      size = 20
    ),
    legend.position = "right"
  )

print(p6c)



#### Fig. 6D: Dominant genera in NJKS infant stool ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(dplyr)
library(ggplot2)

# Download the Figure 6 Source Data workbook accompanying the published article.
# Extract columns A-E from worksheet "Fig. 6d", including column headers,
# and save as "SOURCE DATA.csv".
dominant.df <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

# Verify sample numbers
stopifnot(
  nrow(dominant.df) == 63,
  n_distinct(dominant.df$SampleID) == 63,
  n_distinct(dominant.df$DominantGenus) == 13,
  !anyNA(dominant.df$DominantGenus),
  all(dominant.df$DatasetID == "NJKS"),
  all(dominant.df$SampleType == "InfantStool")
)

# Summarise dominant genera
dominant.summary <- dominant.df %>%
  count(
    Genus = DominantGenus,
    name = "N"
  ) %>%
  mutate(
    Percent = 100 * N / sum(N),
    Highlight = case_when(
      Genus == "Bifidobacterium" ~ "Bifidobacterium",
      Genus == "Streptococcus" ~ "Streptococcus",
      Genus == "Klebsiella" ~ "Klebsiella",
      TRUE ~ "Other"
    )
  ) %>%
  arrange(desc(N), Genus)

# Print summary statistics
dominant.summary %>%
  dplyr::select(Genus, N, Percent) %>%
  print(n = Inf)

# Order genera
dominant.summary$Genus <- factor(
  dominant.summary$Genus,
  levels = rev(dominant.summary$Genus)
)

# Set colours
genus.colours <- c(
  "Bifidobacterium" = "#E69F00",
  "Streptococcus" = "#661100",
  "Klebsiella" = "#CC6677",
  "Other" = "grey75"
)

# Visualise
p6d <- ggplot(
  dominant.summary,
  aes(
    x = Genus,
    y = Percent,
    fill = Highlight
  )
) +
  geom_col(
    width = 0.75
  ) +
  geom_text(
    aes(label = N),
    hjust = -0.25,
    family = "sans",
    size = 5.5
  ) +
  coord_flip() +
  scale_fill_manual(
    values = genus.colours,
    guide = "none"
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.08)
    )
  ) +
  labs(
    x = NULL,
    y = "Infants with indicated dominant genus (%)"
  ) +
  theme_classic(
    base_family = "sans"
  ) +
  theme(
    text = element_text(size = 22),
    axis.text = element_text(colour = "black"),
    axis.title = element_text(colour = "black")
  )

print(p6d)



#### Fig. 6E: Bifidobacterium longum biomass yield ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(dplyr)
library(emmeans)

# Download the Figure 6 Source Data workbook accompanying the published article.
# Extract columns A-F from worksheet "Fig. 6e", including column headers,
# and save as "SOURCE DATA.csv".
data_6e <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

# Prepare data
data_6e <- data_6e %>%
  mutate(
    BiologicalReplicate = factor(BiologicalReplicate),
    Urea = factor(
      Urea_mM,
      levels = c(0, 0.3, 0.6, 0.9, 1.2,
                 1.5, 1.8, 3, 5, 10)
    )
  )

# Verify experimental structure
stopifnot(
  nrow(data_6e) == 60,
  n_distinct(data_6e$BiologicalReplicate) == 6,
  n_distinct(data_6e$Urea) == 10,
  all(is.finite(data_6e$BiomassYield_DeltaOD600)),
  !anyNA(data_6e$BiologicalReplicate),
  !anyNA(data_6e$Urea),
  all(table(data_6e$BiologicalReplicate, data_6e$Urea) == 1)
)

# Statistical analysis
# Descriptive statistics
descriptive_stats <- data_6e %>%
  group_by(Urea_mM) %>%
  summarise(
    N = n(),
    Mean = mean(BiomassYield_DeltaOD600),
    SEM = sd(BiomassYield_DeltaOD600) / sqrt(N),
    .groups = "drop"
  )

print(as.data.frame(descriptive_stats), row.names = FALSE)

# One-way repeated-measures ANOVA
# Biological replicate is the matching factor
model_6e <- aov(
  BiomassYield_DeltaOD600 ~ Urea +
    Error(BiologicalReplicate / Urea),
  data = data_6e
)

summary(model_6e)

# Equivalent blocked linear model
model_posthoc <- lm(
  BiomassYield_DeltaOD600 ~ Urea + BiologicalReplicate,
  data = data_6e
)

# Extract ANOVA statistics
anova_results <- anova(model_posthoc)

anova_stats <- data.frame(
  Test = "One-way repeated-measures ANOVA",
  N_BiologicalReplicates = n_distinct(data_6e$BiologicalReplicate),
  N_Observations = nrow(data_6e),
  N_Conditions = n_distinct(data_6e$Urea),
  DF_Numerator = anova_results["Urea", "Df"],
  DF_Denominator = anova_results["Residuals", "Df"],
  F_statistic = anova_results["Urea", "F value"],
  PartialEtaSquared =
    anova_results["Urea", "Sum Sq"] /
    (anova_results["Urea", "Sum Sq"] +
       anova_results["Residuals", "Sum Sq"]),
  P_value = anova_results["Urea", "Pr(>F)"]
)

print(anova_stats, row.names = FALSE)

# Estimated marginal means
emm_6e <- emmeans(model_posthoc, ~ Urea)

# Two-sided Dunnett comparisons against the 0-mM control
dunnett_6e <- contrast(
  emm_6e,
  method = "trt.vs.ctrl",
  ref = 1
)

# Unadjusted p-values
dunnett_raw <- as.data.frame(
  summary(
    dunnett_6e,
    adjust = "none"
  )
)

# Dunnett-adjusted p-values and simultaneous 95% confidence intervals
# Multivariate t adjustment across all nine comparisons
set.seed(1234)
dunnett_adjusted <- as.data.frame(
  summary(
    dunnett_6e,
    infer = c(TRUE, TRUE),
    level = 0.95,
    adjust = "mvt"
  )
)

# Summarise Dunnett comparisons
dunnett_stats <- data.frame(
  Urea_mM = c(0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 3, 5, 10),
  Reference_mM = 0,
  MeanDifference = dunnett_adjusted$estimate,
  SE = dunnett_adjusted$SE,
  DF = dunnett_adjusted$df,
  T_statistic = dunnett_adjusted$t.ratio,
  CI95_Lower = dunnett_adjusted$lower.CL,
  CI95_Upper = dunnett_adjusted$upper.CL,
  P_raw = dunnett_raw$p.value,
  P_Dunnett = dunnett_adjusted$p.value
)

print(dunnett_stats, row.names = FALSE)



#### Fig. 6F: Bifidobacterium breve biomass yield ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(dplyr)
library(emmeans)

# Download the Figure 6 Source Data workbook accompanying the published article.
# Extract columns A-F from worksheet "Fig. 6f", including column headers,
# and save as "SOURCE DATA.csv".
data_6f <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

# Prepare data
data_6f <- data_6f %>%
  mutate(
    BiologicalReplicate = factor(BiologicalReplicate),
    Urea = factor(
      Urea_mM,
      levels = c(0, 0.3, 0.6, 0.9, 1.2,
                 1.5, 1.8, 3, 5, 10)
    )
  )

# Verify experimental structure
stopifnot(
  nrow(data_6f) == 60,
  n_distinct(data_6f$BiologicalReplicate) == 6,
  n_distinct(data_6f$Urea) == 10,
  all(is.finite(data_6f$BiomassYield_DeltaOD600)),
  !anyNA(data_6f$BiologicalReplicate),
  !anyNA(data_6f$Urea),
  all(table(data_6f$BiologicalReplicate, data_6f$Urea) == 1)
)

# Statistical analysis
# Descriptive statistics
descriptive_stats <- data_6f %>%
  group_by(Urea_mM) %>%
  summarise(
    N = n(),
    Mean = mean(BiomassYield_DeltaOD600),
    SEM = sd(BiomassYield_DeltaOD600) / sqrt(N),
    .groups = "drop"
  )

print(as.data.frame(descriptive_stats), row.names = FALSE)

# One-way repeated-measures ANOVA
# Biological replicate is the matching factor
model_6f <- aov(
  BiomassYield_DeltaOD600 ~ Urea +
    Error(BiologicalReplicate / Urea),
  data = data_6f
)

summary(model_6f)

# Equivalent blocked linear model
model_posthoc <- lm(
  BiomassYield_DeltaOD600 ~ Urea + BiologicalReplicate,
  data = data_6f
)

# Extract ANOVA statistics
anova_results <- anova(model_posthoc)

anova_stats <- data.frame(
  Test = "One-way repeated-measures ANOVA",
  N_BiologicalReplicates = n_distinct(data_6f$BiologicalReplicate),
  N_Observations = nrow(data_6f),
  N_Conditions = n_distinct(data_6f$Urea),
  DF_Numerator = anova_results["Urea", "Df"],
  DF_Denominator = anova_results["Residuals", "Df"],
  F_statistic = anova_results["Urea", "F value"],
  PartialEtaSquared =
    anova_results["Urea", "Sum Sq"] /
    (anova_results["Urea", "Sum Sq"] +
       anova_results["Residuals", "Sum Sq"]),
  P_value = anova_results["Urea", "Pr(>F)"]
)

print(anova_stats, row.names = FALSE)

# Estimated marginal means
emm_6f <- emmeans(model_posthoc, ~ Urea)

# Two-sided Dunnett comparisons against the 0-mM control
dunnett_6f <- contrast(
  emm_6f,
  method = "trt.vs.ctrl",
  ref = 1
)

# Unadjusted p-values
dunnett_raw <- as.data.frame(
  summary(
    dunnett_6f,
    adjust = "none"
  )
)

# Dunnett-adjusted p-values and simultaneous 95% confidence intervals
# Multivariate t adjustment across all nine comparisons
set.seed(1234)
dunnett_adjusted <- as.data.frame(
  summary(
    dunnett_6f,
    infer = c(TRUE, TRUE),
    level = 0.95,
    adjust = "mvt"
  )
)

# Summarise Dunnett comparisons
dunnett_stats <- data.frame(
  Urea_mM = c(0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 3, 5, 10),
  Reference_mM = 0,
  MeanDifference = dunnett_adjusted$estimate,
  SE = dunnett_adjusted$SE,
  DF = dunnett_adjusted$df,
  T_statistic = dunnett_adjusted$t.ratio,
  CI95_Lower = dunnett_adjusted$lower.CL,
  CI95_Upper = dunnett_adjusted$upper.CL,
  P_raw = dunnett_raw$p.value,
  P_Dunnett = dunnett_adjusted$p.value
)

print(dunnett_stats, row.names = FALSE)



#### Fig. 6G: Klebsiella pneumoniae biomass yield ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(dplyr)
library(emmeans)

# Download the Figure 6 Source Data workbook accompanying the published article.
# Extract columns A-F from worksheet "Fig. 6g", including column headers,
# and save as "SOURCE DATA.csv".
data_6g <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

# Prepare data
data_6g <- data_6g %>%
  mutate(
    BiologicalReplicate = factor(BiologicalReplicate),
    Urea = factor(
      Urea_mM,
      levels = c(0, 0.3, 0.6, 0.9, 1.2,
                 1.6, 1.8, 3, 5, 10)
    )
  )

# Verify experimental structure
stopifnot(
  nrow(data_6g) == 30,
  n_distinct(data_6g$BiologicalReplicate) == 3,
  n_distinct(data_6g$Urea) == 10,
  all(is.finite(data_6g$BiomassYield_DeltaOD600)),
  !anyNA(data_6g$BiologicalReplicate),
  !anyNA(data_6g$Urea),
  all(table(data_6g$BiologicalReplicate, data_6g$Urea) == 1)
)

# Statistical analysis
# Descriptive statistics
descriptive_stats <- data_6g %>%
  group_by(Urea_mM) %>%
  summarise(
    N = n(),
    Mean = mean(BiomassYield_DeltaOD600),
    SEM = sd(BiomassYield_DeltaOD600) / sqrt(N),
    .groups = "drop"
  )

print(as.data.frame(descriptive_stats), row.names = FALSE)

# One-way repeated-measures ANOVA
# Biological replicate is the matching factor
model_6g <- aov(
  BiomassYield_DeltaOD600 ~ Urea +
    Error(BiologicalReplicate / Urea),
  data = data_6g
)

summary(model_6g)

# Equivalent blocked linear model
model_posthoc <- lm(
  BiomassYield_DeltaOD600 ~ Urea + BiologicalReplicate,
  data = data_6g
)

# Extract ANOVA statistics
anova_results <- anova(model_posthoc)

anova_stats <- data.frame(
  Test = "One-way repeated-measures ANOVA",
  N_BiologicalReplicates = n_distinct(data_6g$BiologicalReplicate),
  N_Observations = nrow(data_6g),
  N_Conditions = n_distinct(data_6g$Urea),
  DF_Numerator = anova_results["Urea", "Df"],
  DF_Denominator = anova_results["Residuals", "Df"],
  F_statistic = anova_results["Urea", "F value"],
  PartialEtaSquared =
    anova_results["Urea", "Sum Sq"] /
    (anova_results["Urea", "Sum Sq"] +
       anova_results["Residuals", "Sum Sq"]),
  P_value = anova_results["Urea", "Pr(>F)"]
)

print(anova_stats, row.names = FALSE)

# Estimated marginal means
emm_6g <- emmeans(model_posthoc, ~ Urea)

# Two-sided Dunnett comparisons against the 0-mM control
dunnett_6g <- contrast(
  emm_6g,
  method = "trt.vs.ctrl",
  ref = 1
)

# Unadjusted p-values
dunnett_raw <- as.data.frame(
  summary(
    dunnett_6g,
    adjust = "none"
  )
)

# Dunnett-adjusted p-values and simultaneous 95% confidence intervals
# Multivariate t adjustment across all nine comparisons
set.seed(1234)
dunnett_adjusted <- as.data.frame(
  summary(
    dunnett_6g,
    infer = c(TRUE, TRUE),
    level = 0.95,
    adjust = "mvt"
  )
)

# Summarise Dunnett comparisons
dunnett_stats <- data.frame(
  Urea_mM = c(0.3, 0.6, 0.9, 1.2, 1.6, 1.8, 3, 5, 10),
  Reference_mM = 0,
  MeanDifference = dunnett_adjusted$estimate,
  SE = dunnett_adjusted$SE,
  DF = dunnett_adjusted$df,
  T_statistic = dunnett_adjusted$t.ratio,
  CI95_Lower = dunnett_adjusted$lower.CL,
  CI95_Upper = dunnett_adjusted$upper.CL,
  P_raw = dunnett_raw$p.value,
  P_Dunnett = dunnett_adjusted$p.value
)

# Reporting of extremely small Dunnett-adjusted p-values
# The multivariate t integration may be numerically inaccurate
# for extremely small p-values.
# The Bonferroni upper bound provides a conservative reporting
# threshold without changing the statistical test.
dunnett_stats$P_Dunnett_Report <- ifelse(
  nrow(dunnett_stats) * dunnett_stats$P_raw < 1e-5,
  "<1E-05",
  formatC(dunnett_stats$P_Dunnett, format = "E", digits = 2)
)

print(dunnett_stats, row.names = FALSE)