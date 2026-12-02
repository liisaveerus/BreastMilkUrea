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

#### Fig. 2A: Maternal protein intake and serum and milk urea levels ####
# Load libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggbeeswarm)
library(grid)

# Load data
data <- read.csv("SOURCE DATA.csv")

# Prepare data
data$PP1_Maternal_PlantProtein_Exposure24h <- factor(
  data$PP1_Maternal_PlantProtein_Exposure24h,
  levels = c("No", "Yes")
)

# Check sample size
stopifnot(
  nrow(data) == 34,
  n_distinct(data$MotherID) == 34,
  !anyNA(data)
)

# Convert to long format
data_long <- data %>%
  dplyr::select(
    PP1_Maternal_AnimalProteinFood_Count24h,
    Serum_Urea_mgperdL,
    Milk_Urea_mgperdL
  ) %>%
  pivot_longer(
    cols = c(
      Serum_Urea_mgperdL,
      Milk_Urea_mgperdL
    ),
    names_to = "Compartment",
    values_to = "Urea"
  ) %>%
  mutate(
    Compartment = factor(
      Compartment,
      levels = c(
        "Serum_Urea_mgperdL",
        "Milk_Urea_mgperdL"
      ),
      labels = c(
        "Maternal serum",
        "Breast milk"
      )
    )
  )

# Visualise
# Unadjusted Gamma regression curves with 95% CIs
ggplot(
  data_long,
  aes(
    x = PP1_Maternal_AnimalProteinFood_Count24h,
    y = Urea,
    colour = Compartment,
    fill = Compartment
  )
) +
  geom_smooth(
    method = "glm",
    method.args = list(
      family = Gamma(link = "log")
    ),
    se = TRUE,
    linewidth = 1,
    alpha = 0.15
  ) +
  geom_point(
    shape = 15,
    size = 3,
    alpha = 0.5
  ) +
  scale_colour_manual(values = c(
    "Maternal serum" = "#4D6CA8",
    "Breast milk" = "#dc0000"
  )) +
  scale_fill_manual(values = c(
    "Maternal serum" = "#4D6CA8",
    "Breast milk" = "#dc0000"
  )) +
  scale_x_continuous(
    breaks = sort(unique(
      data$PP1_Maternal_AnimalProteinFood_Count24h
    ))
  ) +
  labs(
    x = "Animal-protein foods consumed in previous 24 h",
    y = "Urea (mg/dL)"
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.title = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = 14),
    legend.key.width = unit(0.8, "cm"),
    legend.key.height = unit(0.4, "cm"),
    text = element_text(family = "Arial", size = 20)
  )

# Statistical analysis
# Gamma regression adjusted for infant age and plant-protein consumption

# Maternal serum urea
model_serum <- glm(
  Serum_Urea_mgperdL ~
    PP1_Maternal_AnimalProteinFood_Count24h +
    PP1_Maternal_PlantProtein_Exposure24h +
    InfantAgeinWeeks,
  data = data,
  family = Gamma(link = "log")
)

# Milk urea
model_milk <- glm(
  Milk_Urea_mgperdL ~
    PP1_Maternal_AnimalProteinFood_Count24h +
    PP1_Maternal_PlantProtein_Exposure24h +
    InfantAgeinWeeks,
  data = data,
  family = Gamma(link = "log")
)

# Check model convergence and sample sizes
stopifnot(
  model_serum$converged,
  model_milk$converged,
  nobs(model_serum) == 34,
  nobs(model_milk) == 34
)

# Extract statistical results for animal-protein food count
# Urea ratios are exponentiated coefficients with t-based Wald CIs
extract_protein_results <- function(model, outcome) {
  
  predictor <- "PP1_Maternal_AnimalProteinFood_Count24h"
  coefficients <- coef(summary(model))
  
  estimate <- coefficients[predictor, 1]
  se <- coefficients[predictor, 2]
  df <- df.residual(model)
  
  data.frame(
    Outcome = outcome,
    N = nobs(model),
    Urea_Ratio = exp(estimate),
    CI95_Lower = exp(estimate - qt(0.975, df) * se),
    CI95_Upper = exp(estimate + qt(0.975, df) * se),
    t = coefficients[predictor, 3],
    df = df,
    P = coefficients[predictor, 4],
    row.names = NULL
  )
}

# Combine and display statistical results
protein.results <- dplyr::bind_rows(
  extract_protein_results(model_serum, "Maternal serum urea"),
  extract_protein_results(model_milk, "Milk urea")
)

print(protein.results, digits = 10)



#### Fig. 2B: Association between maternal serum and milk urea levels ####
# Load data
data <- read.csv("SOURCE DATA.csv")

# Check sample size and completeness
stopifnot(
  nrow(data) == 34,
  n_distinct(data$MotherID) == 34,
  !anyNA(data)
)

# Visualise
ggplot(
  data,
  aes(
    x = Serum_Urea_mgperdL,
    y = Milk_Urea_mgperdL
  )
) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    colour = "#dc0000",
    fill = "black",
    alpha = 0.2,
    linewidth = 1
  ) +
  geom_point(
    shape = 15,
    size = 3,
    colour = "#dc0000",
    alpha = 0.5
  ) +
  labs(
    x = "Maternal serum urea (mg/dL)",
    y = "Breast milk urea (mg/dL)"
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    text = element_text(family = "Arial", size = 20)
  )

# Statistical analysis
# Gamma regression adjusted for infant age
model_2b <- glm(
  Milk_Urea_mgperdL ~
    Serum_Urea_mgperdL +
    InfantAgeinWeeks,
  data = data,
  family = Gamma(link = "log")
)

# Check model convergence and sample size
stopifnot(
  model_2b$converged,
  nobs(model_2b) == 34
)

# Extract statistical results for serum urea
# Urea ratio is the exponentiated coefficient with t-based Wald CIs
coefficients <- coef(summary(model_2b))

estimate <- coefficients["Serum_Urea_mgperdL", 1]
se <- coefficients["Serum_Urea_mgperdL", 2]
df <- df.residual(model_2b)

serum.results <- data.frame(
  Predictor = "Maternal serum urea",
  Outcome = "Milk urea",
  N = nobs(model_2b),
  Urea_Ratio = exp(estimate),
  CI95_Lower = exp(estimate - qt(0.975, df) * se),
  CI95_Upper = exp(estimate + qt(0.975, df) * se),
  t = coefficients["Serum_Urea_mgperdL", 3],
  df = df,
  P = coefficients["Serum_Urea_mgperdL", 4],
  row.names = NULL
)

print(serum.results, digits = 10)



#### Fig. 2C: Milk–serum urea differences across infant age groups ####
# Load data
data <- read.csv("SOURCE DATA.csv")

# Order infant age groups
data$InfantAgeGroup <- factor(
  data$InfantAgeGroup,
  levels = c("4–8 weeks", "9–20 weeks")
)

# Check sample sizes and completeness
stopifnot(
  nrow(data) == 34,
  n_distinct(data$MotherID) == 34,
  !anyNA(data),
  all(table(data$InfantAgeGroup) == c(16, 18))
)

# Calculate within-mother milk–serum urea differences
data$MilkSerumUreaDifference_mgperdL <-
  data$Milk_Urea_mgperdL - data$Serum_Urea_mgperdL

# Visualise
ggplot(
  data,
  aes(
    x = InfantAgeGroup,
    y = MilkSerumUreaDifference_mgperdL
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  geom_boxplot(
    color = "#dc0000",
    lwd = 1,
    outlier.shape = NA
  ) +
  geom_beeswarm(
    color = "#dc0000",
    shape = 15,
    size = 2.5,
    alpha = 0.5
  ) +
  scale_x_discrete(labels = c(
    "4–8 weeks" = "4–8\nn = 16",
    "9–20 weeks" = "9–20\nn = 18"
  )) +
  labs(
    x = "Infant age (weeks)",
    y = "Δ milk–serum urea (mg/dL)"
  ) +
  theme_bw(base_family = "Arial") +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black"),
    axis.text.x = element_text(size = 20),
    text = element_text(family = "Arial", size = 20)
  )

# Statistical analysis
# Two-sided Wilcoxon rank-sum test with continuity correction
delta.test <- wilcox.test(
  MilkSerumUreaDifference_mgperdL ~ InfantAgeGroup,
  data = data,
  alternative = "two.sided",
  exact = FALSE,
  correct = TRUE,
  conf.int = TRUE,
  conf.level = 0.95
)

# Extract statistical results
# Location-shift estimate: 4–8 weeks minus 9–20 weeks
delta.results <- data.frame(
  Group1 = "4–8 weeks",
  Group2 = "9–20 weeks",
  N_Group1 = sum(data$InfantAgeGroup == "4–8 weeks"),
  N_Group2 = sum(data$InfantAgeGroup == "9–20 weeks"),
  Estimate = unname(delta.test$estimate),
  CI95_Lower = delta.test$conf.int[1],
  CI95_Upper = delta.test$conf.int[2],
  W = unname(delta.test$statistic),
  P = delta.test$p.value,
  row.names = NULL
)

print(delta.results, digits = 10)
