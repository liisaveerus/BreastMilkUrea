#### BEFORE YOU START ####

# Download the Source Data workbook from the published manuscript.
# Extract the data table from the corresponding figure panel worksheet
# and save it as a CSV file, excluding statistical and summary tables.
# Update the working directory and data file names in the code accordingly.
# Run one panel section at a time, using its corresponding CSV file.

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
library(rstatix)

# Shared settings for panels A and B
condition_levels <- c(
  "1Baseline_ConventionalControlFemale", "1Baseline_ConventionalControlMale",
  "1Baseline_GermFreeControlFemale", "1Baseline_GermFreeControlMale",
  "2MidGestation_ConventionalPregnantFemale",
  "3LateGestation_ConventionalPregnantFemale", "3LateGestation_GermFreePregnantFemale",
  "4EarlyLactation_ConventionalLactatingFemale", "4EarlyLactation_GermFreeLactatingFemale",
  "5PeakLactation_ConventionalLactatingFemale", "5PeakLactation_GermFreeLactatingFemale",
  "6Weaning_ConventionalLactatingFemale"
)
condition_labels <- c(
  "Conventional female", "Conventional male", "Germ-free female", "Germ-free male",
  "Mid-gestation conventional female", "Late-gestation conventional female",
  "Late-gestation germ-free female", "Early-lactation conventional female",
  "Early-lactation germ-free female", "Peak lactation conventional female",
  "Peak lactation germ-free female", "Weaning conventional female"
)
genes <- c("Aqp3", "Slc14a1", "Slc14a2_V1", "Slc14a2_V2")
gene_colours <- c("Aqp3" = "#4dbbd5", "Slc14a1" = "#00a087",
                  "Slc14a2_V1" = "#3c5488", "Slc14a2_V2" = "#dc0000")

# Descriptive statistics for box plots (including pseudovalues)
box_summary <- function(x) {
  q <- quantile(x, c(0.25, 0.5, 0.75), names = FALSE, type = 7)
  iqr <- q[3] - q[1]
  inside <- x[x >= q[1] - 1.5 * iqr & x <= q[3] + 1.5 * iqr]
  tibble(n = length(x), Mean = mean(x), SD = sd(x),
         SEM = sd(x) / sqrt(length(x)), Min = min(x), Q1 = q[1],
         Median = q[2], Q3 = q[3], Max = max(x), IQR = iqr,
         LowerWhisker = min(c(q[1], inside)), UpperWhisker = max(c(q[3], inside)))
}



#### Extended Data Fig. 3A: Detection frequency of mammary urea transporter and aquaporin transcripts ####
# Load data
data <- read.csv("SOURCE DATA.csv")

# Check sample sizes and detection indicators
detection_cols <- paste0(genes, "_Detected")
stopifnot(nrow(data) == 88, n_distinct(data$SampleID) == 88,
          all(data$CombinedMicrobiomeReproductiveStatusSex_CategoryTimePoint %in% condition_levels),
          !anyNA(data[, detection_cols]),
          all(as.matrix(data[, detection_cols]) %in% c(0, 1)))

# Prepare data
detection_long <- data %>%
  pivot_longer(cols = all_of(detection_cols), names_to = "Gene", values_to = "Detected") %>%
  mutate(Gene = factor(sub("_Detected$", "", Gene), levels = genes),
         Condition = factor(CombinedMicrobiomeReproductiveStatusSex_CategoryTimePoint,
                            levels = rev(condition_levels)))

# Descriptive statistics
detection_summary <- detection_long %>%
  group_by(Condition, Gene) %>%
  summarise(N_total = n(), N_detected = sum(Detected),
            Proportion_detected = mean(Detected), .groups = "drop")
print(detection_summary, n = Inf)
print(detection_long %>% group_by(Gene) %>%
        summarise(N_total = n(), N_detected = sum(Detected),
                  N_not_detected = sum(Detected == 0),
                  Proportion_detected = mean(Detected),
                  Percentage_detected = 100 * mean(Detected), .groups = "drop"))

# Sample sizes for axis labels
counts <- table(data$CombinedMicrobiomeReproductiveStatusSex_CategoryTimePoint)
axis_labels <- setNames(paste0(condition_labels, " n = ", counts[condition_levels]), condition_levels)

# Visualise
edfig3a_plot <- ggplot(detection_summary, aes(x = Condition, y = Proportion_detected,
                                            fill = Proportion_detected)) +
  geom_col(width = 0.9) +
  facet_wrap(~ Gene, nrow = 1) +
  coord_flip() +
  scale_x_discrete(labels = axis_labels) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  scale_fill_gradient(low = "#deebf7", high = "#3182bd", limits = c(0, 1)) +
  labs(x = NULL, y = "Proportion of samples with expression", fill = "Proportion") +
  theme_bw(base_family = "Arial") +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "italic"))
print(edfig3a_plot)



#### Extended Data Fig. 3B: Relative gene expression across experimental conditions ####
# Load data
data <- read.csv("SOURCE DATA.csv")
expression_cols <- paste0(genes, "_LnRelativeExpression")
stopifnot(nrow(data) == 88, n_distinct(data$SampleID) == 88,
          all(data$CombinedMicrobiomeReproductiveStatusSex_CategoryTimePoint %in% condition_levels),
          all(is.finite(as.matrix(data[, expression_cols]))))

# Prepare data (the assigned pseudovalue of -6.91 is already in Source Data)
expression_long <- data %>%
  pivot_longer(cols = all_of(expression_cols), names_to = "Gene", values_to = "Expression") %>%
  mutate(Gene = factor(sub("_LnRelativeExpression$", "", Gene), levels = genes),
         Condition = factor(CombinedMicrobiomeReproductiveStatusSex_CategoryTimePoint,
                            levels = rev(condition_levels)))

# Descriptive statistics
summary_b <- expression_long %>% group_by(Condition, Gene) %>%
  group_modify(~ box_summary(.x$Expression)) %>% ungroup()
print(summary_b, n = Inf, width = Inf)

# Sample sizes for axis labels
counts <- table(data$CombinedMicrobiomeReproductiveStatusSex_CategoryTimePoint)
axis_labels <- setNames(paste0(condition_labels, " n = ", counts[condition_levels]), condition_levels)

# Visualise
edfig3b_plot <- ggplot(expression_long, aes(x = Condition, y = Expression, fill = Gene)) +
  geom_hline(yintercept = -6.91, colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6) +
  geom_beeswarm(colour = "black", size = 0.8, priority = "density") +
  facet_wrap(~ Gene, nrow = 1, scales = "fixed") +
  coord_flip() +
  scale_x_discrete(labels = axis_labels) +
  scale_fill_manual(values = gene_colours, guide = "none") +
  labs(x = NULL, y = "ln(Relative gene expression)") +
  theme_bw(base_family = "Arial") +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "italic"))
print(edfig3b_plot)



#### Extended Data Fig. 3C: Relative Aqp3 and Slc14a1 expression by reproductive and microbiome status ####
# Load data (female mice only)
data <- read.csv("SOURCE DATA.csv")
expression_cols <- c("Aqp3_LnRelativeExpression", "Slc14a1_LnRelativeExpression")
stopifnot(nrow(data) == 79, n_distinct(data$SampleID) == 79,
          all(data$MicrobiomeStatus %in% c("Conventional", "GermFree")),
          all(data$ReproductiveStatus %in% c("Control", "Pregnant", "Lactating")),
          all(is.finite(as.matrix(data[, expression_cols]))))

# Prepare data
expr_long <- data %>%
  pivot_longer(cols = all_of(expression_cols), names_to = "Gene", values_to = "Expression") %>%
  mutate(Gene = factor(sub("_LnRelativeExpression$", "", Gene), levels = c("Aqp3", "Slc14a1")),
         ReproductiveStatus = factor(ReproductiveStatus, levels = c("Control", "Pregnant", "Lactating")),
         MicrobiomeStatus = factor(MicrobiomeStatus, levels = c("Conventional", "GermFree")))

# Descriptive statistics
summary_c <- expr_long %>% group_by(Gene, MicrobiomeStatus, ReproductiveStatus) %>%
  group_modify(~ box_summary(.x$Expression)) %>% ungroup()
print(summary_c, n = Inf, width = Inf)

# Statistical analysis: separate tests for each gene and microbiome condition
# Normality checks in the original analysis led to non-parametric tests for all four panels.
omnibus <- expr_long %>% group_by(Gene, MicrobiomeStatus) %>%
  kruskal_test(Expression ~ ReproductiveStatus) %>% ungroup()
print(omnibus, n = Inf, width = Inf)

# Two-sided Dunn's tests; BH adjustment within each set of three comparisons
pairwise <- expr_long %>% group_by(Gene, MicrobiomeStatus) %>%
  dunn_test(Expression ~ ReproductiveStatus, p.adjust.method = "BH", detailed = TRUE) %>%
  ungroup()
print(pairwise, n = Inf, width = Inf)

# Significance letters for the observed pairwise comparison results
# Confirm these assignments against the adjusted p-values above.
letters_c <- tibble(
  Gene = factor(rep(c("Aqp3", "Aqp3", "Slc14a1", "Slc14a1"), each = 3), levels = levels(expr_long$Gene)),
  MicrobiomeStatus = factor(rep(rep(c("Conventional", "GermFree"), 2), each = 3), levels = levels(expr_long$MicrobiomeStatus)),
  ReproductiveStatus = factor(rep(c("Control", "Pregnant", "Lactating"), 4), levels = levels(expr_long$ReproductiveStatus)),
  Letter = c("a", "b", "b", "a", "a", "b", "a", "a", "b", "a", "a", "b")
) %>% left_join(summary_c %>% select(Gene, MicrobiomeStatus, ReproductiveStatus, Max),
                by = c("Gene", "MicrobiomeStatus", "ReproductiveStatus")) %>%
  mutate(LabelPosition = Max + 0.6)

# Check that groups share a letter if and only if their adjusted p-value is >= 0.05
letter_check <- pairwise %>%
  left_join(letters_c %>% transmute(Gene, MicrobiomeStatus, group1 = as.character(ReproductiveStatus), Letter1 = Letter),
            by = c("Gene", "MicrobiomeStatus", "group1")) %>%
  left_join(letters_c %>% transmute(Gene, MicrobiomeStatus, group2 = as.character(ReproductiveStatus), Letter2 = Letter),
            by = c("Gene", "MicrobiomeStatus", "group2"))
stopifnot(nrow(letter_check) == 12, all((letter_check$Letter1 != letter_check$Letter2) == (letter_check$p.adj < 0.05)))

# Sample sizes and labels specific to each microbiome condition
# Use a common discrete axis with six unique group labels, dropping unused groups per column.
stage_labels <- c(Control = "Baseline", Pregnant = "Pregnancy", Lactating = "Nursing")
axis_c <- summary_c %>% filter(Gene == "Aqp3") %>%
  mutate(Group = paste(MicrobiomeStatus, ReproductiveStatus, sep = "_"),
         Label = paste0(stage_labels[as.character(ReproductiveStatus)], " n = ", n))
axis_levels <- axis_c$Group
axis_labels_c <- setNames(axis_c$Label, axis_c$Group)
expr_long <- expr_long %>% mutate(Group = factor(paste(MicrobiomeStatus, ReproductiveStatus, sep = "_"), levels = axis_levels))
letters_c <- letters_c %>% mutate(Group = factor(paste(MicrobiomeStatus, ReproductiveStatus, sep = "_"), levels = axis_levels))

# Visualise
edfig3c_plot <- ggplot(expr_long, aes(x = Group, y = Expression)) +
  geom_hline(yintercept = -6.91, colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_boxplot(aes(fill = Gene), outlier.shape = NA, alpha = 0.9, width = 0.6) +
  geom_beeswarm(colour = "black", size = 1.2, priority = "density") +
  geom_text(data = letters_c, aes(x = Group, y = LabelPosition, label = Letter), inherit.aes = FALSE) +
  facet_grid(Gene ~ MicrobiomeStatus, scales = "free_x", switch = "y",
             labeller = labeller(MicrobiomeStatus = c(Conventional = "Conventional female", GermFree = "Germ-free female"))) +
  scale_x_discrete(labels = axis_labels_c) +
  scale_fill_manual(values = gene_colours, guide = "none") +
  labs(x = "Reproductive stage", y = "ln(Relative gene expression)") +
  theme_bw(base_family = "Arial") +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text.y = element_text(face = "italic"),
        axis.text.x = element_text(angle = 45, hjust = 1))
print(edfig3c_plot)

# Record software versions
sessionInfo()
