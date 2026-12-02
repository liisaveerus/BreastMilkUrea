#### BEFORE YOU START ####

# Download the Source Data workbook from the published manuscript.
# Extract the data table from the corresponding figure panel worksheet
# and save it as a CSV file, excluding statistical and summary tables.
# Update the working directory and data file names in the code accordingly.
# Where sequencing data are used, these are available through the NCBI
# BioProject accession numbers provided in the Data Availability statement.

#### Extended Data Fig. 2A: Maternal microbiome perturbation ####

# Load libraries
library(phyloseq)
library(dplyr)
library(vegan)
library(ggplot2)
library(patchwork)

# Set seed
set.seed(1234)

# Load processed 16S rRNA gene sequencing data
# and corresponding sample metadata
PS <- readRDS("PHYLOSEQ OBJECT.rds")
metadata <- read.csv("METADATA.csv")

rownames(metadata) <- metadata[, 1]
sample_data(PS) <- metadata

# Subset maternal stool samples before and after antibiotic treatment
PS <- subset_samples(
  PS,
  Age == "Dam" &
    SampleType == "Feces" &
    ExtraTimePoint == "No" &
    TimePointContinuous %in% c(2, 3) &
    DamTreatment %in% c(
      "Water",
      "Neomycin",
      "Vancomycin"
    )
)

# Remove absent ASVs
PS <- prune_taxa(
  taxa_sums(PS) > 0,
  PS
)

# Check sample sizes
stopifnot(
  nsamples(PS) == 40,
  n_distinct(sample_data(PS)$AnimalID) == 20
)

print(
  table(
    sample_data(PS)$TimePointContinuous,
    sample_data(PS)$DamTreatment
  )
)

# Ordination and statistical analysis
# Function to perform PCoA and ANOSIM at each timepoint
make_pcoa_df <- function(ps_obj, timepoint_value) {
  
  # Identify samples from the selected timepoint
  meta_all <- as.data.frame(sample_data(ps_obj))
  
  selected_samples <- rownames(meta_all)[
    meta_all$TimePointContinuous == timepoint_value
  ]
  
  # Subset samples
  ps_sub <- prune_samples(
    selected_samples,
    ps_obj
  )
  
  # Remove singleton ASVs
  ps_sub <- prune_taxa(
    taxa_sums(ps_sub) > 1,
    ps_sub
  )
  
  # Check sample sizes
  stopifnot(
    nsamples(ps_sub) == 20,
    n_distinct(sample_data(ps_sub)$AnimalID) == 20,
    all(sample_sums(ps_sub) > 0)
  )
  
  # Normalise to relative abundance
  PSS <- transform_sample_counts(
    ps_sub,
    function(x) x / sum(x)
  )
  
  # Calculate binary Jaccard distances
  distance_matrix <- phyloseq::distance(
    PSS,
    method = "jaccard",
    binary = TRUE
  )
  
  # PCoA using binary Jaccard distances
  ordiPS <- ordinate(
    PSS,
    method = "PCoA",
    distance = distance_matrix
  )
  
  # Extract ordination coordinates
  coords <- as.data.frame(
    ordiPS$vectors[, 1:2]
  )
  
  colnames(coords) <- c("PCoA1", "PCoA2")
  coords$SampleID <- rownames(coords)
  
  # Extract sample metadata
  meta <- as.data.frame(sample_data(PSS))
  meta$SampleID <- rownames(meta)
  
  # Merge ordination coordinates and metadata
  df <- dplyr::left_join(
    coords,
    meta,
    by = "SampleID"
  )
  
  # Percentage of variation explained
  axis_percent <- round(
    100 * ordiPS$values$Relative_eig[1:2],
    1
  )
  
  # Align treatment metadata with distance matrix
  treatment <- meta$DamTreatment[
    match(
      attr(distance_matrix, "Labels"),
      meta$SampleID
    )
  ]
  
  stopifnot(!anyNA(treatment))
  
  # ANOSIM with binary Jaccard distances
  # and 10,000 unrestricted permutations
  anosim_res <- vegan::anosim(
    distance_matrix,
    grouping = treatment,
    permutations = 10000
  )
  
  # Calculate treatment-group centroids
  centroids <- df %>%
    group_by(DamTreatment) %>%
    summarise(
      Centroid1 = mean(PCoA1),
      Centroid2 = mean(PCoA2),
      .groups = "drop"
    )
  
  # Merge centroid coordinates
  df <- df %>%
    left_join(
      centroids,
      by = "DamTreatment"
    )
  
  # Return results
  list(
    df = df,
    centroids = centroids,
    axis_percent = axis_percent,
    anosim_res = anosim_res
  )
}

# Perform separate analyses before and after antibiotics
res_e12 <- make_pcoa_df(PS, 2)
res_e18 <- make_pcoa_df(PS, 3)

# Display percentage of variation explained
print(res_e12$axis_percent)
print(res_e18$axis_percent)

# Display ANOSIM results
print(res_e12$anosim_res)
print(res_e18$anosim_res)

# Generate statistical results table
anosim_stats <- data.frame(
  TimePoint = c(
    "Before antibiotics (E12)",
    "After antibiotics (E18)"
  ),
  N_Samples = c(
    nrow(res_e12$df),
    nrow(res_e18$df)
  ),
  N_Dams = c(
    n_distinct(res_e12$df$AnimalID),
    n_distinct(res_e18$df$AnimalID)
  ),
  R = c(
    res_e12$anosim_res$statistic,
    res_e18$anosim_res$statistic
  ),
  P = c(
    res_e12$anosim_res$signif,
    res_e18$anosim_res$signif
  ),
  Permutations = 10000
)

print(anosim_stats)

# Generate table of variation explained by PCoA axes
pcoa_stats <- data.frame(
  TimePoint = c(
    "Before antibiotics (E12)",
    "After antibiotics (E18)"
  ),
  PCoA1_Percent = c(
    res_e12$axis_percent[1],
    res_e18$axis_percent[1]
  ),
  PCoA2_Percent = c(
    res_e12$axis_percent[2],
    res_e18$axis_percent[2]
  )
)

print(pcoa_stats)

# Visualisation
# Define treatment colours
color_palette <- c(
  "Water"      = "#4dbbd5",
  "Neomycin"   = "#3C5488",
  "Vancomycin" = "#dc0000"
)

# Define treatment order
treatment_breaks <- c(
  "Water",
  "Neomycin",
  "Vancomycin"
)

# Calculate number of individual dams per treatment
treatment_n <- res_e12$df %>%
  distinct(DamTreatment, AnimalID) %>%
  count(DamTreatment, name = "n")

treatment_n_vector <- setNames(
  treatment_n$n,
  treatment_n$DamTreatment
)

# Generate legend labels
treatment_labels <- as.expression(
  lapply(
    treatment_breaks,
    function(g) {
      bquote(
        .(g)~"("*italic(n)~"="~
          .(treatment_n_vector[g])*")"
      )
    }
  )
)

# Define treatment label positions
labels_e12 <- data.frame(
  DamTreatment = c(
    "Water",
    "Neomycin",
    "Vancomycin"
  ),
  LabelX = c(-0.12, 0.13, -0.25),
  LabelY = c(0.13, -0.14, -0.035)
)

labels_e18 <- data.frame(
  DamTreatment = c(
    "Water",
    "Neomycin",
    "Vancomycin"
  ),
  LabelX = c(-0.035, -0.17, 0.43),
  LabelY = c(0.12, -0.12, 0.045)
)

# Function to generate individual PCoA plots
plot_pcoa_panel <- function(
    res,
    panel_title,
    label_positions
) {
  
  ggplot(
    res$df,
    aes(
      x = PCoA1,
      y = PCoA2,
      colour = DamTreatment
    )
  ) +
    geom_segment(
      aes(
        x = Centroid1,
        y = Centroid2,
        xend = PCoA1,
        yend = PCoA2
      ),
      linewidth = 0.5,
      show.legend = FALSE
    ) +
    geom_point(
      size = 2.2,
      alpha = 0.9
    ) +
    geom_text(
      data = label_positions,
      aes(
        x = LabelX,
        y = LabelY,
        label = DamTreatment,
        colour = DamTreatment
      ),
      inherit.aes = FALSE,
      size = 3,
      fontface = "bold",
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = color_palette,
      breaks = treatment_breaks,
      labels = treatment_labels,
      name = NULL
    ) +
    scale_x_continuous(
      breaks = scales::breaks_width(0.2),
      labels = function(x) sprintf("%.1f", x),
      expand = expansion(mult = c(0.15, 0.15))
    ) +
    scale_y_continuous(
      labels = function(x) sprintf("%.1f", x),
      expand = expansion(mult = c(0.08, 0.08))
    ) +
    labs(
      title = panel_title,
      x = paste0(
        "PCoA1 ",
        sprintf("%.1f", res$axis_percent[1]),
        "% (Jaccard)"
      ),
      y = paste0(
        "PCoA2 ",
        sprintf("%.1f", res$axis_percent[2]),
        "% (Jaccard)"
      )
    ) +
    theme_classic() +
    theme(
      text = element_text(size = 8),
      plot.title = element_text(
        size = 10,
        hjust = 0.5,
        face = "bold"
      ),
      axis.title = element_text(size = 8),
      axis.text.x = element_text(
        size = 7,
        colour = "black"
      ),
      axis.text.y = element_text(
        size = 7,
        colour = "black"
      ),
      axis.line = element_line(
        colour = "black",
        linewidth = 0.4
      ),
      axis.ticks = element_line(
        linewidth = 0.4
      ),
      legend.position = "top",
      legend.text = element_text(size = 7),
      legend.key.size = grid::unit(3, "mm"),
      legend.spacing.x = grid::unit(1, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = grid::unit(1, "mm"),
      plot.margin = margin(3, 3, 3, 3, unit = "pt")
    )
}

# Generate PCoA panels
p_e12 <- plot_pcoa_panel(
  res_e12,
  "Before antibiotics (E12)",
  labels_e12
)

p_e18 <- plot_pcoa_panel(
  res_e18,
  "After antibiotics (E18)",
  labels_e18
)

# Combine plots with shared legend
p <- (p_e12 + p_e18) +
  plot_layout(
    ncol = 2,
    guides = "collect"
  ) &
  theme(
    legend.position = "top"
  )

# Display figure
print(p)

# Save figure
ggsave(
  filename = "Extended Data Fig. 2A.pdf",
  plot = p,
  width = 6,
  height = 3,
  units = "in",
  dpi = 600,
  device = cairo_pdf
)

# Source Data
# Extract individual ordination coordinates
source_data <- bind_rows(
  res_e12$df %>%
    mutate(TimePointLabel = "Before antibiotics (E12)"),
  res_e18$df %>%
    mutate(TimePointLabel = "After antibiotics (E18)")
) %>%
  dplyr::select(
    SampleID,
    MouseID = AnimalID,
    DamTreatment,
    TimePoint = TimePointLabel,
    PCoA1,
    PCoA2
  )

# Check sample sizes and completeness
stopifnot(
  nrow(source_data) == 40,
  n_distinct(source_data$SampleID) == 40,
  n_distinct(source_data$MouseID) == 20,
  !anyNA(source_data)
)

print(as.data.frame(source_data))

# Export statistical results
write.csv(
  anosim_stats,
  "Extended Data Fig. 2A_ANOSIM.csv",
  row.names = FALSE
)

# Export ordination coordinates
write.csv(
  source_data,
  "Extended Data Fig. 2A_PCoA Coordinates.csv",
  row.names = FALSE
)

# Export percentage of variation explained
write.csv(
  pcoa_stats,
  "Extended Data Fig. 2A_PCoA Axis Percentages.csv",
  row.names = FALSE
)



#### Extended Data Fig. 2B: Ureabiome genera following maternal antibiotic treatment ####
# Load libraries
library(phyloseq)
library(dplyr)
library(ggplot2)
library(lme4)

set.seed(1234)

# Load the processed 16S rRNA gene sequencing data
# and corresponding sample metadata
PS <- readRDS("PHYLOSEQ OBJECT.rds")
metadata <- read.csv("METADATA.csv")

rownames(metadata) <- metadata[, 1]
sample_data(PS) <- metadata

# Subset maternal stool samples
PS <- subset_samples(
  PS,
  Age == "Dam" &
    SampleType == "Feces" &
    ExtraTimePoint == "No" &
    TimePointContinuous %in% c(2, 3, 4, 5) &
    DamTreatment %in% c(
      "Water",
      "Neomycin",
      "Vancomycin"
    )
)

# Remove taxa absent from the retained samples
PS <- prune_taxa(taxa_sums(PS) > 0, PS)

# Agglomerate at genus level
Genus_PS <- tax_glom(
  PS,
  taxrank = "Genus",
  NArm = TRUE
)

# Convert to relative abundance
stopifnot(all(sample_sums(Genus_PS) > 0))

PSS <- transform_sample_counts(
  Genus_PS,
  function(x) x / sum(x)
)

# Candidate ureabiome genera
ureabiome_taxa <- c(
  "Bifidobacterium",
  "Blautia",
  "Collinsella",
  "Escherichia-Shigella",
  "Klebsiella",
  "Lactobacillus",
  "Ruminococcus",
  "Staphylococcus",
  "Streptococcus"
)

# Prepare genus-level relative abundance data
urea_df <- psmelt(PSS) %>%
  filter(Genus %in% ureabiome_taxa) %>%
  group_by(
    Sample,
    SampleID,
    AnimalID,
    DamTreatment,
    TimePointContinuous,
    Genus
  ) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop"
  ) %>%
  mutate(
    TimePoint = factor(
      TimePointContinuous,
      levels = c(2, 3, 4, 5)
    ),
    DamTreatment = factor(
      DamTreatment,
      levels = c(
        "Water",
        "Neomycin",
        "Vancomycin"
      )
    )
  )

# Identify detected candidate ureabiome genera
present_taxa <- urea_df %>%
  group_by(Genus) %>%
  summarise(
    Detected = any(Abundance > 0),
    .groups = "drop"
  ) %>%
  filter(Detected) %>%
  pull(Genus)

# Check sample sizes and data completeness
stopifnot(
  n_distinct(urea_df$SampleID) == 72,
  n_distinct(urea_df$AnimalID) == 20,
  length(present_taxa) == 7,
  !anyNA(urea_df$Abundance),
  !anyNA(urea_df$AnimalID),
  !anyNA(urea_df$TimePoint),
  !anyNA(urea_df$DamTreatment),
  !anyDuplicated(
    urea_df[, c("Genus", "AnimalID", "TimePoint")]
  ),
  all(urea_df$Abundance >= 0),
  all(urea_df$Abundance <= 1)
)

# Sample sizes per treatment and timepoint
sample_sizes <- urea_df %>%
  distinct(
    SampleID,
    AnimalID,
    DamTreatment,
    TimePoint
  ) %>%
  group_by(DamTreatment, TimePoint) %>%
  summarise(
    N_Samples = n_distinct(SampleID),
    N_Dams = n_distinct(AnimalID),
    .groups = "drop"
  )

print(sample_sizes)

# Statistical analysis
# Test treatment-by-timepoint interactions
# using linear mixed-effects models
results <- lapply(
  present_taxa,
  function(g) {
    
    df <- urea_df %>%
      filter(Genus == g) %>%
      droplevels()
    
    # Full model
    fit.full <- lmer(
      asin(sqrt(Abundance)) ~
        DamTreatment * TimePoint +
        (1 | AnimalID),
      data = df,
      REML = FALSE
    )
    
    # Reduced model
    fit.reduced <- lmer(
      asin(sqrt(Abundance)) ~
        DamTreatment +
        TimePoint +
        (1 | AnimalID),
      data = df,
      REML = FALSE
    )
    
    # Likelihood ratio test
    test <- anova(
      fit.reduced,
      fit.full
    )
    
    data.frame(
      Genus = g,
      N_Samples = n_distinct(df$SampleID),
      N_Dams = n_distinct(df$AnimalID),
      ChiSquare = test$Chisq[2],
      df = test$Df[2],
      P = test$`Pr(>Chisq)`[2],
      Singular_Full = isSingular(fit.full),
      Singular_Reduced = isSingular(fit.reduced)
    )
  }
) %>%
  bind_rows() %>%
  mutate(
    Padj = p.adjust(P, method = "BH")
  ) %>%
  arrange(Padj)

# Display statistical results
print(results)

# Identify significant genera
significant_taxa <- results %>%
  filter(Padj < 0.05) %>%
  pull(Genus)

print(significant_taxa)

# Summary statistics
# Retain significant genera for visualisation
plot_df <- urea_df %>%
  filter(Genus %in% significant_taxa)

# Mean relative abundances and 95% confidence intervals
summary_stats <- plot_df %>%
  group_by(
    Genus,
    DamTreatment,
    TimePointContinuous
  ) %>%
  summarise(
    n = n(),
    MeanRelativeAbundance = mean(Abundance),
    SEM = sd(Abundance) / sqrt(n),
    Lower95CI = MeanRelativeAbundance -
      qt(0.975, df = n - 1) * SEM,
    Upper95CI = MeanRelativeAbundance +
      qt(0.975, df = n - 1) * SEM,
    .groups = "drop"
  ) %>%
  mutate(
    TimePoint = dplyr::recode(
      as.character(TimePointContinuous),
      "2" = "Pre-gestational gavage",
      "3" = "Post-gestational gavage",
      "4" = "Lactating on P7",
      "5" = "Lactating on P19"
    )
  ) %>%
  dplyr::select(
    Genus,
    DamTreatment,
    TimePoint,
    n,
    MeanRelativeAbundance,
    Lower95CI,
    Upper95CI
  )

print(summary_stats, n = Inf)

# Visualisation
# Format genus labels
genus_labels <- setNames(
  paste0(
    "italic(\"",
    significant_taxa,
    "\")"
  ),
  significant_taxa
)

# Number of individual dams per treatment group
treatment_n <- plot_df %>%
  distinct(DamTreatment, AnimalID) %>%
  count(DamTreatment, name = "n")

# Treatment order
treatment_breaks <- c(
  "Water",
  "Neomycin",
  "Vancomycin"
)

treatment_n_vector <- setNames(
  treatment_n$n,
  treatment_n$DamTreatment
)

# Generate treatment labels with sample sizes
treatment_labels <- as.expression(
  lapply(
    treatment_breaks,
    function(g) {
      bquote(
        .(g)~"("*italic(n)~"="~
          .(treatment_n_vector[g])*")"
      )
    }
  )
)

# Define colours
color_palette <- c(
  "Water"      = "#4dbbd5",
  "Neomycin"   = "#3C5488",
  "Vancomycin" = "#dc0000"
)

# Generate LOESS curves and 95% confidence bands
p <- ggplot(
  plot_df,
  aes(
    x = TimePointContinuous,
    y = Abundance,
    colour = DamTreatment,
    fill = DamTreatment
  )
) +
  geom_smooth(
    method = "loess",
    formula = y ~ x,
    se = TRUE,
    level = 0.95,
    alpha = 0.2
  ) +
  facet_wrap(
    ~ Genus,
    scales = "free_y",
    labeller = as_labeller(
      genus_labels,
      label_parsed
    )
  ) +
  scale_colour_manual(
    values = color_palette,
    breaks = treatment_breaks,
    labels = treatment_labels,
    name = NULL
  ) +
  scale_fill_manual(
    values = color_palette,
    breaks = treatment_breaks,
    labels = treatment_labels,
    name = NULL
  ) +
  scale_x_continuous(
    breaks = c(2, 3, 4, 5),
    labels = c(
      "Pre-\ngestational\ngavage",
      "Post-\ngestational\ngavage",
      "Lactating\non P7",
      "Lactating\non P19"
    )
  ) +
  coord_cartesian(
    ylim = c(0, NA)
  ) +
  labs(
    x = "Experimental time point",
    y = "Relative abundance"
  ) +
  theme_bw() +
  theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(
      colour = "black"
    ),
    text = element_text(size = 8),
    axis.title = element_text(size = 8),
    axis.text.x = element_text(
      size = 6,
      angle = 0,
      hjust = 0.5,
      vjust = 1
    ),
    axis.text.y = element_text(size = 7),
    strip.text = element_text(size = 8),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    legend.key.size = grid::unit(3, "mm"),
    legend.spacing.x = grid::unit(1, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(1, "mm"),
    panel.spacing = grid::unit(2, "mm"),
    plot.margin = margin(3, 3, 3, 3, unit = "pt")
  )

print(p)

# Save figure as PDF
ggsave(
  filename = "Extended Data Fig. 2B.pdf",
  plot = p,
  width = 3,
  height = 3,
  units = "in",
  dpi = 600,
  device = cairo_pdf
)


#### Extended Data Fig. 2C: Statistical analysis ####
# Load libraries
library(dplyr)

# Load data
data <- read.csv("SOURCE DATA.csv")

# Check sample sizes and data completeness
stopifnot(
  nrow(data) == 37,
  n_distinct(data$MouseID) == 37,
  !anyNA(data$Serum_Urea_mgperdL),
  !anyNA(data$Milk_Urea_mgperdL)
)

# Check sample sizes per lactation stage and microbiome status
print(table(data$PupAgeCategory, data$MicrobiomeStatus))

# Assess normality
shapiro.test(data$Serum_Urea_mgperdL)
shapiro.test(data$Milk_Urea_mgperdL)

# Two-sided Spearman rank correlation
cor_result <- cor.test(
  data$Serum_Urea_mgperdL,
  data$Milk_Urea_mgperdL,
  method = "spearman",
  alternative = "two.sided",
  exact = FALSE
)

print(cor_result)

# Generate correlation statistics table
cor_stats <- data.frame(
  Comparison = "Serum vs. milk urea",
  n = nrow(data),
  Rho = unname(cor_result$estimate),
  S = unname(cor_result$statistic),
  P = cor_result$p.value
)

print(cor_stats)

# Linear regression for visualisation
lm_result <- lm(
  Milk_Urea_mgperdL ~ Serum_Urea_mgperdL,
  data = data
)

# Extract regression coefficients and 95% confidence intervals
lm_coefficients <- summary(lm_result)$coefficients
lm_ci <- confint(lm_result, level = 0.95)

lm_stats <- data.frame(
  Term = c("Intercept", "Serum_Urea_mgperdL"),
  Estimate = lm_coefficients[, "Estimate"],
  SE = lm_coefficients[, "Std. Error"],
  CI_Lower = lm_ci[, 1],
  CI_Upper = lm_ci[, 2],
  row.names = NULL
)

print(lm_stats)

# Export statistical tables
write.csv(
  cor_stats,
  "Extended Data Fig. 2C_Spearman Correlation.csv",
  row.names = FALSE
)

write.csv(
  lm_stats,
  "Extended Data Fig. 2C_Linear Regression.csv",
  row.names = FALSE
)

# Visualisation
# Load libraries
library(ggplot2)

# Order the lactation stages
data$PupAgeCategory <- factor(
  data$PupAgeCategory,
  levels = c("1VeryEarly", "2Early", "3Peak", "4Weaning")
)

# Define colours
color_palette <- c(
  "1VeryEarly" = "#4dbbd5",
  "2Early"     = "#dc0000",
  "3Peak"      = "#00a087",
  "4Weaning"   = "#3C5488"
)

# Define point shapes
# Filled circles: conventional mice
# Open circles: germ-free mice
shape_palette <- c(
  "1VeryEarly" = 16,
  "2Early"     = 16,
  "3Peak"      = 1,
  "4Weaning"   = 16
)

# Calculate sample sizes
n_values <- table(data$PupAgeCategory)

# Generate legend labels
legend_labels <- c(
  "1VeryEarly" = paste0("P1 (n = ", n_values["1VeryEarly"], ")"),
  "2Early"     = paste0("P7 (n = ", n_values["2Early"], ")"),
  "3Peak"      = paste0("P10–15 (n = ", n_values["3Peak"], ")"),
  "4Weaning"   = paste0("P19 (n = ", n_values["4Weaning"], ")")
)

# Generate scatter plot
p <- ggplot(
  data,
  aes(
    x = Serum_Urea_mgperdL,
    y = Milk_Urea_mgperdL
  )
) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    level = 0.95,
    colour = "black",
    fill = "grey70",
    alpha = 0.6,
    linewidth = 0.8
  ) +
  geom_point(
    aes(
      colour = PupAgeCategory,
      shape = PupAgeCategory
    ),
    size = 3,
    alpha = 0.6,
    stroke = 1
  ) +
  scale_colour_manual(
    values = color_palette,
    labels = legend_labels,
    name = NULL
  ) +
  scale_shape_manual(
    values = shape_palette,
    labels = legend_labels,
    name = NULL
  ) +
  scale_x_continuous(
    breaks = c(0, 5, 10, 15)
  ) +
  scale_y_continuous(
    breaks = c(0, 5, 10, 15)
  ) +
  coord_cartesian(
    xlim = c(0, 17),
    ylim = c(0, 16)
  ) +
  labs(
    x = "Serum urea (mg/dL)",
    y = "Milk urea (mg/dL)"
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(alpha = 1, size = 4)
    )
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12, colour = "black"),
    axis.line = element_line(colour = "black"),
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_rect(
      fill = "white",
      colour = "black"
    ),
    legend.key = element_blank(),
    legend.text = element_text(size = 11),
    legend.title = element_blank()
  )

# Display figure
print(p)

# Save figure
ggsave(
  "Extended Data Fig. 2C.pdf",
  plot = p,
  width = 4,
  height = 4,
  units = "in"
)