#### BEFORE YOU START ####

# Download the Source Data workbook from the published manuscript.
# Extract the data table from the corresponding figure panel worksheet
# and save it as a CSV file, excluding statistical and summary tables.
# Update the working directory and data file names in the code accordingly.
# Where sequencing data are used, these are available through the NCBI
# BioProject accession numbers provided in the Data Availability statement.

#### Fig. 4A: Maternal stool microbiota across pregnancy and early postpartum ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)
library(vegan)

# Load the processed phyloseq object
# Replace the placeholder with the .rds file downloaded from the repository
# specified in the Data Availability statement
ps <- readRDS("REPOSITORY DATA.rds")

# Define collection timepoints
timepoints <- c(
  "1FirstTrimester",
  "2SecondTrimester",
  "3ThirdTrimester",
  "4Postnatal1_1to6M"
)

# Subset maternal stool samples
ps.maternal <- subset_samples(
  ps,
  Host == "Mother" &
    Biospecimen_Type == "Human_Stool" &
    Collection_Timepoint %in% timepoints
)

# Confirm sample sizes
table(sample_data(ps.maternal)$Collection_Timepoint)

stopifnot(
  nsamples(ps.maternal) == 174,
  length(unique(sample_data(ps.maternal)$Lab_ID)) == 63,
  all(
    as.integer(table(factor(
      sample_data(ps.maternal)$Collection_Timepoint,
      levels = timepoints
    ))) == c(14, 34, 63, 63)
  )
)

# Remove singleton ASVs after subsetting
ps.maternal <- prune_taxa(
  taxa_sums(ps.maternal) > 1,
  ps.maternal
)

# Normalize to proportions at ASV level
ps.rel <- transform_sample_counts(
  ps.maternal,
  function(x) x / sum(x)
)

# Agglomerate to genus level for visualization
ps.genus <- tax_glom(
  ps.rel,
  taxrank = "Genus",
  NArm = FALSE
)

tax_table(ps.genus)[
  is.na(tax_table(ps.genus)[, "Genus"]),
  "Genus"
] <- "Unknown"

# Prepare plotting data
genus.df <- psmelt(ps.genus)

genus.df$Collection_Timepoint <- factor(
  genus.df$Collection_Timepoint,
  levels = timepoints
)

# Select the top 10 genera overall
top.overall <- genus.df %>%
  group_by(Genus) %>%
  summarise(
    MeanAbundance = mean(Abundance),
    .groups = "drop"
  ) %>%
  slice_max(
    MeanAbundance,
    n = 10,
    with_ties = FALSE
  ) %>%
  pull(Genus)

# Select the top 10 genera at each collection timepoint
top.timepoint <- genus.df %>%
  group_by(Collection_Timepoint, Genus) %>%
  summarise(
    MeanAbundance = mean(Abundance),
    .groups = "drop"
  ) %>%
  group_by(Collection_Timepoint) %>%
  slice_max(
    MeanAbundance,
    n = 10,
    with_ties = FALSE
  ) %>%
  pull(Genus)

# Combine selected genera
genera.to.plot <- union(
  top.overall,
  top.timepoint
)

# Calculate mean relative abundances
# Genera not selected for visualization are grouped as "Other"
plot.df <- genus.df %>%
  mutate(
    Genus_plot = if_else(
      Genus %in% genera.to.plot,
      Genus,
      "Other"
    )
  ) %>%
  group_by(
    Sample,
    Collection_Timepoint,
    Genus_plot
  ) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop"
  ) %>%
  group_by(
    Collection_Timepoint,
    Genus_plot
  ) %>%
  summarise(
    MeanAbundance = mean(Abundance),
    .groups = "drop"
  )

# Order genera by mean relative abundance across timepoints
genus.order <- plot.df %>%
  filter(Genus_plot != "Other") %>%
  group_by(Genus_plot) %>%
  summarise(
    MeanAbundance = mean(MeanAbundance),
    .groups = "drop"
  ) %>%
  arrange(desc(MeanAbundance)) %>%
  pull(Genus_plot)

plot.df$Genus_plot <- factor(
  plot.df$Genus_plot,
  levels = c(genus.order, "Other")
)

plot.df$Timepoint <- as.numeric(
  plot.df$Collection_Timepoint
)

# Set colours
genus.colours <- c(
  "#0072B2", "#D55E00", "#009E73", "#CC79A7",
  "#E69F00", "#56B4E9", "#882255", "#44AA99",
  "#332288", "#AA4499", "#117733", "#999933",
  "#661100", "#6699CC", "#DDCC77", "#CC6677",
  "#000000"
)

stopifnot(length(genus.order) <= length(genus.colours))

genus.colours <- c(
  setNames(
    genus.colours[seq_along(genus.order)],
    genus.order
  ),
  "Other" = "#000000"
)

# Calculate genus label positions
label.df <- plot.df %>%
  filter(Timepoint == 4) %>%
  arrange(desc(as.integer(Genus_plot))) %>%
  mutate(
    ymax = cumsum(MeanAbundance),
    ymin = lag(ymax, default = 0),
    y = (ymin + ymax) / 2
  )

# Plot mean genus-level relative abundances
p <- ggplot(
  plot.df,
  aes(
    x = Timepoint,
    y = MeanAbundance,
    stratum = Genus_plot,
    alluvium = Genus_plot,
    fill = Genus_plot
  )
) +
  geom_alluvium(
    alpha = 0.4,
    color = NA,
    curve_type = "sine"
  ) +
  geom_stratum(
    width = 0.25,
    color = NA
  ) +
  geom_text(
    data = label.df,
    aes(
      x = 4.18,
      y = y,
      label = Genus_plot
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3
  ) +
  scale_fill_manual(
    values = genus.colours
  ) +
  scale_x_continuous(
    breaks = 1:4,
    labels = c(
      "Trimester 1\n(n = 14)",
      "Trimester 2\n(n = 34)",
      "Trimester 3\n(n = 63)",
      "4–20 w postpartum\n(n = 63)"
    ),
    limits = c(0.8, 5),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  labs(
    x = "Collection timepoint",
    y = "Mean relative abundance"
  ) +
  guides(fill = "none") +
  coord_cartesian(
    clip = "off"
  ) +
  theme_classic(
    base_family = "sans"
  ) +
  theme(
    text = element_text(size = 20),
    axis.text = element_text(
      size = 20,
      color = "black"
    ),
    axis.title = element_text(size = 20),
    plot.margin = margin(10, 160, 10, 10)
  )

print(p)

# Extract mean relative abundances displayed in Fig. 4a
# Values are expressed as proportions (0–1)
source.plot.mean <- plot.df %>%
  arrange(Genus_plot) %>%
  transmute(
    Genus = Genus_plot,
    Collection_Timepoint,
    MeanRelativeAbundance = MeanAbundance
  ) %>%
  pivot_wider(
    names_from = Collection_Timepoint,
    values_from = MeanRelativeAbundance
  ) %>%
  dplyr::select(
    Genus,
    all_of(timepoints)
  )

# Confirm that mean relative abundances sum to 1
colSums(source.plot.mean[, -1])

# Extract individual genus-level relative abundances
# Values are expressed as proportions (0–1)
source.abundance <- genus.df %>%
  group_by(
    Sample,
    Lab_ID,
    Collection_Timepoint,
    Genus
  ) %>%
  summarise(
    RelativeAbundance = sum(Abundance),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = Genus,
    values_from = RelativeAbundance,
    values_fill = 0
  ) %>%
  arrange(Collection_Timepoint, Lab_ID)

# Prepare metadata for ASV-level statistical analysis
meta <- data.frame(
  Collection_Timepoint = factor(
    sample_data(ps.rel)$Collection_Timepoint,
    levels = timepoints
  ),
  Lab_ID = factor(
    sample_data(ps.rel)$Lab_ID
  ),
  row.names = sample_names(ps.rel)
)

# Calculate ASV-level Bray-Curtis dissimilarities
bray <- phyloseq::distance(
  ps.rel,
  method = "bray"
)

# Match metadata to the dissimilarity matrix
meta <- meta[
  attr(bray, "Labels"),
  ,
  drop = FALSE
]

# Restrict permutations within mothers to account for repeated sampling
perm <- permute::how(
  nperm = 9999,
  blocks = meta$Lab_ID
)

# Omnibus PERMANOVA
set.seed(1234)

omnibus <- adonis2(
  bray ~ Collection_Timepoint,
  data = meta,
  permutations = perm
)

omnibus

# Extract omnibus PERMANOVA results
omnibus.results <- data.frame(
  Test = "Omnibus PERMANOVA",
  N_Mothers = nlevels(meta$Lab_ID),
  N_Samples = nrow(meta),
  Numerator_df = omnibus$Df[1],
  Denominator_df = omnibus$Df[2],
  Model_SS = omnibus$SumOfSqs[1],
  Residual_SS = omnibus$SumOfSqs[2],
  F = omnibus$F[1],
  R2 = omnibus$R2[1],
  P = omnibus$`Pr(>F)`[1],
  N_Permutations = length(attr(omnibus, "F.perm"))
)

# Test homogeneity of multivariate dispersion (PERMDISP)
disp <- betadisper(
  bray,
  meta$Collection_Timepoint
)

set.seed(1234)

disp.test <- permutest(
  disp,
  permutations = perm
)

disp.test

# Extract PERMDISP results
disp.results <- data.frame(
  Test = "PERMDISP",
  N_Mothers = nlevels(meta$Lab_ID),
  N_Samples = nrow(meta),
  Numerator_df = disp.test$tab[1, "Df"],
  Denominator_df = disp.test$tab[2, "Df"],
  Model_SS = disp.test$tab[1, "Sum Sq"],
  Residual_SS = disp.test$tab[2, "Sum Sq"],
  F = disp.test$tab[1, "F"],
  P = disp.test$tab[1, "Pr(>F)"],
  N_Permutations = disp.test$tab[1, "N.Perm"]
)

# Pairwise PERMANOVA
# Permutations are restricted within mothers for each comparison
pairs <- combn(
  levels(meta$Collection_Timepoint),
  2,
  simplify = FALSE
)

pairwise.results <- data.frame()

for (pair in pairs) {
  
  keep <- meta$Collection_Timepoint %in% pair
  
  meta.pair <- droplevels(
    meta[keep, , drop = FALSE]
  )
  
  bray.pair <- as.dist(
    as.matrix(bray)[
      rownames(meta.pair),
      rownames(meta.pair)
    ]
  )
  
  perm.pair <- permute::how(
    nperm = 9999,
    blocks = meta.pair$Lab_ID
  )
  
  set.seed(1234)
  
  result <- adonis2(
    bray.pair ~ Collection_Timepoint,
    data = meta.pair,
    permutations = perm.pair
  )
  
  pairwise.results <- bind_rows(
    pairwise.results,
    data.frame(
      Test = "Pairwise PERMANOVA",
      Comparison = paste(pair, collapse = " vs "),
      N_Mothers = nlevels(meta.pair$Lab_ID),
      N_Samples = nrow(meta.pair),
      N_Paired_Mothers = sum(table(meta.pair$Lab_ID) == 2),
      Numerator_df = result$Df[1],
      Denominator_df = result$Df[2],
      Model_SS = result$SumOfSqs[1],
      Residual_SS = result$SumOfSqs[2],
      F = result$F[1],
      R2 = result$R2[1],
      P = result$`Pr(>F)`[1],
      N_Permutations = length(attr(result, "F.perm"))
    )
  )
}

# Benjamini-Hochberg FDR correction across six pairwise comparisons
pairwise.results <- pairwise.results %>%
  mutate(
    P_BH = p.adjust(
      P,
      method = "BH"
    )
  )

# Display statistical results
omnibus.results
disp.results
pairwise.results

# Extract the ASV-level Bray-Curtis dissimilarity matrix
source.bray <- data.frame(
  Sample = rownames(as.matrix(bray)),
  as.matrix(bray),
  check.names = FALSE
)

# Extract metadata used for statistical analysis
source.meta <- data.frame(
  Sample = rownames(meta),
  meta,
  row.names = NULL
)



#### Fig. 4B: Infant stool across postpartum age windows ####
# Clean working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)
library(vegan)

# Load the processed phyloseq object
# Replace the placeholder with the .rds file downloaded from the repository
# specified in the Data Availability statement
ps <- readRDS("REPOSITORY DATA.rds")

# Define infant age groups
agegroup.order <- c(
  "4toLessThan8Weeks",
  "8toLessThan12Weeks",
  "12plusWeeks"
)

agegroup.names <- c(
  "4toLessThan8Weeks" = "4–<8 wk",
  "8toLessThan12Weeks" = "8–<12 wk",
  "12plusWeeks" = "≥12 wk"
)

# Retain all available infant stool samples
ps.infant <- subset_samples(
  ps,
  Host == "Infant" &
    Biospecimen_Type == "Human_Stool" &
    Collection_Timepoint == "4Postnatal1_1to6M"
)

# Assign infant age groups
sample_data(ps.infant)$InfantAgeGroup <- cut(
  sample_data(ps.infant)$InfantAgeinWeeks,
  breaks = c(4, 8, 12, Inf),
  right = FALSE,
  labels = agegroup.order
)

sample_data(ps.infant)$InfantAgeGroup <- factor(
  sample_data(ps.infant)$InfantAgeGroup,
  levels = agegroup.order
)

# Remove singleton ASVs after subsetting
ps.infant <- prune_taxa(
  taxa_sums(ps.infant) > 1,
  ps.infant
)

# Confirm sample sizes
sample.counts <- data.frame(sample_data(ps.infant)) %>%
  count(
    InfantAgeGroup,
    name = "n"
  ) %>%
  mutate(
    InfantAgeGroup = factor(
      InfantAgeGroup,
      levels = agegroup.order
    )
  ) %>%
  arrange(InfantAgeGroup)

sample.counts

stopifnot(
  nsamples(ps.infant) == 63,
  length(unique(sample_data(ps.infant)$FamilyUnit_ID)) == 63,
  all(sample.counts$n == c(18, 26, 19))
)

# Normalize to proportions at ASV level
ps.rel <- transform_sample_counts(
  ps.infant,
  function(x) x / sum(x)
)

# Agglomerate to genus level for visualization
ps.genus <- tax_glom(
  ps.rel,
  taxrank = "Genus",
  NArm = FALSE
)

tax_table(ps.genus)[
  is.na(tax_table(ps.genus)[, "Genus"]),
  "Genus"
] <- "Unknown"

# Prepare plotting data
genus.df <- psmelt(ps.genus)

genus.df$InfantAgeGroup <- factor(
  genus.df$InfantAgeGroup,
  levels = agegroup.order
)

# Calculate mean genus abundance by age group
agegroup.genus <- genus.df %>%
  group_by(
    InfantAgeGroup,
    Genus
  ) %>%
  summarise(
    MeanAbundance = mean(Abundance),
    .groups = "drop"
  )

# Select the top 10 genera based on mean abundance across age groups
top.overall <- agegroup.genus %>%
  group_by(Genus) %>%
  summarise(
    MeanAbundance = mean(MeanAbundance),
    .groups = "drop"
  ) %>%
  slice_max(
    MeanAbundance,
    n = 10,
    with_ties = FALSE
  ) %>%
  pull(Genus)

# Select the top 10 genera within each age group
top.agegroup <- agegroup.genus %>%
  group_by(InfantAgeGroup) %>%
  slice_max(
    MeanAbundance,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  pull(Genus)

# Combine selected genera
genera.to.plot <- union(
  top.overall,
  top.agegroup
)

genera.to.plot

# Calculate mean relative abundances
# Genera not selected for visualization are grouped as "Other"
plot.df <- genus.df %>%
  mutate(
    Genus_plot = if_else(
      Genus %in% genera.to.plot,
      Genus,
      "Other"
    )
  ) %>%
  group_by(
    Sample,
    InfantAgeGroup,
    Genus_plot
  ) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop"
  ) %>%
  group_by(
    InfantAgeGroup,
    Genus_plot
  ) %>%
  summarise(
    MeanAbundance = mean(Abundance),
    .groups = "drop"
  )

# Order genera by mean relative abundance across age groups
genus.order <- plot.df %>%
  filter(Genus_plot != "Other") %>%
  group_by(Genus_plot) %>%
  summarise(
    MeanAbundance = mean(MeanAbundance),
    .groups = "drop"
  ) %>%
  arrange(desc(MeanAbundance)) %>%
  pull(Genus_plot)

plot.df$Genus_plot <- factor(
  plot.df$Genus_plot,
  levels = c(genus.order, "Other")
)

plot.df$Timepoint <- as.numeric(
  plot.df$InfantAgeGroup
)

# Set colours for genera displayed in Fig. 4a
maternal.colours <- c(
  "Blautia" = "#0072B2",
  "Bacteroides" = "#D55E00",
  "Faecalibacterium" = "#009E73",
  "Bifidobacterium" = "#CC79A7",
  "Agathobacter" = "#E69F00",
  "Ruminococcus" = "#56B4E9",
  "Fusicatenibacter" = "#882255",
  "Gemmiger" = "#44AA99",
  "Anaerostipes" = "#332288",
  "Anaerobutyricum" = "#AA4499",
  "Mediterraneibacter" = "#117733",
  "Romboutsia" = "#999933",
  "Segatella" = "#661100",
  "Alistipes" = "#6699CC",
  "Klebsiella" = "#DDCC77"
)

# Set colours for genera displayed only in Fig. 4b
infant.colours <- c(
  "Streptococcus" = "#FF1744",
  "Escherichia-Shigella" = "#651FFF",
  "Clostridium" = "#00E676",
  "Veillonella" = "#00B8D4",
  "Parabacteroides" = "#795548",
  "Enterococcus" = "#FF4081",
  "Thomasclavelia" = "#FFD600",
  "[Ruminococcus] gnavus group" = "#AEEA00",
  "Akkermansia" = "#FF6F61",
  "Staphylococcus" = "#004D40"
)

# Confirm that additional colours are unique
stopifnot(
  !any(duplicated(infant.colours)),
  length(
    intersect(
      unname(infant.colours),
      unname(maternal.colours)
    )
  ) == 0
)

genus.colours <- c(
  maternal.colours,
  infant.colours,
  "Other" = "#000000"
)

# Confirm that every plotted genus has an assigned colour
stopifnot(
  all(
    levels(plot.df$Genus_plot) %in%
      names(genus.colours)
  )
)

# Display final plotted genera and colours
genus.colours[
  levels(plot.df$Genus_plot)
]

# Prepare x-axis labels
x.labels <- paste0(
  agegroup.names[agegroup.order],
  "\n(n = ",
  sample.counts$n[
    match(
      agegroup.order,
      as.character(sample.counts$InfantAgeGroup)
    )
  ],
  ")"
)

# Calculate genus label positions
label.df <- plot.df %>%
  filter(Timepoint == 3) %>%
  arrange(desc(as.integer(Genus_plot))) %>%
  mutate(
    ymax = cumsum(MeanAbundance),
    ymin = lag(ymax, default = 0),
    y = (ymin + ymax) / 2
  )

# Plot mean genus-level relative abundances
p <- ggplot(
  plot.df,
  aes(
    x = Timepoint,
    y = MeanAbundance,
    stratum = Genus_plot,
    alluvium = Genus_plot,
    fill = Genus_plot
  )
) +
  geom_alluvium(
    alpha = 0.4,
    color = NA,
    curve_type = "sine"
  ) +
  geom_stratum(
    width = 0.25,
    color = NA
  ) +
  geom_text(
    data = label.df,
    aes(
      x = 3.18,
      y = y,
      label = Genus_plot
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3,
    color = "black"
  ) +
  scale_fill_manual(
    values = genus.colours
  ) +
  scale_x_continuous(
    breaks = 1:3,
    labels = x.labels,
    limits = c(0.8, 4.7),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  labs(
    x = "Infant age at stool collection",
    y = "Mean relative abundance"
  ) +
  guides(fill = "none") +
  coord_cartesian(
    clip = "off"
  ) +
  theme_classic(
    base_family = "sans"
  ) +
  theme(
    text = element_text(size = 20),
    axis.text = element_text(
      size = 20,
      color = "black"
    ),
    axis.title = element_text(size = 20),
    plot.margin = margin(10, 220, 10, 10)
  )

print(p)

# Extract mean relative abundances displayed in Fig. 4b
# Values are expressed as proportions (0–1)
source.plot.mean <- plot.df %>%
  arrange(Genus_plot) %>%
  transmute(
    Genus = Genus_plot,
    InfantAgeGroup,
    MeanRelativeAbundance = MeanAbundance
  ) %>%
  pivot_wider(
    names_from = InfantAgeGroup,
    values_from = MeanRelativeAbundance
  ) %>%
  dplyr::select(
    Genus,
    all_of(agegroup.order)
  )

# Confirm that mean relative abundances sum to 1
colSums(source.plot.mean[, -1])

# Extract individual genus-level relative abundances
# Values are expressed as proportions (0–1)
source.abundance <- genus.df %>%
  group_by(
    Sample,
    FamilyUnit_ID,
    InfantAgeGroup,
    Genus
  ) %>%
  summarise(
    RelativeAbundance = sum(Abundance),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = Genus,
    values_from = RelativeAbundance,
    values_fill = 0
  ) %>%
  arrange(InfantAgeGroup, FamilyUnit_ID)

# Prepare metadata for ASV-level statistical analysis
meta <- data.frame(
  sample_data(ps.rel)
) %>%
  tibble::rownames_to_column("Sample") %>%
  transmute(
    Sample,
    InfantAgeGroup = factor(
      InfantAgeGroup,
      levels = agegroup.order
    )
  ) %>%
  as.data.frame()

rownames(meta) <- meta$Sample
meta$Sample <- NULL

# Calculate ASV-level Bray-Curtis dissimilarities
bray <- phyloseq::distance(
  ps.rel,
  method = "bray"
)

# Match metadata to the dissimilarity matrix
meta <- meta[
  attr(bray, "Labels"),
  ,
  drop = FALSE
]

# Omnibus PERMANOVA
# Unrestricted permutations are used because each infant contributes one sample
set.seed(1234)

omnibus <- adonis2(
  bray ~ InfantAgeGroup,
  data = meta,
  permutations = 9999
)

omnibus

# Extract omnibus PERMANOVA results
omnibus.results <- data.frame(
  Test = "Omnibus PERMANOVA",
  N_Infants = nrow(meta),
  N_Samples = nrow(meta),
  Numerator_df = omnibus$Df[1],
  Denominator_df = omnibus$Df[2],
  Model_SS = omnibus$SumOfSqs[1],
  Residual_SS = omnibus$SumOfSqs[2],
  F = omnibus$F[1],
  R2 = omnibus$R2[1],
  P = omnibus$`Pr(>F)`[1],
  N_Permutations = length(attr(omnibus, "F.perm"))
)

# Test homogeneity of multivariate dispersion (PERMDISP)
# Apply bias adjustment for unequal group sizes
disp <- betadisper(
  bray,
  meta$InfantAgeGroup,
  bias.adjust = TRUE
)

set.seed(1234)

disp.test <- permutest(
  disp,
  permutations = 9999
)

disp.test

# Extract PERMDISP results
disp.results <- data.frame(
  Test = "PERMDISP",
  N_Infants = nrow(meta),
  N_Samples = nrow(meta),
  Numerator_df = disp.test$tab[1, "Df"],
  Denominator_df = disp.test$tab[2, "Df"],
  Model_SS = disp.test$tab[1, "Sum Sq"],
  Residual_SS = disp.test$tab[2, "Sum Sq"],
  F = disp.test$tab[1, "F"],
  P = disp.test$tab[1, "Pr(>F)"],
  N_Permutations = disp.test$tab[1, "N.Perm"]
)

# Pairwise PERMANOVA
pairs <- combn(
  agegroup.order,
  2,
  simplify = FALSE
)

pairwise.results <- data.frame()

for (pair in pairs) {
  
  meta.pair <- meta[
    meta$InfantAgeGroup %in% pair,
    ,
    drop = FALSE
  ] %>%
    droplevels()
  
  bray.pair <- as.dist(
    as.matrix(bray)[
      rownames(meta.pair),
      rownames(meta.pair)
    ]
  )
  
  set.seed(1234)
  
  result <- adonis2(
    bray.pair ~ InfantAgeGroup,
    data = meta.pair,
    permutations = 9999
  )
  
  pairwise.results <- bind_rows(
    pairwise.results,
    data.frame(
      Test = "Pairwise PERMANOVA",
      Comparison = paste(
        agegroup.names[pair],
        collapse = " vs "
      ),
      N_Infants = nrow(meta.pair),
      N_Samples = nrow(meta.pair),
      Numerator_df = result$Df[1],
      Denominator_df = result$Df[2],
      Model_SS = result$SumOfSqs[1],
      Residual_SS = result$SumOfSqs[2],
      F = result$F[1],
      R2 = result$R2[1],
      P = result$`Pr(>F)`[1],
      N_Permutations = length(attr(result, "F.perm"))
    )
  )
}

# Benjamini-Hochberg FDR correction across three pairwise comparisons
pairwise.results <- pairwise.results %>%
  mutate(
    P_BH = p.adjust(
      P,
      method = "BH"
    )
  )

# Display statistical results
omnibus.results
disp.results
pairwise.results

# Extract the ASV-level Bray-Curtis dissimilarity matrix
source.bray <- data.frame(
  Sample = rownames(as.matrix(bray)),
  as.matrix(bray),
  check.names = FALSE
)

# Extract metadata used for statistical analysis
source.meta <- data.frame(
  Sample = rownames(meta),
  meta,
  row.names = NULL
)



#### Fig. 4C: ASV-level maternal stool, milk, and infant stool microbiomes ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(phyloseq)
library(dplyr)
library(ggplot2)
library(vegan)

# Load the processed phyloseq object
# Replace the placeholder with the .rds file downloaded from the repository
# specified in the Data Availability statement
ps <- readRDS("REPOSITORY DATA.rds")

# Define sample groups
group.order <- c(
  "Maternal T3 stool",
  "Maternal PN1 stool",
  "Milk",
  "Infant PN1 stool"
)

# Subset maternal T3 stool, maternal PN1 stool, milk, and infant PN1 stool
ps.all <- subset_samples(
  ps,
  (
    Host == "Mother" &
      Biospecimen_Type == "Human_Stool" &
      Collection_Timepoint %in% c(
        "3ThirdTrimester",
        "4Postnatal1_1to6M"
      )
  ) |
    (
      Collection_Timepoint == "4Postnatal1_1to6M" &
        (
          (Host == "Infant" & Biospecimen_Type == "Human_Stool") |
            grepl("Milk", Biospecimen_Type, ignore.case = TRUE)
        )
    )
)

# Assign sample groups
sample_data(ps.all)$SampleGroup <- case_when(
  sample_data(ps.all)$Collection_Timepoint == "3ThirdTrimester" ~ "Maternal T3 stool",
  grepl("Milk", sample_data(ps.all)$Biospecimen_Type, ignore.case = TRUE) ~ "Milk",
  sample_data(ps.all)$Host == "Mother" ~ "Maternal PN1 stool",
  sample_data(ps.all)$Host == "Infant" ~ "Infant PN1 stool"
)

sample_data(ps.all)$SampleGroup <- factor(
  sample_data(ps.all)$SampleGroup,
  levels = group.order
)

# Confirm sample sizes
table(sample_data(ps.all)$SampleGroup)

stopifnot(
  nsamples(ps.all) == 252,
  length(unique(sample_data(ps.all)$FamilyUnit_ID)) == 63,
  all(table(sample_data(ps.all)$SampleGroup) == 63),
  all(table(sample_data(ps.all)$FamilyUnit_ID) == 4),
  all(table(
    sample_data(ps.all)$FamilyUnit_ID,
    sample_data(ps.all)$SampleGroup
  ) == 1)
)

# Remove singleton ASVs after subsetting
ps.all <- prune_taxa(
  taxa_sums(ps.all) > 1,
  ps.all
)

# Normalize to proportions at ASV level
ps.all <- transform_sample_counts(
  ps.all,
  function(x) x / sum(x)
)

# Calculate ASV-level Bray-Curtis dissimilarities
bray.all <- phyloseq::distance(
  ps.all,
  method = "bray"
)

# Prepare metadata
meta.all <- data.frame(
  SampleGroup = factor(
    sample_data(ps.all)$SampleGroup,
    levels = group.order
  ),
  FamilyUnit_ID = factor(
    sample_data(ps.all)$FamilyUnit_ID
  ),
  row.names = sample_names(ps.all)
)

# Match metadata to the dissimilarity matrix
meta.all <- meta.all[
  attr(bray.all, "Labels"),
  ,
  drop = FALSE
]

# Principal coordinate analysis
ord <- ordinate(
  ps.all,
  method = "PCoA",
  distance = bray.all
)

plot.df <- plot_ordination(
  ps.all,
  ord,
  type = "samples",
  justDF = TRUE
)

# Calculate variance explained by the first two axes
variance <- 100 * ord$values$Relative_eig[1:2]

variance

# Set colours
group.colours <- c(
  "Maternal T3 stool" = "grey70",
  "Maternal PN1 stool" = "#3C5488",
  "Milk" = "#dc0000",
  "Infant PN1 stool" = "#7E57C2"
)

# Plot principal coordinates
p <- ggplot(
  plot.df,
  aes(
    x = Axis.1,
    y = Axis.2
  )
) +
  stat_ellipse(
    aes(color = SampleGroup),
    level = 0.95,
    linewidth = 0.9,
    show.legend = FALSE
  ) +
  geom_point(
    aes(color = SampleGroup),
    shape = 15,
    size = 3.5,
    alpha = 0.5
  ) +
  geom_point(
    aes(color = SampleGroup),
    shape = 0,
    size = 3.5,
    stroke = 0.8,
    alpha = 1,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = group.colours,
    labels = c(
      "Maternal T3 stool",
      "Maternal PP stool",
      "Milk",
      "Infant PP stool"
    ),
    name = NULL,
    guide = guide_legend(
      override.aes = list(
        shape = 15,
        size = 4,
        alpha = 0.5
      )
    )
  ) +
  labs(
    x = paste0(
      "PCoA1 (",
      round(variance[1], 1),
      "%)"
    ),
    y = paste0(
      "PCoA2 (",
      round(variance[2], 1),
      "%)"
    )
  ) +
  theme_classic(
    base_family = "sans"
  ) +
  theme(
    text = element_text(size = 20),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(size = 16)
  )

print(p)

# Extract PCoA coordinates displayed in Fig. 4c
source.pcoa <- data.frame(
  DatasetID = "NJKS",
  SampleID = rownames(plot.df),
  FamilyUnitID = plot.df$FamilyUnit_ID,
  SampleType = plot.df$SampleGroup,
  PCoA1 = plot.df$Axis.1,
  PCoA2 = plot.df$Axis.2
) %>%
  arrange(
    SampleType,
    FamilyUnitID
  ) %>%
  mutate(
    SampleType = gsub(
      "PN1",
      "PP",
      as.character(SampleType)
    )
  )

# Extract variance explained by the first two axes
# Values are expressed as proportions (0–1)
source.variance <- data.frame(
  Axis = c("PCoA1", "PCoA2"),
  VarianceExplained = variance / 100
)

source.variance

# Restrict permutations within family units
perm <- permute::how(
  nperm = 9999,
  blocks = meta.all$FamilyUnit_ID
)

# Omnibus PERMANOVA
set.seed(1234)

omnibus <- adonis2(
  bray.all ~ SampleGroup,
  data = meta.all,
  permutations = perm
)

omnibus

# Extract omnibus PERMANOVA results
omnibus.results <- data.frame(
  Test = "Omnibus PERMANOVA",
  N_FamilyUnits = nlevels(meta.all$FamilyUnit_ID),
  N_Samples = nrow(meta.all),
  Numerator_df = omnibus$Df[1],
  Denominator_df = omnibus$Df[2],
  Model_SS = omnibus$SumOfSqs[1],
  Residual_SS = omnibus$SumOfSqs[2],
  F = omnibus$F[1],
  R2 = omnibus$R2[1],
  P = omnibus$`Pr(>F)`[1],
  N_Permutations = length(attr(omnibus, "F.perm"))
)

# Test homogeneity of multivariate dispersion (PERMDISP)
disp <- betadisper(
  bray.all,
  meta.all$SampleGroup
)

set.seed(1234)

disp.test <- permutest(
  disp,
  permutations = perm
)

disp.test

# Extract omnibus PERMDISP results
disp.results <- data.frame(
  Test = "PERMDISP",
  N_FamilyUnits = nlevels(meta.all$FamilyUnit_ID),
  N_Samples = nrow(meta.all),
  Numerator_df = disp.test$tab[1, "Df"],
  Denominator_df = disp.test$tab[2, "Df"],
  Model_SS = disp.test$tab[1, "Sum Sq"],
  Residual_SS = disp.test$tab[2, "Sum Sq"],
  F = disp.test$tab[1, "F"],
  P = disp.test$tab[1, "Pr(>F)"],
  N_Permutations = disp.test$tab[1, "N.Perm"]
)

# Define pairwise comparisons
pairs <- combn(
  group.order,
  2,
  simplify = FALSE
)

pairwise.results <- data.frame()
pairwise.disp.results <- data.frame()

# Pairwise PERMANOVA and PERMDISP
# All comparisons are derived from the common Bray-Curtis dissimilarity matrix
# Permutations are restricted within family units
for (pair in pairs) {
  
  meta.pair <- meta.all[
    meta.all$SampleGroup %in% pair,
    ,
    drop = FALSE
  ] %>%
    droplevels()
  
  bray.pair <- as.dist(
    as.matrix(bray.all)[
      rownames(meta.pair),
      rownames(meta.pair)
    ]
  )
  
  perm.pair <- permute::how(
    nperm = 9999,
    blocks = meta.pair$FamilyUnit_ID
  )
  
  # Pairwise PERMANOVA
  set.seed(1234)
  
  fit <- adonis2(
    bray.pair ~ SampleGroup,
    data = meta.pair,
    permutations = perm.pair
  )
  
  pairwise.results <- bind_rows(
    pairwise.results,
    data.frame(
      Test = "Pairwise PERMANOVA",
      Comparison = paste(
        pair,
        collapse = " vs "
      ),
      N_FamilyUnits = nlevels(meta.pair$FamilyUnit_ID),
      N_Samples = nrow(meta.pair),
      Numerator_df = fit$Df[1],
      Denominator_df = fit$Df[2],
      Model_SS = fit$SumOfSqs[1],
      Residual_SS = fit$SumOfSqs[2],
      F = fit$F[1],
      R2 = fit$R2[1],
      P = fit$`Pr(>F)`[1],
      N_Permutations = length(attr(fit, "F.perm"))
    )
  )
  
  # Pairwise PERMDISP
  disp.pair <- betadisper(
    bray.pair,
    meta.pair$SampleGroup
  )
  
  set.seed(1234)
  
  disp.pair.test <- permutest(
    disp.pair,
    permutations = perm.pair
  )
  
  pairwise.disp.results <- bind_rows(
    pairwise.disp.results,
    data.frame(
      Test = "Pairwise PERMDISP",
      Comparison = paste(
        pair,
        collapse = " vs "
      ),
      N_FamilyUnits = nlevels(meta.pair$FamilyUnit_ID),
      N_Samples = nrow(meta.pair),
      Numerator_df = disp.pair.test$tab[1, "Df"],
      Denominator_df = disp.pair.test$tab[2, "Df"],
      Model_SS = disp.pair.test$tab[1, "Sum Sq"],
      Residual_SS = disp.pair.test$tab[2, "Sum Sq"],
      F = disp.pair.test$tab[1, "F"],
      P = disp.pair.test$tab[1, "Pr(>F)"],
      N_Permutations = disp.pair.test$tab[1, "N.Perm"]
    )
  )
}

# Benjamini-Hochberg FDR correction across six pairwise PERMANOVA comparisons
pairwise.results <- pairwise.results %>%
  mutate(
    P_BH = p.adjust(
      P,
      method = "BH"
    ),
    Comparison = gsub(
      "PN1",
      "PP",
      Comparison
    )
  )

# Benjamini-Hochberg FDR correction across six pairwise PERMDISP comparisons
pairwise.disp.results <- pairwise.disp.results %>%
  mutate(
    P_BH = p.adjust(
      P,
      method = "BH"
    ),
    Comparison = gsub(
      "PN1",
      "PP",
      Comparison
    )
  )

# Display statistical results
omnibus.results
disp.results
pairwise.results
pairwise.disp.results

# Extract the ASV-level Bray-Curtis dissimilarity matrix
source.bray <- data.frame(
  Sample = rownames(as.matrix(bray.all)),
  as.matrix(bray.all),
  check.names = FALSE
)

# Extract metadata used for statistical analysis
source.meta <- data.frame(
  Sample = rownames(meta.all),
  meta.all,
  row.names = NULL
)



#### Fig. 4D: Candidate urea-metabolizing genera across maternal reservoirs and infant stool ####

rm(list = ls())
set.seed(1234)

library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(multcomp)

# Load the processed NJKS 16S rRNA gene sequencing dataset
# Replace the file name with the downloaded RDS file from the
# repository specified in the Data Availability statement
ps <- readRDS("REPOSITORY DATA.rds")

# Define candidate urea-metabolizing genera
candidate.genera <- c(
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

# Define sample group order
group.order <- c(
  "Maternal T3",
  "Maternal PN1",
  "Milk PN1",
  "Infant PN1"
)

# Subset third-trimester maternal stool and postpartum maternal stool,
# milk, and infant stool samples
ps.sub <- subset_samples(
  ps,
  (
    Host == "Mother" &
      Biospecimen_Type == "Human_Stool" &
      Collection_Timepoint %in% c(
        "3ThirdTrimester",
        "4Postnatal1_1to6M"
      )
  ) |
    (
      Collection_Timepoint == "4Postnatal1_1to6M" &
        (
          (Host == "Infant" & Biospecimen_Type == "Human_Stool") |
            grepl("Milk", Biospecimen_Type, ignore.case = TRUE)
        )
    )
)

# Confirm complete matched sampling across 63 family units
stopifnot(
  nsamples(ps.sub) == 252,
  length(unique(sample_data(ps.sub)$FamilyUnit_ID)) == 63,
  all(table(sample_data(ps.sub)$FamilyUnit_ID) == 4)
)

# Remove ASVs absent from the selected samples
ps.sub <- prune_taxa(
  taxa_sums(ps.sub) > 0,
  ps.sub
)

# Aggregate ASVs at the genus level
ps.genus <- tax_glom(
  ps.sub,
  taxrank = "Genus",
  NArm = FALSE
)

# Calculate relative abundances
ps.genus <- transform_sample_counts(
  ps.genus,
  function(x) x / sum(x)
)

# Extract relative abundances of candidate genera
genus.df <- psmelt(ps.genus) %>%
  mutate(
    FamilyUnit_ID = as.character(FamilyUnit_ID),
    Genus = as.character(Genus),
    SampleGroup = case_when(
      Collection_Timepoint == "3ThirdTrimester" ~ "Maternal T3",
      grepl("Milk", Biospecimen_Type, ignore.case = TRUE) ~ "Milk PN1",
      Host == "Mother" ~ "Maternal PN1",
      Host == "Infant" ~ "Infant PN1"
    )
  ) %>%
  filter(
    Genus %in% candidate.genera
  ) %>%
  group_by(
    FamilyUnit_ID,
    SampleGroup,
    Genus
  ) %>%
  summarise(
    Abundance = 100 * sum(Abundance),
    .groups = "drop"
  ) %>%
  mutate(
    SampleGroup = factor(
      SampleGroup,
      levels = group.order
    )
  )

# Confirm sample sizes and completeness
sample.counts <- genus.df %>%
  distinct(
    FamilyUnit_ID,
    SampleGroup
  ) %>%
  count(SampleGroup)

sample.counts

stopifnot(
  nrow(sample.counts) == 4,
  all(sample.counts$n == 63),
  n_distinct(genus.df$Genus) == 9,
  nrow(genus.df) == 63 * 4 * 9,
  !anyNA(genus.df$Abundance),
  all(table(
    genus.df$FamilyUnit_ID,
    genus.df$SampleGroup,
    genus.df$Genus
  ) == 1)
)

# Prepare abundance matrix for family-level bootstrap
abundance.mat <- genus.df %>%
  tidyr::unite(
    GroupGenus,
    SampleGroup,
    Genus,
    sep = "___"
  ) %>%
  tidyr::pivot_wider(
    names_from = GroupGenus,
    values_from = Abundance,
    values_fill = 0
  ) %>%
  arrange(
    FamilyUnit_ID
  ) %>%
  dplyr::select(
    -FamilyUnit_ID
  ) %>%
  as.matrix()

stopifnot(
  nrow(abundance.mat) == 63,
  ncol(abundance.mat) == 36
)

# Bootstrap family units to calculate percentile-based 95% confidence intervals
boot.mat <- replicate(
  500,
  colMeans(
    abundance.mat[
      sample(
        nrow(abundance.mat),
        replace = TRUE
      ),
      ,
      drop = FALSE
    ]
  )
)

# Calculate arithmetic means and bootstrap confidence intervals
candidate.plot <- data.frame(
  GroupGenus = colnames(abundance.mat),
  MeanAbundance = colMeans(abundance.mat),
  Lower = apply(boot.mat, 1, quantile, 0.025),
  Upper = apply(boot.mat, 1, quantile, 0.975)
) %>%
  tidyr::separate(
    GroupGenus,
    c("SampleGroup", "Genus"),
    sep = "___"
  ) %>%
  mutate(
    SampleGroup = factor(
      SampleGroup,
      levels = group.order
    )
  )

# Calculate combined relative abundance of candidate genera
candidate.summary <- genus.df %>%
  group_by(
    FamilyUnit_ID,
    SampleGroup
  ) %>%
  summarise(
    CandidateAbundance = sum(Abundance),
    .groups = "drop"
  ) %>%
  group_by(SampleGroup) %>%
  summarise(
    N = n(),
    Mean = mean(CandidateAbundance),
    SEM = sd(CandidateAbundance) / sqrt(N),
    .groups = "drop"
  )

candidate.summary

# Define pseudocount as half the minimum positive relative abundance
# Relative abundances are currently expressed as percentages
pseudocount <- min(
  genus.df$Abundance[genus.df$Abundance > 0]
) / 2

pseudocount

# Log10-transform pseudocount-adjusted relative abundances
genus.df <- genus.df %>%
  mutate(
    LogAbundance = log10(Abundance + pseudocount)
  )

# Fit genus-specific linear mixed-effects models and evaluate planned contrasts
# Sample group is a fixed effect and family unit is a random intercept
run.contrasts <- function(contrast.mat) {
  
  bind_rows(
    lapply(
      candidate.genera,
      function(g) {
        
        fit <- lmer(
          LogAbundance ~ SampleGroup + (1 | FamilyUnit_ID),
          data = filter(genus.df, Genus == g)
        )
        
        posthoc <- glht(
          fit,
          linfct = mcp(SampleGroup = contrast.mat)
        )
        
        estimate <- as.numeric(coef(posthoc))
        se <- sqrt(diag(vcov(posthoc)))
        z <- estimate / se
        
        data.frame(
          Genus = g,
          Contrast = rownames(contrast.mat),
          N_FamilyUnits = n_distinct(
            model.frame(fit)$FamilyUnit_ID
          ),
          N_Samples = nobs(fit),
          Log10FC = estimate,
          SE = se,
          z = z,
          P = 2 * pnorm(-abs(z)),
          Singular = isSingular(fit)
        )
      }
    )
  ) %>%
    mutate(
      P_BH = p.adjust(P, method = "BH"),
      FoldChange = 10^Log10FC,
      LowerFC = 10^(Log10FC - 1.96 * SE),
      UpperFC = 10^(Log10FC + 1.96 * SE)
    ) %>%
    dplyr::select(
      Genus,
      Contrast,
      N_FamilyUnits,
      N_Samples,
      FoldChange,
      LowerFC,
      UpperFC,
      Log10FC,
      SE,
      z,
      P,
      P_BH,
      Singular
    )
}

# Define contrasts across maternal reservoirs
source.contrasts <- rbind(
  "Milk_vs_T3" = c(-1, 0, 1, 0),
  "Milk_vs_PN1" = c(0, -1, 1, 0),
  "PN1_vs_T3" = c(-1, 1, 0, 0)
)

colnames(source.contrasts) <- levels(genus.df$SampleGroup)

# Evaluate maternal reservoir contrasts
# BH correction is applied across 27 contrasts
source.results <- run.contrasts(source.contrasts)

source.results

# Define contrasts between infant stool and maternal reservoirs
infant.contrasts <- rbind(
  "Infant_vs_T3" = c(-1, 0, 0, 1),
  "Infant_vs_PN1" = c(0, -1, 0, 1),
  "Infant_vs_Milk" = c(0, 0, -1, 1)
)

colnames(infant.contrasts) <- levels(genus.df$SampleGroup)

# Evaluate infant restructuring contrasts
# BH correction is applied separately across 27 contrasts
infant.results <- run.contrasts(infant.contrasts)

infant.results

# Confirm completeness of statistical results
stopifnot(
  nrow(source.results) == 27,
  nrow(infant.results) == 27,
  all(source.results$P > 0),
  all(infant.results$P > 0)
)

# Check for singular mixed-effects model fits
model.diagnostics <- source.results %>%
  distinct(
    Genus,
    Singular
  )

model.diagnostics

# Classify maternal reservoirs based on significant differences
# in the same direction between milk and both maternal stool groups
reservoir.stats <- source.results %>%
  filter(
    Contrast %in% c(
      "Milk_vs_T3",
      "Milk_vs_PN1"
    )
  ) %>%
  dplyr::select(
    Genus,
    Contrast,
    FoldChange,
    P_BH
  ) %>%
  tidyr::pivot_wider(
    names_from = Contrast,
    values_from = c(FoldChange, P_BH)
  ) %>%
  mutate(
    Reservoir = case_when(
      P_BH_Milk_vs_T3 < 0.05 &
        P_BH_Milk_vs_PN1 < 0.05 &
        FoldChange_Milk_vs_T3 > 1 &
        FoldChange_Milk_vs_PN1 > 1 ~ "Milk",
      
      P_BH_Milk_vs_T3 < 0.05 &
        P_BH_Milk_vs_PN1 < 0.05 &
        FoldChange_Milk_vs_T3 < 1 &
        FoldChange_Milk_vs_PN1 < 1 ~ "Maternal stool",
      
      TRUE ~ "No clear"
    )
  )

reservoir.stats

# Extract maternal reservoir classifications
reservoir.map <- reservoir.stats %>%
  dplyr::select(
    Genus,
    Reservoir
  )

# Order genera by maternal reservoir and decreasing mean infant abundance
genus.order <- candidate.plot %>%
  filter(
    SampleGroup == "Infant PN1"
  ) %>%
  left_join(
    reservoir.map,
    by = "Genus"
  ) %>%
  mutate(
    Reservoir = factor(
      Reservoir,
      levels = c("Maternal stool", "Milk", "No clear")
    )
  ) %>%
  arrange(
    Reservoir,
    desc(MeanAbundance)
  ) %>%
  pull(Genus)

candidate.plot$Genus <- factor(
  candidate.plot$Genus,
  levels = genus.order
)

# Define colours
group.colours <- c(
  "Maternal T3" = "grey70",
  "Maternal PN1" = "#3C5488",
  "Milk PN1" = "#dc0000",
  "Infant PN1" = "#7E57C2"
)

# Visualise arithmetic means and bootstrap 95% confidence intervals
p <- ggplot(
  candidate.plot,
  aes(
    x = Genus,
    y = MeanAbundance,
    color = SampleGroup
  )
) +
  geom_vline(
    xintercept = c(4.5, 8.5),
    linetype = "dashed",
    linewidth = 0.6,
    color = "grey60"
  ) +
  geom_linerange(
    aes(
      ymin = Lower,
      ymax = Upper
    ),
    linewidth = 0.8,
    alpha = 0.55
  ) +
  geom_point(
    shape = 15,
    size = 8,
    alpha = 0.6
  ) +
  geom_point(
    shape = 0,
    size = 8,
    stroke = 0.9,
    alpha = 1,
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = c(2.5, 6.5, 9),
    y = 55,
    label = c("Maternal stool", "Milk", "No clear"),
    family = "sans",
    size = 6
  ) +
  annotate(
    "text",
    x = 5,
    y = 72,
    label = "Maternal reservoir",
    family = "sans",
    fontface = "bold",
    size = 6
  ) +
  scale_y_log10(
    breaks = c(
      0.003, 0.01, 0.03,
      0.1, 0.3, 1,
      3, 10, 30
    ),
    labels = c(
      "0.003", "0.01", "0.03",
      "0.1", "0.3", "1",
      "3", "10", "30"
    )
  ) +
  coord_cartesian(
    ylim = c(0.002, 80),
    clip = "off"
  ) +
  scale_color_manual(
    values = group.colours,
    labels = c(
      "Maternal T3 stool",
      "Maternal PP stool",
      "Milk",
      "Infant PP stool"
    ),
    name = NULL,
    guide = guide_legend(
      override.aes = list(
        shape = 15,
        size = 4.2,
        alpha = 0.75
      )
    )
  ) +
  scale_x_discrete(
    labels = function(x) {
      parse(text = paste0("italic('", x, "')"))
    }
  ) +
  labs(
    x = NULL,
    y = "Mean relative abundance (%)"
  ) +
  theme_classic(
    base_family = "sans"
  ) +
  theme(
    text = element_text(size = 20),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top",
    legend.text = element_text(size = 16),
    plot.margin = margin(t = 20, r = 10, b = 10, l = 10)
  )

print(p)

# Extract sample identifiers
sample.map <- data.frame(sample_data(ps.sub)) %>%
  tibble::rownames_to_column("SampleID") %>%
  transmute(
    DatasetID = "NJKS",
    SampleID,
    FamilyUnit_ID = as.character(FamilyUnit_ID),
    SampleGroup = case_when(
      Collection_Timepoint == "3ThirdTrimester" ~ "Maternal T3",
      grepl("Milk", Biospecimen_Type, ignore.case = TRUE) ~ "Milk PN1",
      Host == "Mother" ~ "Maternal PN1",
      Host == "Infant" ~ "Infant PN1"
    )
  )

# Extract individual-level relative abundances for comparison with Source Data
# Relative abundances are expressed as proportions (0–1)
source.abundance <- genus.df %>%
  dplyr::select(
    FamilyUnit_ID,
    SampleGroup,
    Genus,
    Abundance
  ) %>%
  mutate(
    Abundance = Abundance / 100
  ) %>%
  pivot_wider(
    names_from = Genus,
    values_from = Abundance,
    values_fill = 0
  ) %>%
  arrange(
    SampleGroup,
    FamilyUnit_ID
  ) %>%
  left_join(
    sample.map,
    by = c("FamilyUnit_ID", "SampleGroup")
  ) %>%
  mutate(
    SampleType = dplyr::recode(
      as.character(SampleGroup),
      "Maternal T3" = "Maternal T3 stool",
      "Maternal PN1" = "Maternal PP stool",
      "Milk PN1" = "Milk",
      "Infant PN1" = "Infant PP stool"
    )
  ) %>%
  dplyr::select(
    DatasetID,
    SampleID,
    FamilyUnitID = FamilyUnit_ID,
    SampleType,
    all_of(genus.order)
  )

stopifnot(
  nrow(source.abundance) == 252,
  n_distinct(source.abundance$SampleID) == 252,
  !anyNA(source.abundance)
)

# Extract plotted means and confidence intervals for comparison with Source Data
source.plot <- candidate.plot %>%
  left_join(
    reservoir.map,
    by = "Genus"
  ) %>%
  transmute(
    Genus,
    Reservoir,
    SampleType = dplyr::recode(
      as.character(SampleGroup),
      "Maternal T3" = "Maternal T3 stool",
      "Maternal PN1" = "Maternal PP stool",
      "Milk PN1" = "Milk",
      "Infant PN1" = "Infant PP stool"
    ),
    n = 63,
    MeanRelativeAbundance = MeanAbundance / 100,
    Lower95CI = Lower / 100,
    Upper95CI = Upper / 100
  ) %>%
  arrange(
    match(Genus, genus.order),
    desc(SampleType == "Infant PP stool"),
    desc(MeanRelativeAbundance)
  )

source.plot

# Prepare maternal reservoir contrast results
source.stats.maternal <- source.results %>%
  mutate(
    Contrast = dplyr::recode(
      Contrast,
      "Milk_vs_T3" = "Milk vs T3",
      "Milk_vs_PN1" = "Milk vs PP",
      "PN1_vs_T3" = "PP vs T3"
    )
  ) %>%
  dplyr::select(-Singular)

source.stats.maternal

# Prepare infant restructuring contrast results
source.stats.infant <- infant.results %>%
  mutate(
    Contrast = dplyr::recode(
      Contrast,
      "Infant_vs_T3" = "Infant vs T3",
      "Infant_vs_PN1" = "Infant vs PP",
      "Infant_vs_Milk" = "Infant vs Milk"
    )
  ) %>%
  dplyr::select(-Singular)

source.stats.infant



#### Fig. 4E: Maternal sharing of candidate urea-metabolizing ASVs ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggbeeswarm)

# Load the processed phyloseq object
# Replace the placeholder with the .rds file downloaded from the repository
# specified in the Data Availability statement
ps <- readRDS("REPOSITORY DATA.rds")

# Define candidate urea-metabolizing genera
candidate.genera <- c(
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

# Subset third-trimester maternal stool and postpartum infant stool
ps.mother <- subset_samples(
  ps,
  Host == "Mother" &
    Biospecimen_Type == "Human_Stool" &
    Collection_Timepoint == "3ThirdTrimester"
)

ps.infant <- subset_samples(
  ps,
  Host == "Infant" &
    Biospecimen_Type == "Human_Stool" &
    Collection_Timepoint == "4Postnatal1_1to6M"
)

# Confirm sample numbers
stopifnot(
  nsamples(ps.mother) == 63,
  nsamples(ps.infant) == 63
)

# Match mother-infant dyads
meta.mother <- data.frame(
  sample_data(ps.mother)
) %>%
  mutate(
    Sample = rownames(.),
    FamilyUnit_ID = as.character(FamilyUnit_ID)
  )

meta.infant <- data.frame(
  sample_data(ps.infant)
) %>%
  mutate(
    Sample = rownames(.),
    FamilyUnit_ID = as.character(FamilyUnit_ID)
  )

stopifnot(
  n_distinct(meta.mother$FamilyUnit_ID) == 63,
  n_distinct(meta.infant$FamilyUnit_ID) == 63
)

families <- sort(
  intersect(
    meta.mother$FamilyUnit_ID,
    meta.infant$FamilyUnit_ID
  )
)

mother.samples <- meta.mother$Sample[
  match(families, meta.mother$FamilyUnit_ID)
]

infant.samples <- meta.infant$Sample[
  match(families, meta.infant$FamilyUnit_ID)
]

stopifnot(
  length(families) == 63,
  !anyNA(mother.samples),
  !anyNA(infant.samples),
  !anyDuplicated(mother.samples),
  !anyDuplicated(infant.samples)
)

# Extract ASV count matrices
get_counts <- function(x) {
  
  counts <- as(
    otu_table(x),
    "matrix"
  )
  
  if (!taxa_are_rows(x)) {
    counts <- t(counts)
  }
  
  counts
}

mother.counts <- get_counts(ps.mother)
infant.counts <- get_counts(ps.infant)

# Match ASV identifiers between maternal and infant count matrices
common.asvs <- intersect(
  rownames(mother.counts),
  rownames(infant.counts)
)

# Convert ASV counts to presence/absence
mother.pa <- mother.counts[
  common.asvs,
  mother.samples,
  drop = FALSE
] > 0

infant.pa <- infant.counts[
  common.asvs,
  infant.samples,
  drop = FALSE
] > 0

# Confirm matching ASV and sample order
stopifnot(
  identical(rownames(mother.pa), rownames(infant.pa)),
  identical(colnames(mother.pa), mother.samples),
  identical(colnames(infant.pa), infant.samples)
)

# Assign ASVs to candidate or other genera
tax <- data.frame(
  tax_table(ps)
)

tax$ASV <- rownames(tax)
tax$Genus <- as.character(tax$Genus)

tax <- tax[
  match(common.asvs, tax$ASV),
  ,
  drop = FALSE
]

stopifnot(
  all(tax$ASV == common.asvs)
)

# Exclude ASVs without genus-level assignments
assigned <- !is.na(tax$Genus) &
  tax$Genus != "" &
  tax$Genus != "Unknown"

candidate.asvs <- tax$ASV[
  assigned &
    tax$Genus %in% candidate.genera
]

other.asvs <- tax$ASV[
  assigned &
    !tax$Genus %in% candidate.genera
]

# Identify ASVs represented in infant stool
infant.present.asvs <- rownames(infant.pa)[
  rowSums(infant.pa) > 0
]

candidate.infant.asvs <- intersect(
  candidate.asvs,
  infant.present.asvs
)

other.infant.asvs <- intersect(
  other.asvs,
  infant.present.asvs
)

# Count ASVs and genera represented in infant stool
n.candidate.asvs <- length(candidate.infant.asvs)
n.other.asvs <- length(other.infant.asvs)

n.candidate.genera <- tax %>%
  filter(ASV %in% candidate.infant.asvs) %>%
  distinct(Genus) %>%
  nrow()

n.other.genera <- tax %>%
  filter(ASV %in% other.infant.asvs) %>%
  distinct(Genus) %>%
  nrow()

feature.counts <- data.frame(
  Class = c("Candidate", "Other"),
  Genera = c(n.candidate.genera, n.other.genera),
  ASVs = c(n.candidate.asvs, n.other.asvs)
)

feature.counts

# Confirm expected numbers of genera and ASVs
stopifnot(
  n.candidate.genera == 9,
  n.candidate.asvs == 221,
  n.other.genera == 280,
  n.other.asvs == 1366
)

# Calculate percentage of infant ASVs shared with maternal stool
calculate_sharing <- function(asvs, class) {
  
  mother.class <- mother.pa[
    asvs,
    ,
    drop = FALSE
  ]
  
  infant.class <- infant.pa[
    asvs,
    ,
    drop = FALSE
  ]
  
  bind_rows(
    lapply(
      seq_along(families),
      function(i) {
        
        infant.present <- infant.class[, i]
        n.infant <- sum(infant.present)
        
        if (n.infant == 0) {
          return(
            data.frame(
              FamilyUnit_ID = families[i],
              Class = class,
              Infant_ASVs = 0,
              Own = NA_real_,
              Unrelated = NA_real_
            )
          )
        }
        
        # Percentage of infant ASVs detected in the biological mother
        own <- 100 *
          sum(
            infant.present &
              mother.class[, i]
          ) /
          n.infant
        
        # Mean percentage detected in the 62 unrelated mothers
        unrelated <- 100 *
          mean(
            colSums(
              mother.class[
                infant.present,
                -i,
                drop = FALSE
              ]
            ) /
              n.infant
          )
        
        data.frame(
          FamilyUnit_ID = families[i],
          Class = class,
          Infant_ASVs = n.infant,
          Own = own,
          Unrelated = unrelated
        )
      }
    )
  )
}

# Calculate sharing for candidate and other ASVs
sharing.df <- bind_rows(
  calculate_sharing(
    candidate.asvs,
    "Candidate"
  ),
  calculate_sharing(
    other.asvs,
    "Other"
  )
) %>%
  mutate(
    Class = factor(
      Class,
      levels = c("Candidate", "Other")
    )
  )

# Confirm completeness of family-level observations
sharing.df %>%
  count(Class)

stopifnot(
  nrow(sharing.df) == 126,
  all(table(sharing.df$Class) == 63),
  all(table(
    sharing.df$FamilyUnit_ID,
    sharing.df$Class
  ) == 1)
)

# Calculate descriptive statistics
sharing.summary <- sharing.df %>%
  group_by(Class) %>%
  summarise(
    N = sum(!is.na(Own)),
    Infant_ASVs_mean = mean(Infant_ASVs),
    Infant_ASVs_SEM = sd(Infant_ASVs) / sqrt(n()),
    Own_mean = mean(Own, na.rm = TRUE),
    Own_SEM = sd(Own, na.rm = TRUE) /
      sqrt(sum(!is.na(Own))),
    Unrelated_mean = mean(Unrelated, na.rm = TRUE),
    Unrelated_SEM = sd(Unrelated, na.rm = TRUE) /
      sqrt(sum(!is.na(Unrelated))),
    .groups = "drop"
  )

sharing.summary

# Visualise ASV sharing between biological mothers and infants
p <- ggplot(
  sharing.df,
  aes(
    x = Class,
    y = Own
  )
) +
  geom_boxplot(
    color = "#7E57C2",
    linewidth = 1,
    outlier.shape = NA
  ) +
  geom_beeswarm(
    color = "#7E57C2",
    shape = 15,
    size = 2.5,
    alpha = 0.5,
    method = "center",
    na.rm = TRUE
  ) +
  scale_x_discrete(
    labels = c(
      "Candidate" = paste0(
        "Candidate\nn = ",
        sharing.summary$N[
          sharing.summary$Class == "Candidate"
        ]
      ),
      "Other" = paste0(
        "Other\nn = ",
        sharing.summary$N[
          sharing.summary$Class == "Other"
        ]
      )
    )
  ) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    limits = c(0, 100),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "Infant ASVs shared with maternal stool (%)"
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
    axis.text.x = element_text(size = 20),
    text = element_text(size = 20)
  )

print(p)

# Prepare paired data for statistical analysis
sharing.wide <- sharing.df %>%
  dplyr::select(
    FamilyUnit_ID,
    Class,
    Infant_ASVs,
    Own,
    Unrelated
  ) %>%
  tidyr::pivot_wider(
    names_from = Class,
    values_from = c(Infant_ASVs, Own, Unrelated),
    names_sep = "_"
  ) %>%
  arrange(FamilyUnit_ID)

stopifnot(
  nrow(sharing.wide) == 63,
  n_distinct(sharing.wide$FamilyUnit_ID) == 63
)

# Define paired comparisons
comparisons <- list(
  "Candidate vs Other: own mother" = c(
    "Own_Candidate",
    "Own_Other"
  ),
  "Candidate: own vs unrelated" = c(
    "Own_Candidate",
    "Unrelated_Candidate"
  ),
  "Other: own vs unrelated" = c(
    "Own_Other",
    "Unrelated_Other"
  )
)

# Perform two-sided paired Wilcoxon signed-rank tests
# P-values are calculated using the normal approximation
# with continuity correction
test.results <- bind_rows(
  lapply(
    names(comparisons),
    function(comp) {
      
      vars <- comparisons[[comp]]
      
      paired.df <- sharing.wide %>%
        dplyr::select(all_of(vars)) %>%
        tidyr::drop_na()
      
      stopifnot(nrow(paired.df) > 0)
      
      x <- paired.df[[1]]
      y <- paired.df[[2]]
      
      test <- wilcox.test(
        x,
        y,
        paired = TRUE,
        alternative = "two.sided",
        exact = FALSE,
        correct = TRUE
      )
      
      data.frame(
        Comparison = comp,
        N_Pairs = nrow(paired.df),
        Mean_1 = mean(x) / 100,
        SEM_1 = sd(x) / sqrt(length(x)) / 100,
        Mean_2 = mean(y) / 100,
        SEM_2 = sd(y) / sqrt(length(y)) / 100,
        Mean_Difference = mean(x - y) / 100,
        V = unname(test$statistic),
        P = test$p.value
      )
    }
  )
) %>%
  mutate(
    P_BH = p.adjust(P, method = "BH")
  )

# Display statistical results
print(
  as.data.frame(test.results),
  row.names = FALSE,
  digits = 12
)

# Extract individual-level ASV-sharing data for comparison with Source Data
# Sharing values are expressed as proportions (0–1)
source.sharing <- sharing.wide %>%
  transmute(
    DatasetID = "NJKS",
    FamilyUnitID = FamilyUnit_ID,
    MaternalSampleID = mother.samples[
      match(FamilyUnit_ID, families)
    ],
    InfantSampleID = infant.samples[
      match(FamilyUnit_ID, families)
    ],
    Candidate_Infant_ASVs = Infant_ASVs_Candidate,
    Other_Infant_ASVs = Infant_ASVs_Other,
    Candidate_Own = Own_Candidate / 100,
    Candidate_Unrelated = Unrelated_Candidate / 100,
    Other_Own = Own_Other / 100,
    Other_Unrelated = Unrelated_Other / 100
  ) %>%
  arrange(FamilyUnitID)

# Confirm sample identifiers and dimensions
stopifnot(
  nrow(source.sharing) == 63,
  n_distinct(source.sharing$FamilyUnitID) == 63,
  n_distinct(source.sharing$MaternalSampleID) == 63,
  n_distinct(source.sharing$InfantSampleID) == 63,
  !anyNA(source.sharing[c(
    "MaternalSampleID",
    "InfantSampleID"
  )])
)

# Confirm that sharing proportions are within the expected range
sharing.values <- unlist(
  source.sharing[c(
    "Candidate_Own",
    "Candidate_Unrelated",
    "Other_Own",
    "Other_Unrelated"
  )]
)

stopifnot(
  all(
    sharing.values >= 0 &
      sharing.values <= 1,
    na.rm = TRUE
  )
)

# Extract descriptive statistics for comparison with Source Data
# Sharing values are expressed as proportions (0–1)
sharing.stats <- sharing.summary %>%
  transmute(
    Class,
    N_Dyads = 63,
    N_Analysed = N,
    Infant_ASVs_Mean = Infant_ASVs_mean,
    Infant_ASVs_SEM = Infant_ASVs_SEM,
    Own_Mean = Own_mean / 100,
    Own_SEM = Own_SEM / 100,
    Unrelated_Mean = Unrelated_mean / 100,
    Unrelated_SEM = Unrelated_SEM / 100
  ) %>%
  left_join(
    feature.counts,
    by = "Class"
  ) %>%
  dplyr::select(
    Class,
    N_Dyads,
    N_Analysed,
    Genera,
    ASVs,
    Infant_ASVs_Mean,
    Infant_ASVs_SEM,
    Own_Mean,
    Own_SEM,
    Unrelated_Mean,
    Unrelated_SEM
  )

# Confirm dimensions of Source Data tables
stopifnot(
  nrow(source.sharing) == 63,
  nrow(sharing.stats) == 2,
  nrow(test.results) == 3
)

# Display Source Data tables
source.sharing

print(
  as.data.frame(sharing.stats),
  row.names = FALSE,
  digits = 12
)

print(
  as.data.frame(test.results),
  row.names = FALSE,
  digits = 12
)



#### Fig. 4F: Birth mode and candidate urea-metabolizing genera in infant stool ####
# Clean the working environment
rm(list = ls())
set.seed(1234)

# Load libraries
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)

# Load the processed phyloseq object
# Replace the placeholder with the .rds file downloaded from the repository
# specified in the Data Availability statement
ps <- readRDS("REPOSITORY DATA.rds")

# Define candidate urea-metabolizing genera
candidate_genera <- c(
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

# Subset postpartum infant stool samples
ps.sub <- subset_samples(
  ps,
  Host == "Infant" &
    Biospecimen_Type == "Human_Stool" &
    Collection_Timepoint == "4Postnatal1_1to6M"
)

# Remove ASVs absent from infant stool
ps.sub <- prune_taxa(
  taxa_sums(ps.sub) > 0,
  ps.sub
)

# Confirm sample numbers
stopifnot(
  nsamples(ps.sub) == 63,
  n_distinct(sample_data(ps.sub)$FamilyUnit_ID) == 63
)

# Extract infant sample identifiers
sample.map <- data.frame(
  sample_data(ps.sub)
) %>%
  tibble::rownames_to_column("SampleID") %>%
  transmute(
    SampleID,
    FamilyUnit_ID = as.character(FamilyUnit_ID)
  )

stopifnot(
  nrow(sample.map) == 63,
  !anyDuplicated(sample.map$SampleID),
  !anyDuplicated(sample.map$FamilyUnit_ID)
)

# Agglomerate ASVs at the genus level
ps.genus <- tax_glom(
  ps.sub,
  taxrank = "Genus",
  NArm = FALSE
)

# Calculate relative abundances
ps.genus <- transform_sample_counts(
  ps.genus,
  function(x) x / sum(x)
)

# Extract relative abundances of candidate genera and infant covariates
genus.df <- psmelt(ps.genus) %>%
  dplyr::filter(
    Genus %in% candidate_genera
  ) %>%
  mutate(
    FamilyUnit_ID = as.character(FamilyUnit_ID),
    Genus = as.character(Genus),
    Delivery_Mode = factor(
      Delivery_Mode,
      levels = c("Vaginal", "Cesarean")
    ),
    InfantAgeinWeeks = as.numeric(
      as.character(InfantAgeinWeeks)
    ),
    PN1_Formula_Exposure = factor(
      PN1_Formula_Exposure,
      levels = c("Never", "Ever")
    )
  ) %>%
  dplyr::filter(
    !is.na(Delivery_Mode),
    !is.na(InfantAgeinWeeks)
  ) %>%
  group_by(
    FamilyUnit_ID,
    Delivery_Mode,
    InfantAgeinWeeks,
    PN1_Formula_Exposure,
    Genus
  ) %>%
  summarise(
    Abundance = 100 * sum(Abundance),
    .groups = "drop"
  )

# Confirm completeness of genus-level data
stopifnot(
  n_distinct(genus.df$FamilyUnit_ID) == 63,
  n_distinct(genus.df$Genus) == 9,
  nrow(genus.df) == 63 * 9,
  all(candidate_genera %in% unique(genus.df$Genus)),
  !anyNA(genus.df$Abundance),
  all(table(
    genus.df$FamilyUnit_ID,
    genus.df$Genus
  ) == 1)
)

# Confirm delivery-mode sample numbers
delivery.counts <- genus.df %>%
  distinct(
    FamilyUnit_ID,
    Delivery_Mode
  ) %>%
  count(Delivery_Mode)

delivery.counts

stopifnot(
  sum(delivery.counts$n[
    delivery.counts$Delivery_Mode == "Vaginal"
  ]) == 43,
  sum(delivery.counts$n[
    delivery.counts$Delivery_Mode == "Cesarean"
  ]) == 20
)

# Define pseudocount as half the minimum positive relative abundance
# Relative abundances are currently expressed as percentages
pseudocount <- min(
  genus.df$Abundance[
    genus.df$Abundance > 0
  ]
) / 2

# Display pseudocount on the proportion scale
pseudocount / 100

# Log2-transform pseudocount-adjusted relative abundances
genus.df <- genus.df %>%
  mutate(
    Log2Abundance = log2(
      Abundance + pseudocount
    )
  )

# Extract matched maternal milk urea concentrations
meta.milk <- data.frame(
  sample_data(ps)
) %>%
  tibble::rownames_to_column("MilkSampleID") %>%
  dplyr::filter(
    Collection_Timepoint == "4Postnatal1_1to6M",
    grepl(
      "Milk",
      Biospecimen_Type,
      ignore.case = TRUE
    )
  ) %>%
  transmute(
    MilkSampleID,
    FamilyUnit_ID = as.character(FamilyUnit_ID),
    Milk_Urea_mgperdL = as.numeric(
      as.character(Milk_Urea_mgperdL)
    )
  )

# Confirm one matched milk sample per family unit
stopifnot(
  nrow(meta.milk) == 63,
  !anyDuplicated(meta.milk$FamilyUnit_ID),
  !anyDuplicated(meta.milk$MilkSampleID),
  setequal(
    genus.df$FamilyUnit_ID,
    meta.milk$FamilyUnit_ID
  )
)

# Add matched milk urea concentrations
genus.df <- genus.df %>%
  left_join(
    meta.milk,
    by = "FamilyUnit_ID"
  )

stopifnot(
  nrow(genus.df) == 63 * 9
)

# Confirm completeness of model covariates
meta.model <- genus.df %>%
  distinct(
    FamilyUnit_ID,
    Delivery_Mode,
    InfantAgeinWeeks,
    PN1_Formula_Exposure,
    Milk_Urea_mgperdL
  )

stopifnot(
  nrow(meta.model) == 63,
  !anyNA(meta.model)
)

# Specify treatment contrasts
# Vaginal delivery and no formula exposure are reference categories
model.contrasts <- list(
  Delivery_Mode = contr.treatment(
    c("Vaginal", "Cesarean"),
    base = 1
  ),
  PN1_Formula_Exposure = contr.treatment(
    c("Never", "Ever"),
    base = 1
  )
)

# Fit genus-specific linear regression models
# Models are adjusted for infant age, formula exposure, and milk urea
stats.results <- bind_rows(
  lapply(
    candidate_genera,
    function(g) {
      
      genus.temp <- genus.df %>%
        dplyr::filter(
          Genus == g
        )
      
      fit <- lm(
        Log2Abundance ~
          Delivery_Mode +
          InfantAgeinWeeks +
          PN1_Formula_Exposure +
          Milk_Urea_mgperdL,
        data = genus.temp,
        na.action = na.omit,
        contrasts = model.contrasts
      )
      
      fit.summary <- summary(fit)
      
      # Confirm model rank and delivery-mode coefficient
      stopifnot(
        fit$rank == length(coef(fit)),
        "Delivery_ModeCesarean" %in%
          rownames(fit.summary$coefficients)
      )
      
      x <- fit.summary$coefficients[
        "Delivery_ModeCesarean",
      ]
      
      estimate <- unname(x["Estimate"])
      se <- unname(x["Std. Error"])
      residual.df <- df.residual(fit)
      
      # Calculate t-based 95% confidence intervals
      critical <- qt(
        0.975,
        df = residual.df
      )
      
      lower <- estimate - critical * se
      upper <- estimate + critical * se
      
      # Extract delivery-mode group sizes
      delivery.groups <- model.frame(fit)$Delivery_Mode
      
      data.frame(
        Genus = g,
        N_Infants = nobs(fit),
        N_Vaginal = sum(
          delivery.groups == "Vaginal"
        ),
        N_Cesarean = sum(
          delivery.groups == "Cesarean"
        ),
        Log2FC = estimate,
        Lower = lower,
        Upper = upper,
        SE = se,
        FoldChange = 2^estimate,
        LowerFC = 2^lower,
        UpperFC = 2^upper,
        t = unname(x["t value"]),
        Residual_df = residual.df,
        P = unname(x["Pr(>|t|)"])
      )
    }
  )
)

# Apply Benjamini-Hochberg FDR correction across nine genera
stats.results <- stats.results %>%
  mutate(
    P_BH = p.adjust(
      P,
      method = "BH"
    )
  ) %>%
  arrange(
    Log2FC
  )

# Confirm completeness of statistical results
stopifnot(
  nrow(stats.results) == 9,
  !anyNA(stats.results),
  all(stats.results$N_Infants == 63),
  all(stats.results$N_Vaginal == 43),
  all(stats.results$N_Cesarean == 20),
  all(stats.results$Residual_df == 58)
)

# Display statistical results
print(
  as.data.frame(stats.results),
  row.names = FALSE,
  digits = 12
)

# Prepare plotting data
stats.plot <- stats.results %>%
  mutate(
    Significant = P_BH < 0.05
  )

stats.plot$Genus <- factor(
  stats.plot$Genus,
  levels = stats.plot$Genus
)

# Position significance symbols beyond confidence intervals
effect.range <- max(
  stats.plot$Upper
) - min(
  stats.plot$Lower
)

star.offset <- 0.06 * effect.range

stats.plot <- stats.plot %>%
  mutate(
    Sig_x = ifelse(
      Log2FC < 0,
      Lower - star.offset,
      Upper + star.offset
    )
  )

# Define plotting limits
x_min <- floor(
  min(
    c(
      stats.plot$Lower,
      stats.plot$Sig_x[
        stats.plot$Significant
      ]
    ),
    na.rm = TRUE
  )
)

x_max <- ceiling(
  max(
    c(
      stats.plot$Upper,
      stats.plot$Sig_x[
        stats.plot$Significant
      ]
    ),
    na.rm = TRUE
  )
)

# Visualise adjusted log2 fold changes and 95% confidence intervals
p <- ggplot(
  stats.plot,
  aes(
    x = Log2FC,
    y = Genus
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "black",
    linewidth = 0.8
  ) +
  geom_segment(
    aes(
      x = Lower,
      xend = Upper,
      yend = Genus
    ),
    color = "#7E57C2",
    linewidth = 1,
    alpha = 0.5
  ) +
  geom_point(
    color = "#7E57C2",
    shape = 15,
    size = 5,
    alpha = 0.5
  ) +
  geom_point(
    color = "#7E57C2",
    shape = 0,
    size = 5,
    stroke = 0.8
  ) +
  geom_text(
    data = stats.plot %>%
      dplyr::filter(
        Significant
      ),
    aes(
      x = Sig_x,
      y = Genus
    ),
    label = "*",
    color = "#7E57C2",
    family = "sans",
    fontface = "bold",
    size = 8
  ) +
  scale_x_continuous(
    breaks = seq(
      x_min,
      x_max,
      by = 1
    )
  ) +
  scale_y_discrete(
    labels = function(x) {
      parse(
        text = paste0(
          "italic('",
          x,
          "')"
        )
      )
    }
  ) +
  coord_cartesian(
    xlim = c(
      x_min,
      x_max
    ),
    clip = "off"
  ) +
  annotate(
    "text",
    x = x_min,
    y = 9.55,
    label = "Higher in vaginal",
    family = "sans",
    size = 7,
    hjust = 0
  ) +
  annotate(
    "text",
    x = x_max,
    y = 9.55,
    label = "Higher in Cesarean",
    family = "sans",
    size = 7,
    hjust = 1
  ) +
  labs(
    x = "log2 fold change in relative abundance\n(Cesarean / vaginal)",
    y = NULL
  ) +
  theme_classic(
    base_family = "sans"
  ) +
  theme(
    text = element_text(
      size = 22
    ),
    axis.text = element_text(
      color = "black"
    ),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(
      30,
      20,
      15,
      15
    )
  )

print(p)

# Extract individual-level relative abundances and model covariates
# Relative abundances are expressed as proportions (0–1)
source.abundance <- genus.df %>%
  dplyr::select(
    FamilyUnit_ID,
    Delivery_Mode,
    InfantAgeinWeeks,
    PN1_Formula_Exposure,
    Milk_Urea_mgperdL,
    Genus,
    Abundance
  ) %>%
  mutate(
    Abundance = Abundance / 100
  ) %>%
  tidyr::pivot_wider(
    names_from = Genus,
    values_from = Abundance
  ) %>%
  left_join(
    sample.map,
    by = "FamilyUnit_ID"
  ) %>%
  mutate(
    DatasetID = "NJKS"
  ) %>%
  arrange(
    InfantAgeinWeeks,
    FamilyUnit_ID
  ) %>%
  dplyr::select(
    DatasetID,
    FamilyUnitID = FamilyUnit_ID,
    SampleID,
    InfantAgeinWeeks,
    Delivery_Mode,
    PN1_Formula_Exposure,
    Milk_Urea_mgperdL,
    all_of(candidate_genera)
  )

# Confirm completeness of individual-level Source Data
stopifnot(
  nrow(source.abundance) == 63,
  ncol(source.abundance) == 16,
  n_distinct(source.abundance$SampleID) == 63,
  n_distinct(source.abundance$FamilyUnitID) == 63,
  !anyNA(source.abundance)
)

# Confirm valid relative abundance values
stopifnot(
  all(
    as.matrix(source.abundance[candidate_genera]) >= 0
  ),
  all(
    as.matrix(source.abundance[candidate_genera]) <= 1
  ),
  all(
    rowSums(source.abundance[candidate_genera]) <= 1 + 1e-10
  )
)

# Extract statistical results for comparison with Source Data
# These estimates and confidence intervals are displayed in Fig. 4f
source.stats.full <- stats.results %>%
  dplyr::select(
    Genus,
    N_Infants,
    N_Vaginal,
    N_Cesarean,
    Log2FC,
    Lower,
    Upper,
    SE,
    FoldChange,
    LowerFC,
    UpperFC,
    t,
    Residual_df,
    P,
    P_BH
  )

# Confirm dimensions of Source Data tables
stopifnot(
  nrow(source.abundance) == 63,
  nrow(source.stats.full) == 9,
  ncol(source.stats.full) == 15
)

# Display Source Data tables
source.abundance

print(
  as.data.frame(source.stats.full),
  row.names = FALSE,
  digits = 12
)



#### Fig. 4G: Milk microbiota co-abundance networks ####

rm(list = ls())
set.seed(1234)

library(phyloseq)
library(SpiecEasi)
library(igraph)
library(tidygraph)
library(ggraph)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# Define lactation stages

age.groups <- c(
  "1 week",
  "1–4 months",
  "5–12 months"
)

age.codes <- c(
  "1First",
  "2Second",
  "3Third"
)

sample.n <- setNames(
  c(9, 15, 12),
  age.groups
)

cor.cutoff <- 0.2
p.cutoff <- 0.05


# SparCC network inference

# Set to TRUE to rerun the original SparCC inference procedure.
# Because SparCC inference is stochastic, newly inferred networks
# may differ from the published network realization.
# The exact published networks are reconstructed separately below.

run.inference <- FALSE

if (run.inference) {
  
  # Replace REPOSITORY DATA.rds with the corresponding processed
  # phyloseq object from the repository specified in Data Availability.
  
  ps <- readRDS("REPOSITORY DATA.rds")
  
  # Extract sample metadata and taxonomy
  
  meta.df <- as(
    sample_data(ps),
    "data.frame"
  )
  
  tax.df <- as.data.frame(
    as(tax_table(ps), "matrix"),
    stringsAsFactors = FALSE
  )
  
  # Aggregate microbial abundances at genus level,
  # retaining taxa without genus-level assignments
  
  ps.genus <- tax_glom(
    ps,
    taxrank = "Genus",
    NArm = FALSE
  )
  
  # Extract abundance matrix with samples in rows
  # and microbial taxa in columns
  
  abundance <- as(
    otu_table(ps.genus),
    "matrix"
  )
  
  if (taxa_are_rows(ps.genus)) {
    abundance <- t(abundance)
  }
  
  stopifnot(all(rowSums(abundance) > 0))
  
  # Convert abundances to percentages
  
  abundance.ra <- sweep(
    abundance,
    1,
    rowSums(abundance),
    FUN = "/"
  ) * 100
  
  # Calculate prevalence across all milk samples
  
  prevalence <- colMeans(
    abundance.ra > 0
  ) * 100
  
  # Evaluate the mean relative abundance retained
  # at prevalence thresholds from 0% to 100%
  
  prevalence.summary <- do.call(
    rbind,
    lapply(seq(0, 100, by = 1), function(x) {
      
      retained <- prevalence >= x
      
      data.frame(
        Prevalence_cutoff = x,
        Mean_relative_abundance = mean(
          rowSums(
            abundance.ra[, retained, drop = FALSE]
          )
        ),
        Number_of_taxa = sum(retained)
      )
    })
  )
  
  # Select the highest prevalence threshold retaining
  # more than 90% of the mean relative abundance
  
  prevalence.cutoff <- max(
    prevalence.summary$Prevalence_cutoff[
      prevalence.summary$Mean_relative_abundance > 90
    ]
  )
  
  # Apply the strict prevalence threshold
  # used in the original analysis
  
  abundance.filtered <- abundance.ra[
    ,
    prevalence > prevalence.cutoff,
    drop = FALSE
  ]
  
  # Report prevalence filtering results
  
  filtering.summary <- data.frame(
    Prevalence_cutoff = prevalence.cutoff,
    Number_of_taxa_before_filtering = ncol(abundance.ra),
    Number_of_taxa_after_filtering = ncol(abundance.filtered),
    Mean_relative_abundance_retained = mean(
      rowSums(abundance.filtered)
    )
  )
  
  print(filtering.summary)
  
  # Generate taxonomic labels consistent with
  # the published genus-level networks
  
  tax.genus <- tax.df[
    colnames(abundance.filtered),
    ,
    drop = FALSE
  ]
  
  tax.genus[is.na(tax.genus)] <- ""
  
  tax.labels <- case_when(
    tax.genus$Genus != "" ~ tax.genus$Genus,
    tax.genus$Family != "" ~ paste0(
      "f_",
      tax.genus$Family,
      ";g_"
    ),
    TRUE ~ paste0(
      "o_",
      tax.genus$Order,
      ";f_;g_"
    )
  )
  
  names(tax.labels) <- rownames(tax.genus)
  
  # Define the SparCC inference function
  
  run.sparcc <- function(feature.table) {
    
    feature.table <- as.matrix(feature.table)
    
    # Estimate SparCC correlations
    
    sparcc.fit <- SpiecEasi::sparcc(
      feature.table,
      iter = 20,
      inner_iter = 10,
      th = 0.1
    )
    
    cor.mat <- sparcc.fit$Cor
    
    dimnames(cor.mat) <- list(
      colnames(feature.table),
      colnames(feature.table)
    )
    
    # Estimate two-sided pseudo-P-values using
    # 100 bootstrap replicates.
    # Bootstrap estimation uses the default SparCC
    # parameters, as in the original analysis.
    
    sparcc.boot <- SpiecEasi::sparccboot(
      feature.table,
      R = 100,
      ncpus = 1
    )
    
    sparcc.pval <- SpiecEasi::pval.sparccboot(
      sparcc.boot,
      sided = "both"
    )
    
    p.mat <- matrix(
      0,
      nrow = ncol(feature.table),
      ncol = ncol(feature.table)
    )
    
    p.mat[upper.tri(p.mat)] <- sparcc.pval$pvals
    
    p.mat <- p.mat + t(p.mat)
    
    diag(p.mat) <- 1
    
    dimnames(p.mat) <- dimnames(cor.mat)
    
    list(
      correlation = cor.mat,
      p.value = p.mat
    )
  }
  
  # Infer networks separately for each lactation stage
  
  sparcc.results <- setNames(
    vector("list", length(age.groups)),
    age.groups
  )
  
  inferred.edges <- setNames(
    vector("list", length(age.groups)),
    age.groups
  )
  
  for (i in seq_along(age.groups)) {
    
    stage <- age.groups[i]
    
    meta.stage <- meta.df[
      which(
        meta.df$BabyAgeThreeGroupsOrdered ==
          age.codes[i]
      ),
      ,
      drop = FALSE
    ]
    
    sample.ids <- as.character(
      meta.stage$FastqID
    )
    
    stopifnot(
      length(sample.ids) == sample.n[stage],
      all(sample.ids %in% rownames(abundance.filtered))
    )
    
    abundance.stage <- abundance.filtered[
      sample.ids,
      ,
      drop = FALSE
    ]
    
    sparcc.results[[stage]] <- run.sparcc(
      abundance.stage
    )
    
    cor.mat <- sparcc.results[[stage]]$correlation
    p.mat <- sparcc.results[[stage]]$p.value
    
    # Retain one entry per undirected taxon pair.
    # Associations are selected using nominal
    # pseudo-P-values without multiple-testing adjustment.
    
    retained.edges <- which(
      upper.tri(cor.mat) &
        abs(cor.mat) > cor.cutoff &
        p.mat < p.cutoff,
      arr.ind = TRUE
    )
    
    from.ids <- rownames(cor.mat)[
      retained.edges[, 1]
    ]
    
    to.ids <- colnames(cor.mat)[
      retained.edges[, 2]
    ]
    
    inferred.edges[[stage]] <- data.frame(
      DatasetID = "USA-1",
      Lactation_stage = stage,
      FromTaxonID = from.ids,
      ToTaxonID = to.ids,
      FromTaxon = unname(tax.labels[from.ids]),
      ToTaxon = unname(tax.labels[to.ids]),
      SparCC_correlation = cor.mat[retained.edges],
      Pseudo_p_value = p.mat[retained.edges]
    )
  }
  
  # Combine newly inferred associations
  
  inferred.edge.df <- bind_rows(inferred.edges)
  
  print(inferred.edge.df)
}


# Reconstruct the published co-abundance networks

# Extract the edge table from the Fig. 4g worksheet
# of the published Source Data workbook.
# Save the seven-column table as SOURCE DATA.csv.

edge.df <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

colnames(edge.df) <- c(
  "DatasetID",
  "Lactation_stage",
  "FromNodeID",
  "ToNodeID",
  "FromTaxon",
  "ToTaxon",
  "SparCC_correlation"
)

edge.df <- edge.df %>%
  mutate(
    Lactation_stage = factor(
      Lactation_stage,
      levels = age.groups
    ),
    FromNodeID = as.integer(FromNodeID),
    ToNodeID = as.integer(ToNodeID),
    SparCC_correlation = as.numeric(SparCC_correlation)
  )

# Validate published edge data

stopifnot(
  nrow(edge.df) == 102,
  !anyNA(edge.df),
  all(edge.df$DatasetID == "USA-1"),
  all(edge.df$FromNodeID != edge.df$ToNodeID),
  all(abs(edge.df$SparCC_correlation) > cor.cutoff),
  all(abs(edge.df$SparCC_correlation) <= 1)
)

# Check that each undirected taxon pair occurs once

edge.keys <- with(
  edge.df,
  paste(
    Lactation_stage,
    pmin(FromNodeID, ToNodeID),
    pmax(FromNodeID, ToNodeID),
    sep = ":"
  )
)

stopifnot(!anyDuplicated(edge.keys))


# Calculate node-level topological properties
# and network-level summary statistics

network.list <- setNames(
  vector("list", length(age.groups)),
  age.groups
)

node.results <- setNames(
  vector("list", length(age.groups)),
  age.groups
)

network.results <- setNames(
  vector("list", length(age.groups)),
  age.groups
)

for (stage in age.groups) {
  
  # Extract edges for the corresponding lactation stage
  
  edge.stage <- edge.df %>%
    filter(Lactation_stage == stage)
  
  # Reconstruct the node table from edge endpoints
  
  node.stage <- bind_rows(
    edge.stage %>%
      transmute(
        NodeID = FromNodeID,
        Taxon = FromTaxon
      ),
    edge.stage %>%
      transmute(
        NodeID = ToNodeID,
        Taxon = ToTaxon
      )
  ) %>%
    distinct() %>%
    arrange(NodeID)
  
  # Ensure that each node identifier has one taxonomic label
  
  stopifnot(!anyDuplicated(node.stage$NodeID))
  
  # Construct an undirected graph with one edge
  # per retained SparCC association.
  # Correlation coefficients are stored as edge attributes
  # rather than shortest-path weights.
  
  graph.edges <- edge.stage %>%
    transmute(
      from = as.character(FromNodeID),
      to = as.character(ToNodeID),
      correlation = SparCC_correlation,
      abs_correlation = abs(SparCC_correlation),
      correlation_sign = ifelse(
        SparCC_correlation > 0,
        "Positive",
        "Negative"
      )
    )
  
  graph.nodes <- node.stage %>%
    transmute(
      name = as.character(NodeID),
      Taxon = Taxon
    )
  
  gg <- igraph::graph_from_data_frame(
    d = graph.edges,
    directed = FALSE,
    vertices = graph.nodes
  )
  
  stopifnot(
    igraph::is_simple(gg),
    igraph::is_connected(gg)
  )
  
  # Degree: number of unique neighboring taxa
  
  node.degree <- igraph::degree(
    gg,
    mode = "all",
    loops = FALSE
  )
  
  # Normalized closeness centrality
  # calculated using unweighted shortest paths
  
  node.closeness <- igraph::closeness(
    gg,
    mode = "all",
    weights = NA,
    normalized = TRUE
  )
  
  # Normalized betweenness centrality
  # calculated using unweighted shortest paths
  
  node.betweenness <- igraph::betweenness(
    gg,
    directed = FALSE,
    weights = NA,
    normalized = TRUE
  )
  
  # Neighborhood connectivity:
  # arithmetic mean degree of neighboring nodes
  
  node.connectivity <- vapply(
    seq_len(igraph::vcount(gg)),
    function(v) {
      
      neighbors.v <- igraph::neighbors(
        gg,
        v,
        mode = "all"
      )
      
      mean(
        node.degree[as.integer(neighbors.v)]
      )
    },
    numeric(1)
  )
  
  # Define highest-degree hubs
  
  highest.degree <- ifelse(
    node.degree == max(node.degree),
    "Y",
    "N"
  )
  
  # Assemble node-level results
  
  node.stats <- data.frame(
    DatasetID = "USA-1",
    Lactation_stage = stage,
    NodeID = as.integer(igraph::V(gg)$name),
    Taxon = igraph::V(gg)$Taxon,
    Degree = as.integer(node.degree),
    Normalized_closeness = as.numeric(node.closeness),
    Normalized_betweenness = as.numeric(node.betweenness),
    Neighborhood_connectivity = node.connectivity,
    Highest_degree_hub = highest.degree
  )
  
  node.results[[stage]] <- node.stats
  
  # Attach node-level properties for visualization
  
  igraph::V(gg)$Degree <- node.stats$Degree
  
  igraph::V(gg)$Highest_degree_hub <-
    node.stats$Highest_degree_hub
  
  network.list[[stage]] <- gg
  
  # Extract Bifidobacterium-specific properties
  
  bifido <- node.stats %>%
    filter(Taxon == "Bifidobacterium")
  
  stopifnot(nrow(bifido) == 1)
  
  # Calculate network-level summary statistics
  
  network.results[[stage]] <- data.frame(
    DatasetID = "USA-1",
    Lactation_stage = stage,
    Number_of_samples = unname(sample.n[stage]),
    Number_of_nodes = igraph::vcount(gg),
    Number_of_unique_edges = igraph::ecount(gg),
    Mean_degree = mean(node.stats$Degree),
    Mean_neighborhood_connectivity = mean(
      node.stats$Neighborhood_connectivity
    ),
    Highest_degree_hub = paste(
      node.stats$Taxon[
        node.stats$Highest_degree_hub == "Y"
      ],
      collapse = "; "
    ),
    Maximum_degree = max(node.stats$Degree),
    Bifidobacterium_degree = bifido$Degree,
    Bifidobacterium_closeness = bifido$Normalized_closeness,
    Bifidobacterium_betweenness = bifido$Normalized_betweenness
  )
}

# Combine node-level and network-level results

node.stats.df <- bind_rows(node.results)

network.stats.df <- bind_rows(network.results)


# Verify published network sizes and degree calculations

stopifnot(
  nrow(node.stats.df) == 59,
  all(
    network.stats.df$Number_of_nodes ==
      c(14, 25, 20)
  ),
  all(
    network.stats.df$Number_of_unique_edges ==
      c(21, 43, 38)
  ),
  all(
    abs(
      network.stats.df$Mean_degree -
        2 * network.stats.df$Number_of_unique_edges /
        network.stats.df$Number_of_nodes
    ) < 1e-10
  )
)


# Statistical outputs
# Network-level comparisons are descriptive.
# No inferential tests are applied to differences in
# topological properties across lactation stages.
print(
  as.data.frame(node.stats.df),
  row.names = FALSE,
  digits = 12
)

print(
  as.data.frame(network.stats.df),
  row.names = FALSE,
  digits = 12
)

# Visualize the published co-abundance networks
# Node size represents the number of unique neighboring taxa.
# Edge color indicates the sign of the SparCC correlation.
# Edge width represents absolute correlation magnitude.
# Highest-degree hubs are highlighted.
layout.seeds <- setNames(
  c(5, 1, 2),
  age.groups
)

network.plots <- setNames(
  vector("list", length(age.groups)),
  age.groups
)

for (stage in age.groups) {
  
  gg <- network.list[[stage]]
  
  set.seed(layout.seeds[stage])
  
  network.plots[[stage]] <- ggraph(
    gg,
    layout = "fr"
  ) +
    
    geom_edge_link(
      aes(
        colour = correlation_sign,
        width = abs_correlation
      ),
      alpha = 0.7
    ) +
    
    geom_node_point(
      aes(size = Degree),
      colour = "black",
      shape = 21,
      fill = "grey70",
      alpha = 0.9
    ) +
    
    geom_node_label(
      aes(
        label = Taxon,
        fill = Highest_degree_hub
      ),
      alpha = 0.8,
      size = 3,
      repel = TRUE,
      max.overlaps = Inf,
      label.r = grid::unit(0, "lines"),
      family = "sans"
    ) +
    
    scale_size_continuous(
      name = "Degree",
      limits = c(1, 16),
      breaks = c(2, 5, 10, 15),
      range = c(2, 9)
    ) +
    
    scale_fill_manual(
      values = c(
        "Y" = "yellow",
        "N" = "transparent"
      ),
      guide = "none"
    ) +
    
    scale_edge_colour_manual(
      name = "Correlation",
      values = c(
        "Positive" = "red",
        "Negative" = "blue"
      ),
      breaks = c("Positive", "Negative"),
      drop = FALSE
    ) +
    
    scale_edge_width_continuous(
      name = "|Correlation|",
      limits = c(
        cor.cutoff,
        max(abs(edge.df$SparCC_correlation))
      ),
      breaks = c(0.25, 0.30, 0.40, 0.60),
      range = c(0.3, 2)
    ) +
    
    labs(
      title = paste0(
        stage,
        " postpartum (n = ",
        sample.n[stage],
        ")"
      )
    ) +
    
    theme_graph(
      base_family = "sans"
    ) +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 12
      ),
      legend.position = "right"
    )
}

# Combine the three lactation-stage networks
fig.4g <- wrap_plots(
  network.plots,
  nrow = 1,
  guides = "collect"
) +
  
  plot_annotation(
    title = "Milk microbiota co-abundance networks"
  ) &
  
  theme(
    legend.position = "right"
  )

print(fig.4g)
