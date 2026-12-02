#### BEFORE YOU START #### 

# Download the Source Data workbook from the published manuscript.
# Extract the data table from the corresponding figure panel worksheet
# and save it as a CSV file, excluding statistical and summary tables.
# Update the working directory and data file names in the code accordingly.
# The processed sample-level data and sequencing data are available
# through the repositories listed in the Data Availability statement.
# These sections reproduce the pie charts from summarized Source Data;
# sample-level SEMs cannot be recalculated from these tables.

#### Fig. 5A: Taxonomic composition of the USA-1 milk ureabiome ####
rm(list = ls())
set.seed(1234)

library(ggplot2)
library(dplyr)
library(patchwork)

# Download the Figure 5 Source Data workbook accompanying the published article.
# Extract columns C-E from worksheet "Fig. 5a", including column headers,
# and save as "SOURCE DATA.csv". Before exporting, format the two
# abundance columns as numerical proportions (not rounded percentages),
# using scientific notation with sufficient significant digits if necessary.
# Run each panel section separately with its corresponding CSV file.
df <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

stopifnot(ncol(df) == 3)
colnames(df) <- c("Taxon", "MeanRA", "UreabiomeRA")

# Prepare data
df$Taxon <- trimws(gsub("\\s+", " ", df$Taxon))

df <- df %>%
  filter(Taxon != "Total", Taxon != "", !is.na(Taxon))

# Convert percentage-formatted values to numerical proportions if required
as.proportion <- function(x) {
  x <- trimws(as.character(x))
  is.percent <- grepl("%", x, fixed = TRUE)
  values <- as.numeric(gsub("%", "", x, fixed = TRUE))
  values[is.percent] <- values[is.percent] / 100
  values
}

df$MeanRA <- as.proportion(df$MeanRA)

df$UreabiomeRA <- as.proportion(df$UreabiomeRA)

# Validate data
stopifnot(
  nrow(df) == 50,
  !anyNA(df),
  !anyDuplicated(df$Taxon),
  all(is.finite(df$MeanRA)),
  all(is.finite(df$UreabiomeRA)),
  all(df$MeanRA >= 0),
  all(df$UreabiomeRA >= 0),
  abs(sum(df$UreabiomeRA) - 1) < 1e-8,
  max(abs(df$UreabiomeRA - df$MeanRA / sum(df$MeanRA))) < 1e-8,
  sum(df$MeanRA) > 0,
  sum(df$MeanRA) <= 1
)

# Calculate total ureabiome relative abundance
ureabiome.total <- sum(df$MeanRA)

metagenome.df <- data.frame(
  Taxon = c("Ureabiome", "Other"),
  RA = c(ureabiome.total, 1 - ureabiome.total)
)

# Calculate relative contribution of each taxon to the ureabiome
df <- df %>%
  mutate(UreabiomeRA = MeanRA / sum(MeanRA)) %>%
  arrange(desc(MeanRA))

# Retain the ten most abundant taxa and aggregate the remainder
ureabiome.df <- df %>%
  slice_head(n = 10) %>%
  transmute(
    Taxon = Taxon,
    RA = UreabiomeRA
  )

ureabiome.df <- bind_rows(
  ureabiome.df,
  data.frame(
    Taxon = "Other",
    RA = sum(df$UreabiomeRA[-seq_len(10)])
  )
)

# Validate pie chart proportions
stopifnot(
  abs(sum(metagenome.df$RA) - 1) < 1e-10,
  abs(sum(ureabiome.df$RA) - 1) < 1e-10
)

# Colour palette
taxon.colors <- c(
  "Ureabiome"                       = "#FF0000",
  "Other"                           = "#7F7F7F",
  "Staphylococcus"                  = "#18376D",
  "Streptococcus"                   = "#EA32CB",
  "Pseudomonas"                     = "#00A5AB",
  "Acinetobacter"                   = "#E87252",
  "Unclassified Moraxellaceae"      = "#7224BB",
  "Unclassified Bacillales"         = "#78B23E",
  "Ligilactobacillus"               = "#F7901F",
  "Unclassified Gammaproteobacteria" = "#537FB3",
  "Unclassified Bacillota"          = "#B47AA3",
  "Corynebacterium"                 = "#4CA248"
)

# Define pie chart order
metagenome.df$Taxon <- factor(
  metagenome.df$Taxon,
  levels = metagenome.df$Taxon
)

ureabiome.df$Taxon <- factor(
  ureabiome.df$Taxon,
  levels = ureabiome.df$Taxon
)

# Prepare percentage labels
metagenome.df$Label <- ifelse(
  metagenome.df$Taxon == "Other",
  sprintf("Other\n%.1f%%", metagenome.df$RA * 100),
  ""
)

ureabiome.df$Label <- ifelse(
  ureabiome.df$Taxon != "Other" &
    ureabiome.df$RA >= 0.065,
  sprintf("%.1f%%", ureabiome.df$RA * 100),
  ""
)

ureabiome.df$TextColor <- ifelse(
  ureabiome.df$Taxon %in% c(
    "Staphylococcus",
    "Streptococcus"
  ),
  "white",
  "black"
)

# Italicize genus names but not higher taxonomic ranks
taxon.labels <- function(x) {
  parse(
    text = ifelse(
      grepl("^Unclassified", x) |
        x %in% c("Other", "Ureabiome"),
      paste0("'", x, "'"),
      paste0("italic('", x, "')")
    )
  )
}

# Plot total metagenome composition
p1 <- ggplot(
  metagenome.df,
  aes(x = 1, y = RA, fill = Taxon)
) +
  geom_col(
    width = 1,
    colour = "white",
    linewidth = 0.5,
    position = position_stack(reverse = TRUE)
  ) +
  geom_text(
    aes(label = Label),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    colour = "white",
    size = 4.5
  ) +
  scale_fill_manual(values = taxon.colors) +
  coord_polar(
    theta = "y",
    start = pi / 2 - pi * ureabiome.total
  ) +
  labs(
    title = "Metagenome",
    subtitle = sprintf(
      "Ureabiome: %.1f%%",
      ureabiome.total * 100
    )
  ) +
  theme_void(base_family = "sans") +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

# Plot ureabiome taxonomic composition
p2 <- ggplot(
  ureabiome.df,
  aes(x = 1, y = RA, fill = Taxon)
) +
  geom_col(
    width = 1,
    colour = "white",
    linewidth = 0.5,
    position = position_stack(reverse = TRUE)
  ) +
  geom_text(
    aes(label = Label, colour = TextColor),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    size = 4.5
  ) +
  scale_fill_manual(
    values = taxon.colors,
    labels = taxon.labels
  ) +
  scale_colour_identity() +
  coord_polar(theta = "y", start = 0) +
  labs(title = "10 most abundant\nureabiome taxa") +
  theme_void(base_family = "sans") +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 9)
  ) +
  guides(fill = guide_legend(ncol = 2))

# Display underlying numerical data
print(metagenome.df)
print(ureabiome.df)

# Assemble figure panel
p <- p1 + p2 +
  plot_layout(
    widths = c(1, 1),
    guides = "collect"
  ) +
  plot_annotation(
    title = "USA-1 milk (n = 32)"
  )

print(p)

#### Fig. 5B: Taxonomic composition of the SA infant stool ureabiome ####
rm(list = ls())
set.seed(1234)

library(ggplot2)
library(dplyr)
library(patchwork)

# Download the Figure 5 Source Data workbook accompanying the published article.
# Extract columns C-E from worksheet "Fig. 5b", including column headers,
# and save as "SOURCE DATA.csv". Before exporting, format the two
# abundance columns as numerical proportions (not rounded percentages),
# using scientific notation with sufficient significant digits if necessary.
# Run each panel section separately with its corresponding CSV file.
df <- read.csv(
  "SOURCE DATA.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

stopifnot(ncol(df) == 3)
colnames(df) <- c("Taxon", "MeanRA", "UreabiomeRA")

# Prepare data
df$Taxon <- trimws(gsub("\\s+", " ", df$Taxon))

df <- df %>%
  filter(Taxon != "Total", Taxon != "", !is.na(Taxon))

# Convert percentage-formatted values to numerical proportions if required
as.proportion <- function(x) {
  x <- trimws(as.character(x))
  is.percent <- grepl("%", x, fixed = TRUE)
  values <- as.numeric(gsub("%", "", x, fixed = TRUE))
  values[is.percent] <- values[is.percent] / 100
  values
}

df$MeanRA <- as.proportion(df$MeanRA)

df$UreabiomeRA <- as.proportion(df$UreabiomeRA)

# Validate data
stopifnot(
  nrow(df) == 83,
  !anyNA(df),
  !anyDuplicated(df$Taxon),
  all(is.finite(df$MeanRA)),
  all(is.finite(df$UreabiomeRA)),
  all(df$MeanRA >= 0),
  all(df$UreabiomeRA >= 0),
  abs(sum(df$UreabiomeRA) - 1) < 1e-8,
  max(abs(df$UreabiomeRA - df$MeanRA / sum(df$MeanRA))) < 1e-8,
  sum(df$MeanRA) > 0,
  sum(df$MeanRA) <= 1
)

# Calculate total ureabiome relative abundance
ureabiome.total <- sum(df$MeanRA)

metagenome.df <- data.frame(
  Taxon = c("Ureabiome", "Other"),
  RA = c(ureabiome.total, 1 - ureabiome.total)
)

# Calculate relative contribution of each taxon to the ureabiome
df <- df %>%
  mutate(UreabiomeRA = MeanRA / sum(MeanRA)) %>%
  arrange(desc(MeanRA))

# Retain the ten most abundant taxa and aggregate the remainder
ureabiome.df <- df %>%
  slice_head(n = 10) %>%
  transmute(
    Taxon = Taxon,
    RA = UreabiomeRA
  )

ureabiome.df <- bind_rows(
  ureabiome.df,
  data.frame(
    Taxon = "Other",
    RA = sum(df$UreabiomeRA[-seq_len(10)])
  )
)

# Validate pie chart proportions
stopifnot(
  abs(sum(metagenome.df$RA) - 1) < 1e-10,
  abs(sum(ureabiome.df$RA) - 1) < 1e-10
)

# Colour palette
taxon.colors <- c(
  "Ureabiome"                       = "#FF0000",
  "Other"                           = "#7F7F7F",
  "Klebsiella"                      = "#0099FF",
  "Streptococcus"                   = "#EA32CB",
  "Unclassified Enterobacteriaceae" = "#196B24",
  "Bifidobacterium"                 = "#FFFF00",
  "Escherichia"                     = "#00CC00",
  "Collinsella"                     = "#9933FF",
  "Unclassified Eubacteriales"      = "#01CA7B",
  "Staphylococcus"                  = "#18376D",
  "Veillonella"                     = "#FEBF1A",
  "Phyllobacterium"                 = "#01FDFE"
)

# Define pie chart order
metagenome.df$Taxon <- factor(
  metagenome.df$Taxon,
  levels = metagenome.df$Taxon
)

ureabiome.df$Taxon <- factor(
  ureabiome.df$Taxon,
  levels = ureabiome.df$Taxon
)

# Prepare percentage labels
metagenome.df$Label <- ifelse(
  metagenome.df$Taxon == "Other",
  sprintf("Other\n%.1f%%", metagenome.df$RA * 100),
  ""
)

ureabiome.df$Label <- ifelse(
  ureabiome.df$Taxon != "Other" &
    ureabiome.df$RA >= 0.065,
  sprintf("%.1f%%", ureabiome.df$RA * 100),
  ""
)

ureabiome.df$TextColor <- ifelse(
  ureabiome.df$Taxon %in% c(
    "Staphylococcus",
    "Streptococcus",
    "Unclassified Enterobacteriaceae"
  ),
  "white",
  "black"
)

# Italicize genus names but not higher taxonomic ranks
taxon.labels <- function(x) {
  parse(
    text = ifelse(
      grepl("^Unclassified", x) |
        x %in% c("Other", "Ureabiome"),
      paste0("'", x, "'"),
      paste0("italic('", x, "')")
    )
  )
}

# Plot total metagenome composition
p1 <- ggplot(
  metagenome.df,
  aes(x = 1, y = RA, fill = Taxon)
) +
  geom_col(
    width = 1,
    colour = "white",
    linewidth = 0.5,
    position = position_stack(reverse = TRUE)
  ) +
  geom_text(
    aes(label = Label),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    colour = "white",
    size = 4.5
  ) +
  scale_fill_manual(values = taxon.colors) +
  coord_polar(
    theta = "y",
    start = pi / 2 - pi * ureabiome.total
  ) +
  labs(
    title = "Metagenome",
    subtitle = sprintf(
      "Ureabiome: %.1f%%",
      ureabiome.total * 100
    )
  ) +
  theme_void(base_family = "sans") +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

# Plot ureabiome taxonomic composition
p2 <- ggplot(
  ureabiome.df,
  aes(x = 1, y = RA, fill = Taxon)
) +
  geom_col(
    width = 1,
    colour = "white",
    linewidth = 0.5,
    position = position_stack(reverse = TRUE)
  ) +
  geom_text(
    aes(label = Label, colour = TextColor),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    size = 4.5
  ) +
  scale_fill_manual(
    values = taxon.colors,
    labels = taxon.labels
  ) +
  scale_colour_identity() +
  coord_polar(theta = "y", start = 0) +
  labs(title = "10 most abundant\nureabiome taxa") +
  theme_void(base_family = "sans") +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 9)
  ) +
  guides(fill = guide_legend(ncol = 2))

# Display underlying numerical data
print(metagenome.df)
print(ureabiome.df)

# Assemble figure panel
p <- p1 + p2 +
  plot_layout(
    widths = c(1, 1),
    guides = "collect"
  ) +
  plot_annotation(
    title = "SA infant stool (n = 19)"
  )

print(p)