library(edgeR)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(grid)

data_directory <- "/Users/axelalmet/Documents/Data/Omics/Veerus_RNASeq/Mammary"
figure_directory <- "/Users/axelalmet/Documents/PublicationSubmissions/Papers/InProgress/Veerus_BreastMilkUrea/Figures/"
results_directory <- "/Users/axelalmet/Documents/PublicationSubmissions/Papers/InProgress/Veerus_BreastMilkUrea/Results/"

# Load the saved edgeR object
y.female <- readRDS(file=paste0(results_directory, "lactating_mammary_rnaseq_females_edgeR.rds"))
fit.female <- readRDS(file=paste0(results_directory, "lactating_mammary_rnaseq_females_edgeR_fit.rds"))

# Load the data
meta_female <- read.csv(paste0(data_directory, "/metadata_mammary_females.csv"), row.names=1)
# meta_female[meta_female$TimepointCombined == "Weaning", "TimepointCombined"] <- "LateLactation"
meta_female[meta_female$Group == "Weaning_Conventional", "Group"] <- "LateLactation_Conventional"
meta_female[meta_female$Group == "Weaning_GF", "Group"] <- "LateLactation_GF"

# Preserve groups in their order of appearance in the metadata
conv_order <- c("Baseline_Conventional", "LatePregnancy_Conventional", "EarlyLactation_Conventional", "PeakLactation_Conventional", "LateLactation_Conventional")
gf_order <- c("Baseline_GF", "LatePregnancy_GF", "EarlyLactation_GF", "PeakLactation_GF", "LateLactation_GF")
group_order <- c(conv_order, gf_order)

ordered_female_samples <- meta_female[order(match(meta_female$Group, group_order)), ]$Azenta_ID
meta_female <- meta_female[
  match(ordered_female_samples, meta_female$Azenta_ID),
  ,
  drop = FALSE
]

# Plot the log2CPM values for visualisation
logcpm.female <- cpm(y.female, log=TRUE)
colnames(logcpm.female) <- rownames(y.female$samples)
logcpm.female <- logcpm.female[, ordered_female_samples]

logcpm.fit.female <- cpm(fit.female, log=TRUE)
colnames(logcpm.fit.female) <- rownames(fit.female$samples)
logcpm.fit.female <- logcpm.fit.female[, ordered_female_samples]

# Average per-timepoint across replicates
tt <- meta_female$Group

stopifnot(
  ncol(logcpm.female) == length(tt)
)

logcpm.female.time <- vapply(
  group_order,
  function(group) {
    rowMeans(
      logcpm.female[
        ,
        tt == group,
        drop = FALSE
      ],
      na.rm = TRUE
    )
  },
  FUN.VALUE = numeric(nrow(logcpm.female))
)

not_detected_col <- "#D9D9D9"


# ---------------------------
# Treatment_Timepoint fill colours
# ---------------------------
conventional_cols <- c(
  "Baseline" = "#c7e9c0",
  "LatePregnancy" = "#a1d99b",
  "EarlyLactation" = "#74c476",
  "PeakLactation" = "#006d2c",
  "LateLactation" = "#00441b"
)

gf_cols <- c(
  "Baseline" = "#efedf5",
  "LatePregnancy" = "#bcbddc",
  "EarlyLactation" = "#9e9ac8",
  "PeakLactation" = "#6a51a3",
  "LateLactation" = "#54278f"
)


# ---------------------------
# Treatment_Timepoint border colours
# ---------------------------

conventional_border_cols <- c(
  "Baseline" = "black",
  "LatePregnancy" = "black",
  "EarlyLactation" = "black",
  "PeakLactation" = "black",
  "LateLactation" = "black"
)

gf_border_cols <- c(
  "Baseline" = "black",
  "LatePregnancy" = "black",
  "EarlyLactation" = "black",
  "PeakLactation" = "black",
  "LateLactation" = "black"
)
# ---------------------------
# Custom top annotation
# This allows per-sample fill AND border colours
# ---------------------------
conventional_timepoint_graphics <- lapply(
  names(conventional_cols),
  function(group)
  {
    function(x, y, w, h)
    {
      grid.rect(
        x = x,
        y = y,
        width = w,
        height = h,
        gp = gpar(
          fill = conventional_cols[group],
          col  = conventional_border_cols[group],
          lwd  = 2
        )
      )
    }
  }
)

names(conventional_timepoint_graphics) <- names(conventional_cols)
conv_timepoint_order  <- gsub("_Conventional", "", conv_order)
conv_bottom_annot <- HeatmapAnnotation(
  Timepoint = anno_customize(
    conv_timepoint_order,
    graphics = conventional_timepoint_graphics
  ),
  annotation_name_side = "left"
)

gf_timepoint_graphics <- lapply(
  names(gf_cols),
  function(group)
  {
    function(x, y, w, h)
    {
      grid.rect(
        x = x,
        y = y,
        width = w,
        height = h,
        gp = gpar(
          fill = gf_cols[group],
          col  = gf_border_cols[group],
          lwd  = 2
        )
      )
    }
  }
)

names(gf_timepoint_graphics) <- names(gf_cols)
gf_timepoint_order  <- gsub("_GF", "", gf_order)

gf_bottom_annot <- HeatmapAnnotation(
  Timepoint = anno_customize(
    gf_timepoint_order,
    graphics = gf_timepoint_graphics
  ),
  annotation_name_side = "left"
)

library(RColorBrewer)
library(circlize)
spectral_cols <- rev(
  brewer.pal(11, "RdYlBu")
)

col_fun <- colorRamp2(
  seq(-5, 10, length.out = length(spectral_cols)),
  spectral_cols
)


########################################################################################################
#                      Plot core lactation genes as controls
########################################################################################################

lactation_genes <- c("Lalba", "B4galt1")
lactation_gene_info <- y.female$genes[which(y.female$genes$SYMBOL %in% lactation_genes), ]
lactation_gene_info <- lactation_gene_info[order(match(lactation_gene_info$SYMBOL, lactation_genes)), ]
lactation_genes <- rownames(lactation_gene_info)
lactation_genes_formatted <- lactation_gene_info$SYMBOL

logcpm.time.lact <- logcpm.female.time[lactation_genes, ]
rownames(logcpm.time.lact) <- lactation_genes_formatted

# Plot only conventionals
logcpm.time.lact.conv <- logcpm.time.lact[, conv_order]
colnames(logcpm.time.lact.conv) <- conv_timepoint_order
ht_conv <- Heatmap(
  logcpm.time.lact.conv,
  name = "Mean\nlogCPM",
  col = col_fun,
  bottom_annotation = conv_bottom_annot,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_column_names = TRUE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  rect_gp = gpar(
    col = "black",
    lwd = 0.5
  ),
  heatmap_legend_param = list(
    title = "Mean\nlogCPM"
  )
)

pdf(
  paste0(figure_directory, "Lactation_ConventionalFemales_Heatmap_Timepoint_Averages_veerus_mammary_rnaseq.pdf"),
  width = 4.0,
  height = 2.0
)

draw(
  ht_conv
)
dev.off()

logcpm.time.lact.gf <- logcpm.time.lact[, gf_order]
colnames(logcpm.time.lact.gf) <- gf_timepoint_order

# Plot only germ-free
ht_gf <- Heatmap(
  logcpm.time.lact.gf,
  name = "Mean\nlogCPM",
  col = col_fun,
  bottom_annotation = gf_bottom_annot,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_column_names = TRUE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  rect_gp = gpar(
    col = "black",
    lwd = 0.5
  ),
  heatmap_legend_param = list(
    title = "Mean\nlogCPM"
  )
)

pdf(
  paste0(figure_directory, "Lactation_GFFemales_Heatmap_Timepoint_Averages_veerus_mammary_rnaseq.pdf"),
  width = 4.0,
  height = 2.0
)

draw(
  ht_gf
)
dev.off()


########################################################################################################
#                      Plot aquaporins and urea transporters
########################################################################################################

aqp_gene_info <- y.female$genes[which(startsWith(y.female$genes$SYMBOL, "Aqp")), ]
aqp_gene_info <- aqp_gene_info[order(unlist(aqp_gene_info$ENTREZID)), ]
aqp_genes <- rownames(aqp_gene_info)
aqp_genes_formatted <- aqp_gene_info$SYMBOL

ut_gene_info <- y.female$genes[which(startsWith(y.female$genes$SYMBOL, "Slc14")), ]
ut_gene_info <- ut_gene_info[order(unlist(ut_gene_info$ENTREZID)), ]
ut_genes <- rownames(ut_gene_info)
ut_genes_formatted <- ut_gene_info$SYMBOL

aqp_ut_gene_info <- rbind(aqp_gene_info, ut_gene_info)
aqp_ut_genes <- rownames(aqp_ut_gene_info)
aqp_ut_genes_formatted <- aqp_ut_gene_info$SYMBOL

# logcpm.female.time <- t(logcpm.female.time)
logcpm.time.aqp_ut <- logcpm.female.time[aqp_ut_genes, ]
rownames(logcpm.time.aqp_ut) <- aqp_ut_genes_formatted

# Add fake row to show Slc14a2 (below threshold)
slc14a2_row <- matrix(
  NA_real_,
  nrow = 1,
  ncol = ncol(logcpm.time.aqp_ut),
  dimnames = list(
    "Slc14a2",
    colnames(logcpm.time.aqp_ut)
  )
)

if (!"Slc14a2" %in% rownames(logcpm.time.aqp_ut)) {
  
  slc14a1_index <- match(
    "Slc14a1",
    rownames(logcpm.time.aqp_ut)
  )
  
  if (is.na(slc14a1_index)) {
    
    # Fall back to adding it at the bottom
    logcpm.time.aqp_ut <- rbind(
      logcpm.time.aqp_ut,
      slc14a2_row
    )
    
  } else {
    
    logcpm.time.aqp_ut <- rbind(
      logcpm.time.aqp_ut[
        seq_len(slc14a1_index),
        ,
        drop = FALSE
      ],
      slc14a2_row,
      logcpm.time.aqp_ut[
        -seq_len(slc14a1_index),
        ,
        drop = FALSE
      ]
    )
  }
}

# Plot only conventionals
logcpm.time.aqp_ut.conv <- logcpm.time.aqp_ut[, conv_order]
colnames(logcpm.time.aqp_ut.conv) <- conv_timepoint_order
ht_conv <- Heatmap(
  logcpm.time.aqp_ut.conv,
  name = "Mean\nlogCPM",
  col = col_fun,
  na_col = not_detected_col,
  bottom_annotation = conv_bottom_annot,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_column_names = TRUE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  rect_gp = gpar(
    col = "black",
    lwd = 0.5
  ),
  heatmap_legend_param = list(
    title = "Mean\nlogCPM"
  )
)

not_detected_legend <- ComplexHeatmap::Legend(
  labels = "Not detected",
  legend_gp = gpar(
    fill = not_detected_col,
    col = "black"
  )
)

pdf(
  paste0(figure_directory, "AQP+UT_ConventionalFemales_Heatmap_Timepoint_Averages_Rescaled_Colours_veerus_mammary_rnaseq.pdf"),
  width = 4.0,
  height = 4.25
)

draw(
  ht_conv,
  heatmap_legend_list = list(
    not_detected_legend
  )
)
dev.off()

logcpm.time.aqp_ut.gf <- logcpm.time.aqp_ut[, gf_order]
colnames(logcpm.time.aqp_ut.gf) <- gf_timepoint_order

# Plot only germ-free
ht_gf <- Heatmap(
  logcpm.time.aqp_ut.gf,
  name = "Mean\nlogCPM",
  col = col_fun,
  na_col = not_detected_col,
  bottom_annotation = gf_bottom_annot,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_column_names = TRUE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  rect_gp = gpar(
    col = "black",
    lwd = 0.5
  ),
  heatmap_legend_param = list(
    title = "Mean\nlogCPM"
  )
)

not_detected_legend <- ComplexHeatmap::Legend(
  labels = "Not detected",
  legend_gp = gpar(
    fill = not_detected_col,
    col = "black"
  )
)

pdf(
  paste0(figure_directory, "AQP+UT_GFFemales_Heatmap_Timepoint_Averages_Rescaled_Colours_veerus_mammary_rnaseq.pdf"),
  width = 4.0,
  height = 4.25
)

draw(
  ht_gf,
  heatmap_legend_list = list(
    not_detected_legend
  )
)
dev.off()

########################################################################################################
#                      Plot urea cycle genes
########################################################################################################

urea_genes <- c("Nags", "Cps1", "Otc", "Ass1", "Asl", "Arg1", "Arg2", "Oat")

urea_gene_info <- y.female$genes[which(y.female$genes$SYMBOL %in% urea_genes), ]
urea_gene_info <- urea_gene_info[order(match(urea_gene_info$SYMBOL, urea_genes)), ]
urea_genes <- rownames(urea_gene_info)
urea_genes_formatted <- urea_gene_info$SYMBOL

logcpm.time.urea <- logcpm.female.time[urea_genes, ]
rownames(logcpm.time.urea) <- urea_genes_formatted

# Plot only conventionals
logcpm.time.urea.conv <- logcpm.time.urea[, conv_order]
colnames(logcpm.time.urea.conv) <- conv_timepoint_order
ht_conv <- Heatmap(
  logcpm.time.urea.conv,
  name = "Mean\nlogCPM",
  col = col_fun,
  na_col = not_detected_col,
  bottom_annotation = conv_bottom_annot,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_column_names = TRUE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  rect_gp = gpar(
    col = "black",
    lwd = 0.5
  ),
  heatmap_legend_param = list(
    title = "Mean\nlogCPM"
  )
)

not_detected_legend <- ComplexHeatmap::Legend(
  labels = "Not detected",
  legend_gp = gpar(
    fill = not_detected_col,
    col = "black"
  )
)

pdf(
  paste0(figure_directory, "UreaCycle_ConventionalFemales_Heatmap_Timepoint_Averages_veerus_mammary_rnaseq.pdf"),
  width = 4.0,
  height = 4.0
)

draw(
  ht_conv,
  heatmap_legend_list = list(
    not_detected_legend
  )
)
dev.off()

logcpm.time.urea.gf <- logcpm.time.urea[, gf_order]
colnames(logcpm.time.urea.gf) <- gf_timepoint_order

# Plot only germ-free
ht_gf <- Heatmap(
  logcpm.time.urea.gf,
  name = "Mean\nlogCPM",
  col = col_fun,
  na_col = not_detected_col,
  bottom_annotation = gf_bottom_annot,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_column_names = TRUE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  rect_gp = gpar(
    col = "black",
    lwd = 0.5
  ),
  heatmap_legend_param = list(
    title = "Mean\nlogCPM"
  )
)

not_detected_legend <- ComplexHeatmap::Legend(
  labels = "Not detected",
  legend_gp = gpar(
    fill = not_detected_col,
    col = "black"
  )
)

pdf(
  paste0(figure_directory, "UreaCycle_GFFemales_Heatmap_Timepoint_Averages_veerus_mammary_rnaseq.pdf"),
  width = 4.0,
  height = 4.0
)

draw(
  ht_gf,
  heatmap_legend_list = list(
    not_detected_legend
  )
)
dev.off()