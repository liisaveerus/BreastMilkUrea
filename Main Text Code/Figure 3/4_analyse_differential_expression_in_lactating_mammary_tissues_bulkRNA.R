library(dplyr)
library(edgeR)
library(stringr)
library(tximport)
library(rhdf5)
require(AnnotationHub)

# Get the correct annotations for the transcript IDs
ah <- AnnotationHub()

mm39_files <- query(ah, c("Mus musculus", "GRCm39", "108")) #We're searching for the mouse GRCm39.108 reference used to to align the data

edb <- ah[['AH109367']] # 
edb.info <- select(
  edb,
  keys = keys(edb, keytype = "TXID"),
  keytype = "TXID",
  columns = c(
    "TXIDVERSION",
    "GENEID",
    "GENEIDVERSION",
    "GENEBIOTYPE",
    "SYMBOL"
  )
)

# Use this to map the ENSEMBL ID to ENTREZ ID
library(org.Mm.eg.db)
library(AnnotationDbi)

data_directory <- "/Users/axelalmet/Documents/Data/Omics/Veerus_RNASeq/Mammary"
figure_directory <- "/Users/axelalmet/Documents/PublicationSubmissions/Papers/InProgress/Veerus_BreastMilkUrea/Figures/"
results_directory <- "/Users/axelalmet/Documents/PublicationSubmissions/Papers/InProgress/Veerus_BreastMilkUrea/Results/"

# Load the data
meta_female <- read.csv(paste0(data_directory, "/metadata_mammary_females.csv"))

meta_female <- meta_female %>%
  mutate(
    sample_number = as.integer(str_remove(Azenta_ID, "LV")),
    kallisto_folder = paste0("abundance_", sample_number - 32), # Accounts for samples starting from 41
    abundance_file = file.path(data_directory, "quant_unfiltered", kallisto_folder, "abundance.h5"),
  )

meta_female$Group <- paste(meta_female$TimepointCombined, meta_female$Treatment, sep="_") # Construct a group that is all of the different combinations (it's easier to do contrasts that way)

files <- meta_female$abundance_file
names(files) <- meta_female$Azenta_ID

tx2gene <- edb.info[, c("TXIDVERSION", "GENEIDVERSION")]

txi <- tximport(files, type = "kallisto",  tx2gene = tx2gene)
y.female <- DGEListFromTximport(txi, samples=meta_female) # Note that we do not set divide = TRUE because we want to do gene-level analysis for this

write.table(y.female$counts, file=paste0(data_directory, "/female_mammary_rnaseq_counts.tsv"), 
            sep = "\t",
            quote = FALSE,
            row.names = TRUE)
meta_female$Timepoint <- relevel(as.factor(meta_female$Timepoint), ref="Baseline")
meta_female$TimepointCombined <- relevel(as.factor(meta_female$TimepointCombined), ref="Baseline")
meta_female$Treatment <- relevel(as.factor(meta_female$Treatment), ref="Conventional")

# Add the gene annotations
edb.info.female <- edb.info[match(rownames(y.female),edb.info$GENEIDVERSION),]
y.female$genes <- cbind(y.female$genes,edb.info.female[,-1])

# Add ENTREZ IDs for GO analysis
genes.female <- y.female$genes$GENEID

entrez.female <- mapIds(
  org.Mm.eg.db,
  keys = genes.female,
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
)

y.female$genes$ENTREZID <- entrez.female

### Fit the female-only data
design.female <- model.matrix(~0 + Group, data = meta_female)
keep.female <- filterByExpr(y.female, design.female)
y.female <- y.female[keep.female, , keep.lib.sizes=FALSE]

y.female <- normLibSizes(y.female)

fit.female <- glmQLFit(y.female, design.female, robust=TRUE)

# Save the edgeR object for future use
# saveRDS(y.female, file=paste0(results_directory, "lactating_mammary_rnaseq_females_edgeR.rds"))
# saveRDS(fit.female, file=paste0(results_directory, "lactating_mammary_rnaseq_females_edgeR_fit.rds"))
y.female <- readRDS(file=paste0(results_directory, "lactating_mammary_rnaseq_females_edgeR.rds"))
fit.female <- readRDS(file=paste0(results_directory, "lactating_mammary_rnaseq_females_edgeR_fit.rds"))

########################################################################################################
#                      Testing time-specific effects in females
########################################################################################################

fdr <- 0.05

contrasts_female <- makeContrasts(Conventional_BaselinevsLatePregnancy = GroupLatePregnancy_Conventional - GroupBaseline_Conventional,
                                  Conventional_BaselinevsEarlyLactation = GroupEarlyLactation_Conventional - GroupBaseline_Conventional,
                                  Conventional_BaselinevsPeakLactation = GroupPeakLactation_Conventional - GroupBaseline_Conventional,
                                  Conventional_BaselinevsLateLactation = GroupLateLactation_Conventional - GroupBaseline_Conventional,
                                  GF_BaselinevsLatePregnancy = GroupLatePregnancy_GF - GroupBaseline_GF,
                                  GF_BaselinevsEarlyLactation = GroupEarlyLactation_GF - GroupBaseline_GF,
                                  GF_BaselinevsPeakLactation = GroupPeakLactation_GF - GroupBaseline_GF,
                                  GF_BaselinevsLateLactation = GroupLateLactation_GF - GroupBaseline_GF,
                                  ConventionalvsGF_LatePregnancy = (GroupLatePregnancy_GF - GroupBaseline_GF) - (GroupLatePregnancy_Conventional - GroupBaseline_Conventional),
                                  ConventionalvsGF_EarlyLactation = (GroupEarlyLactation_GF - GroupBaseline_GF) - (GroupEarlyLactation_Conventional - GroupBaseline_Conventional),
                                  ConventionalvsGF_PeakLactation = (GroupPeakLactation_GF - GroupBaseline_GF) - (GroupPeakLactation_Conventional - GroupBaseline_Conventional),
                                  ConventionalvsGF_LateLactation = (GroupLateLactation_GF - GroupBaseline_GF) - (GroupLateLactation_Conventional - GroupBaseline_Conventional),
                                  levels=design.female)

qlf_anytime_conventional <- glmQLFTest(fit.female, contrast=contrasts_female[, 
                                                                             c("Conventional_BaselinevsLatePregnancy",
                                                                               "Conventional_BaselinevsEarlyLactation",
                                                                               "Conventional_BaselinevsPeakLactation",
                                                                               "Conventional_BaselinevsLateLactation")])

tt_anytime_conventional <- topTags(qlf_anytime_conventional, n=Inf)$table
degs_anytime_conventional <- rownames(tt_anytime_conventional[tt_anytime_conventional$FDR < fdr, ])

qlf_anytime_gf <- glmQLFTest(fit.female, contrast=contrasts_female[, 
                                                                   c("GF_BaselinevsLatePregnancy",
                                                                     "GF_BaselinevsEarlyLactation",
                                                                     "GF_BaselinevsPeakLactation",
                                                                     "GF_BaselinevsLateLactation")])
tt_anytime_gf  <- topTags(qlf_anytime_gf, n=Inf)$table
degs_anytime_gf <- rownames(tt_anytime_gf[tt_anytime_gf$FDR < fdr, ])

qlf_anytime_conv_vs_gf <- glmQLFTest(fit.female, contrast=contrasts_female[, 
                                                                           c("ConventionalvsGF_LatePregnancy",
                                                                             "ConventionalvsGF_EarlyLactation",
                                                                             "ConventionalvsGF_PeakLactation",
                                                                             "ConventionalvsGF_LateLactation")])
tt_anytime_conv_vs_gf <- topTags(qlf_anytime_conv_vs_gf, n=Inf)$table
degs_anytime_conv_vs_gf <- rownames(tt_anytime_conv_vs_gf[tt_anytime_conv_vs_gf$FDR < fdr, ])

# Get the DEGs that change in both conventional and GF  mice across lactation stage but not the DEGs that change between conventional and GF
# degs_conv <- rownames(degs_anytime_conventional)
# degs_gf <- rownames(degs_anytime_gf)
# degs_interaction <- rownames(degs_anytime_conv_vs_gf)

degs_shared_candidate <- setdiff(
  intersect(degs_anytime_conventional, degs_anytime_gf),
  degs_anytime_conv_vs_gf
)

# Save the different DEG lists for further analysis
write.csv(tt_anytime_conventional, file=paste0(results_directory, "edgeR_DE_timepoint_conventional_lactating_mammary_rnaseq.csv"))
write.csv(tt_anytime_gf, file=paste0(results_directory, "edgeR_DE_timepoint_gf_lactating_mammary_rnaseq.csv"))
write.csv(tt_anytime_conv_vs_gf, file=paste0(results_directory, "edgeR_DE_conventional_vs_gf_lactating_mammary_rnaseq.csv"))
write.csv(degs_shared_candidate, file=paste0(results_directory, "conserved_stage_dependent_genes_lactating_mammary_rnaseq.csv"))

