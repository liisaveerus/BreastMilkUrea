import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse import csr_matrix

plt.rcParams['font.family'] = 'Arial'

data_directory = '../data/'
sc.settings.figdir = data_directory + 'Figures/'

adata = sc.read_h5ad(data_directory + 'nyquist22_merged.h5ad')

celltype_label = 'cell_type__ontology_label' # Or cell_type__ontology_label, we'll do both

timepoint_order = ['early', 'transitional', 'mature', 'late_1', 'late_2', 'late_3', 'late_4']

aqp_ut_genes = ['AQP3', 'AQP7', 'AQP9', 'AQP10', 'SLC14A1', 'SLC14A2']
aqp_ut_genes = [gene for gene in aqp_ut_genes if gene in adata.var_names]

urea_cycle_genes = ['NAGS', 'CPS1', 'OTC', 'ASS1', 'ASL', 'ARG1', 'ARG2', 'OAT']
urea_cycle_genes = [gene for gene in urea_cycle_genes if gene in adata.var_names]

celltype_colours = {'epithelial cell': "#1f78b4",
                    'fibroblast': "#f16913",
                    'neutrophil': "#fb9a99",
                    'eosinophil': "#fccde5",
                    'macrophage': "#00441b",
                'dendritic cell': "#addd8e",
                'T cell': "#3f007d",
                'B cell': "#9e9ac8"}

celltype_order = ['macrophage', 'neutrophil', 'eosinophil', 'dendritic cell', 'T cell', 'B cell', 'fibroblast', 'epithelial cell']

min_nonzero_fraction = 0.1

# We want to remove genes that are expressed in less than 10% of cells in any cell type. So we will filter the genes based on this criterion.
filtered_aqp_ut_genes = []
for gene in aqp_ut_genes:
    gene_expression = adata[:, gene].X
    if isinstance(gene_expression, csr_matrix):
        gene_expression = gene_expression.toarray().flatten()

    for celltype in adata.obs[celltype_label].unique():
        celltype_mask = adata.obs[celltype_label] == celltype
        gene_expression_celltype = gene_expression[celltype_mask]
        nonzero_fraction = np.sum(gene_expression_celltype > 0) / len(gene_expression_celltype)
        if nonzero_fraction >= min_nonzero_fraction:
            filtered_aqp_ut_genes.append(gene)
            break  # No need to check other cell types if this one passes

print(filtered_aqp_ut_genes)

filtered_urea_cycle_genes = []
for gene in urea_cycle_genes:
    gene_expression = adata[:, gene].X
    if isinstance(gene_expression, csr_matrix):
        gene_expression = gene_expression.toarray().flatten()

    for celltype in adata.obs[celltype_label].unique():
        celltype_mask = adata.obs[celltype_label] == celltype
        gene_expression_celltype = gene_expression[celltype_mask]
        nonzero_fraction = np.sum(gene_expression_celltype > 0) / len(gene_expression_celltype)
        if nonzero_fraction >= min_nonzero_fraction:
            filtered_urea_cycle_genes.append(gene)
            break  # No need to check other cell types if this one passes

print(filtered_urea_cycle_genes)

dp_aqp_ut = sc.pl.dotplot(adata,
            var_names=filtered_aqp_ut_genes,
            groupby=celltype_label,
            categories_order=celltype_order, 
            cmap='RdYlBu_r',
            swap_axes=True,
            show=False,
            vmin=0.0,
            vmax=1.0,
            dot_max=1.0,
            return_fig=True,
            save = '_nyquist22_AQP+UT_filtered_' + celltype_label + '.pdf')

mean_expression = dp_aqp_ut.dot_color_df.copy()
fraction_expressing = dp_aqp_ut.dot_size_df.copy()

print(mean_expression)
print(fraction_expressing)

dp_urea_cycle = sc.pl.dotplot(adata,
            var_names=filtered_urea_cycle_genes,
            groupby=celltype_label,
            categories_order=celltype_order, 
            cmap='RdYlBu_r',
            swap_axes=True,
            show=False,
            vmin=0.0,
            vmax=1.0,
            dot_max=1.0,
            return_fig=True,
            save = '_nyquist22_UreaCycle_filtered_' + celltype_label + '.pdf')
            
mean_expression = dp_urea_cycle.dot_color_df.copy()
fraction_expressing = dp_urea_cycle.dot_size_df.copy()

print(mean_expression)
print(fraction_expressing)