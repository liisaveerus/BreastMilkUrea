import scanpy as sc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

plt.rcParams['font.family'] = 'Arial'

sc.settings.figdir = '/Users/axelalmet/Documents/Data/Omics/Reed2024/Figures/'
data_directory = '/Users/axelalmet/Documents/Data/Omics/Reed2024/'
adata = sc.read_h5ad(data_directory + 'reed24_Reed_WT.h5ad')
adata = adata[adata.obs['cell_type'] != 'unknown']

# Going to hack it, but I can do it properly later
celltype_order = [
   "macrophage",
   "dendritic cell", 
   "class switched memory B cell",
    "naive B cell",
    "unswitched memory B cell",
    "plasma cell",
    "innate lymphoid cell",
    "natural killer cell",
   "CD4-positive helper T cell",
   "CD8-positive, alpha-beta memory T cell",
    "effector memory CD8-positive, alpha-beta T cell",
   "mature NK T cell", 
    "naive thymus-derived CD4-positive, alpha-beta T cell",
   "Tc1 cell",
   "endothelial cell of lymphatic vessel",
   "capillary endothelial cell",
    "endothelial cell of artery",
    "endothelial tip cell",
    "vein endothelial cell",
    "perivascular cell",
   "fibroblast of mammary gland",
    "basal-myoepithelial cell of mammary gland",
   "mammary gland epithelial cell",
   "luminal adaptive secretory precursor cell of mammary gland",
   "luminal hormone-sensing cell of mammary gland",
   "unknown"
]

adata.obs['cell_type_merged'] = adata.obs['cell_type'].replace({
    'class switched memory B cell': 'B cell',
    'naive B cell': 'B cell',
    'unswitched memory B cell': 'B cell',
    'plasma cell': 'B cell',
    'innate lymphoid cell': 'IL cell',
    'natural killer cell': 'IL cell',
    'CD4-positive helper T cell': 'T cell',
    'CD8-positive, alpha-beta memory T cell': 'T cell',
    'effector memory CD8-positive, alpha-beta T cell': 'T cell',
    'mature NK T cell': 'T cell',
    'naive thymus-derived CD4-positive, alpha-beta T cell': 'T cell',
    'Tc1 cell': 'T cell',
    "capillary endothelial cell": "vascular cell",
    "endothelial cell of artery": "vascular cell",
    "endothelial tip cell": "vascular cell",
    "vein endothelial cell": "vascular cell",
    "perivascular cell": "vascular cell",
    "fibroblast of mammary gland": "fibroblast"
})

celltype_merged_order = ['macrophage',
                         'dendritic cell',
                         'B cell',
                         'IL cell',
                         'T cell',
                         'vascular cell',
                         'fibroblast',
                        'basal-myoepithelial cell of mammary gland',
                         'mammary gland epithelial cell',
                         'luminal adaptive secretory precursor cell of mammary gland',
                         'luminal hormone-sensing cell of mammary gland']

# Artificially stack zeros in the matrix for missing genes, so that the dotplot function doesn't throw an error
urea_permissible_aqps = ['AQP3', 'AQP7', 'AQP9', 'AQP10']
# aqp_genes = sorted([gene for gene in adata.var_names if gene.startswith('AQP') and gene not in urea_permissible_aqps])
aqp_ut_genes = urea_permissible_aqps + ['SLC14A1', 'SLC14A2']
aqp_ut_genes = [gene for gene in aqp_ut_genes if gene in adata.var_names]
urea_cycle_genes = ['NAGS', 'CPS1', 'OTC', 'ASS1', 'ASL', 'ARG1', 'ARG2', 'OAT']
urea_cycle_genes = [gene for gene in urea_cycle_genes if gene in adata.var_names]

adata.obs["cell_type_merged"] = pd.Categorical(
    adata.obs["cell_type_merged"],
    categories=celltype_merged_order,
    ordered=True,
)

min_nonzero_fraction = 0.1

# We want to remove genes that are expressed in less than 10% of cells in any cell type. So we will filter the genes based on this criterion.
filtered_aqp_ut_genes = []
for gene in aqp_ut_genes:
    gene_expression = adata[:, gene].X
    if isinstance(gene_expression, csr_matrix):
        gene_expression = gene_expression.toarray().flatten()

    for celltype in adata.obs['cell_type_merged'].unique():
        celltype_mask = adata.obs['cell_type_merged'] == celltype
        gene_expression_celltype = gene_expression[celltype_mask]
        nonzero_fraction = np.sum(gene_expression_celltype > 0) / len(gene_expression_celltype)
        if nonzero_fraction >= min_nonzero_fraction:
            filtered_aqp_ut_genes.append(gene)
            break  # No need to check other cell types if this one passes

filtered_urea_cycle_genes = []
for gene in urea_cycle_genes:
    gene_expression = adata[:, gene].X
    if isinstance(gene_expression, csr_matrix):
        gene_expression = gene_expression.toarray().flatten()

    for celltype in adata.obs['cell_type_merged'].unique():
        celltype_mask = adata.obs['cell_type_merged'] == celltype
        gene_expression_celltype = gene_expression[celltype_mask]
        nonzero_fraction = np.sum(gene_expression_celltype > 0) / len(gene_expression_celltype)
        if nonzero_fraction >= min_nonzero_fraction:
            filtered_urea_cycle_genes.append(gene)
            break  # No need to check other cell types if this one passes

# I need to add AQP7 back into filtered_aqp_ut_genes because it's kept in another dataset
filtered_aqp_ut_genes.insert(1, 'AQP7')  # Insert AQP7 at index 1

print(filtered_aqp_ut_genes)

dp_aqp_ut = sc.pl.dotplot(
    adata,
    var_names=filtered_aqp_ut_genes,
    groupby="cell_type_merged",
    categories_order=celltype_merged_order,
    cmap="RdYlBu_r",
    swap_axes=True,
    show=False,
    vmin=0.0,
    vmax=0.5,
    dot_max=1.0,
    save="reed24_AQP+UT_filtered_cell_type_merged.pdf",
    return_fig=True,
)

mean_expression = dp_aqp_ut.dot_color_df.copy()
fraction_expressing = dp_aqp_ut.dot_size_df.copy()

mean_expression.to_csv(f'{data_directory}/reed24_WT_AQP+UT_filtered_mean_expression_cell_type_merged.csv', index=True)
fraction_expressing.to_csv(f'{data_directory}/reed24_WT_AQP+UT_filtered_fraction_expressing_cell_type_merged.csv', index=True)

dp_urea_cycle = sc.pl.dotplot(
    adata,
    var_names=filtered_urea_cycle_genes,
    groupby="cell_type_merged",
    categories_order=celltype_merged_order,
    cmap="RdYlBu_r",
    swap_axes=True,
    show=False,
    dot_max=1.0,
    vmin=0.0,
    vmax=0.5,
    save="reed24_UreaCycle_filtered_cell_type_merged.pdf",
    return_fig=True,
)

mean_expression = dp_urea_cycle.dot_color_df.copy()
fraction_expressing = dp_urea_cycle.dot_size_df.copy()

mean_expression.to_csv(f'{data_directory}/reed24_WT_UreaCycle_filtered_mean_expression_cell_type_merged.csv', index=True)
fraction_expressing.to_csv(f'{data_directory}/reed24_WT_UreaCycle_filtered_fraction_expressing_cell_type_merged.csv', index=True)
