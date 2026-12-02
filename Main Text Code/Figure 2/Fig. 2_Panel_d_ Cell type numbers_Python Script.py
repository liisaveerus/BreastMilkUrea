import scanpy as sc
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import seaborn as sns

plt.rcParams['font.family'] = 'Arial'

data_directory = '../data/'
figure_directory = data_directory + 'Figures/'
sc.settings.figdir = figure_directory

adata = sc.read_h5ad(data_directory + 'reed24_Reed_WT.h5ad')
adata = adata[adata.obs['cell_type'] != 'unknown']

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
    "fibroblast of mammary gland": "fibroblast",    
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

celltype_colours = {}
celltype_colours['macrophage'] = '#232323'
celltype_colours['dendritic cell'] = '#232323'
celltype_colours['B cell'] = '#232323'
celltype_colours['IL cell'] = '#232323'
celltype_colours['T cell'] = '#232323'
celltype_colours['vascular cell'] = '#d1d3d6'
celltype_colours['fibroblast'] = '#da8c41'
celltype_colours['basal-myoepithelial cell of mammary gland'] = '#7c5ea1'
celltype_colours['mammary gland epithelial cell'] = '#7c5ea1'
celltype_colours['luminal adaptive secretory precursor cell of mammary gland'] = '#7c5ea1'
celltype_colours['luminal hormone-sensing cell of mammary gland'] = '#7c5ea1'

numbers_df = adata.obs['cell_type_merged'].value_counts()
numbers_df = numbers_df.loc[celltype_merged_order]

numbers_df.to_csv(f'{data_directory}/Reed24_WT_celltype_merged_numbers.csv', index=True)
print(numbers_df)

ax = numbers_df.plot(kind='bar', figsize=(3.75, 0.5), width=0.8, color=[celltype_colours[celltype] for celltype in celltype_merged_order], legend=False)
ax.set_yscale('log')
ax.set_ylim(ax.get_ylim()[0], 105000)  # Set the upper limit of the y-axis to ~100000
ax.set_ylabel('Number of cells')
ax.set_xlabel('Cell type')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_linewidth(1.0)
ax.spines['bottom'].set_linewidth(1.0)

plt.savefig(f'{figure_directory}/Reed24_WT_celltype_merged_numbers.pdf', dpi=300, bbox_inches='tight')
# plt.show()