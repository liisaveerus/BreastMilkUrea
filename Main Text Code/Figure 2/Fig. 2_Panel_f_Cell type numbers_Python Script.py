import scanpy as sc
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams['font.family'] = 'Arial'

data_directory = '../data/'
figure_directory = data_directory + 'Figures/'
sc.settings.figdir = figure_directory

adata = sc.read_h5ad(data_directory + 'nyquist22_merged.h5ad')

celltype_order = ['macrophage', 'neutrophil', 'eosinophil', 'dendritic cell', 'T cell', 'B cell', 'fibroblast', 'epithelial cell']

celltype_colours = {}
celltype_colours['macrophage'] = '#232323'
celltype_colours['neutrophil'] = '#232323'
celltype_colours['eosinophil'] = '#232323'
celltype_colours['dendritic cell'] = '#232323'
celltype_colours['T cell'] = '#232323'
celltype_colours['B cell'] = '#232323'
celltype_colours['fibroblast'] = '#da8c41'
celltype_colours['epithelial cell'] = '#7c5ea1'

numbers_df = adata.obs['cell_type__ontology_label'].value_counts()
numbers_df = numbers_df.loc[celltype_order]

numbers_df.to_csv(f'{data_directory}/nyquist22_celltype_merged_numbers.csv', index=True)

ax = numbers_df.plot(kind='bar', figsize=(2.65, 0.5), width=0.8, color=[celltype_colours[celltype] for celltype in celltype_order], legend=False)
ax.set_yscale('log')
ax.set_ylim(ax.get_ylim()[0], 105000)  # Set the upper limit of the y-axis to ~100000
ax.set_ylabel('Number of cells')
ax.set_xlabel('Cell type')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_linewidth(1.0)
ax.spines['bottom'].set_linewidth(1.0)

plt.savefig(f'{figure_directory}/nyquist22_celltype_merged_numbers.pdf', dpi=300, bbox_inches='tight')
# plt.show()