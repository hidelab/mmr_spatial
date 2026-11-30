# -*- coding: utf-8 -*-
"""
Created on Sun Nov 23 21:33:24 2025

@author: BowenGu
"""

import os
# Check your CPU cores
cpu_count = os.cpu_count()
print(f"Your system has {cpu_count} CPU cores")
#48 CPU core
# Set thread limits BEFORE any imports
os.environ['OPENBLAS_NUM_THREADS'] = '24'
os.environ['MKL_NUM_THREADS'] = '24'
os.environ['OMP_NUM_THREADS'] = '24'
os.environ['NUMEXPR_NUM_THREADS'] = '24'

import anndata as ad
import pandas as pd
import scanpy as sc
import scanpy.external as sce
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np


wd = '//triton9.hms.harvard.edu/BowenGu/Analysis/DKO/'
output = wd + '01/'
if not os.path.isdir(output):
    os.mkdir(output)
    print('Created ' + str(output))
else:
    print('Found existing ' + str(output))


filename = "DKO_"

pc = 25
SEED=0

# my_palette =['#ffe119', '#3cb44b', '#e6194B', '#4363d8', '#f58231', 
# '#911eb4', '#42d4f4', '#f032e6', '#bfef45', '#fabed4', 
# '#469990', '#dcbeff', '#f48fb1', '#800000', '#9A6324',
# '#aaffc3', '#808000']

#%%
def process_anndata(path, name):
    """
    Reads a loom file, processes it, and returns an anndata object.
    
    Args:
        path (str): The path to the directory containing the loom file.
        name (str): The name to prefix the observation index with.
        
    Returns:
        anndata.AnnData: The processed anndata object.
    """
    adata = ad.read_loom(f"{path}segmentation_counts.loom")
    adata.var_names = adata.var["Name"]
    adata.obs.index = [f'{name}_{cell}' for cell in adata.obs.index]
    adata.obs.index.name = None
    return adata

# Define the sample paths and group them in a dictionary
sample_paths = {
    'WT1': '//triton9.hms.harvard.edu/BowenGu/251123_WT-4/outs/analysis/segmentation/baysor7/outs_cp7z3d/',
    'WT2': '//triton9.hms.harvard.edu/BowenGu/251227_DKO/outs/analysis/segmentation/baysor7/outs_C/',
    'WT3': '//triton9.hms.harvard.edu/BowenGu/251231_DKO/outs/analysis/segmentation/baysor7/outs_A/',
    'DKO1': '//triton9.hms.harvard.edu/BowenGu/251124_DKO-1/outs/analysis/segmentation/baysor7/outs_sub1/',
    'DKO2': '//triton9.hms.harvard.edu/BowenGu/251227_DKO/outs/analysis/segmentation/baysor7/outs_D/',
    'DKO3': '//triton9.hms.harvard.edu/BowenGu/251231_DKO/outs/analysis/segmentation/baysor7/outs_C/',
    'DKO4': '//triton9.hms.harvard.edu/BowenGu/251228_DKO2/outs/analysis/segmentation/baysor7/outs_sub2/',
}

# Process each sample and store the results
adata_list = []
adata_keys = []
for name, path in sample_paths.items():
    adata_list.append(process_anndata(path, name))
    adata_keys.append(name)

# Concatenate the AnnData objects
adata = ad.concat(
    adata_list,
    join="inner",
    label="sample",
    keys=adata_keys,
    merge='unique'
)

# Create the 'condition' column
condition_map = {'W': 'WT', 'D': 'KO'}
adata.obs['condition'] = adata.obs['sample'].str[0].map(condition_map)                    

# 1. Calculate metrics
sc.pp.calculate_qc_metrics(adata, inplace=True)


# 2. Visualize distributions
sc.pl.violin(adata, ['total_counts', 'n_genes_by_counts'], jitter=0.4, multi_panel=True)

# Histogram with a log scale is often more informative
plt.hist(adata.obs['total_counts'], bins=50)
plt.xlabel('Total Counts')
plt.ylabel('Number of Cells')
plt.show()


# Sort counts in descending order
counts = np.sort(adata.obs['total_counts'])[::-1]

plt.plot(range(len(counts)), counts)
plt.yscale('log')
plt.xscale('log')
plt.xlabel('Rank')
plt.ylabel('Total Counts')
plt.title('Knee Plot for Filtering Thresholds')
plt.axhline(y=50, color='r', linestyle='--') # Your proposed threshold
plt.show()

sc.pp.filter_cells(adata, min_counts=30)
sc.pp.filter_genes(adata, min_cells=3)
adata.X.shape
#(2275740, 740)

# Make a copy of the raw counts before normalization
adata.layers["counts"] = adata.X.copy()
adata.raw = adata

#%%
# Save as h5ad 
adata.write_h5ad(wd + filename + 'with_blank.h5ad')

adata = sc.read(wd + filename + 'with_blank.h5ad')


#%%
adata.obs.drop('lifespan', axis=1, inplace=True)

# 1. Check how many cells you have before filtering
print(f"Original cells: {adata.n_obs}")
#(330115)
# 2. Apply the filter
# We keep cells where confidence is Greater Than or Equal to 0.6
adata = adata[adata.obs['avg_assignment_confidence'] >= 0.6].copy()

# 3. Check the result
print(f"Cells after filtering: {adata.n_obs}")
#(328211)


#%%
adata.var['blank'] = adata.var_names.str.startswith('Blank-')

adata_original = adata.copy()

# # This requires a step from scanpy's QC tutorial
# sc.pp.calculate_qc_metrics(adata, qc_vars=['blank'], percent_top=None, inplace=True)

# # Plot the distribution
# plt.figure(figsize=(8, 5))
# sns.histplot(adata.obs['pct_counts_blank'], kde=True, bins=50)
# plt.title('Distribution of % Blank Counts')
# plt.xlabel('% Blank Counts')
# plt.ylabel('Number of Cells')
# plt.show()

# # Filter bad cells based on this metric (e.g., remove cells with > 5% noise)
# # adata = adata[adata.obs['pct_counts_blank'] < 5, :]

# # Calculate the 99th percentile (excluding the top 1% worst cells)
# cutoff = np.percentile(adata.obs['pct_counts_blank'], 99)
# print(f"99th percentile cutoff: {cutoff:.2f}%")
# # 7.47%
# # Apply the filter
# adata = adata[adata.obs['pct_counts_blank'] < cutoff, :]
# #(2245493, 740)
# total_rna_all = adata.X.sum()
# print(f"Total reads in dataset: {total_rna_all}")
# # 366944704
#%%
# Create a new view/object without the blank genes
adata = adata[:, ~adata.var['blank']].copy()

#%%

# Normalizing to median total counts
sc.pp.normalize_total(adata)
# Logarithmize the data
sc.pp.log1p(adata) 
adata.raw = adata
# feature selection
sc.pp.scale(adata, max_value=10)

# Dimensionality Reduction
sc.tl.pca(adata, svd_solver='arpack', random_state=SEED)

sc.pl.pca_variance_ratio(adata, n_pcs = 50, log=True)

sc.pp.neighbors(adata, n_pcs = pc, metric = 'cosine', random_state=SEED)

sc.tl.umap(adata, min_dist=0.1, random_state=SEED)

sc.pl.umap(adata)

sc.pl.umap(
    adata,
    color = ['condition'],
)

#%%
# harmony
sce.pp.harmony_integrate(adata, 'sample')
adata.obsm['X_pca'] = adata.obsm['X_pca_harmony']
sc.pp.neighbors(adata, n_pcs = pc, metric = 'cosine', random_state=SEED)
sc.tl.umap(adata, min_dist=0.1, random_state=SEED)

#%%
# clustering
sc.tl.leiden(
    adata,  
    resolution=1.5, 
    flavor="leidenalg",
    random_state=SEED
)

# plot
fig, ax = plt.subplots(figsize=(6, 6))
sc.pl.umap(
    adata,
    color="leiden",
    legend_loc="on data",
    show=False,
    ax=ax
)
#plt.savefig(output + filename + '_umap_harmony.pdf', bbox_inches='tight')
plt.savefig(output + filename + "leiden.png", dpi=300, bbox_inches="tight")
plt.close()

fig, ax = plt.subplots(figsize=(6, 6))
sc.pl.umap(
    adata,
    color="leiden",
    legend_loc="on data",
    # show=False,
    ax=ax
)

# Obtain cluster-specific differentially expressed genes
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")

# Re-compute the dendrogram for the current set of clusters
sc.tl.dendrogram(adata, groupby='leiden')

#sc.settings.set_figure_params(dpi_save=300, format='pdf')
sc.pl.rank_genes_groups_dotplot(
    adata,
    groupby="leiden",
    standard_scale="var",
    n_genes=5,
#    swap_axes=True,
    show=False
)
plt.savefig(output + filename + 'dotplot_15.pdf', bbox_inches='tight')
plt.close()


# Get all cluster labels
group_names = adata.obs["leiden"].unique()  

# Create a DataFrame for all groups and add cluster names
df_list = []
for group in group_names:
    df = sc.get.rank_genes_groups_df(adata, group=group)
    df["cluster"] = group  # Add cluster name as a new column
    df_list.append(df)

# Combine all into one DataFrame
df_all = pd.concat(df_list, ignore_index=True)


df_all.to_csv(output + filename + "DE_genes_res_1.5.csv", index=False)

top10_df = df_all.groupby('cluster').head(10)
top10_df.to_csv(output + filename + "top10_DE_genes_res_1.5.csv", index=False)

#%%
# adata.write_h5ad(output + filename + 'harm.h5ad')

# adata = sc.read(output + filename + 'harm.h5ad')

#%%

# Extract the coordinate columns and convert them to a numpy array
coords = adata.obs[['x', 'y']].to_numpy()
# Assign this array to the correct key in .obsm
adata.obsm['spatial'] = coords

#Check spatial cell type on specific sample
# adata_L1 = adata[adata.obs['sample'] == 'L1']
# sc.pl.spatial(adata_L1, color="leiden", title="L1", spot_size=20)



#%%

# annotate cell types
cluster2celltype = {
    '0': "Fibroblast",
    '1': "Macrophage (Cxcl16+)",
    '2': "Tumor",
    '3': "Macrophage (Arg1+)",
    '4': "Macrophage (Mrc1+)",
    '5': "Tumor",
    '6': "Myofibroblast",
    '7': "Mast Cell",
    '8': "Endothelial Cell",
    '9': "Neutrophil",
    '10': "CD8+ T",
    '11': "Basal/Luminal",
    '12': "Treg",
    '13': "NK",
    '14': "Adipocyte",
    '15': "DC (Ccr7+)",
    '16': "cDC1",
    '17': "pDC",
}

adata.obs['Tier1_celltype'] = adata.obs['leiden'].map(cluster2celltype)

cluster2group = {
    # Epithelial cells
    '2': 'Epithelial',
    '5': 'Epithelial',
    '11': 'Epithelial',
    # Stromal cells
    '0': 'Stromal',
    '6': 'Stromal',
    '8': 'Stromal',
    '14': 'Stromal',
    # Immune cells
    '1': 'Myeloid',
    '3': 'Myeloid',
    '4': 'Myeloid',
    '7': 'Myeloid',
    '9': 'Myeloid',
    '15': 'Myeloid',
    '16': 'Myeloid',
    '17': 'Myeloid',
    
    '10': 'Lymphoid',
    '12': 'Lymphoid',
    '13': 'Lymphoid',
    }

adata.obs['Tier1_group'] = adata.obs['leiden'].map(cluster2group)

# Verify the assignment
print(adata.obs['Tier1_celltype'].value_counts())
# print(adata.obs['Tier1_group'].value_counts())
print(adata.obs['sample'].value_counts())

#%%
# Define your lineage-aware palette
lineage_palette = {
    # --- Epithelial (Reds/Pinks) ---
    'Tumor': '#7f4f24',            # Deep Brown
    'Basal/Luminal': '#a68a64',            # Light Brown
    
    # --- Myeloid (Greens) ---
    'Macrophage (Cxcl16+)': '#1b7837', # Dark Green
    'Macrophage (Arg1+)': '#4daf4a',   # Medium Green
    'Macrophage (Mrc1+)': '#91cf60',   # Light Green
    'Mast Cell': '#b5e48c',           # Pale Green
    'Neutrophil': '#bfd8bd',          # Yellowish (often grouped near myeloid)
    'DC (Ccr7+)': '#68b0ab',          # Grass Green
    'cDC1': '#8fc0a9',                # Lime Green
    'pDC': '#c8d5b9',                 # Very Pale Green
    
    # --- Lymphoid (Blues/Purples) ---
    'CD8+ T': '#e3170a',         # Red
    'Treg': '#f77f00',                # Orange
    'NK': '#ffa5ab',             # Pink
    
    # --- Stromal (Greys/Browns/Teals) ---
    'Fibroblast': '#ddbdfc',          # Dark Grey
    'Myofibroblast': '#bbadff',       # Medium Grey
    'Endothelial Cell': '#788bff',    # Deep Teal
    'Adipocyte': '#9bb1ff',           # Brown
}

# Define the logical order by lineage
lineage_order = [
    # --- Epithelial ---
    'Tumor', 'Basal/Luminal',
    
    # --- Myeloid ---
    'Macrophage (Cxcl16+)', 'Macrophage (Arg1+)', 'Macrophage (Mrc1+)', 
    'Mast Cell', 'Neutrophil', 'DC (Ccr7+)', 'cDC1', 'pDC',
    
    # --- Lymphoid ---
    'CD8+ T', 'Treg', 'NK',
    
    # --- Stromal ---
    'Fibroblast', 'Myofibroblast', 'Endothelial Cell', 'Adipocyte'
]

# 1. Ensure the column is categorical
adata.obs['Tier1_celltype'] = adata.obs['Tier1_celltype'].astype('category')

# 2. Reorder based on your list
# Note: Ensure every cell type present in your data is included in lineage_order
adata.obs['Tier1_celltype'] = adata.obs['Tier1_celltype'].cat.reorder_categories(
    [c for c in lineage_order if c in adata.obs['Tier1_celltype'].cat.categories],
    ordered=True
)

#%%

# Update your plotting code to use this dictionary
fig, ax = plt.subplots(figsize=(6, 6))
sc.pl.umap(
    adata, 
    color="Tier1_celltype", 
    size=2,
    palette=lineage_palette, # Use the dictionary here
    frameon=False,
    ax=ax,
    show=False
)
ax.set_title(None)
plt.savefig(output + filename + "lineage_celltype.png", dpi=300, bbox_inches="tight")
plt.close()

#%%
import matplotlib.colors as mcolors
grey_red_cmap = mcolors.LinearSegmentedColormap.from_list("mid_grey", ["#e0e0e0", "grey", "red"])

fig, ax = plt.subplots(figsize=(4, 4))
sc.pl.umap(
    adata,
    size = 2,
    color=['Cxcl16'],
    cmap=grey_red_cmap,
    #cmap='magma',
    show=False,
    frameon=False,
    ax=ax,
)
plt.savefig(output + filename + "Cxcl16_1.png", dpi=300, bbox_inches="tight")
plt.close()

fig, ax = plt.subplots(figsize=(4, 4))
sc.pl.umap(
    adata,
    size = 2,
    color=['Cxcr6'],
    cmap=grey_red_cmap,
    #cmap='magma',
    show=False,
    frameon=False,
    ax=ax,
)
plt.savefig(output + filename + "Cxcr6_1.png", dpi=300, bbox_inches="tight")
plt.close()

fig, ax = plt.subplots(figsize=(4, 4))
sc.pl.umap(
    adata,
    size = 2,
    color=['Il15'],
    cmap=grey_red_cmap,
    show=False,
    frameon=False,
    ax=ax,
)
plt.savefig(output + filename + "Il15.png", dpi=300, bbox_inches="tight")
plt.close()

fig, ax = plt.subplots(figsize=(4, 4))
sc.pl.umap(
    adata,
    size = 2,
    color=['Sox18'],
    cmap=grey_red_cmap,
    show=False,
    frameon=False,
    ax=ax,
)
plt.savefig(output + filename + "Sox18.png", dpi=300, bbox_inches="tight")
plt.close()


#%%
# Obtain cluster-specific differentially expressed genes
sc.tl.rank_genes_groups(adata, groupby="Tier1_celltype", method="wilcoxon")
# Re-compute the dendrogram for the current set of clusters
sc.tl.dendrogram(adata, groupby='Tier1_celltype')

sc.pl.rank_genes_groups_dotplot(
    adata,
    groupby="Tier1_celltype",
    standard_scale="var",
    n_genes=5,
#    swap_axes=True,
    show=False
)
plt.savefig(output + 'Tier1_celltype_dotplot.pdf', bbox_inches='tight')
# plt.savefig(output + subname + "Tier2_celltype_dotplot.png", dpi=300, bbox_inches="tight")
plt.close()

#%%
import pandas as pd
import matplotlib.pyplot as plt

# 1. Create the contingency table
tmp = pd.crosstab(adata.obs['condition'], adata.obs['Tier1_celltype'])

# 2. Normalize to proportions
prox = tmp.div(tmp.sum(axis=1), axis=0)

# 3. REORDER the rows here
# Replace 'WT' and 'KO' with the exact names in your adata.obs['condition']
target_order = ['WT', 'KO'] 
prox = prox.reindex(target_order)

# 4. Plot
ax = prox.plot(kind='bar', 
               stacked=True, 
               figsize=(6, 6), 
               color= lineage_palette,
               width=0.9
               )

plt.legend(title='Cell Type', bbox_to_anchor=(1.05, 1), loc='upper left')
plt.ylabel('Proportion of Cells')
plt.xticks(rotation=0)
plt.tight_layout()
plt.savefig(output + filename + 'proportion2.png',dpi=300, bbox_inches='tight')
plt.close()

#%%
import pandas as pd
import matplotlib.pyplot as plt

# 1. Create and normalize (Same as your code)
tmp = pd.crosstab(adata.obs['condition'], adata.obs['Tier1_celltype'])
prox = tmp.div(tmp.sum(axis=1), axis=0)

# 3. REORDER rows
target_order = ['WT', 'KO'] 
prox = prox.reindex(target_order)

# 4. Plot
# Increase 'width' to decrease the interval (0.8 is usually a good balance)
ax = prox.plot(kind='bar', 
               stacked=True, 
               figsize=(8, 8), 
               # color= my_palette, 
               width=0.8, # Increased width makes the gap smaller
               edgecolor='black',
               color= lineage_palette,
               linewidth=0.5
               )

# 5. Add proportions on the bar segments
for c in ax.containers:
    # We only show labels if the segment is large enough to see (e.g., > 3%)
    # Otherwise, the text overlaps and becomes unreadable.
    labels = [f'{v.get_height():.1%}' if v.get_height() > 0.01 else '' for v in c]
    
    ax.bar_label(c, labels=labels, label_type='center', fontsize=9, color='white', fontweight='bold')

# Formatting
plt.legend(title='Cell Type', bbox_to_anchor=(1.05, 1), loc='upper left')
plt.ylabel('Proportion of Cells')
plt.xticks(rotation=0)

# Optional: Set the physical box to be square
ax.set_box_aspect(1)

plt.tight_layout()
plt.savefig(output + filename + 'proportion3.png', dpi=300, bbox_inches='tight')
plt.close()

#%%
#################-------Heatmap of cell type proportion change-------#######################
# --- 1. Get the raw cell counts ---
# Create a cross-tabulation of cell types (rows) vs. conditions (columns)
counts_df = pd.crosstab(adata.obs['Tier1_celltype'], adata.obs['condition'])

# --- 2. Order your columns chronologically ---
# pandas will sort alphabetically ('Early', 'Late', 'Normal')
# Let's re-order them logically.
condition_order = ['WT', 'KO']
counts_df = counts_df[condition_order]

# --- 3. Calculate relative abundance (column-wise) ---
# This calculates the proportion of each cell type *within* each condition.
# (e.g., "T-cells make up 25% of the 'Early' condition")
# We divide each column by that column's sum, then multiply by 100.
proportions_df = counts_df.div(counts_df.sum(axis=0), axis=1)

# You can print this to check:
print(proportions_df)


plt.figure(figsize=(2, 8)) # Adjust the size acoording to the number of cell types
# 1. Capture the axes object by assigning the heatmap to 'ax'
ax = sns.heatmap(
    proportions_df, 
    # annot=True,
    # fmt=".1f",
    cmap="Blues", 
    # linewidths=.5,      # This adds lines BETWEEN cells, not around the outside
    cbar_kws={'shrink': 0.5, 'aspect': 10}
)

# 2. Add the frame (spines)
for _, spine in ax.spines.items():
    spine.set_visible(True)
    spine.set_linewidth(1) # Adjust thickness here
    spine.set_color('black') # Adjust color here

#plt.show()
plt.savefig(output + filename + 'Tier1_heatmap.pdf', bbox_inches='tight')
plt.close()

#%%

# split by conditions
fig,ax = plt.subplots(nrows=1,ncols=2,figsize=(10, 5), dpi=300)  
for i,j in zip(adata.obs["condition"].unique().tolist(),ax.ravel()):
 	sc.pl.umap(adata[adata.obs["condition"].isin([i])],
            color=["Tier1_celltype"],
            size = 1,
            legend_loc="on data",
            title = i,
            legend_fontsize=7,
            #palette= my_palette,
            show = False,
            ax=j)
# plt.tight_layout()
# plt.show()
   
plt.tight_layout()
#plt.savefig(output + filename + "_umap_harmony_by_sample.pdf", bbox_inches="tight")  # Save as PDF
plt.savefig(output + filename + "umap_by_conditions2.png", dpi=300, bbox_inches="tight")
plt.close()

#%%
# Plot cell type spatial plot of all samples
out = output + 'spatial_plots/'
if not os.path.isdir(out):
    os.mkdir(out)
    print('Created ' + str(out))
else:
    print('Found existing ' + str(out))

# 1. Get the list of your unique sample IDs
sample_ids = adata.obs['sample'].unique().tolist()

# 2. Loop through each sample to save its plot
print("Starting to save individual plots...")
for sample in sample_ids:
    print(f"Processing: {sample}")
    
    # Subset the AnnData object for the current sample
    adata_sample = adata[adata.obs['sample'] == sample]
    
    # 4. Plot using sc.pl.spatial
    sc.pl.spatial(adata_sample,
                  color="Tier1_celltype",
                  spot_size=15,
                  title=sample,
                  #palette= my_palette,
                  legend_loc='right margin',  # Add legend to each plot
                  show=False)
    
    # 5. Create a dynamic filename for this sample
    save_path = f"{out}{sample}_spatial.png" 
    
    # 6. Save the *current* figure and close it
    plt.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close() # IMPORTANT: Closes the figure to free memory

print("All individual plots saved.")

#%%
# Spatial plot individually
# Get a list of all unique samples
unique_samples = adata.obs['sample'].unique().tolist()
print(f"Found samples: {unique_samples}")

for sample in unique_samples:
    print(f"\n--- Processing Sample: {sample} ---")
    
    # 1. Create a dynamic folder for this specific sample
    # We use os.path.join for safer path construction
    # 'exist_ok=True' handles the check automatically
    sample_out_dir = os.path.join(output, f'{sample}_spatial_plots')
    os.makedirs(sample_out_dir, exist_ok=True)
    
    # 2. Subset the data for the current sample
    adata_sub = adata[adata.obs['sample'] == sample]
    
    # 3. Get cell types for this specific sample
    # Dropping NaNs ensures we don't try to plot unassigned cells
    cell_types_in_sample = adata_sub.obs['Tier1_celltype'].dropna().unique().tolist()
    
    for celltype in cell_types_in_sample:
        
        # ---
        # 4. Construct the filename FIRST to check for existence
        # ---
        safe_celltype_name = celltype.replace(' ', '_').replace('/', '_').replace('+', 'plus')
        
        # Naming convention: {Sample}_{CellType}_spatial.png
        # (I removed the 'filename' variable from your snippet as it wasn't defined, 
        # but you can add it back if it was a specific prefix)
        fname = f"{sample}_{safe_celltype_name}_spatial.png"
        save_path = os.path.join(sample_out_dir, fname)
        
        # ---
        # 5. Check if file exists. If so, SKIP.
        # ---
        if os.path.exists(save_path):
            print(f"Skipping (already exists): {fname}")
            continue # Jump to the next cell type
            
        # ---
        # 6. Generate and Save Plot
        # ---
        print(f"Plotting: {celltype}")
        
        try:
            sc.pl.spatial(adata_sub, 
                          color="Tier1_celltype", 
                          title=f"{sample} - {celltype}", 
                          spot_size=15,
                          groups=[celltype], 
                          legend_loc=None, 
                          show=False)
            
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
            plt.close() # Close memory
            
        except Exception as e:
            print(f"Error plotting {celltype} in {sample}: {e}")
            plt.close() # Ensure figure is closed even on error

print("\nAll samples processed.")

#%%
# Setup output directory
out = output + 'spatial_plots_selected_1/'
if not os.path.isdir(out):
    os.mkdir(out)
    print('Created ' + str(out))
else:
    print('Found existing ' + str(out))

# 1. Get the list of your unique sample IDs
sample_ids = adata.obs['sample'].unique().tolist()

# Define the specific cell types you want to highlight
target_cells = ['Tumor', 'CD8+ T']

# 2. Loop through each sample to save its plot
print("Starting to save individual plots...")
for sample in sample_ids:
    print(f"Processing: {sample}")
    
    # Subset the AnnData object for the current sample
    adata_sample = adata[adata.obs['sample'] == sample]
    
    # 4. Plot using sc.pl.spatial with the 'groups' parameter
    sc.pl.spatial(adata_sample,
                  color="Tier1_celltype",
                  groups=target_cells,       # <--- Only plot these types
                  na_color='lightgrey',      # <--- Color for non-target cells (optional)
                  spot_size=15,
                  title=sample,
                  legend_loc='right margin',
                  show=False)
    
    # 5. Create a dynamic filename for this sample
    save_path = f"{out}{sample}_spatial_subset.png" 
    
    # 6. Save the *current* figure and close it
    plt.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close() 

print("All individual plots saved.")


#%%


adata.write_h5ad(output + filename + 'Tier1.h5ad')

adata = sc.read(output + filename + 'Tier1.h5ad')





sc.pl.umap(adata, color=['Prlr', 'Pgr', 'Krt5'])

sc.pl.umap(adata, color=['Mmp9'])


#4T1 markers
sc.pl.umap(adata, color=['Cd44', 'Tnfrsf12a', 'Nt5e'])



#%%
adata = adata[adata.obs['sample'] == 'DKO4'].copy()

#%%
import numpy as np
from scipy.spatial import cKDTree
import scanpy as sc
import matplotlib.pyplot as plt

def classify_binary_infiltration(adata, threshold=20):
    # 1. Identify coords
    is_tumor = adata.obs['Tier1_celltype'] == 'Tumor'
    is_cd8 = adata.obs['Tier1_celltype'] == 'CD8+ T Cell'
    
    tumor_coords = adata.obsm['spatial'][is_tumor]
    cd8_coords = adata.obsm['spatial'][is_cd8]
    
    # 2. Build Tree and Query
    tree = cKDTree(tumor_coords)
    distances, _ = tree.query(cd8_coords)
    
    # 3. Apply Binary Logic
    # We initialize all CD8s as Non-infiltrating, then update the ones within 20um
    adata.obs['infiltration_status'] = 'N/A' # Default for other cell types
    
    # Create an array of 'Non-infiltrating' for all CD8s
    binary_labels = np.where(distances <= threshold, 'Infiltrating', 'Non-infiltrating')
    
    # Map back to the dataframe
    adata.obs.loc[is_cd8, 'infiltration_status'] = binary_labels
    
    # Convert to category for scanpy plotting compatibility
    adata.obs['infiltration_status'] = adata.obs['infiltration_status'].astype('category')
    
    counts = adata.obs.loc[is_cd8, 'infiltration_status'].value_counts()
    print(f"Results for CD8 T cells:\n{counts}")
    return adata

# --- Visualization ---
def plot_binary_spatial(adata):
    # Subset to just CD8s for clear coloring
    cd8_only = adata[adata.obs['Tier1_celltype'] == 'CD8+ T Cell'].copy()
    
    fig, ax = plt.subplots(figsize=(8, 8))
    
    # Plot Tumor in background (light grey)
    sc.pl.spatial(adata[adata.obs['Tier1_celltype'] == 'Tumor'], 
                  color='Tier1_celltype', palette={'Tumor': '#e0e0e0'}, 
                  spot_size=30, alpha=0.5, show=False, ax=ax, title="CD8 Infiltration (20um threshold)")
    
    # Overlay Binary Infiltration Status
    sc.pl.spatial(cd8_only, color='infiltration_status', 
                  palette={'Infiltrating': '#d73027', 'Non-infiltrating': '#4575b4'},
                  spot_size=50, ax=ax, show=False)
    
    plt.show()

# Execution
adata = classify_binary_infiltration(adata, threshold=20)
plot_binary_spatial(adata)

#%%
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial import cKDTree
from scipy import stats

# --- 1. Setup ---
adata.obs['infiltration_status'] = 'N/A'
sample_results_list = [] # Stores one row per sample (for T-test)
all_distances_list = []  # Stores one row per CD8 cell (for Histogram)
threshold = 20

# --- 2. Main Processing Loop (Per Sample) ---
print(f"Processing {len(adata.obs['sample'].unique())} samples...")

for sample_id in adata.obs['sample'].unique():
    # Mask for current sample
    sample_mask = adata.obs['sample'] == sample_id
    
    # Identify cells
    is_tumor = (adata.obs['Tier1_celltype'] == 'Tumor') & sample_mask
    is_cd8 = (adata.obs['Tier1_celltype'] == 'CD8+ T Cell') & sample_mask
    
    if is_tumor.sum() == 0 or is_cd8.sum() == 0:
        continue
        
    # Get coordinates
    tumor_coords = adata.obsm['spatial'][is_tumor]
    cd8_coords = adata.obsm['spatial'][is_cd8]
    
    # Calculate Distances
    tree = cKDTree(tumor_coords)
    distances, _ = tree.query(cd8_coords) # Distance to nearest tumor cell
    
    # Get condition (WT/KO)
    condition_label = adata.obs.loc[sample_mask, 'condition'].iloc[0]
    
    # A. Store Cell-Level Data for Histogram
    # We zip distances with the condition so we can color the histogram by WT/KO
    for dist in distances:
        all_distances_list.append({'distance': dist, 'condition': condition_label})
    
    # B. Store Sample-Level Data for T-Test
    binary_labels = np.where(distances <= threshold, 'Infiltrating', 'Non-infiltrating')
    adata.obs.loc[is_cd8, 'infiltration_status'] = binary_labels
    
    n_infiltrating = np.sum(binary_labels == 'Infiltrating')
    total_cd8 = len(binary_labels)
    proportion = n_infiltrating / total_cd8
    
    sample_results_list.append({
        'sample': sample_id,
        'condition': condition_label,
        'proportion': proportion
    })

# Convert lists to DataFrames
df_stats = pd.DataFrame(sample_results_list)
df_distances = pd.DataFrame(all_distances_list)

# --- 3. Visualization: Distance Distribution (Histogram) ---
# This helps validte your threshold choice
plt.figure(figsize=(10, 6))

# Plot density curves (KDE) for WT vs KO
sns.histplot(data=df_distances, x='distance', hue='condition', 
             element="step", stat="density", common_norm=False, 
             palette={'WT': '#4575b4', 'KO': '#d73027'}, alpha=0.3)

# Add threshold line
plt.axvline(x=threshold, color='black', linestyle='--', linewidth=2, label=f'Threshold ({threshold}um)')
plt.xlim(0, 200) # Limit x-axis to see the relevant "near" structure (adjust as needed)
plt.title('Distribution of CD8 T Cell Distances to Nearest Tumor Cell')
plt.xlabel('Distance (um)')
plt.legend()
plt.show()



# --- 4. Statistical Comparison (WT vs KO) ---
ko_props = df_stats[df_stats['condition'] == 'KO']['proportion']
wt_props = df_stats[df_stats['condition'] == 'WT']['proportion']
t_stat, p_val = stats.ttest_ind(ko_props, wt_props, equal_var=False)


print(f"Mean Infiltration KO: {ko_props.mean():.4f}")
print(f"Mean Infiltration WT: {wt_props.mean():.4f}")
print(f"P-value: {p_val:.5f}")

# --- 5. Boxplot ---
plt.figure(figsize=(6, 5))
sns.boxplot(data=df_stats, x='condition', y='proportion', order=['WT', 'KO'], palette='Set2')
sns.stripplot(data=df_stats, x='condition', y='proportion', order=['WT', 'KO'], color='black', size=6)
plt.title(f'CD8 Infiltration Frequency\n(p={p_val:.4f})')
plt.ylabel('Proportion of Infiltrating CD8+ T Cells')
plt.show()

# B. Spatial Check (Visualizing the last processed sample to verify logic)
# Ensure categorical for plotting
adata.obs['infiltration_status'] = adata.obs['infiltration_status'].astype('category')

fig, ax = plt.subplots(figsize=(7, 7))
# Background Tumor cells
sc.pl.spatial(adata[adata.obs['sample'] == sample_id], 
              color='Tier1_celltype', groups=['Tumor'],
              palette={'Tumor': '#e0e0e0'}, 
              spot_size=30, alpha=0.3, show=False, ax=ax)

# Overlay CD8 cells colored by status
sc.pl.spatial(adata[(adata.obs['sample'] == sample_id) & (adata.obs['Tier1_celltype'] == 'CD8+ T Cell')], 
              color='infiltration_status', 
              palette={'Infiltrating': '#d73027', 'Non-infiltrating': '#4575b4'},
              spot_size=50, ax=ax, show=False, 
              title=f"Sample: {sample_id} ({condition_label})")
plt.show()

#%%
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial import cKDTree
from scipy import stats

# --- 1. Setup ---
sample_results = []
all_cell_distances = [] # For plotting the full distribution

# --- 2. Main Processing Loop ---
print(f"Processing {len(adata.obs['sample'].unique())} samples...")

for sample_id in adata.obs['sample'].unique():
    # Mask for current sample
    sample_mask = adata.obs['sample'] == sample_id
    
    # Identify cells
    is_tumor = (adata.obs['Tier1_celltype'] == 'Tumor') & sample_mask
    is_cd8 = (adata.obs['Tier1_celltype'] == 'CD8+ T') & sample_mask
    
    # Skip valid samples
    if is_tumor.sum() == 0 or is_cd8.sum() == 0:
        continue
        
    # Get coordinates
    tumor_coords = adata.obsm['spatial'][is_tumor]
    cd8_coords = adata.obsm['spatial'][is_cd8]
    
    # --- Calculate Distances ---
    # For every CD8 cell, find the distance to the NEAREST tumor cell
    tree = cKDTree(tumor_coords)
    distances, _ = tree.query(cd8_coords) 
    
    # Get condition info
    condition_label = adata.obs.loc[sample_mask, 'condition'].iloc[0]
    
    # A. Store Sample-Level Summary (for Stats)
    # We use median because biological distances are often skewed by outliers
    mean_dist = np.mean(distances)
    median_dist = np.median(distances)
    
    sample_results.append({
        'sample': sample_id,
        'condition': condition_label,
        'mean_distance': mean_dist,
        'median_distance': median_dist
    })
    
    # B. Store Cell-Level Data (for Histogram/CDF)
    # Create a small temporary DF for this sample's cells
    temp_df = pd.DataFrame({
        'distance': distances,
        'condition': condition_label,
        'sample': sample_id
    })
    all_cell_distances.append(temp_df)

# Combine results
df_stats = pd.DataFrame(sample_results)
df_cells = pd.concat(all_cell_distances, ignore_index=True)

# --- 3. Statistical Comparison (Sample-Level) ---
# We compare the Mean Distance per sample between groups
wt_means = df_stats[df_stats['condition'] == 'WT']['mean_distance']
ko_means = df_stats[df_stats['condition'] == 'KO']['mean_distance']

t_stat, p_val = stats.ttest_ind(ko_means, wt_means, equal_var=False)

print(f"\n--- Statistical Results (Mean Distance to Tumor) ---")
print(f"Mean Distance (WT): {wt_means.mean():.2f} um")
print(f"Mean Distance (KO): {ko_means.mean():.2f} um")
print(f"P-value: {p_val:.5f}")


# --- 4. Visualization ---

# Plot 1: Boxplot of Mean Distance per Sample
plt.figure(figsize=(6, 6))
sns.boxplot(data=df_stats, x='condition', y='mean_distance', 
            order=['WT', 'KO'], palette='Set2')
sns.stripplot(data=df_stats, x='condition', y='mean_distance', 
              order=['WT', 'KO'], color='black', size=6, jitter=True)

plt.title(f'Average Distance to Tumor\n(p={p_val:.4f})')
plt.ylabel('Mean Distance (µm)')
plt.xlabel('Condition')
# plt.tight_layout()
# plt.show()
plt.savefig(output + 'CD8_to_Tumor.pdf', bbox_inches='tight')
plt.close()

# Plot 2: Cumulative Distribution Function (CDF)
plt.figure(figsize=(8, 6))
sns.ecdfplot(data=df_cells, x='distance', hue='condition', 
             palette={'WT': '#4575b4', 'KO': '#d73027'}, 
             linewidth=2.5)

plt.title('Cumulative Distribution of CD8-Tumor Distances')
plt.xlabel('Distance to Nearest Tumor Cell (µm)')
plt.ylabel('Proportion of CD8 Cells')
plt.xlim(0, 200) # Focusing on the immediate tumor neighborhood
plt.grid(True, linestyle='--', alpha=0.5)
# plt.tight_layout()
# plt.show()
plt.savefig(output + 'CD8_Tumor_Cumulative.pdf', bbox_inches='tight')
plt.close()

#%%

import numpy as np
import scanpy as sc
import matplotlib.pyplot as plt

# --- Setup ---
target_genes = ['Klrk1', 'Gzmb', 'Prf1']
valid_genes = [g for g in target_genes if g in adata.var_names]
spot_size = 20 # Adjust this based on your preference

# --- Main Visualization Loop ---
print(f"Generating plots for {len(adata.obs['sample'].unique())} samples...")

for sample_id in adata.obs['sample'].unique():
    # 1. Prepare data for this sample
    sample_adata = adata[adata.obs['sample'] == sample_id].copy()
    
    # Create the binary mask for the Tumor plot (avoids KeyError)
    sample_adata.obs['tumor_mask'] = np.where(sample_adata.obs['Tier1_celltype'] == 'Tumor', 'Tumor', 'Other')
    
    # 2. Setup Figure (1 row, 4 columns: Tumor + 3 Genes)
    n_plots = 1 + len(valid_genes)
    fig, axes = plt.subplots(1, n_plots, figsize=(5 * n_plots, 5))
    
    # Get condition label for the title
    condition = sample_adata.obs['condition'].iloc[0]
    fig.suptitle(f"Sample: {sample_id} ({condition})", fontsize=16)
    
    # --- Plot A: Tumor Mask ---
    sc.pl.spatial(sample_adata, 
                  color='tumor_mask', 
                  groups=['Tumor'], 
                  palette={'Tumor': '#9A6324', 'Other': '#e0e0e0'}, 
                  spot_size=spot_size, 
                  alpha=0.6, 
                  ax=axes[0], 
                  show=False, 
                  title="Tumor Region")
    
    # --- Plot B, C, D: Target Genes ---
    for i, gene in enumerate(valid_genes):
        # Determine max value for color scaling (optional, but helps visibility)
        # v_max = np.percentile(sample_adata[:, gene].X.toarray(), 99) if hasattr(sample_adata.X, "toarray") else np.percentile(sample_adata[:, gene].X, 99)
        
        sc.pl.spatial(sample_adata, 
                      color=gene, 
                      cmap='Reds', 
                      spot_size=spot_size, 
                      # vmax=v_max, # Uncomment to fix contrast if signals are weak
                      ax=axes[i+1], 
                      show=False, 
                      title=f"{gene}")
    
    plt.tight_layout()
    plt.subplots_adjust(top=0.85) # Make room for the suptitle
    # plt.show()
    plt.savefig(output + f"{sample_id}_Tumor_Klrk1.png", dpi=300, bbox_inches='tight')
    plt.close()

#%%
sc.pl.umap(adata, color='Il15', cmap='magma')

sc.pl.dotplot(adata, var_names=['Il15', 'Il15ra', 'Il2rb', 'Il2rg'], groupby='Tier1_celltype', standard_scale='var', show=False)  

sc.pl.dotplot(adata, var_names=['Klrk1', 'Il15', 'Il15ra'], groupby='Tier1_celltype', standard_scale='var', show=False)  
plt.savefig(output + filename + 'Klrk1_dotplot.pdf', bbox_inches='tight')
plt.close()

#%%
#comparison

sc.pl.dotplot(
    adata, 
    var_names=['Klrk1', 'Il15', 'Il15ra', 'Gzmb', 'Prf1'], 
    groupby=['Tier1_celltype', 'condition'], # Groups by celltype THEN condition
    standard_scale='var', 
    show=False
)
plt.savefig(output + 'comparison_dotplot.pdf', bbox_inches='tight')
plt.close()

#%%
# 1. Define the specific cell types you want to focus on
# (e.g., focusing on the cytotoxic and myeloid source cells)
target_cells = ['NK', 'CD8+ T', 'DC (Ccr7+)', 'Macrophage (Cxcl16+)']

# 2. Plot using the subsetted adata
sc.pl.dotplot(
    adata[adata.obs['Tier1_celltype'].isin(target_cells)], # Filter here
    var_names=['Klrk1', 'Il15', 'Il15ra', 'Gzmb', 'Prf1', 'Cxcl16', 'Cxcr6'], 
    groupby=['Tier1_celltype', 'condition'], 
    standard_scale='var', 
    show=False
)

plt.savefig(output + 'filtered_comparison_dotplot.pdf', bbox_inches='tight')
plt.close()

#%%
# 1. Define the specific cell types you want to focus on
# (e.g., focusing on the cytotoxic and myeloid source cells)
target_cells = ['Myeloid', 'Lymphoid']

# 2. Plot using the subsetted adata
sc.pl.dotplot(
    adata[adata.obs['Tier1_group'].isin(target_cells)], # Filter here
    var_names=['Cxcl9', 'Cxcl10', 'Cxcl11', 'Cxcr3', 'Cxcl16', 'Cxcr6', 'Ccl22', 'Ccr4', 
               'Cd80', 'Ctla4', 'Ccl8', 'Ccr5', 'Cxcl12','Cxcr4', 'Cd274','Pdcd1',], 
    groupby=['Tier1_celltype', 'condition'], 
    standard_scale='var', 
    # dot_min=0.2,
    show=False
)

plt.savefig(output + 'chemokin_dotplot1.pdf', bbox_inches='tight')
plt.close()


#%%
# 1. Define the specific cell types you want to focus on
# (e.g., focusing on the cytotoxic and myeloid source cells)
target_cells = ['Lymphoid']

# 2. Plot using the subsetted adata
sc.pl.dotplot(
    adata[adata.obs['Tier1_group'].isin(target_cells)], # Filter here
    var_names=['Prf1', 'Gzma', 'Gzmb', 'Gzmm', 'Gzmk', 'Ifng', 'Tnf','Klrk1', 'Klrb1c', 
               'Ncr1', 'Klrc1', 'Klrd1', 'Klra1', 'Klrc2'], 
    groupby=['Tier1_celltype', 'condition'], 
    standard_scale='var', 
    show=False
)

plt.savefig(output + 'killer_dotplot.pdf', bbox_inches='tight')
plt.close()



#%%

sc.pl.violin(
    adata, 
    keys='Klrk1', 
    groupby='Tier1_celltype', 
    rotation=90, 
    stripplot=False,
    scale='width',  # <--- Forces all violins to have the same max width
    width=0.8       # <--- Increases the overall width of the violins on the X-axis
)

sc.pl.stacked_violin(adata, var_names=['Klrk1', 'Il15', 'Il15ra'], groupby='Tier1_celltype', swap_axes=True)



#%%
# For the WT condition
sc.pl.dotplot(
    adata[adata.obs['condition'] == 'WT'], # Subset here
    var_names=['Klrk1', 'Il15', 'Il15ra'], 
    groupby='Tier1_celltype', 
    standard_scale='var', 
    show=False
)
plt.savefig(output + filename + 'Il15_dotplot_WT.pdf', bbox_inches='tight')
plt.close()

# For the KO condition
sc.pl.dotplot(
    adata[adata.obs['condition'] == 'KO'], # Subset here
    var_names=['Klrk1', 'Il15', 'Il15ra'], 
    groupby='Tier1_celltype', 
    standard_scale='var', 
    show=False
)
plt.savefig(output + filename + 'Il15_dotplot_KO.pdf', bbox_inches='tight')
plt.close()

#%%
# 1. Ensure the order is WT first, then KO for a clean side-by-side look
adata.obs['condition'] = adata.obs['condition'].astype('category')
adata.obs['condition'] = adata.obs['condition'].cat.reorder_categories(['WT', 'KO'])

# 2. Plot with combined groupby
sc.pl.dotplot(
    adata, 
    var_names=['Klrk1', 'Il15', 'Il15ra'], 
    groupby=['condition', 'Tier1_celltype'], # Groups by condition THEN celltype
    swap_axes=True,                          # Puts the groups on the X-axis
    standard_scale='var', 
    colorbar_title='Standardized\nexpression',
    show=False
)

plt.savefig(output + filename + 'Il15_SideBySide_dotplot.pdf', bbox_inches='tight')
plt.close()

sc.pl.violin(adata, keys='Il15ra', groupby='Tier1_celltype', rotation=90, stripplot=False)
   