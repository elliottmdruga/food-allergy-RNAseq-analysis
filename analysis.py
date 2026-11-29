"""
This is an analysis pipeline for transcriptomic data from nf-core RNAseq pipeline.
This script should work with any standard output from the star-salmon pipeline. Any number of
sample groups can be provided, and pairwise contrasts between all pairs of groups will be used
for analysis.

INPUT FORMAT:
python analysis.py [counts.tsv] [metadata.csv] [gene_id_name_table.csv] [/output/directory]

counts.tsv, metadata.tsv, gene_id_name_table.tsv:
All outputs from the preprocess_nfcore_counts.py script. counts.tsv contains gene counts
in the format expected by PyDeseq2, metadata.tsv contains study metadata (groups to be compared),
and gene_id_name_table.csv maps gene IDs to gene names.

The script will output a variety of visualizations to the specified directory.
"""

# Imports
import sys
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import gseapy as gp
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

"""----------INPUT PROCESSING----------"""

# Arguments that will print the overview and usage message, and those messages
help_strings = ["h", "help", "-h", "-help", "--h", "--help"]
overview_message = ("Script for producing downstream analyses of RNAseq data processed by nf-core"
                    " RNAseq pipeline with star-salmon. Generates a variety of visualizations.")
usage_message = "USAGE: python analysis.py [counts.tsv] [metadata.csv] [gene_id_name_table.csv] [/output/directory]"

# Check if the first argument provided is a help string, print usage if so
if len(sys.argv) > 1 and sys.argv[1] in help_strings:
    print(overview_message)
    print(usage_message)
    sys.exit()

# Check if enough arguments are provided, and print a message if not
if len(sys.argv) < 5:
    print("Insufficient arguments.")
    print(usage_message)
    sys.exit()

# Read filenames in from arguments
counts_file = sys.argv[1]
metadata_file = sys.argv[2]
id_mapping_file = sys.argv[3]
output_dir = sys.argv[4]

# Read counts file into a dataframe
try:
    counts = pd.read_csv(counts_file, sep="\t", index_col=0)
# Print a message if file is not found
except FileNotFoundError:
    print(f"{counts_file} not found. Please provide a valid counts tsv file.")
    print(usage_message)
    sys.exit()

# Read metadata file into a dataframe
try:
    meta = pd.read_csv(metadata_file, index_col=0)
# Print a message if file is not found
except FileNotFoundError:
    print(f"{metadata_file} not found. Please provide a valid counts csv file.")
    print(usage_message)
    sys.exit()

# Read gene mapping file into a dataframe
try:
    gene_id_name_mapping = pd.read_csv(id_mapping_file, index_col=0)
# Print a message if file is not found
except FileNotFoundError:
    print(f"{id_mapping_file} not found. Please provide a valid id mapping csv file.")
    print(usage_message)
    sys.exit()

"""----------PCA PLOT----------"""

# From metadata table, get unique integer groups IDs and a list of unique groups
# This will be useful for various labeling steps
group_ids, unique_groups = pd.factorize(meta['group'])

# Scale the raw counts data for PCA analysis
counts_pca_scaled = StandardScaler().fit_transform(counts)
# Fit PCA on our data and get the explained variance
pca = PCA()
counts_pca_output = pca.fit_transform(counts_pca_scaled)
var_ratio = pca.explained_variance_ratio_

# Generate a plot for our results
fig, ax = plt.subplots()
# Plot the first two PCs on a scatter plot, colored by sample group
scatter = ax.scatter(counts_pca_output[:,0], counts_pca_output[:,1], c=group_ids, cmap='Set1')
# Set the explained variance for each PC as axis labels
ax.set_xlabel(f"PC1 ({var_ratio[0]:.1%} variance)")
ax.set_ylabel(f"PC2 ({var_ratio[1]:.1%} variance)")
ax.set_title("2D PCA Projection")
# Create a legend with sample group labels
ax.legend(handles=scatter.legend_elements()[0], labels=list(unique_groups), title="Sample Group")
plt.show()

"""----------ANALYSIS----------"""
"""
# Create deseq dataset from counts and metadata
# Using group study design - no other significant varaibles to consider
# Maybe make this more variable based on input?
dds = DeseqDataSet(counts=counts, metadata=meta, design="~ group")
dds.deseq2()
stats = DeseqStats(dds, contrast=["group", "FA", "NFA"])
stats.summary()
res = stats.results_df
"""
"""----------VISUALIZATION----------"""

#sns.clustermap(counts)
#plt.show()

"""
workflow

create deseq2 dataset
rlog transform data
pca plot (all genes)

heatmap of most differentially expressed genes (per contrast)
volcano plot (per contrast)
enrichment analysis bar plot (per contrast)

"""

