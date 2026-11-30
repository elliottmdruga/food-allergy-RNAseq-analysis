"""
This is an analysis pipeline for transcriptomic data from nf-core RNAseq pipeline.
This script should work with any standard output from the star-salmon pipeline. Any number of
sample groups can be provided, and pairwise contrasts between all pairs of groups will be used
for analysis.

INPUT FORMAT:
python analysis.py [counts.tsv] [metadata.csv] [gene_id_name_table.csv] [/output/directory] [significance threshold] [control group]

counts.tsv, metadata.tsv, gene_id_name_table.tsv:
All outputs from the preprocess_nfcore_counts.py script. counts.tsv contains gene counts
in the format expected by PyDeseq2, metadata.tsv contains study metadata (groups to be compared),
and gene_id_name_table.csv maps gene IDs to gene names.

significance threshold:
Float; the p-value threshold to be used for downstream analyses. Can be adjusted based on the study to
find the most useful results - a study with less statistical power may need a higher threshold
to get anything worthwhile.

control group:
The name of the control group. Needed for running Deseq2.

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
import matplotlib
# Non-dynamic backend speeds up code and fixes some errors
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from itertools import combinations
from pathlib import Path

"""----------INPUT PROCESSING----------"""
print("Processing files...")

# Arguments that will print the overview and usage message, and those messages
help_strings = ["h", "help", "-h", "-help", "--h", "--help"]
overview_message = ("Script for producing downstream analyses of RNAseq data processed by nf-core"
                    " RNAseq pipeline with star-salmon. Generates a variety of visualizations.")
usage_message = "USAGE: python analysis.py [counts.tsv] [metadata.csv] [gene_id_name_table.csv] [/output/directory] [significance threshold]"

# Check if the first argument provided is a help string, print usage if so
if len(sys.argv) > 1 and sys.argv[1] in help_strings:
    print(overview_message)
    print(usage_message)
    sys.exit()

# Check if enough arguments are provided, and print a message if not
if len(sys.argv) < 7:
    print("Insufficient arguments.")
    print(usage_message)
    sys.exit()

# Read filenames in from arguments
counts_file = sys.argv[1]
metadata_file = sys.argv[2]
id_mapping_file = sys.argv[3]
output_dir = sys.argv[4]
significance_threshold = float(sys.argv[5])
control_group = sys.argv[6]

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

# Create output directories
Path(f"{output_dir}/heatmap").mkdir(parents=True, exist_ok=True)
Path(f"{output_dir}/volcano").mkdir(parents=True, exist_ok=True)
Path(f"{output_dir}/enrichment").mkdir(parents=True, exist_ok=True)
Path(f"{output_dir}/deseq2").mkdir(parents=True, exist_ok=True)

"""----------PCA PLOT----------"""
print("Generating dataset-wide PCA visualization...")

# From metadata table, get unique integer groups IDs and a list of unique groups
# This will be useful for various steps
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
scatter = ax.scatter(counts_pca_output[:,0], counts_pca_output[:,1], c=group_ids, cmap='Set2')
# Set the explained variance for each PC as axis labels
ax.set_xlabel(f"PC1 ({var_ratio[0]:.1%} variance)")
ax.set_ylabel(f"PC2 ({var_ratio[1]:.1%} variance)")
ax.set_title("2D PCA Projection")
# Create a legend with sample group labels
ax.legend(handles=scatter.legend_elements()[0], labels=list(unique_groups), title="Sample Group")

# Save figure and close
fig.savefig(f"{output_dir}/pca_scatter.png", dpi=450, bbox_inches='tight')
plt.close(fig)

"""----------ANALYSIS----------"""
# Generates all possible pairwise combinations of conditions to be used for DEA and GSEA
group_pairs = list(combinations(list(unique_groups), 2))

# Create the Deseq dataset and fit with Deseq2
print("Running Deseq2 on dataset...")
dds = DeseqDataSet(counts=counts, metadata=meta, design="~ group")
dds.deseq2()
print("Deseq2 successfully executed!")

# Generate visualizations for each pairwise contrast in our study design
print("Beginning pairwise group analysis...")
for group_pair in group_pairs:
    group1, group2 = group_pair

    # Swap groups if needed to the control group is in the right positon for Deseq2
    if group1 == control_group:
        group1, group2 = group2, group1

    print(f"Analyzing {group1} vs {group2}...")
    stats = DeseqStats(dds, contrast=["group", group1, group2])
    stats.summary()
    res = stats.results_df
    res.to_csv(f"{output_dir}/deseq2/{group1}_{group2}_results.csv")

    """BEGIN HEATMAP CODE"""
    print("Generating heatmap...")

    # Get top 25 genes sorted by p-value
    top_genes = res.dropna(subset=["padj"]).sort_values("padj").head(25).index

    # Get normalized counts and log2 transform them
    norm_counts = pd.DataFrame(dds.layers["normed_counts"], index=dds.obs_names, columns=dds.var_names)
    transformed_counts = np.log2(norm_counts[top_genes] + 1).T

    # Reindex the results with gene symbols instead of IDs, using our mapping table
    symbols = gene_id_name_mapping["gene_name"].reindex(transformed_counts.index)
    transformed_counts.index = symbols.values

    # Map unique sample groups in dds to colors
    sample_colors = dds.obs["group"].map(
        dict(zip(dds.obs["group"].unique(), sns.color_palette("Set2")))
    )

    # Generate the clustermap
    cluster = sns.clustermap(
        transformed_counts,
        z_score=0,
        cmap="vlag",
        center=0,
        col_colors=sample_colors,
        yticklabels=True,
        xticklabels=True,
    )

    # Set clustermap axis labels and title
    cluster.ax_heatmap.set_ylabel("Genes")
    cluster.ax_heatmap.set_xlabel("Samples")
    cluster.ax_heatmap.set_title(f"Top 25 Differentially Expressed Genes between {group1} and {group2}", x=0.5, y=1)

    # Save figure and close
    cluster.figure.savefig(f"{output_dir}/heatmap/{group1}_{group2}_heatmap.png", dpi=450, bbox_inches='tight')
    plt.close(cluster.figure)

    """BEGIN VOLCANO PLOT CODE"""
    print("Generating volcano plot...")

    # Get copy of results, make sure there are no NA values
    volc = res.dropna(subset=["padj", "log2FoldChange"])

    # Thresholds
    padj_cut = significance_threshold
    lfc_cut = 1.0

    # -log10 transform the p-values for visualization
    volc["neg_log10_padj"] = -np.log10(res["padj"].clip(lower=1e-300))

    # Assign a category to each gene based on defined thresholds
    volc["category"] = "Not Significant"
    volc.loc[(volc["padj"] < padj_cut) & (volc["log2FoldChange"] >= lfc_cut), "category"] = "Upregulated"
    volc.loc[(volc["padj"] < padj_cut) & (volc["log2FoldChange"] <= -lfc_cut), "category"] = "Downregulated"

    # Color upregulated genes red, downregulated genes blue, nonsignificant gray
    colors = {"Not Significant": "lightgrey", "Upregulated": "firebrick", "Downregulated": "royalblue"}

    # Create subplot
    fig, ax = plt.subplots()
    # Loop over the three categories
    for cat, color in colors.items():
        # Get subset of data in the current category
        sub = volc[volc["category"] == cat]
        # Plot current category on the volcano plot, create corresponding label including number
        # of genes in this category (len(sub))
        ax.scatter(sub["log2FoldChange"], sub["neg_log10_padj"],
                   s=10, c=color, alpha=0.7, label=f"{cat} ({len(sub)})", edgecolor="none")

    # Threshold lines - one at the p-value cutoff, and one at each of the pos and neg fold-change cutoffs
    ax.axhline(-np.log10(padj_cut), ls="--", c="black", lw=0.7)
    ax.axvline(lfc_cut, ls="--", c="black", lw=0.7)
    ax.axvline(-lfc_cut, ls="--", c="black", lw=0.7)

    # Reindex the results with gene symbols instead of IDs, using our mapping table
    symbols = gene_id_name_mapping["gene_name"].reindex(volc.index)
    volc.index = symbols.values

    # Get only the genes that are upregulated or downregulated
    significant_genes = volc[volc["category"] != "Not Significant"]

    # Plot the symbol for each significant gene on the volcano plot
    for symbol, row in significant_genes.iterrows():
        ax.annotate(symbol, (row["log2FoldChange"], row["neg_log10_padj"]),
                    fontsize=6)

    # Set axis labels and title, show the plot
    ax.set_xlabel("log2 Fold Change")
    ax.set_ylabel("-log10 Adjusted p-value")
    ax.set_title(f"{group1} vs {group2} Volcano Plot")
    ax.legend()

    # Save figure and close
    fig.savefig(f"./{output_dir}/volcano/{group1}_{group2}_volcano.png", dpi=450, bbox_inches='tight')
    plt.close(fig)

    """BEGIN GSEA CODE"""
    print("Generating enrichment barplot...")

    # Define list of significant genes and background genes for enrichr
    sig_gene_list = list(significant_genes.index)
    background_genes = list(volc.index)

    # Run enrichment (over-representation) analysis using enrichr
    enr = gp.enrichr(
        gene_list=sig_gene_list,
        gene_sets=["GO_Biological_Process_2023"],
        organism="human",  # 'mouse', 'yeast', etc.
        background=background_genes,
        outdir=None,  # set a path to save results
        no_plot=True,
        cutoff=0.05,  # only affects plotting/filtering of output files
    )

    # Create barplot to visualize enrichment results
    ax = gp.barplot(enr.results, column="Adjusted P-value", top_term=15, title=f"Enriched Gene Sets for Diff. Expressed Genes, {group1} vs {group2}")

    # Save figure and close
    ax.figure.savefig(f"./{output_dir}/enrichment/{group1}_{group2}_barplot.png", dpi=450, bbox_inches='tight')
    plt.close(ax.figure)

print("Analysis script finished!")