"""
This is a helper script to prepare raw output data from the nf-core pipeline for
use in the provided analysis script. Salmon-star outputs counts with features (genes)
as rows, but many downstream analysis tools expect them as columns. This script adjusts
the counts format and performs some light preprocessing. It will also generate the required
metadata file for the analysis.py script using provided sample groups.

INPUT FORMAT:
python preprocess_nfcore_counts.py [raw_counts.tsv] [sample_groups_list.txt] [counts_cutoff]

raw_counts.tsv:
TSV file containing gene counts for each sample. This script expects the standard output format
from salmon-star, run using the nf-core pipeline. The first column should contain gene IDs,
the second column gene names, and each subsequent column represents a sample, with the sample
ID as the header.

sample_groups_list.txt:
A plaintext file containing a list of group labels for each sample in the raw counts file, separated
by commas. Ensure that the groups are provided in the same order as the samples in the counts file.
This will be used to generate the metadata file for downstream use. This file should only be one line.

counts_cutoff:
An integer indicating the cutoff for filtering out low-expression genes. Optional; the default is 10.


OUTPUT FORMAT:
raw_counts_preprocessed.tsv:
Output counts file with adjusted format appropriate for downstream use in the analysis.py script.

metadata.csv:
CSV file containing sample-group mappings according to the user-provided group assignments.

gene_id_name_table.csv:
CSV file which maps gene_ids to gene names. Needed for labeling charts in the analysis.py script.
"""

import sys
import pandas as pd

"""----------INPUT PROCESSING----------"""

# Arguments that will print the overview and usage message, and those messages
help_strings = ["h", "help", "-h", "-help", "--h", "--help"]
overview_message = "Preprocessing script for nf-core RNAseq star-salmon counts output."
usage_message = "USAGE: python preprocess_nfcore_counts.py [raw_counts.tsv] [sample_groups_list.txt]"

# Check if the first argument provided is a help string, print usage if so
if len(sys.argv) > 1 and sys.argv[1] in help_strings:
    print(overview_message)
    print(usage_message)
    sys.exit()

# Check if enough arguments are provided, and print a message if not
if len(sys.argv) < 3:
    print("Insufficient arguments.")
    print(usage_message)
    sys.exit()

# Read filenames for counts and metadata files from arguments
counts_file = sys.argv[1]
groups_file = sys.argv[2]

# Set low-expression cutoff for filtering genes
try:
    if len(sys.argv) > 3:
        count_cutoff = int(sys.argv[3])
    else:
        count_cutoff = 10
except TypeError:
    print("Error reading counts cutoff parameter. Please provide a valid integer value or omit to use default.")
    print(usage_message)
    sys.exit()

# Read counts file into a dataframe
try:
    counts = pd.read_csv(counts_file, sep="\t")
# Print a message if file is not found
except FileNotFoundError:
    print(f"{counts_file} not found. Please provide a valid counts tsv file.")
    print(usage_message)
    sys.exit()

# Read group assignments from filename
try:
    with open(groups_file, 'r') as f:
        groups = f.readlines()
# Print a message if file is not found
except FileNotFoundError:
    print(f"{groups_file} not found. Please provide a valid groups file.")
    print(usage_message)
    sys.exit()

"""----------FILTERING AND PREPROCESSING----------"""


# Set gene_id and gene_name as index columns
counts = counts.set_index(['gene_id'])

# Create separate mapping table between gene IDs and gene names
gene_id_table = counts['gene_name']
gene_id_table.index = counts.index

# Get rid of gene_id column - not needed
counts = counts.drop(columns=["gene_name"])

# Convert raw counts to integers for analysis in Deseq2
counts = counts.round().astype(int)

# Filter out low-count genes according to cutoff
counts = counts.loc[counts.sum(axis=1) >= count_cutoff, :]

# Transpose counts matrix for use in Deseq2
counts = counts.T
# Rename index column
counts.index.name = 'sample'

# Remove duplicate columns (IDs should be unique but just in case)
counts = counts.loc[:, ~counts.columns.duplicated()].copy()

"""----------GENERATE METADATA FILE----------"""

# Create dataframe
meta = pd.DataFrame()
# Set index to be same as counts index
meta.index = counts.index
# Get list of groups from data read from file
groups = groups[0].split(",")
# Create group column in df from list
meta['group'] = groups

"""----------SCRIPT OUTPUT----------"""

meta.to_csv("metadata.csv")
counts_file_ext_removed = counts_file.replace(".tsv", "")
counts.to_csv(counts_file_ext_removed + "_preprocessed.tsv", sep="\t")
gene_id_table.to_csv("gene_id_name_table.csv")

print("Successfully processed raw counts file.")
print("Generated the following files:")
print(f"metadata.csv\n{counts_file_ext_removed}_preprocessed.tsv\ngene_id_name_table.csv")

