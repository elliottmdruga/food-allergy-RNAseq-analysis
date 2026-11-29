"""
This is a helper script to prepare raw output data from the nf-core pipeline for
use in the provided analysis script. Salmon-star outputs counts with features (genes)
as rows, but many downstream analysis tools expect them as columns. This script adjusts
the counts format and performs some light preprocessing. It will also generate the required
metadata file for the analysis.py script using provided sample groups.

INPUT FORMAT:
python preprocess_nfcore_counts.py [raw_counts.tsv] [sample_groups_list.txt]

raw_counts.tsv:
TSV file containing gene counts for each sample. This script expects the standard output format
from salmon-star, run using the nf-core pipeline.

sample_groups_list.txt:
A plaintext file containing a list of group labels for each sample in the raw counts file, separated
by spaces. Ensure that the groups are provided in the same order as the samples in the counts file.
This will be used to generate the metadata file for downstream use.

OUTPUT FORMAT:

raw_counts_preprocessed.tsv:
Output counts file with adjusted format appropriate for downstream use in the analysis.py script.

metadata.csv:
CSV file containing sample-group mappings according to the user-provided group assignments.

"""