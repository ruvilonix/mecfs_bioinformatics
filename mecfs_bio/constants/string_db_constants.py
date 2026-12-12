"""
Constants for the STRING protein network database (https://string-db.org/).
"""

# Columns of the protein links file.
STRING_PROTEIN_1_COL = "protein1"
STRING_PROTEIN_2_COL = "protein2"
STRING_COMBINED_SCORE_COL = "combined_score"

# STRING scores are stored as integers from 0 to 1000.
STRING_SCORE_SCALE = 1000

# Columns of the protein info file.
STRING_INFO_PROTEIN_ID_COL = "#string_protein_id"
STRING_PREFERRED_NAME_COL = "preferred_name"

# Columns of the cluster files.
STRING_CLUSTER_ID_COL = "cluster_id"
STRING_CLUSTER_PROTEIN_ID_COL = "protein_id"
STRING_CLUSTER_SIZE_COL = "cluster_size"
STRING_CLUSTER_DESCRIPTION_COL = "best_described_by"

# Name of the gene connectedness covariate in the MAGMA covariate file.
STRING_DEGREE_COVAR = "degree"
