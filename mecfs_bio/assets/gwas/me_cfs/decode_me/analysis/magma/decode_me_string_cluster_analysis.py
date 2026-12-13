"""
STRING cluster analysis of the DecodeME GWAS, and a gene set analysis of the same
clusters for comparison.

The MAGMA gene analysis is taken from the human brain atlas analysis of DecodeME, because it has
Entrez gene ids and a window of 35 kb upstream and 10 kb downstream of each gene, like the gene
analyses used for the STRING cluster analyses of other traits.
"""

from mecfs_bio.asset_generator.string_cluster_magma_asset_generator import (
    generate_string_cluster_gene_set_magma_tasks,
    generate_string_cluster_magma_tasks,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.analysis.magma.decode_me_hba_magma_analysis import (
    DECODE_ME_HBA_MAGMA_TASKS,
)

DECODE_ME_STRING_CLUSTER_TASKS = generate_string_cluster_magma_tasks(
    base_name="decode_me",
    magma_gene_analysis_task=DECODE_ME_HBA_MAGMA_TASKS.magma_gene_analysis_task,
)

# Gene set analysis of the same clusters, for comparison.
DECODE_ME_STRING_CLUSTER_GENE_SET_TASKS = generate_string_cluster_gene_set_magma_tasks(
    base_name="decode_me",
    magma_gene_analysis_task=DECODE_ME_HBA_MAGMA_TASKS.magma_gene_analysis_task,
)
