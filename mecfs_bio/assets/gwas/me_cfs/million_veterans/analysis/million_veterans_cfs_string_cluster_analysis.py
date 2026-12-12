"""
STRING cluster analysis of the Million Veteran Program chronic fatigue syndrome GWAS.

The MAGMA gene analysis is taken from the human brain atlas analysis of the same GWAS, because it
has Entrez gene ids and a window of 35 kb upstream and 10 kb downstream of each gene, like the gene
analyses used for the STRING cluster analyses of other traits.
"""

from mecfs_bio.asset_generator.string_cluster_magma_asset_generator import (
    generate_string_cluster_magma_tasks,
)
from mecfs_bio.assets.gwas.me_cfs.million_veterans.analysis.million_veterans_cfs_standard_analysis import (
    MILLION_VETERANS_CFS_STANDARD_ANALYSIS_TASK_GROUP,
)

MILLION_VETERANS_CFS_STRING_CLUSTER_TASKS = generate_string_cluster_magma_tasks(
    base_name="million_veterans_cfs",
    magma_gene_analysis_task=MILLION_VETERANS_CFS_STANDARD_ANALYSIS_TASK_GROUP.hba_magma_tasks_unwrap.magma_gene_analysis_task,
)
