"""
STRING cluster analysis of the Han et al. asthma GWAS, and a gene set analysis of the same
clusters for comparison.

The MAGMA gene analysis is taken from the human brain atlas analysis of the same GWAS, because it
has Entrez gene ids and a window of 35 kb upstream and 10 kb downstream of each gene.
"""

from mecfs_bio.asset_generator.string_cluster_magma_asset_generator import (
    generate_string_cluster_gene_set_magma_tasks,
    generate_string_cluster_magma_tasks,
)
from mecfs_bio.assets.gwas.asthma.han_et_al_2022.analysis.asthma_standard_analysis import (
    HAN_ASTHMA_STANDARD_ANALYSIS,
)

HAN_ASTHMA_STRING_CLUSTER_TASKS = generate_string_cluster_magma_tasks(
    base_name="han_asthma",
    magma_gene_analysis_task=HAN_ASTHMA_STANDARD_ANALYSIS.hba_magma_tasks_unwrap.magma_gene_analysis_task,
)

# Gene set analysis of the same clusters, for comparison.
HAN_ASTHMA_STRING_CLUSTER_GENE_SET_TASKS = generate_string_cluster_gene_set_magma_tasks(
    base_name="han_asthma",
    magma_gene_analysis_task=HAN_ASTHMA_STANDARD_ANALYSIS.hba_magma_tasks_unwrap.magma_gene_analysis_task,
)
