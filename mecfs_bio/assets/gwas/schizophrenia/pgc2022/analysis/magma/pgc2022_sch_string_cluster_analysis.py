"""
STRING cluster analysis of the PGC 2022 schizophrenia GWAS, and a gene set analysis of the same
clusters for comparison.

The MAGMA gene analysis used here has Entrez gene ids and a window of 35 kb upstream and 10 kb
downstream of each gene.
"""

from mecfs_bio.asset_generator.string_cluster_magma_asset_generator import (
    generate_string_cluster_gene_set_magma_tasks,
    generate_string_cluster_magma_tasks,
)
from mecfs_bio.assets.gwas.schizophrenia.pgc2022.processed.magma.pgc2022_sch_magna_entrez_gene_analysis import (
    PGC2022_SCH_MAGMA_ENTREZ_GENE_ANALYSIS,
)

PGC2022_SCH_STRING_CLUSTER_TASKS = generate_string_cluster_magma_tasks(
    base_name="pgc2022_sch",
    magma_gene_analysis_task=PGC2022_SCH_MAGMA_ENTREZ_GENE_ANALYSIS,
)

# Gene set analysis of the same clusters, for comparison.
PGC2022_SCH_STRING_CLUSTER_GENE_SET_TASKS = (
    generate_string_cluster_gene_set_magma_tasks(
        base_name="pgc2022_sch",
        magma_gene_analysis_task=PGC2022_SCH_MAGMA_ENTREZ_GENE_ANALYSIS,
    )
)
