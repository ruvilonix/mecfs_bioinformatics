"""
Asset generator for testing whether genes that are more closely connected to particular STRING
clusters carry more GWAS signal, using MAGMA gene-property analysis.
"""

from mecfs_bio.asset_generator.magma_gene_covar_asset_generator import (
    MagmaGeneCovarTasks,
    generate_magma_gene_covar_tasks,
)
from mecfs_bio.assets.reference_data.string_db.processed.string_v12_human_cluster_gene_covar import (
    STRING_V12_HUMAN_CLUSTER_GENE_COVAR,
)
from mecfs_bio.assets.reference_data.string_db.processed.string_v12_human_cluster_labels import (
    STRING_V12_HUMAN_CLUSTER_LABELS,
)
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.multiple_testing_table_task import Method
from mecfs_bio.constants.string_db_constants import STRING_DEGREE_COVAR


def generate_string_cluster_magma_tasks(
    base_name: str,
    magma_gene_analysis_task: Task,
    alpha: float = 0.05,
    multiple_testing_method: Method = "fdr_bh",
) -> MagmaGeneCovarTasks:
    """
    magma_gene_analysis_task must use Entrez gene ids.

    Each cluster is tested for a positive association between a gene's closeness to the cluster
    and its MAGMA gene score, conditional on the gene's overall connectedness in STRING.  The
    final table has one row per cluster, with a false discovery rate correction across clusters.
    """
    return generate_magma_gene_covar_tasks(
        base_name=base_name + "_string_cluster",
        magma_gene_analysis_task=magma_gene_analysis_task,
        gene_covar_task=STRING_V12_HUMAN_CLUSTER_GENE_COVAR,
        labels_task=STRING_V12_HUMAN_CLUSTER_LABELS,
        condition_on=[STRING_DEGREE_COVAR],
        alpha=alpha,
        multiple_testing_method=multiple_testing_method,
    )
