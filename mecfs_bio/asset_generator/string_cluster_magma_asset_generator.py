"""
Asset generators for testing whether genes that are more closely connected to particular STRING
clusters carry more GWAS signal, using MAGMA gene-property analysis, and for the MAGMA gene set
analysis of the same clusters that this can be compared with.
"""

from mecfs_bio.asset_generator.magma_gene_set_analysis_asset_generator import (
    MagmaGeneSetAnalysisTasks,
    generate_magma_gene_set_analysis_tasks,
)
from mecfs_bio.assets.reference_data.string_db.processed.string_v12_human_cluster_gene_covar import (
    STRING_V12_HUMAN_CLUSTER_GENE_COVAR,
)
from mecfs_bio.assets.reference_data.string_db.processed.string_v12_human_cluster_gene_sets import (
    STRING_V12_HUMAN_CLUSTER_GENE_SETS,
)
from mecfs_bio.assets.reference_data.string_db.processed.string_v12_human_cluster_labels import (
    STRING_V12_HUMAN_CLUSTER_LABELS,
)
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.magma.magma_gene_set_analysis_task import ModelParams
from mecfs_bio.build_system.task.multiple_testing_table_task import Method
from mecfs_bio.constants.string_db_constants import STRING_DEGREE_COVAR


def generate_string_cluster_magma_tasks(
    base_name: str,
    magma_gene_analysis_task: Task,
    alpha: float = 0.05,
    multiple_testing_method: Method = "fdr_bh",
) -> MagmaGeneSetAnalysisTasks:
    """
    magma_gene_analysis_task must use Entrez gene ids.

    Each cluster is tested for a positive association between a gene's closeness to the cluster
    and its MAGMA gene score, conditional on the gene's overall connectedness in STRING.  The
    final table has one row per cluster, with a false discovery rate correction across clusters.
    """
    return generate_magma_gene_set_analysis_tasks(
        base_name=base_name + "_string_cluster",
        magma_gene_analysis_task=magma_gene_analysis_task,
        gene_set_or_covar_task=STRING_V12_HUMAN_CLUSTER_GENE_COVAR,
        labels_task=STRING_V12_HUMAN_CLUSTER_LABELS,
        set_or_covar="covar",
        model_params=ModelParams(
            direction_covar="greater", condition_hide=[STRING_DEGREE_COVAR]
        ),
        alpha=alpha,
        multiple_testing_method=multiple_testing_method,
    )


def generate_string_cluster_gene_set_magma_tasks(
    base_name: str,
    magma_gene_analysis_task: Task,
    alpha: float = 0.05,
    multiple_testing_method: Method = "fdr_bh",
) -> MagmaGeneSetAnalysisTasks:
    """
    magma_gene_analysis_task must use Entrez gene ids.

    Gene set analysis of the same clusters as generate_string_cluster_magma_tasks, for comparison
    with it. Each cluster is tested for its member genes having higher MAGMA gene scores than
    other genes.

    MAGMA leaves out clusters with fewer than two member genes in the gene analysis, so the
    final table can have slightly fewer rows than that of generate_string_cluster_magma_tasks.
    """
    return generate_magma_gene_set_analysis_tasks(
        base_name=base_name + "_string_cluster",
        magma_gene_analysis_task=magma_gene_analysis_task,
        gene_set_or_covar_task=STRING_V12_HUMAN_CLUSTER_GENE_SETS,
        labels_task=STRING_V12_HUMAN_CLUSTER_LABELS,
        set_or_covar="set",
        model_params=None,
        alpha=alpha,
        multiple_testing_method=multiple_testing_method,
    )
