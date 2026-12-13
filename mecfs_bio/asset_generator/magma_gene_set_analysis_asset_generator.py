"""
Asset generator for testing whether gene sets or gene properties are associated with GWAS
signal, using MAGMA gene set analysis or MAGMA gene property analysis. Starts from an existing
MAGMA gene analysis.
"""

from pathlib import PurePath

from attrs import frozen

from mecfs_bio.assets.executable.extracted.magma_binary_extracted import (
    MAGMA_1_1_BINARY_EXTRACTED,
)
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameReadSpec,
    DataFrameWhiteSpaceSepTextFormat,
)
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.copy_file_from_directory_task import (
    CopyFileFromDirectoryTask,
)
from mecfs_bio.build_system.task.join_dataframes_task import JoinDataFramesTask
from mecfs_bio.build_system.task.magma.magma_gene_set_analysis_task import (
    GENE_SET_ANALYSIS_OUTPUT_STEM_NAME,
    MagmaGeneSetAnalysisTask,
    ModelParams,
    SetOrCovar,
)
from mecfs_bio.build_system.task.multiple_testing_table_task import (
    Method,
    MultipleTestingTableTask,
)
from mecfs_bio.constants.magma_constants import MAGMA_P_COLUMN, MAGMA_VARIABLE_COLUMN


@frozen(slots=True)
class MagmaGeneSetAnalysisTasks:
    gene_set_analysis_task: MagmaGeneSetAnalysisTask
    result_extract_task: CopyFileFromDirectoryTask
    result_labeled_task: JoinDataFramesTask
    multiple_testing_task: MultipleTestingTableTask

    def terminal_tasks(self) -> list[Task]:
        return [self.multiple_testing_task]


def generate_magma_gene_set_analysis_tasks(
    base_name: str,
    magma_gene_analysis_task: Task,
    gene_set_or_covar_task: Task,
    labels_task: Task,
    set_or_covar: SetOrCovar,
    model_params: ModelParams | None,
    alpha: float = 0.05,
    multiple_testing_method: Method = "fdr_bh",
) -> MagmaGeneSetAnalysisTasks:
    """
    set_or_covar and model_params are passed on to MagmaGeneSetAnalysisTask.

    With set_or_covar "set", gene_set_or_covar_task is a MAGMA gene set file: one line per gene
    set, with the name of the set followed by its genes. Each gene set is tested for its genes
    having higher MAGMA gene scores than other genes.

    With set_or_covar "covar", gene_set_or_covar_task is a MAGMA gene covariate file: a gene id
    column, then one column per gene property. Each column is tested for an association with
    the MAGMA gene score. model_params sets the direction of the test, and which columns are
    adjusted for and not tested themselves.

    The gene ids of gene_set_or_covar_task must be of the same kind as those of
    magma_gene_analysis_task.

    labels_task is a table with one row per tested gene set or column, joined to the results on
    the MAGMA variable column.

    The final table has one row per tested gene set or column, with a multiple testing
    correction across them. multiple_testing_method chooses the correction: fdr_bh and fdr_by
    control the false discovery rate, and bonferroni controls the family-wise error rate.
    """
    # "gene_set" or "gene_covar"
    kind = "gene_" + set_or_covar
    gene_set_analysis_task = MagmaGeneSetAnalysisTask.create(
        asset_id=f"{base_name}_{kind}",
        magma_gene_analysis_task=magma_gene_analysis_task,
        magma_binary_task=MAGMA_1_1_BINARY_EXTRACTED,
        gene_set_task=gene_set_or_covar_task,
        set_or_covar=set_or_covar,
        model_params=model_params,
    )
    result_extract_task = CopyFileFromDirectoryTask.create_result_table(
        asset_id=f"{base_name}_{kind}_results_extracted",
        source_directory_task=gene_set_analysis_task,
        path_inside_directory=PurePath(GENE_SET_ANALYSIS_OUTPUT_STEM_NAME + ".gsa.out"),
        extension=".txt",
        read_spec=DataFrameReadSpec(DataFrameWhiteSpaceSepTextFormat(comment_code="#")),
    )
    result_labeled_task = JoinDataFramesTask.create_from_result_df(
        asset_id=f"{base_name}_{kind}_results_labeled",
        result_df_task=result_extract_task,
        reference_df_task=labels_task,
        how="left",
        left_on=[MAGMA_VARIABLE_COLUMN],
        right_on=[MAGMA_VARIABLE_COLUMN],
    )
    multiple_testing_task = MultipleTestingTableTask.create_from_result_table_task(
        alpha=alpha,
        source_task=result_labeled_task,
        method=multiple_testing_method,
        asset_id=f"{base_name}_{kind}_results_multiple_testing",
        p_value_column=MAGMA_P_COLUMN,
        apply_filter=False,
    )
    return MagmaGeneSetAnalysisTasks(
        gene_set_analysis_task=gene_set_analysis_task,
        result_extract_task=result_extract_task,
        result_labeled_task=result_labeled_task,
        multiple_testing_task=multiple_testing_task,
    )
