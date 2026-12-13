"""
Probe: compares the STRING cluster connection score analysis with a MAGMA gene set analysis of
the same clusters, for every trait that has both.

For each trait, prints how many clusters each analysis finds after correction for multiple
testing, and the p-values of both analyses side by side for the clusters ranked best by the
connection score analysis. Only prints; nothing is checked against an expectation.

Run with: pixi r python -m experiments.claude.string_cluster_vs_gene_set
"""

import polars as pl

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.asset_generator.magma_gene_set_analysis_asset_generator import (
    MagmaGeneSetAnalysisTasks,
)
from mecfs_bio.assets.gwas.asthma.han_et_al_2022.analysis.asthma_string_cluster_analysis import (
    HAN_ASTHMA_STRING_CLUSTER_GENE_SET_TASKS,
    HAN_ASTHMA_STRING_CLUSTER_TASKS,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.analysis.magma.decode_me_string_cluster_analysis import (
    DECODE_ME_STRING_CLUSTER_GENE_SET_TASKS,
    DECODE_ME_STRING_CLUSTER_TASKS,
)
from mecfs_bio.assets.gwas.me_cfs.million_veterans.analysis.million_veterans_cfs_string_cluster_analysis import (
    MILLION_VETERANS_CFS_STRING_CLUSTER_GENE_SET_TASKS,
    MILLION_VETERANS_CFS_STRING_CLUSTER_TASKS,
)
from mecfs_bio.assets.gwas.me_cfs.multistudy.meta_analysis.decode_me_million_veterans_meta_analysis import (
    DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_GENE_SET_TASKS,
    DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_TASKS,
)
from mecfs_bio.assets.gwas.schizophrenia.pgc2022.analysis.magma.pgc2022_sch_string_cluster_analysis import (
    PGC2022_SCH_STRING_CLUSTER_GENE_SET_TASKS,
    PGC2022_SCH_STRING_CLUSTER_TASKS,
)
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.task.multiple_testing_table_task import (
    REJECT_NULL_LABEL,
    MultipleTestingTableTask,
)
from mecfs_bio.constants.magma_constants import MAGMA_P_COLUMN, MAGMA_VARIABLE_COLUMN
from mecfs_bio.constants.string_db_constants import STRING_CLUSTER_DESCRIPTION_COL

# Trait name, connection score analysis, gene set analysis.
COMPARISONS: list[tuple[str, MagmaGeneSetAnalysisTasks, MagmaGeneSetAnalysisTasks]] = [
    (
        "Schizophrenia",
        PGC2022_SCH_STRING_CLUSTER_TASKS,
        PGC2022_SCH_STRING_CLUSTER_GENE_SET_TASKS,
    ),
    (
        "Asthma",
        HAN_ASTHMA_STRING_CLUSTER_TASKS,
        HAN_ASTHMA_STRING_CLUSTER_GENE_SET_TASKS,
    ),
    (
        "DecodeME",
        DECODE_ME_STRING_CLUSTER_TASKS,
        DECODE_ME_STRING_CLUSTER_GENE_SET_TASKS,
    ),
    (
        "MVP",
        MILLION_VETERANS_CFS_STRING_CLUSTER_TASKS,
        MILLION_VETERANS_CFS_STRING_CLUSTER_GENE_SET_TASKS,
    ),
    (
        "DecodeME + MVP",
        DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_TASKS,
        DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_GENE_SET_TASKS,
    ),
]
TOP_N = 10
ALPHA = 0.05

_P_SCORE = "p_connection_score"
_P_SET = "p_gene_set"


def _load(task: MultipleTestingTableTask) -> pl.DataFrame:
    result = DEFAULT_RUNNER.run([task], incremental_save=True)
    asset = result[task.asset_id]
    assert isinstance(asset, FileAsset)
    return scan_dataframe_asset(asset, task.meta).collect().to_polars()


def _report(name: str, score: pl.DataFrame, gene_set: pl.DataFrame) -> None:
    for label, table in [("connection score", score), ("gene set", gene_set)]:
        fdr = table.filter(pl.col(REJECT_NULL_LABEL)).height
        bonferroni = table.filter(pl.col(MAGMA_P_COLUMN) < ALPHA / table.height).height
        print(
            f"{name}, {label}: {table.height} clusters tested, {fdr} pass FDR, "
            f"{bonferroni} pass Bonferroni, smallest p = {table[MAGMA_P_COLUMN].min():.2e}"
        )
    side_by_side = (
        score.select(
            MAGMA_VARIABLE_COLUMN,
            pl.col(MAGMA_P_COLUMN).alias(_P_SCORE),
            STRING_CLUSTER_DESCRIPTION_COL,
        )
        .join(
            gene_set.select(
                MAGMA_VARIABLE_COLUMN, pl.col(MAGMA_P_COLUMN).alias(_P_SET)
            ),
            on=MAGMA_VARIABLE_COLUMN,
            how="left",
        )
        .sort(_P_SCORE)
        .select(MAGMA_VARIABLE_COLUMN, _P_SCORE, _P_SET, STRING_CLUSTER_DESCRIPTION_COL)
    )
    with pl.Config(tbl_rows=TOP_N, fmt_str_lengths=70, tbl_width_chars=200):
        print(side_by_side.head(TOP_N))
    print()


def run_probe() -> None:
    for name, score_tasks, gene_set_tasks in COMPARISONS:
        _report(
            name,
            _load(score_tasks.multiple_testing_task),
            _load(gene_set_tasks.multiple_testing_task),
        )


if __name__ == "__main__":
    run_probe()
