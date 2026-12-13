"""
Probe: does the STRING cluster gene property analysis recover known biology?

Runs the STRING cluster analyses of two traits with well-known biology, and checks expectations
that were written down before the first run:

Schizophrenia (PGC 2022), a trait with well-known synaptic enrichment:
    - at least one cluster that STRING describes as synaptic passes the false discovery rate
      correction;
    - at least one of the ten best-ranked clusters is synaptic.

Asthma (Han et al. 2022), an immune trait, as a check on specificity:
    - at least one of the ten best-ranked clusters is immune-related;
    - no synaptic cluster passes the false discovery rate correction.

Run with: pixi r python -m experiments.claude.string_cluster_probe
"""

import polars as pl

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.asset_generator.magma_gene_set_analysis_asset_generator import (
    MagmaGeneSetAnalysisTasks,
)
from mecfs_bio.assets.gwas.asthma.han_et_al_2022.analysis.asthma_string_cluster_analysis import (
    HAN_ASTHMA_STRING_CLUSTER_TASKS,
)
from mecfs_bio.assets.gwas.schizophrenia.pgc2022.analysis.magma.pgc2022_sch_string_cluster_analysis import (
    PGC2022_SCH_STRING_CLUSTER_TASKS,
)
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.task.multiple_testing_table_task import REJECT_NULL_LABEL
from mecfs_bio.constants.magma_constants import MAGMA_P_COLUMN, MAGMA_VARIABLE_COLUMN
from mecfs_bio.constants.string_db_constants import STRING_CLUSTER_DESCRIPTION_COL

SYNAPTIC_PATTERN = "(?i)synap"
IMMUNE_PATTERN = "(?i)immun|cytokine|interleukin|interferon|inflammat|leukocyte|lymphocyte|T cell|MHC"
TOP_N = 10


def _run(tasks: MagmaGeneSetAnalysisTasks) -> pl.DataFrame:
    result = DEFAULT_RUNNER.run(tasks.terminal_tasks(), incremental_save=True)
    asset = result[tasks.multiple_testing_task.asset_id]
    assert isinstance(asset, FileAsset)
    return (
        scan_dataframe_asset(asset, tasks.multiple_testing_task.meta)
        .collect()
        .to_polars()
        .sort(MAGMA_P_COLUMN)
    )


def _matches(table: pl.DataFrame, pattern: str) -> pl.DataFrame:
    return table.filter(pl.col(STRING_CLUSTER_DESCRIPTION_COL).str.contains(pattern))


def _report(name: str, table: pl.DataFrame) -> None:
    with pl.Config(tbl_rows=TOP_N, fmt_str_lengths=90, tbl_width_chars=200):
        print(f"\n{name}: {table.height} clusters tested")
        print(
            f"{name}: {table.filter(pl.col(REJECT_NULL_LABEL)).height} clusters pass FDR"
        )
        print(
            table.head(TOP_N).select(
                MAGMA_VARIABLE_COLUMN,
                MAGMA_P_COLUMN,
                REJECT_NULL_LABEL,
                STRING_CLUSTER_DESCRIPTION_COL,
            )
        )


def run_probe() -> None:
    schizophrenia = _run(PGC2022_SCH_STRING_CLUSTER_TASKS)
    _report("Schizophrenia", schizophrenia)
    asthma = _run(HAN_ASTHMA_STRING_CLUSTER_TASKS)
    _report("Asthma", asthma)

    assert (
        _matches(schizophrenia, SYNAPTIC_PATTERN)
        .filter(pl.col(REJECT_NULL_LABEL))
        .height
        > 0
    ), "Schizophrenia: no synaptic cluster passes FDR"
    assert _matches(schizophrenia.head(TOP_N), SYNAPTIC_PATTERN).height > 0, (
        "Schizophrenia: no synaptic cluster among the best-ranked"
    )
    assert _matches(asthma.head(TOP_N), IMMUNE_PATTERN).height > 0, (
        "Asthma: no immune cluster among the best-ranked"
    )
    assert (
        _matches(asthma, SYNAPTIC_PATTERN).filter(pl.col(REJECT_NULL_LABEL)).height == 0
    ), "Asthma: a synaptic cluster passes FDR"
    print("\nAll expectations met.")


if __name__ == "__main__":
    run_probe()
