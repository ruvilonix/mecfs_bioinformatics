"""
Probe: STRING cluster analysis of DecodeME.

Prints the best-ranked clusters. Expectation written down before the first run: no cluster passes the false discovery rate correction for DecodeME alone. This comes from an earlier Claude analysis outside this repo, which has not been human-verified. That analysis used the same scoring formula, but built its own DecodeME gene scores and counted only genes present in its MAGMA results towards cluster size, giving 2,491 clusters instead of 2,592.

Run with: pixi r python -m experiments.claude.string_cluster_decode_me
"""

import polars as pl

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.gwas.me_cfs.decode_me.analysis.magma.decode_me_string_cluster_analysis import (
    DECODE_ME_STRING_CLUSTER_TASKS,
)
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.task.multiple_testing_table_task import REJECT_NULL_LABEL
from mecfs_bio.constants.magma_constants import MAGMA_P_COLUMN, MAGMA_VARIABLE_COLUMN
from mecfs_bio.constants.string_db_constants import STRING_CLUSTER_DESCRIPTION_COL

TOP_N = 20


def run_probe() -> None:
    result = DEFAULT_RUNNER.run(
        DECODE_ME_STRING_CLUSTER_TASKS.terminal_tasks(), incremental_save=True
    )
    asset = result[DECODE_ME_STRING_CLUSTER_TASKS.multiple_testing_task.asset_id]
    assert isinstance(asset, FileAsset)
    table = (
        scan_dataframe_asset(
            asset, DECODE_ME_STRING_CLUSTER_TASKS.multiple_testing_task.meta
        )
        .collect()
        .to_polars()
        .sort(MAGMA_P_COLUMN)
    )
    n_passing = table.filter(pl.col(REJECT_NULL_LABEL)).height
    with pl.Config(tbl_rows=TOP_N, fmt_str_lengths=90, tbl_width_chars=200):
        print(f"\nDecodeME: {table.height} clusters tested")
        print(f"DecodeME: {n_passing} clusters pass FDR")
        print(
            table.head(TOP_N).select(
                MAGMA_VARIABLE_COLUMN,
                MAGMA_P_COLUMN,
                REJECT_NULL_LABEL,
                STRING_CLUSTER_DESCRIPTION_COL,
            )
        )
    assert n_passing == 0, f"DecodeME: {n_passing} clusters pass FDR, expected none"


if __name__ == "__main__":
    run_probe()
