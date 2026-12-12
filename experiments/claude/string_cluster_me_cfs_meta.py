"""
Probe: STRING cluster gene property analysis of the fixed effects meta analysis of DecodeME and
the Million Veteran Program chronic fatigue syndrome GWAS.

Prints the best-ranked clusters. Expectations written down before the first run:
    - the best-ranked cluster is one of the four synaptic clusters named below;
    - at least one of those four passes the false discovery rate correction.

These come from an earlier Claude analysis outside this repo, which has not been human-verified.
That analysis used the same scoring formula and found those four clusters leading. It differed in
how the data was prepared: it matched the two studies by position and allele pair without
harmonizing either to the reference genome, built its own gene scores, and counted only genes
present in its MAGMA results towards cluster size, giving 2,491 clusters instead of 2,592.

The first run of this script failed its original check, which looked for the text "synap" in the
description of the best-ranked cluster. That cluster was CL:22978, which the earlier analysis
counted as synaptic but which STRING describes as "Transmitter-gated channel activity, and
Neurexins and neuroligins". The check now names the four clusters instead of matching text.

Run with: pixi r python -m experiments.claude.string_cluster_me_cfs_meta
"""

import polars as pl

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.gwas.me_cfs.multistudy.meta_analysis.decode_me_million_veterans_meta_analysis import (
    DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_TASKS,
)
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.task.multiple_testing_table_task import REJECT_NULL_LABEL
from mecfs_bio.constants.magma_constants import MAGMA_P_COLUMN, MAGMA_VARIABLE_COLUMN
from mecfs_bio.constants.string_db_constants import STRING_CLUSTER_DESCRIPTION_COL

# Postsynaptic cell membrane; transmitter-gated channel activity; neurotransmitter receptor
# complex; synapse.
EXPECTED_CLUSTERS = ["CL:22977", "CL:22978", "CL:22979", "CL:22975"]
TOP_N = 30


def run_probe() -> None:
    tasks = DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_TASKS
    result = DEFAULT_RUNNER.run(tasks.terminal_tasks(), incremental_save=True)
    asset = result[tasks.multiple_testing_task.asset_id]
    assert isinstance(asset, FileAsset)
    table = (
        scan_dataframe_asset(asset, tasks.multiple_testing_task.meta)
        .collect()
        .to_polars()
        .sort(MAGMA_P_COLUMN)
    )
    passing = table.filter(pl.col(REJECT_NULL_LABEL))
    with pl.Config(tbl_rows=TOP_N, fmt_str_lengths=90, tbl_width_chars=200):
        print(f"\nDecodeME + MVP: {table.height} clusters tested")
        print(f"DecodeME + MVP: {passing.height} clusters pass FDR")
        print(
            table.head(TOP_N).select(
                MAGMA_VARIABLE_COLUMN,
                MAGMA_P_COLUMN,
                REJECT_NULL_LABEL,
                STRING_CLUSTER_DESCRIPTION_COL,
            )
        )
    expected = pl.col(MAGMA_VARIABLE_COLUMN).is_in(EXPECTED_CLUSTERS)
    assert table.head(1).filter(expected).height == 1, (
        "The best-ranked cluster is not one of the expected synaptic clusters"
    )
    assert passing.filter(expected).height > 0, (
        "None of the expected synaptic clusters passes FDR"
    )
    print("\nAll expectations met.")


if __name__ == "__main__":
    run_probe()
