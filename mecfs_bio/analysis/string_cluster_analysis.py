"""
Run the STRING cluster analysis on the following traits:

Asthma, schizophrenia, ME/CFS (DecodeME), ME/CFS (Million Veterans Program),
ME/CFS (meta-analysis of DecodeME and MVP)

For each trait, also run the gene set analysis of the same clusters, for comparison.
"""

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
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


def run_string_cluster_analysis() -> None:
    """
    Run the STRING cluster analysis of schizophrenia, asthma, DecodeME, the Million Veteran
    Program chronic fatigue syndrome GWAS, and the meta analysis of the last two. For each
    trait, also run the gene set analysis of the same clusters.
    """
    DEFAULT_RUNNER.run(
        PGC2022_SCH_STRING_CLUSTER_TASKS.terminal_tasks()
        + HAN_ASTHMA_STRING_CLUSTER_TASKS.terminal_tasks()
        + DECODE_ME_STRING_CLUSTER_TASKS.terminal_tasks()
        + MILLION_VETERANS_CFS_STRING_CLUSTER_TASKS.terminal_tasks()
        + DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_TASKS.terminal_tasks()
        + PGC2022_SCH_STRING_CLUSTER_GENE_SET_TASKS.terminal_tasks()
        + HAN_ASTHMA_STRING_CLUSTER_GENE_SET_TASKS.terminal_tasks()
        + DECODE_ME_STRING_CLUSTER_GENE_SET_TASKS.terminal_tasks()
        + MILLION_VETERANS_CFS_STRING_CLUSTER_GENE_SET_TASKS.terminal_tasks()
        + DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_GENE_SET_TASKS.terminal_tasks(),
        incremental_save=True,
    )


if __name__ == "__main__":
    run_string_cluster_analysis()
