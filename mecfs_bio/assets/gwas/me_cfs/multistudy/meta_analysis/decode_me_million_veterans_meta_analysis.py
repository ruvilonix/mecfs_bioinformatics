"""
Fixed effects meta analysis of two ME/CFS GWAS: DecodeME GWAS-1 and the Million Veteran Program
chronic fatigue syndrome GWAS (European ancestry), in genome build GRCh37.

DECODE_ME_MILLION_VETERANS_META_ANALYSIS holds the union of the two studies' variants.

DECODE_ME_MILLION_VETERANS_META_HBA_MAGMA_TASKS runs the MAGMA gene analysis on the variants
reported by both studies.

DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_TASKS tests custom-made STRING cluster scores
against those gene scores.

DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_GENE_SET_TASKS runs a gene set analysis of the
same clusters, for comparison.
"""

from mecfs_bio.asset_generator.hba_magma_asset_generator import (
    generate_human_brain_atlas_magma_tasks,
)
from mecfs_bio.asset_generator.string_cluster_magma_asset_generator import (
    generate_string_cluster_gene_set_magma_tasks,
    generate_string_cluster_magma_tasks,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.processed_gwas_data.decode_me_annovar_37_rsids_assignment import (
    DECODE_ME_GWAS_1_37_ANNOVAR_DBSNP150_RSID_ASSIGNED,
)
from mecfs_bio.assets.gwas.me_cfs.million_veterans.processed.million_veterans_cfs_build_37_harmonized import (
    MILLION_VETERANS_CFS_BUILD_37_HARMONIZED,
)
from mecfs_bio.build_system.sample_size_spec import PerVariantSampleSize
from mecfs_bio.build_system.task.fixed_effect_meta_analysis_task import (
    META_ANALYSIS_NUM_STUDIES_COL,
    CaseControlSampleInfo,
    FixedEffectsMetaAnalysisTask,
    GwasSource,
)
from mecfs_bio.build_system.task.magma.plot_magma_brain_atlas_result import PlotSettings
from mecfs_bio.build_system.task.pipes.compute_p_from_beta_se import (
    ComputePFromBetaSEPipeIfNeeded,
)
from mecfs_bio.build_system.task.pipes.filter_rows_by_value import FilterRowsByValue

_SOURCES = [
    GwasSource(
        task=DECODE_ME_GWAS_1_37_ANNOVAR_DBSNP150_RSID_ASSIGNED.harmonize_task,
        sample_info=CaseControlSampleInfo(cases=15_579, controls=259_909),
    ),
    GwasSource(
        task=MILLION_VETERANS_CFS_BUILD_37_HARMONIZED,
        sample_info=CaseControlSampleInfo(cases=3_891, controls=439_202),
    ),
]

DECODE_ME_MILLION_VETERANS_META_ANALYSIS = FixedEffectsMetaAnalysisTask.create(
    asset_id="decode_me_million_veterans_cfs_meta_analysis",
    meta_analysis_name="decode_me_million_veterans_meta_analysis",
    sources=_SOURCES,
)

DECODE_ME_MILLION_VETERANS_META_HBA_MAGMA_TASKS = generate_human_brain_atlas_magma_tasks(
    base_name="decode_me_million_veterans_meta",
    gwas_parquet_with_rsids_task=DECODE_ME_MILLION_VETERANS_META_ANALYSIS,
    sample_size=PerVariantSampleSize(),
    plot_settings=PlotSettings("plotly_white"),
    pipes=[
        # Keep the variants reported by both studies. Each variant has an rsID, carried over
        # from the Million Veteran Program file.
        FilterRowsByValue(
            target_column=META_ANALYSIS_NUM_STUDIES_COL,
            valid_values=[len(_SOURCES)],
        ),
        # The meta analysis reports an effect size and standard error, but no p value.
        ComputePFromBetaSEPipeIfNeeded(),
    ],
)

DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_TASKS = generate_string_cluster_magma_tasks(
    base_name="decode_me_million_veterans_meta",
    magma_gene_analysis_task=DECODE_ME_MILLION_VETERANS_META_HBA_MAGMA_TASKS.magma_gene_analysis_task,
)

# Gene set analysis of the same clusters, for comparison.
DECODE_ME_MILLION_VETERANS_META_STRING_CLUSTER_GENE_SET_TASKS = generate_string_cluster_gene_set_magma_tasks(
    base_name="decode_me_million_veterans_meta",
    magma_gene_analysis_task=DECODE_ME_MILLION_VETERANS_META_HBA_MAGMA_TASKS.magma_gene_analysis_task,
)
