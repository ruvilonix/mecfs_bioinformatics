"""
Genome-reference harmonization of the Million Veteran Program chronic fatigue syndrome GWAS
(European ancestry), lifted over from the GWAS Catalog harmonised file's GRCh38 positions to
GRCh37, against the UCSC hg19 genome and the gnomAD v2.1.1 genomes allele-frequency panel
(non-Finnish European frequencies).

The deposited file reports an odds ratio with a 95% confidence interval, and no standard error.
Before harmonization the effect size is taken as BETA = ln(OR), and its standard error as
SE = (ln(upper limit) - ln(lower limit)) / (3.92).

Variants with a minor allele frequency below 0.005 are left out to keep memory use down.

Palindromic variants whose strand cannot be resolved are dropped, since this table is meant for
analyses that depend on the direction of effect.
"""

import narwhals

from mecfs_bio.assets.gwas.me_cfs.million_veterans.raw.million_veterans_cfs_download import (
    MILLION_VETERANS_CFS_RAW,
)
from mecfs_bio.assets.reference_data.genome_sequence.ucsc_hg19_fasta import (
    UCSC_HG19_INDEXED_FASTA,
)
from mecfs_bio.assets.reference_data.gnomad.gnomad_allele_frequency_panels import (
    GNOMAD_V2_1_1_GENOMES_HG19_ALLELE_FREQUENCIES_REHOSTED,
)
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.task.genome_reference_harmonization.genome_reference_harmonization_task import (
    GenomeReferenceHarmonizationTask,
)
from mecfs_bio.build_system.task.gwaslab.gwaslab_create_sumstats_task import (
    GWASLabColumnSpecifiers,
    GWASLabCreateSumstatsTask,
)
from mecfs_bio.build_system.task.gwaslab.gwaslab_sumstats_to_table_task import (
    GwasLabSumstatsToTableTask,
)
from mecfs_bio.build_system.task.pipes.composite_pipe import CompositePipe
from mecfs_bio.build_system.task.pipes.drop_col_pipe import DropColPipe
from mecfs_bio.build_system.task.pipes.expr_pipe import ExprPipe
from mecfs_bio.build_system.task.pipes.filter_rows_by_min_in_col import (
    FilterRowsByMinInCol,
)
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_BETA_COL,
    GWASLAB_ODDS_RATIO_95L_COL,
    GWASLAB_ODDS_RATIO_95U_COL,
    GWASLAB_ODDS_RATIO_COL,
    GWASLAB_SE_COL,
)

# Width of a 95% confidence interval, in standard errors.
_CI_95 = 3.92

_RAW_EAF_COL = "effect_allele_frequency"
_RAW_MAF_COL = "minor_allele_frequency"
# The deposited file has about 20 million variants, most of them rare.  Loading them all needs
# more than 16 GB of memory.  DecodeME reports no variant with a minor allele frequency below
# 0.01, so rarer variants here could not take part in a meta analysis with it anyway; the
# lower threshold leaves a margin for frequency differences between the two cohorts.
_MIN_MAF = 0.005

MILLION_VETERANS_CFS_SUMSTATS_LIFTOVER_TO_37 = GWASLabCreateSumstatsTask(
    df_source_task=MILLION_VETERANS_CFS_RAW,
    target_asset_id=AssetId(
        "million_veterans_cfs_common_variants_sumstats_liftover_to_37"
    ),
    basic_check=True,
    genome_build="38",
    liftover_to="19",
    fmt=GWASLabColumnSpecifiers(
        rsid="rsid",
        chrom="chromosome",
        pos="base_pair_location",
        ea="effect_allele",
        nea="other_allele",
        OR="odds_ratio",
        or_95l="ci_lower",
        or_95u="ci_upper",
        eaf=_RAW_EAF_COL,
        p="p_value",
        n="n",
    ),
    pre_pipe=CompositePipe(
        [
            ExprPipe(
                narwhals.min_horizontal(
                    narwhals.col(_RAW_EAF_COL), 1 - narwhals.col(_RAW_EAF_COL)
                ).alias(_RAW_MAF_COL)
            ),
            FilterRowsByMinInCol(min_value=_MIN_MAF, col=_RAW_MAF_COL),
        ]
    ),
)

MILLION_VETERANS_CFS_BUILD_37_PRE_HARMONIZATION_TABLE = GwasLabSumstatsToTableTask.create_from_source_task(
    source_tsk=MILLION_VETERANS_CFS_SUMSTATS_LIFTOVER_TO_37,
    asset_id="million_veterans_cfs_common_variants_build_37_pre_harmonization_dump_to_parquet",
    sub_dir="processed",
    pipe=CompositePipe(
        [
            ExprPipe(
                narwhals.col(GWASLAB_ODDS_RATIO_COL).log().alias(GWASLAB_BETA_COL)
            ),
            # Calculation of standard error from odds ratio confidence interval using formula
            # described in https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-06#section-6-3-2
            # (ln(OR_upper_ci) - ln(OR_lower_ci))/3.92
            ExprPipe(
                (
                    (
                        narwhals.col(GWASLAB_ODDS_RATIO_95U_COL).log()
                        - narwhals.col(GWASLAB_ODDS_RATIO_95L_COL).log()
                    )
                    / (_CI_95)
                ).alias(GWASLAB_SE_COL)
            ),
            DropColPipe(
                [
                    GWASLAB_ODDS_RATIO_COL,
                    GWASLAB_ODDS_RATIO_95L_COL,
                    GWASLAB_ODDS_RATIO_95U_COL,
                ]
            ),
        ]
    ),
)

MILLION_VETERANS_CFS_BUILD_37_HARMONIZED = GenomeReferenceHarmonizationTask.create(
    asset_id="million_veterans_cfs_common_variants_build_37_genome_reference_harmonized",
    sumstats_task=MILLION_VETERANS_CFS_BUILD_37_PRE_HARMONIZATION_TABLE,
    fasta_task=UCSC_HG19_INDEXED_FASTA,
    panel_task=GNOMAD_V2_1_1_GENOMES_HG19_ALLELE_FREQUENCIES_REHOSTED,
    panel_ancestry="nfe",
)
