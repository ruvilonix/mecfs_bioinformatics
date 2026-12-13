from pathlib import Path

import polars.testing

from mecfs_bio.asset_generator.magma_gene_set_analysis_asset_generator import (
    generate_magma_gene_set_analysis_tasks,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.analysis.magma.decode_me_hba_magma_analysis import (
    DECODE_ME_HBA_MAGMA_TASKS,
)
from mecfs_bio.assets.reference_data.magma_specificity_matrices.raw.magma_specificity_matrix_from_hbca_rna_duncan import (
    MAGMA_ENTREZ_SPECIFICITY_MATRIX_HBCA_RNA_DUNCAN,
)
from mecfs_bio.assets.reference_data.research_paper_supplementary_material.duncan_et_al_2025.processed.duncan_et_al_2025_st1_label_columns import (
    DUNCAN_ET_AL_2025_ST1_LABEL_COLS,
)
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.rebuilder.verifying_trace_rebuilder.tracer.imohash import (
    ImoHasher,
)
from mecfs_bio.build_system.runner.simple_runner import SimpleRunner
from mecfs_bio.build_system.task.magma.magma_gene_set_analysis_task import ModelParams
from mecfs_bio.constants.magma_constants import MAGMA_VARIABLE_COLUMN
from test_mecfs_bio.system.util import log_on_error


def test_generator_reproduces_human_brain_atlas_analysis(tmp_path: Path) -> None:
    """
    Give the generator the inputs and settings of the human brain atlas analysis of DecodeME,
    which is a gene property analysis, and check that its final table is the same as that of
    the human brain atlas generator.

    The human brain atlas analysis adjusts for no column of its covariate file, so this does not
    cover conditioning. It also does not cover gene set mode.
    """
    info_store = tmp_path / "info_store.yaml"
    asset_root = tmp_path / "asset_store"
    asset_root.mkdir(parents=True, exist_ok=True)
    tasks = generate_magma_gene_set_analysis_tasks(
        "test_decode_me_hba_inputs",
        magma_gene_analysis_task=DECODE_ME_HBA_MAGMA_TASKS.magma_gene_analysis_task,
        gene_set_or_covar_task=MAGMA_ENTREZ_SPECIFICITY_MATRIX_HBCA_RNA_DUNCAN,
        labels_task=DUNCAN_ET_AL_2025_ST1_LABEL_COLS,
        set_or_covar="covar",
        model_params=ModelParams(direction_covar="greater", condition_hide=[]),
        alpha=0.01,
        multiple_testing_method="bonferroni",
    )
    reference_task = DECODE_ME_HBA_MAGMA_TASKS.magma_hba_multiple_testing_task

    with log_on_error(info_store):
        test_runner = SimpleRunner(
            tracer=ImoHasher.with_xxhash_128(),
            info_store=info_store,
            asset_root=asset_root,
        )
        result = test_runner.run(
            tasks.terminal_tasks() + [reference_task],
            incremental_save=True,
        )
        from_generator = (
            scan_dataframe_asset(
                result[tasks.multiple_testing_task.asset_id],
                meta=tasks.multiple_testing_task.meta,
            )
            .collect()
            .to_polars()
            .sort(MAGMA_VARIABLE_COLUMN)
        )
        reference = (
            scan_dataframe_asset(
                result[reference_task.asset_id], meta=reference_task.meta
            )
            .collect()
            .to_polars()
            .sort(MAGMA_VARIABLE_COLUMN)
        )
        assert from_generator.height > 0
        polars.testing.assert_frame_equal(from_generator, reference)
