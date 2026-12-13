"""
Task to write STRING clusters as gene sets, for MAGMA gene set analysis.
Initial implementation by Claude
"""

from pathlib import Path, PurePath

import polars as pl
import structlog
from attrs import frozen

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.meta import Meta
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.string_db.string_protein_mapping import (
    map_string_proteins_to_entrez,
)
from mecfs_bio.build_system.wf.base_wf import WF
from mecfs_bio.constants.magma_constants import MAGMA_GENE_COL
from mecfs_bio.constants.string_db_constants import (
    STRING_CLUSTER_ID_COL,
    STRING_CLUSTER_PROTEIN_ID_COL,
    STRING_INFO_PROTEIN_ID_COL,
)

logger = structlog.get_logger()


@frozen(slots=True)
class StringClusterGeneSetTask(Task):
    """
    Writes a MAGMA gene set file with one line per STRING cluster: the STRING id of the cluster,
    such as CL:39184, then the Entrez ids of its member genes, separated by spaces.

    STRING proteins are mapped to Entrez ids by matching the STRING preferred name to the gene
    symbol in the MAGMA gene location file. Proteins without a match are dropped. Clusters are
    kept if they have between min_cluster_genes and max_cluster_genes members after this mapping.
    """

    meta: Meta
    protein_info_task: Task
    cluster_proteins_task: Task
    gene_loc_task: Task
    min_cluster_genes: int
    max_cluster_genes: int

    def __attrs_post_init__(self) -> None:
        assert 1 <= self.min_cluster_genes <= self.max_cluster_genes, (
            f"Expected 1 <= min_cluster_genes <= max_cluster_genes, found "
            f"{self.min_cluster_genes} and {self.max_cluster_genes}"
        )

    @property
    def deps(self) -> list[Task]:
        return [self.protein_info_task, self.cluster_proteins_task, self.gene_loc_task]

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> Asset:
        gene_loc_asset = fetch(self.gene_loc_task.asset_id)
        assert isinstance(gene_loc_asset, FileAsset)

        # Table mapping STRING protein ids to Entrez ids (needed for MAGMA).
        protein_to_entrez = map_string_proteins_to_entrez(
            protein_info=_collect(self.protein_info_task, fetch),
            gene_loc_path=gene_loc_asset.path,
        )

        # Table with one row per retained cluster, holding the cluster id and its member genes.
        gene_sets = _cluster_gene_sets(
            cluster_proteins=_collect(self.cluster_proteins_task, fetch),
            protein_to_entrez=protein_to_entrez,
            min_cluster_genes=self.min_cluster_genes,
            max_cluster_genes=self.max_cluster_genes,
        )
        logger.info("writing STRING cluster gene sets", n_clusters=len(gene_sets))

        out_path = scratch_dir / "string_cluster_gene_sets.txt"
        _write_gene_set_file(out_path=out_path, gene_sets=gene_sets)
        return FileAsset(out_path)

    @classmethod
    def create(
        cls,
        asset_id: str,
        protein_info_task: Task,
        cluster_proteins_task: Task,
        gene_loc_task: Task,
        min_cluster_genes: int,
        max_cluster_genes: int,
    ) -> "StringClusterGeneSetTask":
        source_meta = cluster_proteins_task.meta
        assert isinstance(source_meta, ReferenceFileMeta)
        meta = ReferenceFileMeta(
            group=source_meta.group,
            sub_group=source_meta.sub_group,
            sub_folder=PurePath("processed"),
            id=AssetId(asset_id),
            extension=".txt",
        )
        return cls(
            meta=meta,
            protein_info_task=protein_info_task,
            cluster_proteins_task=cluster_proteins_task,
            gene_loc_task=gene_loc_task,
            min_cluster_genes=min_cluster_genes,
            max_cluster_genes=max_cluster_genes,
        )


def _collect(task: Task, fetch: Fetch) -> pl.DataFrame:
    asset = fetch(task.asset_id)
    return scan_dataframe_asset(asset, task.meta).collect().to_polars()


def _cluster_gene_sets(
    cluster_proteins: pl.DataFrame,
    protein_to_entrez: pl.DataFrame,
    min_cluster_genes: int,
    max_cluster_genes: int,
) -> pl.DataFrame:
    """
    Returns one row per retained cluster (within the chosen cluster size), sorted by cluster id,
    with the cluster id and the sorted list of the Entrez ids of its member genes.
    """
    return (
        cluster_proteins.select(STRING_CLUSTER_ID_COL, STRING_CLUSTER_PROTEIN_ID_COL)
        .join(
            protein_to_entrez,
            left_on=STRING_CLUSTER_PROTEIN_ID_COL,
            right_on=STRING_INFO_PROTEIN_ID_COL,
            how="inner",
        )
        .select(STRING_CLUSTER_ID_COL, MAGMA_GENE_COL)
        .unique()
        .group_by(STRING_CLUSTER_ID_COL)
        .agg(pl.col(MAGMA_GENE_COL).sort())
        .filter(
            pl.col(MAGMA_GENE_COL)
            .list.len()
            .is_between(min_cluster_genes, max_cluster_genes)
        )
        .sort(STRING_CLUSTER_ID_COL)
    )


def _write_gene_set_file(out_path: Path, gene_sets: pl.DataFrame) -> None:
    """
    Writes one line per cluster: the cluster id, then its genes, separated by spaces.
    """
    with open(out_path, "w") as f:
        for cluster_id, genes in gene_sets.select(
            STRING_CLUSTER_ID_COL, MAGMA_GENE_COL
        ).iter_rows():
            f.write(" ".join([cluster_id] + [str(gene) for gene in genes]) + "\n")
