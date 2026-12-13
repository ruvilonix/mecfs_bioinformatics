"""
Runs StringClusterGeneSetTask on four genes and three clusters.

Proteins P1 to P4 are genes A to D, with Entrez ids 1 to 4. Protein P5 has no matching gene
symbol.

Cluster CL:1 has members P1 and P2. CL:2 has all five proteins, so four genes. CL:3 has only
P4.
"""

from pathlib import Path, PurePath

import polars as pl
import pytest

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameReadSpec,
    DataFrameTextFormat,
)
from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.string_db.string_cluster_gene_set_task import (
    StringClusterGeneSetTask,
)
from mecfs_bio.build_system.wf.base_wf import make_wf
from mecfs_bio.constants.string_db_constants import (
    STRING_CLUSTER_ID_COL,
    STRING_CLUSTER_PROTEIN_ID_COL,
    STRING_INFO_PROTEIN_ID_COL,
    STRING_PREFERRED_NAME_COL,
)

_INFO_ID = AssetId("info")
_CLUSTERS_ID = AssetId("clusters")
_GENE_LOC_ID = AssetId("gene_loc")


def _fake_task(asset_id: AssetId, separator: str | None) -> FakeTask:
    return FakeTask(
        meta=ReferenceFileMeta(
            group="g",
            sub_group="sg",
            sub_folder=PurePath("raw"),
            id=asset_id,
            extension=".txt",
            read_spec=(
                DataFrameReadSpec(DataFrameTextFormat(separator=separator))
                if separator is not None
                else None
            ),
        )
    )


class _DictFetch(Fetch):
    def __init__(self, paths: dict[AssetId, Path]) -> None:
        self._paths = paths

    def __call__(self, asset_id: AssetId) -> Asset:
        return FileAsset(self._paths[asset_id])


def _write_inputs(tmp_path: Path) -> _DictFetch:
    info_path = tmp_path / "info.txt"
    pl.DataFrame(
        {
            STRING_INFO_PROTEIN_ID_COL: ["P1", "P2", "P3", "P4", "P5"],
            STRING_PREFERRED_NAME_COL: ["A", "B", "C", "D", "NOT_IN_GENE_LOC"],
        }
    ).write_csv(info_path, separator="\t")

    clusters_path = tmp_path / "clusters.txt"
    pl.DataFrame(
        {
            STRING_CLUSTER_ID_COL: ["CL:1"] * 2 + ["CL:2"] * 5 + ["CL:3"],
            STRING_CLUSTER_PROTEIN_ID_COL: ["P1", "P2"]
            + ["P1", "P2", "P3", "P4", "P5"]
            + ["P4"],
        }
    ).write_csv(clusters_path, separator="\t")

    # Columns: Entrez id, chromosome, start, end, strand, gene symbol. No header.
    gene_loc_path = tmp_path / "gene_loc.txt"
    gene_loc_path.write_text(
        "1\t1\t100\t200\t+\tA\n"
        "2\t1\t300\t400\t+\tB\n"
        "3\tX\t500\t600\t-\tC\n"
        "4\t2\t700\t800\t+\tD\n"
    )
    return _DictFetch(
        {
            _INFO_ID: info_path,
            _CLUSTERS_ID: clusters_path,
            _GENE_LOC_ID: gene_loc_path,
        }
    )


def _run(tmp_path: Path, min_cluster_genes: int, max_cluster_genes: int) -> list[str]:
    fetch = _write_inputs(tmp_path)
    task = StringClusterGeneSetTask.create(
        asset_id="string_cluster_gene_sets",
        protein_info_task=_fake_task(_INFO_ID, separator="\t"),
        cluster_proteins_task=_fake_task(_CLUSTERS_ID, separator="\t"),
        gene_loc_task=_fake_task(_GENE_LOC_ID, separator=None),
        min_cluster_genes=min_cluster_genes,
        max_cluster_genes=max_cluster_genes,
    )
    scratch_dir = tmp_path / "scratch"
    scratch_dir.mkdir()
    asset = task.execute(scratch_dir=scratch_dir, fetch=fetch, wf=make_wf())
    assert isinstance(asset, FileAsset)
    return asset.path.read_text().splitlines()


def test_writes_one_line_per_cluster_with_its_member_genes(tmp_path: Path) -> None:
    """
    CL:3 has one gene, so it is below the minimum size. P5 has no Entrez id, so it is left
    out of CL:2.
    """
    assert _run(tmp_path, min_cluster_genes=2, max_cluster_genes=4) == [
        "CL:1 1 2",
        "CL:2 1 2 3 4",
    ]


@pytest.mark.parametrize(
    "max_cluster_genes,expected_lines",
    [
        [4, ["CL:1 1 2", "CL:2 1 2 3 4"]],
        [3, ["CL:1 1 2"]],
    ],
)
def test_cluster_size_is_counted_in_mapped_genes(
    tmp_path: Path, max_cluster_genes: int, expected_lines: list[str]
) -> None:
    """
    CL:2 has five proteins but four mapped genes, so a maximum size of 4 keeps it and a maximum
    size of 3 does not.
    """
    assert (
        _run(tmp_path, min_cluster_genes=2, max_cluster_genes=max_cluster_genes)
        == expected_lines
    )


def test_rejects_inverted_cluster_size_limits() -> None:
    with pytest.raises(AssertionError):
        StringClusterGeneSetTask.create(
            asset_id="string_cluster_gene_sets",
            protein_info_task=_fake_task(_INFO_ID, separator="\t"),
            cluster_proteins_task=_fake_task(_CLUSTERS_ID, separator="\t"),
            gene_loc_task=_fake_task(_GENE_LOC_ID, separator=None),
            min_cluster_genes=5,
            max_cluster_genes=4,
        )
