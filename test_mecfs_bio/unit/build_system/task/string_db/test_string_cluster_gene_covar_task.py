"""
Runs StringClusterGeneCovarTask on a four-gene network small enough to score by hand.

The network (edge weights are STRING combined scores divided by 1000):

    A - B: 0.5      A - C: 1.0      B - C: 0.2      C - D: 0.4

Cluster CL:1 has members A and B, CL:2 includes all genes, and CL:3 only includes D.
Protein P5 has no matching gene symbol.

---

Gene scores for cluster CL:1:

A's score is the sum of A's connections to CL:1 members divided by the number of members in CL:1 (excluding itself):

0.5 / 1 = 0.5

Same with B's score, which is only a connection to A:

0.5 / 1 = 0.5

C's score is based on connections to both A and B:

(1.0 + 0.2) / 2 = 0.6

D has no connections to CL:1 members, so its score is 0:

(0 + 0) / 2 = 0

---

Degree is the log(1+x) of the sum of all of a gene's connections to other genes.

A has connections to B and C, so its degree is log(1 + (0.5 + 1.0))

B has connections to A and C, so its degree is log(1 + (0.5 + 0.2))

C has connections to A, B, and D, so its degree is log(1 + (1.0 + 0.2 + 0.4))

D has a connection to C, so its degree is log(1 + (0.4))


"""

from pathlib import Path, PurePath

import numpy as np
import polars as pl
import pytest

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameReadSpec,
    DataFrameTextFormat,
)
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.string_db.string_cluster_gene_covar_task import (
    StringClusterGeneCovarTask,
)
from mecfs_bio.build_system.wf.base_wf import make_wf
from mecfs_bio.constants.magma_constants import MAGMA_GENE_COL
from mecfs_bio.constants.string_db_constants import (
    STRING_CLUSTER_ID_COL,
    STRING_CLUSTER_PROTEIN_ID_COL,
    STRING_COMBINED_SCORE_COL,
    STRING_DEGREE_COVAR,
    STRING_INFO_PROTEIN_ID_COL,
    STRING_PREFERRED_NAME_COL,
    STRING_PROTEIN_1_COL,
    STRING_PROTEIN_2_COL,
)

_LINKS_ID = AssetId("links")
_INFO_ID = AssetId("info")
_CLUSTERS_ID = AssetId("clusters")
_GENE_LOC_ID = AssetId("gene_loc")

_KEPT_CLUSTERS = ["CL:1", "CL:2"]

_UNDIRECTED_EDGES = [
    ("P1", "P2", 500),
    ("P1", "P3", 1000),
    ("P2", "P3", 200),
    ("P3", "P4", 400),
    ("P4", "P5", 900),
]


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
    links_path = tmp_path / "links.txt"
    pl.DataFrame(
        [
            {
                STRING_PROTEIN_1_COL: first,
                STRING_PROTEIN_2_COL: second,
                STRING_COMBINED_SCORE_COL: score,
            }
            for a, b, score in _UNDIRECTED_EDGES
            for first, second in ((a, b), (b, a))
        ]
    ).write_csv(links_path, separator=" ")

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
            STRING_CLUSTER_ID_COL: [_KEPT_CLUSTERS[0]] * 2
            + [_KEPT_CLUSTERS[1]] * 4
            + ["CL:3"],
            STRING_CLUSTER_PROTEIN_ID_COL: ["P1", "P2", "P1", "P2", "P3", "P4", "P4"],
        }
    ).write_csv(clusters_path, separator="\t")

    gene_loc_path = tmp_path / "gene.loc"
    gene_loc_path.write_text(
        "".join(
            f"{entrez}\t{chrom}\t{100 * entrez}\t{100 * entrez + 50}\t+\t{symbol}\n"
            for entrez, chrom, symbol in (
                (1, "1", "A"),
                (2, "1", "B"),
                (3, "2", "C"),
                (4, "X", "D"),
            )
        )
    )
    return _DictFetch(
        {
            _LINKS_ID: links_path,
            _INFO_ID: info_path,
            _CLUSTERS_ID: clusters_path,
            _GENE_LOC_ID: gene_loc_path,
        }
    )


def _make_task(min_combined_score: int) -> StringClusterGeneCovarTask:
    return StringClusterGeneCovarTask.create(
        asset_id="covar",
        protein_links_task=_fake_task(_LINKS_ID, separator=" "),
        protein_info_task=_fake_task(_INFO_ID, separator="\t"),
        cluster_proteins_task=_fake_task(_CLUSTERS_ID, separator="\t"),
        gene_loc_task=_fake_task(_GENE_LOC_ID, separator=None),
        min_combined_score=min_combined_score,
        min_cluster_genes=2,
        max_cluster_genes=4,
    )


def _run(tmp_path: Path, min_combined_score: int) -> pl.DataFrame:
    fetch = _write_inputs(tmp_path)
    task = _make_task(min_combined_score)
    scratch_dir = tmp_path / "scratch"
    scratch_dir.mkdir()
    asset = task.execute(scratch_dir=scratch_dir, fetch=fetch, wf=make_wf())
    return scan_dataframe_asset(asset, task.meta).collect().to_polars()


def test_scores_match_hand_calculation(tmp_path: Path) -> None:
    result = _run(tmp_path, min_combined_score=0)

    # CL:3 is outside the size limits.
    assert result.columns == [MAGMA_GENE_COL, STRING_DEGREE_COVAR] + _KEPT_CLUSTERS
    assert result[MAGMA_GENE_COL].to_list() == [1, 2, 3, 4]
    # A and B are members, so each is scored against the one other member.  C and D are scored
    # against both members.
    np.testing.assert_allclose(
        result[_KEPT_CLUSTERS[0]].to_numpy(),
        [0.5, 0.5, (1.0 + 0.2) / 2, 0.0],
        atol=1e-6,
    )
    # CL:2 includes all members, so the score of each gene is based on the sum of its connections to
    # all other genes, divided by 3 (number of genes in cluster apart from the gene being scored).
    np.testing.assert_allclose(
        result[_KEPT_CLUSTERS[1]].to_numpy(),
        [(0.5 + 1.0) / 3, (0.5 + 0.2) / 3, (1 + 0.2 + 0.4) / 3, 0.4 / 3],
        atol=1e-6,
    )
    # Degree of A, for instance, is log(1 + (sum of all of A's connections to other genes: 0.5 + 1.0 + 0))
    np.testing.assert_allclose(
        result[STRING_DEGREE_COVAR].to_numpy(),
        np.log1p([0.5 + 1.0, 0.5 + 0.2, 1.0 + 0.2 + 0.4, 0.4]),
        atol=1e-6,
    )


def test_score_threshold_drops_weak_edges_and_isolated_genes(tmp_path: Path) -> None:
    """
    Minimum score is 450, so only A - B and A - C remain, which leaves D with no edges.
    """
    result = _run(tmp_path, min_combined_score=450)

    assert result[MAGMA_GENE_COL].to_list() == [1, 2, 3]
    np.testing.assert_allclose(
        result[_KEPT_CLUSTERS[0]].to_numpy(), [0.5, 0.5, 1.0 / 2], atol=1e-6
    )


def test_rejects_inverted_cluster_size_limits() -> None:
    """
    min_cluster_genes is higher than max_cluster_genes, raising an error
    """

    with pytest.raises(AssertionError):
        StringClusterGeneCovarTask.create(
            asset_id="covar",
            protein_links_task=_fake_task(_LINKS_ID, separator=" "),
            protein_info_task=_fake_task(_INFO_ID, separator="\t"),
            cluster_proteins_task=_fake_task(_CLUSTERS_ID, separator="\t"),
            gene_loc_task=_fake_task(_GENE_LOC_ID, separator=None),
            min_combined_score=0,
            min_cluster_genes=5,
            max_cluster_genes=2,
        )
