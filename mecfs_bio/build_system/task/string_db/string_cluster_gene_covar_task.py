"""
Task to score every gene's closeness to each STRING cluster, for MAGMA gene property analysis.
Initial implementation by Claude

Dimension letters used below:
    G: number of genes that have an Entrez id and at least one retained STRING edge.
    C: number of retained STRING clusters.

"Weights", "connections", and "edges" are sometimes used interchangeably.
"""

from pathlib import Path, PurePath

import narwhals as nw
import numpy as np
import polars as pl
import structlog
from attrs import frozen
from scipy import sparse

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.meta import Meta
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameReadSpec,
    DataFrameTextFormat,
)
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.wf.base_wf import WF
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
    STRING_SCORE_SCALE,
)

logger = structlog.get_logger()

# The MAGMA gene location file has no header.  Its columns are, in order: Entrez id, chromosome,
# start, end, strand, gene symbol.
_GENE_LOC_ENTREZ_POSITION = 0
_GENE_LOC_SYMBOL_POSITION = 5

_GENE_INDEX_COL = "gene_index"
_CLUSTER_INDEX_COL = "cluster_index"
_ENTREZ_1_COL = "entrez_1"
_ENTREZ_2_COL = "entrez_2"
_WEIGHT_COL = "weight"


@frozen(slots=True)
class StringClusterGeneCovarTask(Task):
    """
    Writes a MAGMA gene covariate file with one row per gene and these columns:

    GENE: Entrez id.
    degree: log(1 + sum of the weights of all of the gene's STRING edges).  This measures how
        connected the gene is overall.  It is meant to be conditioned on, so that genes with many
        connections do not score as close to every cluster.
    One column per cluster, named by its STRING id such as CL:39184: the sum of the weights of
        the edges from the gene to the members of the cluster, divided by the number of members
        other than the gene itself.

    An edge weight is the STRING combined score divided by 1000.  Edges with a combined score
    below min_combined_score are dropped.  STRING itself does not report pairs scoring below 150.

    STRING proteins are mapped to Entrez ids by matching the STRING preferred name to the gene
    symbol in the MAGMA gene location file.  Proteins without a match are dropped, as are genes
    left with no edges.  Clusters are kept if they have between min_cluster_genes and
    max_cluster_genes members after this mapping.
    """

    meta: Meta
    protein_links_task: Task
    protein_info_task: Task
    cluster_proteins_task: Task
    gene_loc_task: Task
    min_combined_score: int
    min_cluster_genes: int
    max_cluster_genes: int

    def __attrs_post_init__(self) -> None:
        assert 0 <= self.min_combined_score <= STRING_SCORE_SCALE, (
            f"min_combined_score must be between 0 and {STRING_SCORE_SCALE}, "
            f"found {self.min_combined_score}"
        )
        assert 1 <= self.min_cluster_genes <= self.max_cluster_genes, (
            f"Expected 1 <= min_cluster_genes <= max_cluster_genes, found "
            f"{self.min_cluster_genes} and {self.max_cluster_genes}"
        )

    @property
    def deps(self) -> list[Task]:
        return [
            self.protein_links_task,
            self.protein_info_task,
            self.cluster_proteins_task,
            self.gene_loc_task,
        ]

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> Asset:
        gene_loc_asset = fetch(self.gene_loc_task.asset_id)
        assert isinstance(gene_loc_asset, FileAsset)

        # Table mapping STRING protein IDs to Entrez IDs (needed for MAGMA)
        protein_to_entrez = _map_proteins_to_entrez(
            protein_info=_collect(self.protein_info_task, fetch),
            gene_loc_path=gene_loc_asset.path,
        )

        # Table that includes two genes based on Entrez IDs and connection strength.
        edges = _load_edges(
            links=_collect_links(
                self.protein_links_task,
                fetch,
                min_combined_score=self.min_combined_score,
            ),
            protein_to_entrez=protein_to_entrez,
        )

        # List of genes that have any connection.
        genes = _genes_with_edges(edges)

        # Matrix with genes as rows and columns, and intersection is the connection strength.
        weights = _weight_matrix(edges=edges, genes=genes)

        # Table mapping genes (based on weight matrix index) to clusters
        membership_table = _load_membership(
            cluster_proteins=_collect(self.cluster_proteins_task, fetch),
            protein_to_entrez=protein_to_entrez,
            genes=genes,
            min_cluster_genes=self.min_cluster_genes,
            max_cluster_genes=self.max_cluster_genes,
        )

        # List of clusters in membership table along with column index for later membership array
        clusters = _cluster_names(membership_table)

        # Matrix with genes as rows and clusters as columns, where a value of 1 means the gene is in the cluster.
        membership = _membership_matrix(
            membership_table=membership_table, n_genes=len(genes), clusters=clusters
        )
        logger.info(
            "building STRING cluster covariates",
            n_genes=len(genes),
            n_edges=len(edges),
            n_clusters=len(clusters),
        )
        out_path = scratch_dir / "string_cluster_gene_covar.txt"
        _write_covar_file(
            out_path=out_path,
            genes=genes,
            degree=gene_degree(weights),
            clusters=clusters,
            scores=cluster_connection_scores(weights=weights, membership=membership),
        )
        return FileAsset(out_path)

    @classmethod
    def create(
        cls,
        asset_id: str,
        protein_links_task: Task,
        protein_info_task: Task,
        cluster_proteins_task: Task,
        gene_loc_task: Task,
        min_combined_score: int,
        min_cluster_genes: int,
        max_cluster_genes: int,
    ) -> "StringClusterGeneCovarTask":
        source_meta = protein_links_task.meta
        assert isinstance(source_meta, ReferenceFileMeta)
        meta = ReferenceFileMeta(
            group=source_meta.group,
            sub_group=source_meta.sub_group,
            sub_folder=PurePath("processed"),
            id=AssetId(asset_id),
            extension=".txt",
            read_spec=DataFrameReadSpec(DataFrameTextFormat(separator="\t")),
        )
        return cls(
            meta=meta,
            protein_links_task=protein_links_task,
            protein_info_task=protein_info_task,
            cluster_proteins_task=cluster_proteins_task,
            gene_loc_task=gene_loc_task,
            min_combined_score=min_combined_score,
            min_cluster_genes=min_cluster_genes,
            max_cluster_genes=max_cluster_genes,
        )


def gene_degree(weights: sparse.csr_array) -> np.ndarray:
    """
    weights: (G, G) float.  Symmetric edge weights with a zero diagonal.

    Returns (G,) float: log(1 + d_g), where d_g is the sum of gene g's weights to all other genes.
    """
    return np.log1p(np.asarray(weights.sum(axis=1)).ravel())


def cluster_connection_scores(
    weights: sparse.csr_array, membership: sparse.csr_array
) -> np.ndarray:
    """
    Scores how closely every gene is connected to every cluster.

    weights: (G, G) float.  The entry in row g, column h is the weight of the edge between
        gene g and gene h, or 0 if there is none.  Symmetric, with a zero diagonal.
    membership: (G, C) float.  The entry in row g, column c is 1 if gene g is a member of
        cluster c, otherwise 0.

    Returns (G, C) float.  The entry in row g, column c is the score of gene g for cluster c:

        score = (total weight of the edges from g to the members of c)
                / (number of members of c, not counting g itself)

    So a member of c is scored against the other members, and a non-member against all of
    them.
    """
    n_genes = weights.shape[0]
    assert weights.shape == (n_genes, n_genes), (
        f"weights must be square, found shape {weights.shape}"
    )
    assert membership.shape[0] == n_genes, (
        f"membership has {membership.shape[0]} rows, expected {n_genes}"
    )
    dense_membership = membership.toarray()
    cluster_sizes = dense_membership.sum(axis=0)

    # other_members is a (G, C) table where each cell is the number of members in the cluster
    # excluding that row's gene. Used as denominator for averaging.
    other_members = cluster_sizes - dense_membership

    assert (other_members > 0).all(), (
        "Every cluster needs at least two members to be scored"
    )

    # For every gene-cluster pair, filter to weights between that gene and genes that are in the given cluster, then sum those weights. Then divide gene-cluster summed weight by the number of members in the cluster (not counting the given gene if it is in the cluster).
    summed_weights = (weights @ membership).toarray()
    return summed_weights / other_members


def _collect(task: Task, fetch: Fetch) -> pl.DataFrame:
    asset = fetch(task.asset_id)
    return scan_dataframe_asset(asset, task.meta).collect().to_polars()


def _collect_links(task: Task, fetch: Fetch, min_combined_score: int) -> pl.DataFrame:
    """
    Reads only the columns and rows of the protein links file that are needed, since the full
    file is large.
    """
    asset = fetch(task.asset_id)
    return (
        scan_dataframe_asset(asset, task.meta)
        .select(STRING_PROTEIN_1_COL, STRING_PROTEIN_2_COL, STRING_COMBINED_SCORE_COL)
        .filter(nw.col(STRING_COMBINED_SCORE_COL) >= min_combined_score)
        .collect()
        .to_polars()
    )


def _map_proteins_to_entrez(
    protein_info: pl.DataFrame, gene_loc_path: Path
) -> pl.DataFrame:
    """
    Returns one row per STRING protein that could be mapped, with the STRING protein id and the
    Entrez id.  If several proteins map to one Entrez id, only the first is kept.
    """
    # Read every column as text: the chromosome column mixes numbers with X and Y.
    gene_loc = pl.read_csv(
        gene_loc_path, separator="\t", has_header=False, infer_schema=False
    )

    # Add headers to gene location file so that gene symbol header matches STRING column name and Entrez ID
    # header matches name needed for MAGMA covar files. Then keep only unique gene symbols.
    symbol_to_entrez = gene_loc.select(
        gene_loc.to_series(_GENE_LOC_SYMBOL_POSITION).alias(STRING_PREFERRED_NAME_COL),
        gene_loc.to_series(_GENE_LOC_ENTREZ_POSITION)
        .cast(pl.Int64)
        .alias(MAGMA_GENE_COL),
    ).unique(subset=[STRING_PREFERRED_NAME_COL], keep="first", maintain_order=True)

    # Join STRING protein info table with symbol_to_entrez mapping table. Only keep unique mappings of
    # proteins to Entrez IDs. Keep only STRING protein ID and Entrez ID columns.
    mapped = (
        protein_info.select(STRING_INFO_PROTEIN_ID_COL, STRING_PREFERRED_NAME_COL)
        .join(symbol_to_entrez, on=STRING_PREFERRED_NAME_COL, how="inner")
        .unique(subset=[MAGMA_GENE_COL], keep="first", maintain_order=True)
        .select(STRING_INFO_PROTEIN_ID_COL, MAGMA_GENE_COL)
    )
    logger.info(
        "mapped STRING proteins to Entrez ids",
        n_proteins=len(protein_info),
        n_mapped=len(mapped),
    )
    return mapped


def _load_edges(links: pl.DataFrame, protein_to_entrez: pl.DataFrame) -> pl.DataFrame:
    """
    Takes protein links table, maps STRING protein IDs to Entrez IDs, divides score by 1000 (STRING's maximum score),
    and outputs a three column table with the two entrez IDs and the connection weight. STRING lists all
    pairs in both orders.

    Example output:
        entrez_1 | entrez_2 | weight
             123 |      145 |   0.35
             123 |      253 |   0.20
             145 |      123 |   0.35
             253 |      123 |   0.20
    """
    return (
        links.join(
            protein_to_entrez.rename({MAGMA_GENE_COL: _ENTREZ_1_COL}),
            left_on=STRING_PROTEIN_1_COL,
            right_on=STRING_INFO_PROTEIN_ID_COL,
            how="inner",
        )
        .join(
            protein_to_entrez.rename({MAGMA_GENE_COL: _ENTREZ_2_COL}),
            left_on=STRING_PROTEIN_2_COL,
            right_on=STRING_INFO_PROTEIN_ID_COL,
            how="inner",
        )
        .filter(pl.col(_ENTREZ_1_COL) != pl.col(_ENTREZ_2_COL))
        .select(
            _ENTREZ_1_COL,
            _ENTREZ_2_COL,
            (pl.col(STRING_COMBINED_SCORE_COL) / STRING_SCORE_SCALE).alias(_WEIGHT_COL),
        )
    )


def _genes_with_edges(edges: pl.DataFrame) -> pl.DataFrame:
    """
    Returns the Entrez ids of the genes with at least one edge, sorted, with their row index.

    Example output:
        gene_index | GENE
        0          | 123
        1          | 145
        2          | 253
    """
    return (
        pl.concat(
            [
                edges.select(pl.col(_ENTREZ_1_COL).alias(MAGMA_GENE_COL)),
                edges.select(pl.col(_ENTREZ_2_COL).alias(MAGMA_GENE_COL)),
            ]
        )
        .unique()
        .sort(MAGMA_GENE_COL)
        .with_row_index(_GENE_INDEX_COL)
    )


def _weight_matrix(edges: pl.DataFrame, genes: pl.DataFrame) -> sparse.csr_array:
    """
    Returns the (G, G) matrix of edge weights.
    """

    # indexed is a table with row and column indexes for each edge to allow transforming
    # to gene-gene grid.
    indexed = edges.join(
        genes.rename({MAGMA_GENE_COL: _ENTREZ_1_COL, _GENE_INDEX_COL: "row"}),
        on=_ENTREZ_1_COL,
    ).join(
        genes.rename({MAGMA_GENE_COL: _ENTREZ_2_COL, _GENE_INDEX_COL: "col"}),
        on=_ENTREZ_2_COL,
    )

    # Create sparse array with genes as rows and columns, and intersecting cell as connection strength
    # between the genes.
    weights = sparse.coo_array(
        (
            indexed[_WEIGHT_COL].to_numpy(),
            (indexed["row"].to_numpy(), indexed["col"].to_numpy()),
        ),
        shape=(len(genes), len(genes)),
    ).tocsr()
    mirrored = weights.T
    # Taking the maximum of a cell and its mirrored cell ensures that a connection that was only described in one direction
    # is still symmetrical in the weights grid.
    return weights.maximum(mirrored).tocsr()


def _load_membership(
    cluster_proteins: pl.DataFrame,
    protein_to_entrez: pl.DataFrame,
    genes: pl.DataFrame,
    min_cluster_genes: int,
    max_cluster_genes: int,
) -> pl.DataFrame:
    """
    Returns one row per (cluster, gene in cluster) for the retained clusters (within chosen cluster size), including
    the cluster id and the gene's row index in the weight matrix.
    """
    return (
        cluster_proteins.select(STRING_CLUSTER_ID_COL, STRING_CLUSTER_PROTEIN_ID_COL)
        .join(
            protein_to_entrez,
            left_on=STRING_CLUSTER_PROTEIN_ID_COL,
            right_on=STRING_INFO_PROTEIN_ID_COL,
            how="inner",
        )
        .join(genes, on=MAGMA_GENE_COL, how="inner")
        .select(STRING_CLUSTER_ID_COL, _GENE_INDEX_COL)
        .unique()
        .filter(
            pl.len()
            .over(STRING_CLUSTER_ID_COL)
            .is_between(min_cluster_genes, max_cluster_genes)
        )
    )


def _cluster_names(membership_table: pl.DataFrame) -> pl.DataFrame:
    """
    Returns the retained cluster ids, sorted, with their column index.
    """
    return (
        membership_table.select(STRING_CLUSTER_ID_COL)
        .unique()
        .sort(STRING_CLUSTER_ID_COL)
        .with_row_index(_CLUSTER_INDEX_COL)
    )


def _membership_matrix(
    membership_table: pl.DataFrame, n_genes: int, clusters: pl.DataFrame
) -> sparse.csr_array:
    """
    Returns the (G, C) matrix that is 1 where a gene is a member of a cluster.
    """
    indexed = membership_table.join(clusters, on=STRING_CLUSTER_ID_COL)
    return sparse.coo_array(
        (
            np.ones(len(indexed)),
            (
                indexed[_GENE_INDEX_COL].to_numpy(),
                indexed[_CLUSTER_INDEX_COL].to_numpy(),
            ),
        ),
        shape=(n_genes, len(clusters)),
    ).tocsr()


def _write_covar_file(
    out_path: Path,
    genes: pl.DataFrame,
    degree: np.ndarray,
    clusters: pl.DataFrame,
    scores: np.ndarray,
) -> None:
    table = pl.concat(
        [
            genes.select(MAGMA_GENE_COL),
            pl.DataFrame({STRING_DEGREE_COVAR: degree}),
            pl.from_numpy(scores, schema=clusters[STRING_CLUSTER_ID_COL].to_list()),
        ],
        how="horizontal",
    )
    table.write_csv(out_path, separator="\t", float_precision=6)
