"""
Mapping of STRING protein ids to Entrez gene ids.
Initial implementation by Claude
"""

from pathlib import Path

import polars as pl
import structlog

from mecfs_bio.constants.magma_constants import MAGMA_GENE_COL
from mecfs_bio.constants.string_db_constants import (
    STRING_INFO_PROTEIN_ID_COL,
    STRING_PREFERRED_NAME_COL,
)

logger = structlog.get_logger()

# The MAGMA gene location file has no header.  Its columns are, in order: Entrez id, chromosome,
# start, end, strand, gene symbol.
_GENE_LOC_ENTREZ_POSITION = 0
_GENE_LOC_SYMBOL_POSITION = 5


def map_string_proteins_to_entrez(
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
