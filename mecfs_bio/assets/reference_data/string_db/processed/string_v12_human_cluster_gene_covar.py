"""
Connection strength of every gene to each human cluster from STRING version 12.0, as a
MAGMA gene covariate file.

Minimum connection score is set to 0, so every connection is kept and used for generating
the score. The download itself has no pair with a score below 150.  Only clusters that include
from 10 to 500 genes after mapping are scored.

The mapping of protein ids to Entrez ids is based on a GRCh37 gene location file.
"""

from mecfs_bio.assets.reference_data.magma_gene_locations.processed.magma_entrez_gene_locations_data_build_37_unzipped import (
    MAGMA_ENTREZ_GENE_LOCATION_REFERENCE_DATA_BUILD_37_EXTRACTED,
)
from mecfs_bio.assets.reference_data.string_db.raw.string_v12_human import (
    STRING_V12_HUMAN_CLUSTER_PROTEINS,
    STRING_V12_HUMAN_PROTEIN_INFO,
    STRING_V12_HUMAN_PROTEIN_LINKS_DETAILED,
)
from mecfs_bio.build_system.task.string_db.string_cluster_gene_covar_task import (
    StringClusterGeneCovarTask,
)

STRING_V12_HUMAN_CLUSTER_GENE_COVAR = StringClusterGeneCovarTask.create(
    asset_id="string_v12_human_cluster_gene_covar",
    protein_links_task=STRING_V12_HUMAN_PROTEIN_LINKS_DETAILED,
    protein_info_task=STRING_V12_HUMAN_PROTEIN_INFO,
    cluster_proteins_task=STRING_V12_HUMAN_CLUSTER_PROTEINS,
    gene_loc_task=MAGMA_ENTREZ_GENE_LOCATION_REFERENCE_DATA_BUILD_37_EXTRACTED,
    min_combined_score=0,
    min_cluster_genes=10,
    max_cluster_genes=500,
)
