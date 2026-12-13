"""
Human clusters from STRING version 12.0 as a MAGMA gene set file: one line per cluster, with
the cluster id followed by the Entrez ids of its member genes.

Only clusters that include from 10 to 500 genes after mapping are kept, as in
STRING_V12_HUMAN_CLUSTER_GENE_COVAR, so that the two can be compared.

The mapping of protein ids to Entrez ids is based on a GRCh37 gene location file.
"""

from mecfs_bio.assets.reference_data.magma_gene_locations.processed.magma_entrez_gene_locations_data_build_37_unzipped import (
    MAGMA_ENTREZ_GENE_LOCATION_REFERENCE_DATA_BUILD_37_EXTRACTED,
)
from mecfs_bio.assets.reference_data.string_db.raw.string_v12_human import (
    STRING_V12_HUMAN_CLUSTER_PROTEINS,
    STRING_V12_HUMAN_PROTEIN_INFO,
)
from mecfs_bio.build_system.task.string_db.string_cluster_gene_set_task import (
    StringClusterGeneSetTask,
)

STRING_V12_HUMAN_CLUSTER_GENE_SETS = StringClusterGeneSetTask.create(
    asset_id="string_v12_human_cluster_gene_sets",
    protein_info_task=STRING_V12_HUMAN_PROTEIN_INFO,
    cluster_proteins_task=STRING_V12_HUMAN_CLUSTER_PROTEINS,
    gene_loc_task=MAGMA_ENTREZ_GENE_LOCATION_REFERENCE_DATA_BUILD_37_EXTRACTED,
    min_cluster_genes=10,
    max_cluster_genes=500,
)
