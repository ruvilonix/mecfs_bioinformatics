"""
STRING version 12.0, human (taxon 9606).

STRING_V12_HUMAN_PROTEIN_LINKS_DETAILED: one row per ordered protein pair, with a score for each
evidence channel and the combined score.  Each pair appears twice, once in each order.

STRING_V12_HUMAN_PROTEIN_INFO: one row per protein, with its preferred name (usually the gene
symbol).

STRING_V12_HUMAN_CLUSTER_PROTEINS: one row per protein-cluster pair for the hierarchical clusters
that STRING precomputes from the full network.  Clusters are nested, so a protein is in many.

STRING_V12_HUMAN_CLUSTER_INFO: one row per cluster, with its size and a text description.

Source: https://string-db.org/cgi/download?species_text=Homo+sapiens
"""

from pathlib import PurePath

from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameReadSpec,
    DataFrameTextFormat,
)
from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.task.download_file_task import DownloadFileTask

_GROUP = "string_db"
_SUB_GROUP = "v12_human"
_SUB_FOLDER = PurePath("raw")

STRING_V12_HUMAN_PROTEIN_LINKS_DETAILED = DownloadFileTask(
    meta=ReferenceFileMeta(
        group=_GROUP,
        sub_group=_SUB_GROUP,
        sub_folder=_SUB_FOLDER,
        filename="9606.protein.links.detailed.v12.0",
        extension=".txt.gz",
        id=AssetId("string_v12_human_protein_links_detailed"),
        read_spec=DataFrameReadSpec(DataFrameTextFormat(separator=" ")),
    ),
    url="https://stringdb-downloads.org/download/protein.links.detailed.v12.0/9606.protein.links.detailed.v12.0.txt.gz",
    md5_hash="1fbb6885583541bf0b3d82919ed0b649",
)

STRING_V12_HUMAN_PROTEIN_INFO = DownloadFileTask(
    meta=ReferenceFileMeta(
        group=_GROUP,
        sub_group=_SUB_GROUP,
        sub_folder=_SUB_FOLDER,
        filename="9606.protein.info.v12.0",
        extension=".txt.gz",
        id=AssetId("string_v12_human_protein_info"),
        read_spec=DataFrameReadSpec(DataFrameTextFormat(separator="\t")),
    ),
    url="https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz",
    md5_hash="1ca9efcefcc68b5cc3b037a335cb870b",
)

STRING_V12_HUMAN_CLUSTER_PROTEINS = DownloadFileTask(
    meta=ReferenceFileMeta(
        group=_GROUP,
        sub_group=_SUB_GROUP,
        sub_folder=_SUB_FOLDER,
        filename="9606.clusters.proteins.v12.0",
        extension=".txt.gz",
        id=AssetId("string_v12_human_cluster_proteins"),
        read_spec=DataFrameReadSpec(DataFrameTextFormat(separator="\t")),
    ),
    url="https://stringdb-downloads.org/download/clusters.proteins.v12.0/9606.clusters.proteins.v12.0.txt.gz",
    md5_hash="50a9db6b87bb581d2d84e12f28ad0a4b",
)

STRING_V12_HUMAN_CLUSTER_INFO = DownloadFileTask(
    meta=ReferenceFileMeta(
        group=_GROUP,
        sub_group=_SUB_GROUP,
        sub_folder=_SUB_FOLDER,
        filename="9606.clusters.info.v12.0",
        extension=".txt.gz",
        id=AssetId("string_v12_human_cluster_info"),
        read_spec=DataFrameReadSpec(DataFrameTextFormat(separator="\t")),
    ),
    url="https://stringdb-downloads.org/download/clusters.info.v12.0/9606.clusters.info.v12.0.txt.gz",
    md5_hash="68a858f7863219fa8a82ed9078f9aa7b",
)
