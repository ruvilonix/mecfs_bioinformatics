"""
One row per STRING version 12.0 human cluster: its id under the column name MAGMA uses for variables, its size as reported by
STRING, and STRING's text description of it.

Used for matching results from MAGMA with cluster details.
"""

from mecfs_bio.assets.reference_data.string_db.raw.string_v12_human import (
    STRING_V12_HUMAN_CLUSTER_INFO,
)
from mecfs_bio.build_system.task.dataframe_output import CSVOutFormat
from mecfs_bio.build_system.task.pipe_dataframe_task import PipeDataFrameTask
from mecfs_bio.build_system.task.pipes.rename_col_pipe import RenameColPipe
from mecfs_bio.build_system.task.pipes.select_pipe import SelectColPipe
from mecfs_bio.constants.magma_constants import MAGMA_VARIABLE_COLUMN
from mecfs_bio.constants.string_db_constants import (
    STRING_CLUSTER_DESCRIPTION_COL,
    STRING_CLUSTER_ID_COL,
    STRING_CLUSTER_SIZE_COL,
)

STRING_V12_HUMAN_CLUSTER_LABELS = PipeDataFrameTask.create(
    source_task=STRING_V12_HUMAN_CLUSTER_INFO,
    asset_id="string_v12_human_cluster_labels",
    out_format=CSVOutFormat(sep=","),
    backend="polars",
    pipes=[
        RenameColPipe(old_name=STRING_CLUSTER_ID_COL, new_name=MAGMA_VARIABLE_COLUMN),
        SelectColPipe(
            cols_to_select=[
                MAGMA_VARIABLE_COLUMN,
                STRING_CLUSTER_SIZE_COL,
                STRING_CLUSTER_DESCRIPTION_COL,
            ]
        ),
    ],
)
