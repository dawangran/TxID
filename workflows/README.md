# Workflow integrations

Both WDL workflows run TxID on existing annotations. Choose the workflow by
how the input files share tool and annotation metadata.

| Workflow | Use | Documentation |
| --- | --- | --- |
| [txid_multi_add.wdl](txid_multi_add.wdl) | Multiple annotation files sharing one tool and annotation context | [Example inputs](txid_multi_add.inputs.example.json), [Chinese guide](../docs/txid-multi-add-wdl-guide.zh-CN.md) |
| [txid_batch.wdl](txid_batch.wdl) | Cohort imports with per-file sample, tool and annotation provenance | [Example inputs](txid_batch.inputs.example.json), [Chinese guide](../docs/txid-batch-wdl-guide.zh-CN.md) |

The WDL integrations import inputs within one task because isolated scatter tasks
cannot safely mutate a shared SQLite registry. The image input can be overridden;
use the final published image digest for archival runs. See
[installation](../docs/installation.md) for container details.
