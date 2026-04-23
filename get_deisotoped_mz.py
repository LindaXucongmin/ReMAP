# metabolite_db

This module builds the project's reference-knowledge layer.
It integrates MS2 evidence from public databases such as HMDB, MONA, and GNPS together with
curated in-house evidence, then produces merged spectra collections and reference-network files
for downstream metabolite inference.

## Main Responsibilities

- preprocess individual database exports;
- normalize multi-source MS2 evidence into a common representation;
- merge spectra across sources under configurable matching rules;
- generate reference-network JSON artifacts for downstream inference.

## Directory Layout

| Path | Purpose |
| --- | --- |
| `datasource_integration/GetHMDBallinfo.py` | Extract HMDB metadata used across downstream steps. |
| `datasource_integration/HMDBprocess.py` | Prepare HMDB MS2 evidence. |
| `datasource_integration/MONADBprocess.py` | Prepare MONA MS2 evidence. |
| `datasource_integration/GNPSDBprocess.py` | Prepare GNPS MS2 evidence. |
| `datasource_integration/GOLDENDBprocess.py` | Prepare curated in-house GOLDEN-style evidence. |
| `datasource_integration/DBIntegrateProcess.py` | Merge sources and build the reference network. |
| `datasource_integration/database_config.template.yaml` | Template for source-specific preprocessing. |
| `datasource_integration/config.template.yaml` | Template for integration and network building. |

## Typical Inputs

- public-database MS2 exports that have been prepared for this repository;
- HMDB metadata JSON from `GetHMDBallinfo.py`;
- optional curated GOLDEN-style MS2 evidence derived from the LC-MS extraction stage;
- configuration specifying ionization mode, category, source paths, and matching thresholds.

## Typical Outputs

- merged MS2 collections such as `{mode}_{category}_merged_ms2_data.json`;
- reference-network artifacts such as `{mode}_{category}_reference_network.json`;
- supporting intermediate files saved under the configured output directory.

## Recommended Execution Order

### 1. Prepare source-specific inputs

```bash
python metabolite_db/datasource_integration/GetHMDBallinfo.py --config metabolite_db/datasource_integration/database_config.template.yaml
python metabolite_db/datasource_integration/HMDBprocess.py --config metabolite_db/datasource_integration/database_config.template.yaml
python metabolite_db/datasource_integration/MONADBprocess.py --config metabolite_db/datasource_integration/database_config.template.yaml
python metabolite_db/datasource_integration/GNPSDBprocess.py --config metabolite_db/datasource_integration/database_config.template.yaml
python metabolite_db/datasource_integration/GOLDENDBprocess.py --config metabolite_db/datasource_integration/database_config.template.yaml
```

### 2. Merge sources and build the network

```bash
python metabolite_db/datasource_integration/DBIntegrateProcess.py --config metabolite_db/datasource_integration/config.template.yaml
```

## Reproducible Workflow Entry Point

For a cleaner execution path, prefer the workflow wrapper:

```bash
snakemake --snakefile workflows/innovation/db_reference_build/Snakefile --cores all
```

See [`workflows/innovation/db_reference_build/README.md`](../workflows/innovation/db_reference_build/README.md)
for the workflow-specific interface.

## Relationship To The Full Pipeline

`metabolite_db` sits between evidence extraction and inference:

- upstream: [`data_processing/`](../data_processing/README.md) can provide curated GOLDEN-style evidence;
- downstream: [`mz_inference/`](../mz_inference/README.md) consumes the reference network JSON produced here.

