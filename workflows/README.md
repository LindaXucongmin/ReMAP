# workflows

This directory contains the reproducible workflow layer of the repository.
It is the best entry point when you want to rerun the project in a
configuration-driven way instead of calling individual research scripts manually.

## Two Workflow Families

| Family | Path | Role |
| --- | --- | --- |
| `innovation` | `workflows/innovation/` | Project-native workflows for LC-MS extraction and reference building. |
| `bridges` | `workflows/bridges/` | Thin wrappers around the trimmed third-party `msiflow_preprocessing_and_segmentation` preprocessing and segmentation flows. |

## Recommended Execution Order

### Step 1. QE/QTOF targeted extraction

Path: [`innovation/qe_qtof_processing/`](innovation/qe_qtof_processing/README.md)

```bash
snakemake --snakefile workflows/innovation/qe_qtof_processing/Snakefile --cores all
```

### Step 2. Reference-network construction

Path: [`innovation/db_reference_build/`](innovation/db_reference_build/README.md)

```bash
snakemake --snakefile workflows/innovation/db_reference_build/Snakefile --cores all
```

### Step 3. MSI preprocessing bridge

Path: [`bridges/msi_preprocess/`](bridges/msi_preprocess/README.md)

```bash
snakemake --snakefile workflows/bridges/msi_preprocess/Snakefile --cores all
```

### Step 4. MSI segmentation bridge

Path: [`bridges/msi_segmentation/`](bridges/msi_segmentation/README.md)

```bash
snakemake --snakefile workflows/bridges/msi_segmentation/Snakefile --cores all
```

## What These Workflows Produce

- `qe_qtof_processing` writes targeted extraction summaries under `outputs/data_processing/qe_qtof/`.
- `db_reference_build` writes merged MS2 files and reference networks under `outputs/reference_network/`.
- `msi_preprocess` and `msi_segmentation` delegate to the retained `msiflow_preprocessing_and_segmentation` subworkflows.

## Important Notes

- The new LC-MS entry point is `innovation/qe_qtof_processing/`, not the older inference workflow path.
- Example configs are repository-local templates and should be edited for your machine and data layout.
- The `bridges/` workflows are wrappers, not independent reimplementations of the original MSI logic.

