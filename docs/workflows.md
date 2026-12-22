# Workflows

This document describes the reproducible execution layer of the repository.
The workflows provide the main path for rerunning the pipeline,
while lower-level Python scripts remain available for debugging and custom adaptation.

## Workflow Inventory

| Workflow | Path | Purpose |
| --- | --- | --- |
| QE/QTOF extraction | `workflows/innovation/qe_qtof_processing/` | Extract targeted LC-MS evidence from mzXML inputs. |
| Reference build | `workflows/innovation/db_reference_build/` | Build merged MS2 collections and reference networks. |
| MSI preprocess bridge | `workflows/bridges/msi_preprocess/` | Run the retained `msiflow_preprocessing_and_segmentation` MSI preprocessing pipeline. |
| MSI segmentation bridge | `workflows/bridges/msi_segmentation/` | Run the retained `msiflow_preprocessing_and_segmentation` MSI segmentation pipeline. |

## Recommended Execution Order

### 1. QE/QTOF extraction

```bash
snakemake --snakefile workflows/innovation/qe_qtof_processing/Snakefile --cores all
```

This stage consumes target definitions plus mzXML data and writes targeted extraction summaries.

### 2. Reference-network build

First run the [database preparation commands](../README.md#3-run-the-main-workflow-stages)
or provide the existing metadata and per-source spectra specified in the workflow config.

```bash
snakemake --snakefile workflows/innovation/db_reference_build/Snakefile --cores all
```

This stage consumes curated database inputs and writes merged MS2 collections together with
`*_reference_network.json` artifacts.

### 3. MSI preprocessing bridge

```bash
snakemake --snakefile workflows/bridges/msi_preprocess/Snakefile --cores all
```

The default entry point expects profile data. For aligned imzML with a shared m/z axis
add `--config data_path=path/to/dataset input_stage=aligned` to skip peak picking and alignment.

### 4. MSI segmentation bridge

```bash
snakemake --snakefile workflows/bridges/msi_segmentation/Snakefile --cores all
```

This optional stage expects aligned data, not raw profile spectra. Set its own `data_path`
to a directory with an `msi/` subdirectory containing the aligned pairs.

## After The Workflows

The final inference step is currently invoked directly:

```bash
python mz_inference/mz_inference.py --config mz_inference/config.template.yaml
```

This separation is intentional: the repository keeps the inference script visible as the final
interpretation layer instead of hiding it behind another orchestration wrapper.

## Notes

- Workflow configs in this repository are examples and should be adapted to your data layout.
- The canonical LC-MS workflow path is `workflows/innovation/qe_qtof_processing/`.
- The bridge workflows are wrappers for retained MSI logic, not a full rewrite of `msiflow_preprocessing_and_segmentation`.
