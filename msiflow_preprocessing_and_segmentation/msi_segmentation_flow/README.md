# msi_segmentation_flow

This directory contains the retained `msiflow_preprocessing_and_segmentation` MSI segmentation workflow used by
`project_name`. It is a Snakemake-based spatial segmentation pipeline for `.imzML`
inputs and related MSI data prepared for clustering-oriented analysis.

Within the current repository structure, this workflow is the underlying implementation used by
[`workflows/bridges/msi_segmentation/`](../../workflows/bridges/msi_segmentation/README.md).

## Supported Modes

The retained workflow supports two common segmentation modes:

| Mode | Description |
| --- | --- |
| Single-sample segmentation | Each MSI sample is segmented independently after dimensionality reduction and clustering. |
| Multi-sample segmentation | Multiple samples are combined before dimensionality reduction and clustering to produce a shared segmentation space. |

## Core Methods

The workflow is organized around two main algorithmic components:

- dimensionality reduction, typically using UMAP;
- clustering, typically using HDBSCAN or K-Means.

The exact method choices depend on the configuration.

## Inputs

Typical inputs include:

- `.imzML` files under the project MSI data directory;
- a `config.yaml` file controlling paths, segmentation mode, and clustering parameters.

As with the retained preprocessing workflow, common input naming follows a pattern similar to:

- `group_sampleno.imzML`

## Outputs

Typical outputs are written under a segmentation result directory and can include:

- sample-level segmentation figures;
- global cluster summaries for multi-sample mode;
- dimensionality-reduction coordinates such as `umap_data.csv`.

Representative output files may include:

| File | Meaning |
| --- | --- |
| `group_sampleno_cluster_image.svg` | segmentation figure for a single sample |
| `group_sampleno.png` | per-sample figure produced in multi-sample mode |
| `clusters.png` | global clustering summary |
| `umap_data.csv` | UMAP coordinates for downstream inspection |

## Run

You can invoke the retained workflow directly:

```bash
snakemake --snakefile msiflow_preprocessing_and_segmentation/msi_segmentation_flow/Snakefile --cores all --configfile <path-to-config.yaml>
```

In the current repository layout, the recommended entry point is the bridge workflow:

```bash
snakemake --snakefile workflows/bridges/msi_segmentation/Snakefile --cores all
```

## Relationship To The Full Pipeline

This workflow can be run as a standalone MSI analysis path, but it is also used internally
alongside preprocessing outputs and related spatial-analysis steps in the retained `msiflow_preprocessing_and_segmentation`
subtree.

