# msi_preprocessing_flow

This directory contains the retained `msiflow_preprocessing_and_segmentation` MSI preprocessing workflow used by
`ReMAP`. It is a Snakemake-based pipeline for transforming raw MSI inputs such as
`.d` or `.imzML` files into cleaned, aligned, filtered, and normalized outputs that can
support downstream analysis.

Within the current repository structure, this workflow is the underlying implementation used by
[`workflows/bridges/msi_preprocess/`](../../workflows/bridges/msi_preprocess/README.md).

## What The Workflow Does

The preprocessing pipeline can include the following stages:

1. spectral smoothing;
2. peak picking;
3. peak alignment;
4. matrix removal;
5. peak filtering based on spatial coherence;
6. intra-sample normalization;
7. inter-sample normalization for multi-sample settings;
8. outlier removal (off by default);
9. deisotoping (off by default).

The exact stages used depend on the workflow configuration.

## Inputs

Typical inputs include:

- MSI data files under a project data directory, usually `.imzML` or vendor-specific raw inputs such as `.d`;
- a `config.yaml` file defining paths and preprocessing parameters.

The original naming convention in the retained workflow expects MSI files similar to:

- `group_sampleno.imzML`

## Outputs

The workflow writes stepwise outputs across nested subdirectories created for each processing stage.
By default, the final products are normalized `.imzML` and `.ibd` pairs.

With the default profile settings for one sample, the output hierarchy is:

```text
data/msi/
`-- peakpicking_3snr/
    `-- alignment_3pxperc/
        `-- matrix_removal/
            `-- 500sc_filtered/
                `-- intranorm_mfc/
```

Multiple samples also use `internorm_mfc/` by default. To add a final `deisotoped/`
stage, set `general.deisotoping: True` in [data/config.yaml](data/config.yaml).
Each imzML must have a matching `.ibd`. Use a fresh working directory when changing sample sets.

## Run

You can invoke the retained workflow directly:

```bash
snakemake --snakefile msiflow_preprocessing_and_segmentation/msi_preprocessing_flow/Snakefile --cores all --configfile <path-to-config.yaml>
```

In the current repository layout, the recommended entry point is the bridge workflow:

```bash
snakemake --snakefile workflows/bridges/msi_preprocess/Snakefile --cores all
```

## Relationship To The Full Pipeline

This workflow provides upstream MSI preprocessing for the repository.
Its outputs can support downstream MSI segmentation as well as the inference stage that consumes
processed sample-side evidence.

