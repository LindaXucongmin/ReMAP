# Data Linkage

This document explains how outputs from one part of the repository are expected to feed the next.
The goal is to make the pipeline legible for readers and contributors.

## High-Level Data Flow

```text
data_processing  ->  curated GOLDEN-style evidence  ->  metabolite_db  ->  reference network  ->  mz_inference
MSI preprocessing/segmentation --------------------------------------------------------------^
```

## Stage 1. LC-MS Extraction To Curated Evidence

The QE/QTOF extraction stage produces targeted LC-MS evidence from mzXML inputs.
In the public project structure, these results are the upstream source for curated in-house
MS2 evidence that can be merged with HMDB, MONA, and GNPS.

Typical repository-facing output location:

- `outputs/data_processing/qe_qtof/summary.json`

Typical linkage:

- `GOLDENDBprocess.py` reads the negative-mode summary (or legacy scan directories),
  matches HMDB IDs against the supplied endogenous list and collects peaks from either scan;
- that curated file becomes one of the optional sources used by `metabolite_db`.

## Stage 2. Curated Sources To Reference Network

`metabolite_db` merges database-specific inputs into a shared output space.

Common input conventions include:

- `hmdb_{category}_{mode}_ms2_data.json`
- `mona_{category}_{mode}_ms2_data.json`
- `gnps_{category}_{mode}_ms2_data.json`
- `golden_negative_ms2data.json` (optional, negative mode only)

Typical outputs include:

- `{mode}_{category}_merged_ms2_data.json`
- `{mode}_{category}_reference_network.json`

These outputs are written under the configured reference-network directory, for example:

- `outputs/reference_network/negative_endogenous_reference_network.json`

## Stage 3. Reference Network Plus Sample Evidence To Inference

`mz_inference` consumes:

- a reference-network JSON produced by `metabolite_db`;
- aligned imzML plus its .ibd or a JSON mass list with optional pixel intensities;
- HMDB metadata.

Typical outputs include:

- `{sample}_meta_inferance_results.json`
- `{sample}_everymz_matching_nodes.json`

## Path Conventions

To keep the repository portable:

- prefer relative paths inside config files;
- write intermediate outputs under `outputs/` with module-specific subdirectories;
- keep source-data paths and generated outputs separate;
- treat workflow config files as templates, not machine-specific truth.

## Practical Reading Order

If you are tracing a result end to end, read these in order:

1. [`../data_processing/README.md`](../data_processing/README.md)
2. [`../metabolite_db/README.md`](../metabolite_db/README.md)
3. [`../mz_inference/README.md`](../mz_inference/README.md)
4. [`workflows.md`](workflows.md)
