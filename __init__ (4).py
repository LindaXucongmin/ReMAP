# Architecture

`project_name` is organized as a layered research system rather than a collection of
standalone scripts. The goal is to make the full scientific workflow easier to explain,
reuse, and navigate.

## Layer 1: Evidence Extraction

This layer produces sample-side evidence from experimental data.

| Module | Input | Output |
| --- | --- | --- |
| `data_processing/qe_qtof` | LC-MS mzXML files and target metadata | Targeted MS1/MS2 evidence and extraction summaries |
| `msiflow_preprocessing_and_segmentation` bridge workflows | MSI inputs such as imzML data | Processed MSI outputs and segmentation-ready artifacts |

## Layer 2: Reference Knowledge Construction

This layer consolidates public and in-house MS2 evidence into a common reference space.

| Module | Input | Output |
| --- | --- | --- |
| `metabolite_db/datasource_integration` | HMDB, MONA, GNPS, curated GOLDEN-style evidence | Merged MS2 collections and reference-network JSON |

## Layer 3: Inference

This layer combines sample-side evidence with the reference network.

| Module | Input | Output |
| --- | --- | --- |
| `mz_inference/mz_inference.py` | Reference-network JSON, sample m/z evidence, metadata tables | Metabolite-level inference results and per-m/z matching records |

## Design Principles

### 1. Separate evidence from inference

The repository avoids mixing raw-signal extraction with final interpretation logic.
This makes it easier to rerun the upstream processing without changing the downstream
decision layer.

### 2. Keep public workflows explicit

The `workflows/` directory exists to expose the reproducible path through the repository.
It provides a clear interface on top of research scripts that may still evolve.

### 3. Preserve MSI capability without keeping unused third-party baggage

Only the MSI preprocessing and segmentation pieces required for this project are retained
from the original `msiflow_preprocessing_and_segmentation` codebase. Other archived or unrelated flows are intentionally excluded
from the active public structure.

## Architectural Summary

```mermaid
flowchart LR
    A[Raw LC-MS data] --> B[data_processing]
    C[Raw MSI data] --> D[msiflow_preprocessing_and_segmentation bridges]
    E[Public MS2 sources] --> F[metabolite_db]
    B --> G[Curated in-house MS2 evidence]
    G --> F
    F --> H[Reference network]
    D --> I[Sample-side MSI evidence]
    H --> J[mz_inference]
    I --> J
```
