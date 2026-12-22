# ReMAP


`ReMAP` is a modular research codebase for multi-modal mass spectrometry analysis.
It brings together targeted LC-MS feature extraction, curated reference-network construction,
MSI preprocessing/segmentation bridges, and m/z-level metabolite inference in one repository.

The repository is organized around a reproducible modular workflow:
each analysis layer can be run independently, while the `workflows/` directory provides
clear execution entry points across the full analysis stack.

## Why This Repository Exists

This project is designed around a simple research question:
how do we connect raw experimental evidence from LC-MS and MSI to a reproducible,
interpretable metabolite inference workflow?

The codebase therefore separates the pipeline into three layers:

1. Evidence extraction from LC-MS and MSI data.
2. Reference knowledge construction from public and in-house MS2 sources.
3. Inference over sample-level m/z evidence using the reference network.

## Highlights

- Clear separation between data processing, reference building, and inference.
- Reproducible Snakemake workflows for the main research paths.
- Modular configs for local adaptation instead of hard-coded one-off scripts.
- Trimmed `msiflow_preprocessing_and_segmentation` bridge workflows for MSI preprocessing and segmentation.
- Documentation organized for clear navigation and reproducible use.

## Project Structure View

```mermaid
flowchart TB
    subgraph IN[Inputs]
        LC[LC-MS mzXML]
        MSI[MSI imzML]
        DBS[HMDB / MONA / GNPS]
    end

    subgraph EX[Evidence Extraction]
        QE[data_processing/qe_qtof]
        MSIWF[msiflow_preprocessing_and_segmentation]
    end

    subgraph KB[Reference Knowledge]
        GOLDEN[Curated GOLDEN-style evidence]
        MDB[metabolite_db]
        NET[Reference network JSON]
    end

    subgraph IF[Inference]
        SAMPLE[Sample-side MSI evidence]
        MZI[mz_inference]
    end

    LC --> QE
    MSI --> MSIWF
    QE --> GOLDEN
    GOLDEN --> MDB
    DBS --> MDB
    MDB --> NET
    MSIWF --> SAMPLE
    NET --> MZI
    SAMPLE --> MZI

    classDef input fill:#eef6ff,stroke:#5b8def,color:#16324f,stroke-width:1px;
    classDef process fill:#f5f7fa,stroke:#7f8c9b,color:#1f2933,stroke-width:1px;
    classDef artifact fill:#eefaf1,stroke:#49a36d,color:#153a24,stroke-width:1px;
    classDef core fill:#fff4e8,stroke:#d9822b,color:#5c2f0a,stroke-width:1.2px;

    class LC,MSI,DBS input;
    class QE,MSIWF,MDB,MZI core;
    class GOLDEN,NET,SAMPLE artifact;
```

## Directory Layout

```text
ReMAP/
├── data_processing/                  # LC-MS processing and targeted feature extraction
│   └── qe_qtof/                      # Core QE/QTOF processing scripts
├── metabolite_db/                    # Reference knowledge construction
│   └── datasource_integration/       # Multi-database MS2 integration
├── mz_inference/                     # m/z inference engine
├── msiflow_preprocessing_and_segmentation/  # Retained MSI workflows
│   ├── msi_preprocessing_flow/
│   └── msi_segmentation_flow/
├── workflows/                        # Reproducible workflow entry points
│   ├── innovation/
│   │   ├── db_reference_build/       # Reference network construction
│   │   └── qe_qtof_processing/       # QE/QTOF batch extraction
│   └── bridges/                      # MSI bridge workflows
│       ├── msi_preprocess/           # MSI preprocessing bridge
│       └── msi_segmentation/         # MSI segmentation bridge
├── docs/                             # Architecture and project docs
├── pyproject.toml                    # Build and packaging config
└── requirements.txt                  # Dependency list
```

## Repository Map

| Path | Role |
| --- | --- |
| [`data_processing/`](data_processing/README.md) | Targeted LC-MS processing and feature extraction. |
| [`metabolite_db/`](metabolite_db/README.md) | Multi-source MS2 integration and reference-network construction. |
| [`mz_inference/`](mz_inference/README.md) | m/z-level metabolite inference over MSI/sample evidence. |
| [`workflows/`](workflows/README.md) | Reproducible Snakemake entry points for the main analysis routes. |
| [`docs/`](docs/index.md) | Architecture, workflow, and data-linkage documentation. |

## Quick Start

### 1. Clone and install


```bash
git clone https://github.com/LindaXucongmin/ReMAP.git
cd ReMAP

conda create -n ReMAP python=3.12
conda activate ReMAP
pip install -e .
```

Run the commands from the repository root on Linux or WSL. Use `pip install -r requirements.txt`
instead for a non-editable install. Bruker .d input requires the optional `bruker` extra.
Only the optional dot diagrams require a system Graphviz installation with `dot` on PATH.

### 2. Prepare configuration files

Start from the provided templates:

- [`data_processing/qe_qtof/config.template.yaml`](data_processing/qe_qtof/config.template.yaml)
- [`metabolite_db/datasource_integration/database_config.template.yaml`](metabolite_db/datasource_integration/database_config.template.yaml)
- [`metabolite_db/datasource_integration/config.template.yaml`](metabolite_db/datasource_integration/config.template.yaml)
- [`mz_inference/config.template.yaml`](mz_inference/config.template.yaml)

The repository does not include the experimental inputs or full public databases.
Set `input_dir` and `targets_csv` in the [extraction config](workflows/innovation/qe_qtof_processing/config.yaml).
Set the raw database paths, category map and endogenous ID list in
[`database_config.template.yaml`](metabolite_db/datasource_integration/database_config.template.yaml).
The [reference workflow config](workflows/innovation/db_reference_build/config.yaml)
must point to the resulting metadata and spectra. Paths are relative to the repository root
unless absolute. Use a fresh output directory when switching datasets.

### 3. Run the main workflow stages

```bash
# 1) Targeted QE/QTOF extraction (negative mode for GOLDEN)
snakemake --snakefile workflows/innovation/qe_qtof_processing/Snakefile --cores all

# 2) Prepare the inputs for the default reference workflow
(
  set -e
  db=metabolite_db/datasource_integration
  for source in GetHMDBallinfo HMDBprocess MONADBprocess GNPSDBprocess GOLDENDBprocess; do
    python "$db/$source.py" --config "$db/database_config.template.yaml"
  done
)
```

Continue only after all sources have succeeded. GOLDEN reads the negative-mode
extraction summary once, including targets with MS1 or MS2 peaks. To use public
sources only, omit GOLDEN preparation and set `golden_categories: []`.

```bash
# 3) Build the reference network
snakemake --snakefile workflows/innovation/db_reference_build/Snakefile --cores all
```

The MSI branch is independent of reference construction. Put working copies of
`group_sample.imzML` and `group_sample.ibd` in `<data_path>/msi/`. For profile input:

```bash
snakemake -s workflows/bridges/msi_preprocess/Snakefile --cores 3 --config data_path=data/raw/msi_dataset
```

For already aligned spectra, use `input_stage=aligned` to skip picking and alignment,
or use the aligned pair directly for inference if that matches the experimental design.
[MSI preprocessing](workflows/bridges/msi_preprocess/README.md) ends at normalization by default.
If spatial filtering or optional deisotoping retains no peaks, the run stops. This is not a
completed preprocessing run. [Standalone segmentation](workflows/bridges/msi_segmentation/README.md)
uses aligned spectra and is optional. Its images are not inference inputs.

Set `data_paths.mz_array` in the [inference config](mz_inference/config.template.yaml)
to the selected aligned imzML file or a JSON mass list. For a mass list without
pixel intensities disable both `msi_filter` and `second_modify`.

```bash
# Optional: use a dataset containing aligned spectra
snakemake -s workflows/bridges/msi_segmentation/Snakefile --cores 3 --config data_path=data/aligned

# 5) Combine sample evidence and the reference network
python mz_inference/mz_inference.py --config mz_inference/config.template.yaml
```

## Reproducible Workflow Entry Points

| Workflow | Path | Purpose |
| --- | --- | --- |
| QE/QTOF extraction | [`workflows/innovation/qe_qtof_processing/`](workflows/innovation/qe_qtof_processing/README.md) | Extract targeted MS1/MS2 evidence from mzXML files. |
| Reference build | [`workflows/innovation/db_reference_build/`](workflows/innovation/db_reference_build/README.md) | Merge HMDB, MONA, GNPS, and curated GOLDEN-style evidence into a reference network. |
| MSI preprocessing bridge | [`workflows/bridges/msi_preprocess/`](workflows/bridges/msi_preprocess/README.md) | Call the trimmed `msiflow_preprocessing_and_segmentation` preprocessing workflow from project-level configs. |
| MSI segmentation bridge | [`workflows/bridges/msi_segmentation/`](workflows/bridges/msi_segmentation/README.md) | Call the trimmed `msiflow_preprocessing_and_segmentation` segmentation workflow from project-level configs. |

## Documentation

- [`docs/index.md`](docs/index.md): documentation landing page.
- [`docs/architecture.md`](docs/architecture.md): system architecture and design rationale.
- [`docs/workflows.md`](docs/workflows.md): execution order and workflow responsibilities.
- [`docs/data_linkage.md`](docs/data_linkage.md): how outputs from one module feed the next.



## Citation

If you use this repository in a paper, please cite the accompanying publication once the
manuscript metadata is finalized. Until then, cite the software repository and describe the
exact commit or release used in your experiments.

> TODO: Replace this placeholder citation guidance with the final paper title, author list, venue, year, DOI, and BibTeX entry once available.

## License

This repository is released under the [MIT License](LICENSE).

