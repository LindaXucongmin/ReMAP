# data_processing

This module contains the evidence-extraction layer of the project.
Its primary public entry point is the targeted QE/QTOF pipeline under `qe_qtof/`,
which extracts metabolite-related MS1/MS2 evidence from mzXML files and prepares
artifacts that can later support curated database integration.

## Scope

The `data_processing` layer is responsible for:

- reading raw experimental LC-MS data;
- locating target metabolite evidence by formula or mass metadata;
- extracting MS1 and optional MS2 fragments;
- producing intermediate outputs that can later be curated into GOLDEN-style evidence.

## Directory Layout

| Path | Purpose |
| --- | --- |
| `qe_qtof/process_data_qe.py` | Targeted extraction shared by QE and QTOF. |
| `qe_qtof/process_data.py` | Legacy peak-shape diagnostics; does not return the batch extraction result. |
| `qe_qtof/calculate_peak.py` | Peak calculation and peak-merging utilities. |
| `qe_qtof/remove_noise.py` | Noise filtering helpers. |
| `qe_qtof/config.template.yaml` | Optional workflow configuration. |
| `qe_qtof/datasets/` | Placeholder for local datasets that are not distributed with the repository. |

## Inputs And Outputs

### Inputs

- mzXML files for the target samples;
- a CSV target list with columns such as `file_name`, `name`, `formula`, and `accession`;
- run-time parameters from `config.template.yaml` or workflow config files.

The repository does not bundle the QE/QTOF datasets or spreadsheet manifests used in local
development. Point the configs and demo scripts to your local copies.

### Outputs

Typical outputs include:

- extracted target summaries;
- fragment m/z and intensity records;
- optional quality-control or diagnostic figures;
- intermediate evidence that can later be assembled into curated GOLDEN-style MS2 data.

The exact layout depends on the chosen script and config, but the workflow examples write to
`outputs/data_processing/qe_qtof/`.

## Run The Workflow

Both instruments use `process_data_qe.process_spectra`. Neither processing module is a CLI.
Set the input paths in [the template](qe_qtof/config.template.yaml), then run from the repository root:

```bash
snakemake -s workflows/innovation/qe_qtof_processing/Snakefile --cores 3 \
  --configfile data_processing/qe_qtof/config.template.yaml
```

Omit `--configfile` to use the workflow's own config instead. Check the thresholds before
switching configs. Each summary entry records the configured `mode`; only negative-mode
summaries can be used for GOLDEN. Regenerate older summaries without this field.

See [`workflows/innovation/qe_qtof_processing/README.md`](../workflows/innovation/qe_qtof_processing/README.md)
for the workflow-specific configuration interface.

## How This Module Connects To The Rest Of The Repository

`data_processing` is the upstream evidence layer.
Its extracted LC-MS results are intended to feed curated standard evidence that is later
merged inside [`metabolite_db/`](../metabolite_db/README.md), ultimately contributing to the
reference network consumed by [`mz_inference/`](../mz_inference/README.md).

