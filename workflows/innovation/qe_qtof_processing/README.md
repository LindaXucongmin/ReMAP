# qe_qtof_processing workflow

This workflow is the reproducible entry point for targeted QE/QTOF extraction.
It wraps the `data_processing/qe_qtof` logic in a Snakemake interface so the stage can be
reused in a configuration-driven way.

## Inputs

The workflow config expects:

- `input_dir`: directory containing mzXML files;
- `targets_csv`: CSV with at least `file_name`, `name`, `formula`, and `accession`;
- extraction parameters such as `mode`, `ppm_threshold`, and `similarity_threshold`.

The bundled `config.yaml` serves as a starting point. Replace `input_dir` with a path
available in your environment, because the QE/QTOF datasets are not distributed with the repository.

## Outputs

The workflow writes:

- extracted per-target artifacts under `output_dir`;
- a summary JSON file at `output_summary`.

In the default example config, these live under `outputs/data_processing/qe_qtof/`.

## Run

```bash
snakemake --snakefile workflows/innovation/qe_qtof_processing/Snakefile --cores all
```

## Relationship To The Full Pipeline

This workflow is the upstream LC-MS evidence stage.
Its outputs are intended to support curated GOLDEN-style evidence that is later merged into the
reference-network build workflow.

