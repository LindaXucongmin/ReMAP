# db_reference_build workflow

This workflow builds the project's reference network from curated MS2 sources.
It is the main workflow wrapper around the `metabolite_db/datasource_integration`
module and the recommended way to regenerate reference-network artifacts.

## Inputs

The workflow config specifies:

- the ionization mode to build;
- the metabolite categories to process;
- source-specific path templates for HMDB, MONA, GNPS, and optional GOLDEN-style evidence;
- the output directory for merged spectra and reference networks.

See [`config.yaml`](config.yaml) for the repository-local example.

Public-source paths support `{category}` and `{mode}`. For positive mode, set
`golden_categories: []` and omit GOLDEN from `db_names`: the curated export is negative-only.
The existing `min_db_num` is a match-count threshold, not a strict distinct-database count:
a single spectrum is passed through, and ppm and rounded matches can both contribute.

## Outputs

For each configured category, the workflow writes:

- `{mode}_{category}_merged_ms2_data.json`
- `{mode}_{category}_reference_network.json`

## Run

```bash
snakemake --snakefile workflows/innovation/db_reference_build/Snakefile --cores all
```

## Relationship To The Full Pipeline

This workflow connects the upstream evidence layer to the downstream inference layer:

- upstream: curated LC-MS evidence can be added as GOLDEN-style input;
- downstream: the generated reference-network JSON is consumed by `mz_inference`.

