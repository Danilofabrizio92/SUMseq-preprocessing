# Explanations

This directory provides snakemake profiles. Invoke it with the --profile option, see the workflow folder for an example.

Currently it contains:

-   SLURM profile
-   local profile

The only difference between them is whether or not SLURM is being used. It uses the following options for running snakemake:

## Performance options

`cores: 16`

`local-cores: 2`

`latency-wait: 300`

`restart-times: 0`

## Development options

`printshellcmds: True`

`notemp: true`

`keep-going: True`

`reason: True`

## Rules for incomplete rule exits

`rerun-incomplete: True`

`keep-incomplete: False`

## Container, modules and conda

`use-singularity: False`

`use-conda: True`

`use-envmodules: True`
