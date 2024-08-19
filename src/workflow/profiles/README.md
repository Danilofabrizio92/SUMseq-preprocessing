# Explanations

This directory provides snakemake profiles. Invoke it with the `--profile` option, see the workflow folder for an example.

Currently it contains:

-   SLURM profiles (cluster execution)
    -   Profile `slurm`: default profile for "regular" SUMseq runs (e.g., NextSeq runs)
    -   Profile `slurm_high`: "high" resources profile for "high-throughput" SUMseq runs (e.g., NovaSeq or AVITI runs)
-   Profile `local`: local profile (local execution)


Note that all profiles currently use the `--restart-times 1` parameter, which means that failed jobs are automatically restarted once. This should solve many temporary (cluster-related) problems that may occur, and this is suited for cluster systems. This value can of course be adjusted.

The only difference between them is whether or not a cluster system (here: SLURM) is being used. It uses the following options for running snakemake:

## Performance options

`cores: 16`

`local-cores: 2`

`latency-wait: 300`

`restart-times: 1`

## Development options

`printshellcmds: True`

`notemp: true`

`keep-going: True`

`reason: True`

## Rules for incomplete rule exits

`rerun-incomplete: True`

`keep-incomplete: False`

## Container, modules and conda

`use-singularity: True`

`singularity-prefix`: Adjust to a local path that can be used and shared across users

`singularity-args`

-   Default: `"--bind /g/scb,/g/zaugg,/scratch,/tmp:/var/log/bcl-convert"`

-   Add all directories here (comma-separated) that the Singularity containers may need access to. Important: Keep the `/tmp:/var/log/bcl-convert` part here, see the documentation for details.

`use-conda: False`

`use-envmodules: False`

## Cluster options

`slurm: True`

`jobs: 100`

`max-jobs-per-second: 10`

`max-status-checks-per-second: 10`

`show-failed-logs: True`
