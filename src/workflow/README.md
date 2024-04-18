# Explanations

More to follow soon. 

## Running the workflow using the example data

See also the README in the examples folder, but in short run the workflow with:

`snakemake --profile profiles/local --dry-run` for local execution (on seneca) and 
`snakemake --profile profiles/slurm --dry-run` for SLURM. Adjust `--dry-run` and other options accordingly or run without a profile.

By default, without specifying a config file explicitly, this uses by default the config file in `examples/input/config.yaml`. To specify a different config file, simply invoke `snakemake` with `--config` and specify your config file path.
