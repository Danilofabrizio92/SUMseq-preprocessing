# General explanations for the example folder

- go to the input directory and adjust the config file there (config.yaml)
- install snakemake in a conda environment and load the environment

Generally, the output folder is set to a (shared) directory outside the repository (`/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output`). I suggest we keep it there so everyone can use it

Then run snakemake as follows:

    - navigate to the `workflow` directory of the repository (where the Snakefile is located) and run snakemake. You may either use the `local` or the `slurm` profile, see the `profiles` folder and the README in there for more explanations. For example, for local execution (on seneca, for example)  type `snakemake --dry-run --profile profiles/local`
    
