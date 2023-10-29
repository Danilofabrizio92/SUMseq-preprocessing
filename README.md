# SUM-seq preprocessing pipeline

<!-- [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4675671.svg)](https://doi.org/10.5281/zenodo.4675671) -->

[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A57.20.0-brightgreen.svg)](https://snakemake.github.io) [![Snakemake-Report](https://img.shields.io/badge/snakemake-report-green.svg)](https://cdn.rawgit.com/snakemake-workflows/rna-seq-kallisto-sleuth/main/.test/report.html)

A Snakemake workflow for preprocessing of SUMseq data.

## Usage

To use the pipeline, follow these steps:

### Clone the Git repository

Clone the Git repository so that you have a copy of it in your local directories.

`git clone https://git.embl.de/grp-zaugg/SUMseq.git`

### Install Snakemake

We recommend installing snakemake in a new conda environment, follow the instructions [here](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html).

Importantly, we require at least snakemake version 7.29.0.

### Adjust and prepare the input files and folders

Time to prepare the analysis. In this step, 3 files have to modified / prepared, as well as few other options and - of course- the input data

First, we recommend to copy the `examples/input` directory to a new folder and modify / adopt the files for the new analysis.

#### Configuration files and options

In total, only three files have to be prepared /adapted.

Modify the file `config.yaml` and adapt the path for all parameters that need adaptation. If you do not have access to the `/g` file systems, you need to copy the resources that we provide alongside the repository first, and adapt the path to them afterwards. For more information and guidelines, see the description in the example config file.

    
If you also want to use `hg38` as assembly (we did not test other assemblies yet), you can keep all other assembly-related paths untouched.

You also need to adapt the content of the `barcodes` files for both RNA and ATAC, see the examples in the `metadata` directory and adjust them accordingly. Make sure to have the same column separator (TAB) as the original files. Verify with `cat -A {filename}` that it looks identical to the original files.

#### Input data (files and folders)

Lastly, copy the 2 `bcl` or `fastq` directories for both RNA and ATAC to a designated directory and link them accordingly in the config file. Make sure they contain the file `RunInfo.xml` in their root directory in case you start from `bcl`.

### Decide for local or cluster execution

The pipeline can be run in both local and cluster mode, and ready-to-go profiles are provided as part of the Git repository within the `profiles` folder within the `workflow` directory. For both types of execution, one profile is provided, and it is usually the easiest to simply use the available and pre-configured profiles, although you can of course also generate your own ones or run snakemake completely manual.

For the cluster mode, we currently only provide a profile for the SLURM cluster using the `--slurm` argument in newer snakemake versions.

### Run the pipeline

After all preparations, you can finally run the pipeline. We strongly recommend that ou use the profiles we already provide. We also strongly recommend to always start with a `dry-run`. Once this works and looks as expected, you can remove this argument and run it for real. Typical commands are summarized here:

-   Dry-run using the cluster (slurm) profile: `snakemake --profile profiles/slurm --dry-run`
-   Dry-run using the local profile: `snakemake --profile profiles/local --dry-run`

Be careful with local execution and only execute when you are fully aware of the consequences with respect to required and available resources on the machine. Some steps need \>70 GB of memory with bcl input.

You may add or over-write snakemake arguments as you wish by adding arguments for further customization or by editing the profiles directly.

As mentioned before, remove the `--dry-run` option to actually run (or resume) the pipeline.

### Inspect the results

All pipeline output is in th specified output folder from the config file.

We tried to make the file structure as logical as possible, output files and results are split by data modality (`RNA` and `ATAC`). A designated `QC` folder within each contains QC plots and files. We also run `multiqc` in the very end to include all supported reports and QC files in a comprehensive and customized multiqc report, see the folder `RNA+ATAC/QC` and the html file therein.

### Proceed with the analysis

After the automated preprocessing pipeline, further preprocessing is required. This may happen via the designated `SUMseq` R package (in preparation). Importantly, all output files can be used directly as input for the `SUMseq` R package. Further instructions and vignettes for the R package will follow soon via a designated website.

## Current limitations

There is a number of limitations currently that we plan to address soon:

    - We focused first on input based on binary base call (BCL) sequence files, and not `fastq` already. Thus, `fastq` input probably wont yet work, but that is not hard to fix just takes some time.
    - Singularity containers are almost ready but not yet deployed and fully tested. All non-R rules can be used with either `conda` or `modules`. For running the R rules, one however needs to manually make sure the required packages are installed in the personal R library (see the `scripts` directory) when not running with Singularity.
    - for RNA, we are missing a heatmap QC plot still, will be added in a timely manner.
    - Demultiplexing RNA is still quite slow, as we use the tool `je` which cannot be parallelized. We plan to use a different program in the near future but have not yet done so.
    - the multiqc report misses a few tools, either because they are simply not yet officially supported and recognized (e.g., `je` or `chromap`) or because a known bug in multiqc 1.17 prevents it (`fastp`). The latter will be addressed.
    - the pipeline currently only runs for `hg38` and has not been tested for other genomes, although in principle it should also work for other assemblies.

## Bugs and Issues

If you encounter bugs, errors, if you have recommendations, please post an Issue here: <https://git.embl.de/grp-zaugg/SUMseq/-/issues>

Feel free to contact us for other questions you may have: Christian ([christian.arnold\@embl.de](mailto:christian.arnold@embl.de)), Evi ([pefstath\@embl.de](mailto:pefstath@embl.de)) and Mikael ([mikael.marttinen\@embl.de](mailto:mikael.marttinen@embl.de))

## Contributions

Alphabetical order to avoid any unwanted prioritization:
- Christian: Technical oversight, pipeline and rule implementation, future robustness and flexibility
- Evi: pipeline implementation, guidance on methodological details, test runs, QC implementations
- Judith: general project oversight
- Mikael: initial workflow and implementation, expert knowledge and guidance for present and future changes and methodological details


## Citation

If you use this workflow in a paper, don't forget to give credits to the authors by citing the URL of this (original) repository and its DOI (see above). The corresponding paper is in preparation.
