# SUM-seq preprocessing pipeline

<!-- [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4675671.svg)](https://doi.org/10.5281/zenodo.4675671) -->

[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A57.20.0-brightgreen.svg)](https://snakemake.github.io) [![Snakemake-Report](https://img.shields.io/badge/snakemake-report-green.svg)](https://cdn.rawgit.com/snakemake-workflows/rna-seq-kallisto-sleuth/main/.test/report.html)

A scalable and reproducible `Snakemake` workflow for preprocessing of SUMseq data.

## Usage

To use the pipeline, follow these steps:

### Clone the Git repository

Clone the Git repository so that you have a copy of it in your local directories by executing the following command:

`git clone https://git.embl.de/grp-zaugg/SUMseq.git`

### Install Snakemake and Singularity

#### Snakemake and associated libraries
While you can install `Snakemake` in any way you want, we generally recommend installing it in a new `conda` environment. You may follow the official instructions [here](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html). In addition, verify you have the package `snakemake_wrapper_utils` installed (see [here](https://anaconda.org/bioconda/snakemake-wrapper-utils) for instructions, we recommend using `mamba` to install insteaf of conda for reasons of speed).

Importantly, we require at least `Snakemake` version 7.29.0.

#### Singularity
We also highly recommend using (and installing, if not already present) Singularity / apptainer. **Importantly, we can only provide support for cases when Singularity was used with the containers we provide** for reasons of complexity. For installation instructions, see [here](https://docs.sylabs.io/guides/3.0/user-guide/installation.html), you may also want to consult IT to install it for you as installation requires superuser permissions. While not stritly necessary, we highly recommend using Singularity, as otherwise, you have to use orthogonal / manual ways of installing the required software and R packages. For almost all non-R rules (except bcl_convert), we also provide conda environments that can be used by activating conda via snakemake (see the profiles we provide and activate conda within). However, we do not (yet) provide conda environments for R-based rules, and you need to manually install all required packages before running the pipeline.



### Adjust and prepare the input files and folders

Time to prepare the analysis. In this step, 3 files have to modified / prepared, as well as few other options and - of course- the input data

First, we recommend to copy the `examples/input` directory to a new folder and modify / adopt the files for the new analysis.

#### Configuration files and options

In total, only three files have to be prepared /adapted.

##### config.yaml

Modify the file `config.yaml` and adapt the path for all parameters that need adaptation. Genome-specific auxiliary files that are required may have to retrieved separately if you do not have access to the path as specified in the config file. We soon provide a separate download link that contains all required auxiliary files. For more information and guidelines, see the description in the example config file.

We currently support the following different genomes: 

- for human data `hg38` and the new human gap-free `T2T-CHM13v2.0` assembly as well as . For more details for the latter assembly, see, for example, the [official Github page](https://github.com/marbl/CHM13) or the corresponding publication that are linked from there (such as [this one](https://www.nature.com/articles/s41586-023-06457-y)). 
- for mouse data, `mm10` as well as the newer (and recommended) `mm39` assembly

In the example config, we still use `hg38` as default, while we generally recommend using `T2T-CHM13v2.0` due to its superiority.

##### Barcode files for RNA and ATAC

You also need to adapt the content of the `barcodes` files for both RNA and ATAC, see the examples in the `metadata` directory and adjust them accordingly. Make sure to have the same column separator (TAB) as the original files. Verify with `cat -A {filename}` that it looks identical to the original files.

#### Input data (files and folders)

Lastly, copy the 2 `bcl` or `fastq` directories for both RNA and ATAC to a designated directory and link them accordingly in the config file. Make sure they contain the file `RunInfo.xml` in their root directory in case you start from `bcl`.

### Decide for local or cluster execution

The pipeline can be run in both local and cluster mode, and ready-to-go profiles are provided as part of the Git repository within the `profiles` folder within the `workflow` directory. For both types of execution, one profile is provided, and it is usually the easiest to simply use the available and pre-configured profiles, although you can of course also generate your own ones or run `Snakemake` completely manual.

For the cluster mode, we currently only provide a profile for the SLURM cluster using the `--slurm` argument in newer `Snakemake` versions.

### Run the pipeline

After all preparations, you can finally run the pipeline, and typical `Snakemake` rules and guidelines apply. We strongly recommend that ou use the profiles we already provide. We also strongly recommend to always start with a `dry-run`. Once this works and looks as expected, you can remove this argument and run it for real. Typical commands are summarized here:

-   Dry-run using the cluster (slurm) profile: `snakemake --profile profiles/slurm --dry-run`
-   Dry-run using the local profile: `snakemake --profile profiles/local --dry-run`

By default, both profiles activate Singularity and therefore all rules are run within the containers that we provide so that no software installation is necessary except for what is mentioned in the Installation instructions above. We currently use two different containers: one for non-R rules and one for R-based rules, and both contain all required software and R packages that are needed so that no further custom installation is necessary. However, in case you do not want to run with Singularity, you can easily adapt these profiles and activate, for example, conda or the environment modules. To deactivate Singularity, simply put a comment sign in front of the three lines that concern Singularity. Note that the module names may differ on your system, so adjust the names accordingly if necessary. 

Be careful with local execution and only execute when you are fully aware of the consequences with respect to required and available resources on the machine. Some steps need \>70 GB of memory with bcl input.

You may add or over-write `Snakemake` arguments as you wish by adding arguments for further customization or by editing the profiles directly.

Finally, as mentioned before, remove the `--dry-run` option to actually run (or resume) the pipeline.

### Inspect the results

All pipeline output is in th specified output folder from the config file.

We tried to make the file structure as logical as possible, output files and results are split by data modality (`RNA` and `ATAC`). A designated `QC` folder within each contains QC plots and files. We also run `multiqc` in the very end to include all supported reports and QC files in a comprehensive and customized `multiqc` report, see the folder `RNA+ATAC/QC` and the html file therein.

### Proceed with the analysis

After the automated preprocessing pipeline, further preprocessing is required. This may happen via the designated `SUMseq` R package (in preparation). Importantly, all output files can be used directly as input for the `SUMseq` R package. Further instructions and vignettes for the R package will follow soon via a designated website.

## Additional technical and experimental notes

### Sequencing lanes

We currently require that RNA and ATAC modalities are not sequenced in the same experiment / lanes. For each modality, it is supported that the data are split among lanes, and we do not split lanes for each modality when processing the bcl input.


### Singularity-related notes

- when using Singularity, make sure to include at least the following bind path to the list of bind paths (see the `singularity-args` keyword in the profiles we provide: `/tmp:/var/log/bcl-convert`. While `/tmp` can be exchanged to writable directory of your choice, `/var/log/bcl-convert` must remain as such because this path is hard-coded into the tool `bcl-convert` and since Singularity containers are read-only, this path must be writable - therefore the additional bind path to allow that.


## Current limitations

There is a number of limitations currently that we plan to address soon:

    - We focused first on input based on binary base call (BCL) sequence files, and not `fastq` already. Thus, `fastq` input probably wont yet work, but that is not hard to fix just takes some time.
    - for RNA, we are missing a heatmap QC plot still, will be added in a timely manner.
    - Demultiplexing RNA is still quite slow, as we use the tool `je` which cannot be parallelized. We plan to use a different program in the near future but have not yet done so.
    - the multiqc report misses a few tools, either because they are simply not yet officially supported and recognized (e.g., `je` or `chromap`).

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
