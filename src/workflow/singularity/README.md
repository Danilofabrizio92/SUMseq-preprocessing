# SUM-seq preprocessing pipeline: Notes for Singularity

## Install Singularity

We highly recommend using (and installing, if not already present) Singularity / apptainer. **Importantly, we can only provide support for cases when Singularity was used with the containers we provide** for reasons of complexity. For installation instructions, see [here](https://docs.sylabs.io/guides/3.0/user-guide/installation.html), you may also want to consult IT to install it for you as installation requires superuser permissions. While not stritly necessary, we highly recommend using Singularity, as otherwise, you have to use orthogonal / manual ways of installing the required software and R packages. For almost all non-R rules (except bcl_convert), we also provide conda environments that can be used by activating conda via Snakemake (see the profiles we provide and activate conda within). However, we do not (yet) provide conda environments for R-based rules, and you need to manually install all required packages before running the pipeline.

## Run the pipeline with or without Singularity

Running the pipeline with Singularity is the default and Singularity is by default enabled in both profiles that we provide in this repository.

All rules are therefore run within the containers that we provide so that no software installation is necessary except for what is mentioned in the Installation instructions above. We currently use two different containers: one for non-R rules and one for R-based rules, and both contain all required software and R packages that are needed so that no further custom installation is necessary.

However, in case you do not want to run with Singularity, you can easily adapt these profiles and activate, for example, conda or the environment modules. To deactivate Singularity, simply put a comment sign in front of the three lines that concern Singularity. Note that the module names may differ on your system, so adjust the names accordingly if necessary.

## Singularity images

Although the user normally never directly needs to access and download the Singularity images (as Snakemake takes care of that in the background), the imageas can nevertheless also be manually downloaded. For this, simply use the `push` command for apptainer / Singularity:

- `apptainer pull oras://registry.git.embl.org/grp-zaugg/singularity-reg/sumseq_conda:stable`
- `apptainer pull oras://registry.git.embl.org/grp-zaugg/singularity-reg/sumseq_r:stable`

The containers are stored as `sif` and can be used normally as any other Singularity container (e.g., via the `run` or `shell` subcommands).

## Tools and versions

-   `bcl-convert`(00.000.000.4.2.4)
-   `fastp` (0.23.4)
-   `fastqc` (v0.12.1)
-   `chromap` (0.2.5-r473)
-   `htslib` ( 1.19)
-   `bcl2fastq` (v2.19.0.316)
-   `je-suite` (2.0.RC)
-   `STAR` (2.7.11a)
-   `R` (4.3.0)
-   `multiqc` (1.18)
-   `defastq` (0.2.0)

**Note that different tool versions may produce errors, warnings and/or incompatibilities that we are not aware of. For this reason, we can only provide support for cases for which our Singularity containers have been used.**

## Apptainer / Singularity-related notes

-   when using Singularity, make sure to include at least the following bind path to the list of bind paths (see the `singularity-args` keyword in the profiles we provide: `/tmp:/var/log/bcl-convert`. While `/tmp` can be exchanged to writable directory of your choice, `/var/log/bcl-convert` must remain as such because this path is hard-coded into the tool `bcl-convert` and since Singularity containers are read-only, this path must be writable - therefore the additional bind path to allow that.

For example, to query the installed version of `bcl-convert`, the following command can be used:
`apptainer exec  --bind "/tmp:/var/log/bcl-convert" Singularity.conda.sif  bcl-convert --version`

## Singularity recipe details

We also provide the recipes we used to build the containers in this repository (`src/workflow/singularity`) so they can be replicated or the software can be installed manually in cases when Singularity is not available.
