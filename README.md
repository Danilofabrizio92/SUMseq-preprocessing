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

While you can install `Snakemake` in any way you want, we generally recommend installing it in a new `conda` environment. You may follow the official instructions [here](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html).

**Importantly, we require at least version 7.29.0 but we did not yet test and adopt the pipeline to version 8 and above. Thus, we highly recommend to use version 7.32.4 until we made sure that v8 works as well.** To do so, you may execute the following command after having installed `mamba`:

`mamba create --name snakemakeTest snakemake=7.32.4`

**In addition, verify you have the package `snakemake_wrapper_utils` installed** (see [here](https://anaconda.org/bioconda/snakemake-wrapper-utils) for instructions, we recommend using `mamba` to install instead of conda for reasons of speed).

#### Singularity / apptainer

We created a [Singularity-specific README](src/workflow/singularity/README.md) for all Singularity-related content, please check there for installation instructions.

### Adjust and prepare the input files and folders

Time to prepare the analysis. In this step, 3 files have to modified / prepared, as well as few other options and - of course- the input data

First, we recommend to copy the `examples/input` directory to a new folder and modify / adopt the files for the new analysis.

#### Retrieve the annotation data and auxiliary files

In addition to the actual experimental files, you also need various annotation files. For the supported genome assembly versions (`mm10`, `mm39`, `hg38`), we provide compatible annotation files as public downloads that can be used.

**Users have 3 options here:**

1.  Download them beforehand using our downloads: After the download, reference their path in the config file. For the STAR resource, untar the downloaded archive and provide the path to the folder in the config file. The files can be downloaded here:
    -   Genomes (in gzipped fasta format, for ATAC): [hg38](https://s3.embl.de/zaugg-web/SUMseq/resources/hg38/hg38.fa.gz), [mm10](https://s3.embl.de/zaugg-web/SUMseq/resources/mm10/mm10.fa.gz), [mm39](https://s3.embl.de/zaugg-web/SUMseq/resources/mm39/mm39.fa.gz)
    -   `STAR` index files (folder, for RNA, needs to be untar'ed to use): [hg38](https://s3.embl.de/zaugg-web/SUMseq/resources/hg38/STAR/STAR_bp100.tar), [mm10](https://s3.embl.de/zaugg-web/SUMseq/resources/mm10/STAR/STAR_bp100.tar), [mm39](https://s3.embl.de/zaugg-web/SUMseq/resources/mm39/STAR/STAR_bp100.tar)
    -   `chromap` index (individual file, for ATAC): [hg38](https://s3.embl.de/zaugg-web/SUMseq/resources/hg38/Chromap/index), [mm10](https://s3.embl.de/zaugg-web/SUMseq/resources/mm10/Chromap/index), [mm39](https://s3.embl.de/zaugg-web/SUMseq/resources/mm39/Chromap/index)
2.  Use your own version: In that case, we recommend to download one example resource file (see 1) and compare with with your own one to make sure they are compatible.
3.  **Keep the values empty so that our defaults are being used (see 1, but additionally with automatic downloads as part of the pipeline, the default, easiest and recommended way)**.

#### Configuration files and options

In total, only three files have to be prepared /adapted.

##### config.yaml

Modify the file `config.yaml` and adapt the path for all parameters that need adaptation. For more information and guidelines, see the description in the example config file. See also the section Input data for more details.

Also note that ATAC and RNA modalities can be processed separately, and there are two parameters to specify whether the modalities are to be processed: `processRNA` and `processATAC`.

**We currently support the following different genomes:**

-   for human data `hg38`. In principal, we also support the new human gap-free `T2T-CHM13v2.0` assembly, but we disabled the support for the time being due to issues with the existing annotation files. For more details for the latter assembly, see, for example, the [official Github page](https://github.com/marbl/CHM13) or the corresponding publication that are linked from there (such as [this one](https://www.nature.com/articles/s41586-023-06457-y)).
-   for mouse data, `mm10` as well as the newer (and recommended) `mm39` assembly
-   soon, we may also support a combined hg38 + mm10 assembly. Stay tuned.

In the example config, we use `hg38` as default.

##### SUMseq barcode files for RNA and ATAC

You also need to adapt the content of the `barcodes` files for both RNA and ATAC, see the examples in the `metadata` directory and adjust them accordingly. Make sure to have the same column separator (TAB) as the original files. Verify with `cat -A {filename}` that it looks identical to the original files.

**Make sure the barcodes are correctly specified** - SUMseq uses a total of 96 possible oligos for RNA and ATAC (whitelist). For standard NextSeq analyses, RNA barcode directionality is the original direction and for ATAC it is usually the reverse complement. Sometimes users just tend to give the original direction for both, hence the ATAC fails. **Depending on the sequencing machine, you may also have to reverse the barcodes for ATAC**. This is a list of sequencing platforms and protocols along with the barcode directionality. Please verify the correctness, we give this here only for a rough orientation:

-   original cell barcode whitelist: NovaSeq 6000 with v1 reagents, MiniSeq with rapid reagent kits, MiSeq, HiSeq 2500, or HiSeq 2000
-   reverse complement of the cell barcode whitelist: iSeq 100, MiniSeq with standard reagent kits, NextSeq systems, NovaSeq 6000 with v1.5 reagents, NovaSeq X/X Plus, HiSeq X, or HiSeq 3000/4000

#### Input data (files and folders)

##### BCL input

**We currently support Binary Base Call (BCL) files as input for both RNA and ATAC, the raw data files generated by Illumina sequencers**. If you have AVITI data, BCL input is currently therefore NOT possible, and you need to ask your core facility for creating fastq files or you run it separately (`bases2fastq`).

For the pipeline to work, locate (and copy to a different folder, if necessary) the 2 `BCL` directories for both RNA and ATAC and link them accordingly in the config file. Make sure that the directory contains the file `RunInfo.xml` in its root directory - that file is parsed by the pipeline and is required.

##### fastq input

In addition, we also support input directly from fastq files. Here, an additional fastq-specific sample sheet is needed and has to be referenced in the config file. Due to the way how the libraries are constructed, this works slightly differently for RNA and ATAC:

1.  RNA: The fastq files **before** demultiplexing have to be specified (**that is, exactly one line with 4 files**: R1, R2, I1, and I2). They can be located anywhere on disk, they just have to be referenced in the fastq sample sheet. They are usually named "Undetermined"and the like because they contain reads from different samples as these are the multiplexed files. **The actual sample name in this table is ignored** as the real samples names are specified and determined from the barcode file.

2.  ATAC: The fastq files **after** demultiplexing have to be specified. For this, in addition to the fastq sample sheet (which, unlike RNA, only requires the names of the sample, one column), two additional parameters have to be specified in the config file: `fastq_inputFolder` and `fastq_fileSuffix`. All input files (that is, R1, R2, I1 and I2) from each specified sample have to be located in the same folder and they have to be named consistently.

**If you have AVITI data, be aware of the following notes**:

-   all fastq files may be located in individual subfolders as part of the `bases2fastq` output - you have to either create symlinks or move the files to the same input folder.
-   Also, if any of the reads (such as I2 for ATAC) contains a `_UMI` suffix, this also has to be removed to have consistent naming for all read files. For further explanations, see the config file.
-   Due to a bug in the involved software (see section Bugs below), specifically for AVITI data, the demultiplexing program `defastq` may crash - we therefore recommend to use `je` as alternative, see the config file - despite the longer running time, this is still the best compromise currently.

### Decide for local or cluster execution

The pipeline can be run in both local and cluster mode, and ready-to-go profiles are provided as part of the Git repository within the `profiles` folder within the `workflow` directory. For both types of execution, one profile is provided, and it is usually the easiest to simply use the available and pre-configured profiles, although you can of course also generate your own ones or run `Snakemake` completely manual.

For the cluster mode, we currently only provide a profile for the SLURM cluster using the `--slurm` argument in newer `Snakemake` versions.

### Run the pipeline

After all preparations, you can finally run the pipeline, and typical `Snakemake` rules and guidelines apply. We strongly recommend that you use the profiles we already provide. Profiles are setting default command line arguments, and we provide a few profiles for commonly used settings. It is of course also possible to not use the profiles we provide, make sure to specify all command line arguments that are needed / useful for your analysis in that case.

Nevertheless, we also strongly recommend to always start with a `dry-run`. Once this works and looks as expected, you can remove this argument and run it for real.

In the `example` folder, we provide an example analysis and configuration files that can be quickly adapted for new analysis.

For the following command to work, make sure you are in the `workflow` directory so that the relative paths specified below as well as automatic identification of the `Snakefile` works even without specifying it.

Typical commands that use the pre-shipped profiles using the "example" config file data are summarized here:

-   Dry-run using the cluster (SLURM) profile: `snakemake --profile profiles/slurm --dry-run --configfile example/input/config.yaml`
-   Dry-run using the cluster (SLURM) profile with increased resources: `snakemake --profile profiles/slurm_high --dry-run --configfile example/input/config.yaml`
-   Dry-run using the local profile: `snakemake --profile profiles/local --dry-run --configfile example/input/config.yaml`

By default, all profiles activate Singularity/Apptainer and therefore all rules are run within the containers that we provide so that no software installation is necessary except for what is mentioned in the Installation instructions above. For more details, see the [Apptainer/Singularity-specific README](src/workflow/singularity/README.md)

Be careful with local execution and only execute when you are fully aware of the consequences with respect to required and available resources on the machine. Some steps need \>70 GB of memory with bcl input.

You may add or over-write `Snakemake` arguments as you wish by adding arguments for further customization or by editing the profiles directly.

Finally, as mentioned before, remove the `--dry-run` option to actually run (or resume) the pipeline.

### Inspect the results

All pipeline output is in th specified output folder from the config file.

We tried to make the file structure as logical as possible, output files and results are split by data modality (`RNA` and `ATAC`). A designated `QC` folder within each contains QC plots and files. We also run `multiqc` in the very end to include all supported reports and QC files in a comprehensive and customized `multiqc` report, see the folder `RNA+ATAC/QC` and the html file therein.

### Proceed with the analysis

After the automated preprocessing pipeline, further preprocessing may be required such as data filtering, cell calling and modality integration. This can be achieved in many ways (R, python) and you can choose your favorite tool - all the necessary files are provided as part of this pipeline.

## Tools and versions

For more details, see the [Singularity-specific README](src/workflow/singularity/README.md).

## Additional technical and experimental notes

### Sequencing lanes

We currently require that RNA and ATAC modalities must not be sequenced in the same experiment / lanes. With BCL input, for each modality, it is supported that the data are split among lanes, and we do not split lanes.

### Apptainer/Singularity-related notes

For more details, see the [Apptainer/Singularity-specific README](src/workflow/singularity/README.md).

## Current limitations

There is a few limitations currently that we plan to address in the future:

-   for ATAC, input must either be BCL or demultiplexed fastq, but it cannot be multiplexed fastq (as for RNA). We may add support for this soon.
-   AVITI input already works, but we do not yet support BCL input for AVITI, fastq generation has to be run outside of the pipeline (see comments above)
-   additional demultiplexing of RNA by I1 is not yet possible but in development (available in a separate branch but not yet merged and fully tested)
-   the `multiqc` report misses a few tools, either because they are simply not yet officially supported and recognized (e.g., `je`, `defastq` or `chromap`).

## Upcoming features

-   SUMseq barcode files are not yet verified against a whitelist. This feature is in development
-   support for a combined hg38 + mm10 genome
-   additional downstream rules for further QC and processing (in progress)

## Known bugs, new bugs and other issues

### Known bugs

In this section, we report recurring and issues that have been reported.

#### ERROR: The 0 read in {bla.fastq.gz}, FASTQ should start with \@, not

This error seems to only occur for particular gz files (those coming from AVITI) and only when using `defastq`, while it works with `je` - indicating it is a bug of `defastq`. We do not know exactly where the bug comes from and how it can be fixed, but there are currently two workarounds for this:

1.  Switch to `je` for demultiplexing (this takes significantly longer, though, unfortunately)
2.  Decompress the fastq.gz file and recompress to gz: This seems to work but also needs a significant amount of time and disk space (hundreds of GB, a few hours of running time)

### Other bugs

If you encounter other bugs, errors, if you have recommendations, please post an Issue here: <https://git.embl.de/grp-zaugg/SUMseq/-/issues>

Feel free to contact us for other questions you may have: Christian ([christian.arnold\@embl.de](mailto:christian.arnold@embl.de)), Evi ([pefstath\@embl.de](mailto:pefstath@embl.de)) and Mikael ([mikael.marttinen\@embl.de](mailto:mikael.marttinen@embl.de))

## Contributions

Alphabetical order to avoid any unwanted prioritization: - Christian: Technical oversight, pipeline and rule implementation, future robustness and flexibility - Evi: pipeline implementation, guidance on methodological details, test runs, QC implementations - Judith: general project oversight - Mikael: initial workflow and implementation, expert knowledge and guidance for present and future changes and methodological details

## Citation

If you use the SUMseq protocol and /or the processing pipeline from this repository, do not forget to cite the official SUMseq paper:
<https://www.biorxiv.org/content/10.1101/2023.12.26.573253v4>

The final publication and link will be updated here soon, we are currently finalizing the manuscript ("acceptance in principle").
