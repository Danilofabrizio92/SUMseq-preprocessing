# Function not needed anymore, code has been simplified
# def multiqc_input(processRNA, processATAC):
#
#     files = []
#     if processRNA:
#         end_RNA  = expand("{dir}/{sample}/Aligned.sortedByCoord.out.bam", dir = STARDir, sample = allSamplesUnique_RNA)
#         files.extend(end_RNA)
#
#     if processATAC:
#         end_ATAC = expand("{dir}/allSamples_fragments.merged.s.bed.gz", dir = ArchRDir_ATAC + "/ArrowFiles")
#         files.extend(end_ATAC)
#
#         "{dir4}/{sample}.arrow"
#     ],
#     dir = fragmentDir_ATAC,
#     dir2 = fastpDir_ATAC,
#     dir3 = fastqcDir_ATAC,
#     dir4 = ArchRDir_ATAC + "/ArrowFiles",
#
#     return files


# Taken from https://snakemake-wrappers.readthedocs.io/en/stable/wrappers/multiqc.html
# Adjust end so that multiqc always runs in the end
# Wrapper deactivated for now because it is not functional as of October 22 2023 due to a known issue
# rule multiqc_dir:
#     input: generateAllInputFiles(config["general"]["processRNA"], config["general"]["processATAC"])
#     output: multiqcDir + "/multiqc.html"
#     log: logDir_both + "/multiqc.log"
#     benchmark: benchmarkDir_both + "/multiqc_dir.benchmark"
#     params:
#         # extra = "--config  " + "resources/multiqc/multiqc_config.yaml"
#     wrapper:
#         "v2.6.0/bio/multiqc"

rule multiqc_dir:
    input: generateAllInputFiles(config["general"]["processRNA"], config["general"]["processATAC"])
    output: multiqcDir + "/SUMseq-preprocessing-pipeline-summary_multiqc_report.html"
    log: logDir_both + "/multiqc.log"
    benchmark: benchmarkDir_both + "/multiqc_dir.benchmark"
    message: "Run multiqc for the root folder {ROOT_dir}..."
    threads: 1
    params:
        outputDir = multiqcDir,
        #basename  = lambda wildcards, output: os.path.basename(output.report),
        rootDir   = ROOT_dir,
        config    = "resources/multiqc/multiqc_config.yaml"  # see https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html#snakefiles-aux-source-files
    conda: "../envs/multiqc.yaml"
    singularity: singularity_conda
    shell:
        """
            multiqc \
                --force  \
                --ignore *.out --ignore *.err \
                --config {params.config} \
                -o {params.outputDir}  \
                {params.rootDir:q}
        """

# DO NOT PUT RULES AFTER multiqc but before and adjust multiqc input to enforce that it runs last
