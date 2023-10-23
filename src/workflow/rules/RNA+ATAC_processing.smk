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
rule multiqc_dir:
    input: generateAllInputFiles(config["general"]["processRNA"], config["general"]["processATAC"])
    output: multiqcDir + "/multiqc.html"
    log: logDir_both + "/multiqc.log"
    benchmark: benchmarkDir_both + "/multiqc_dir.benchmark"
    params:
        # extra = "--config  " + "resources/multiqc/multiqc_config.yaml"
    wrapper:
        "v2.6.0/bio/multiqc"


# DO NOT PUT RULES AFTER multiqc but before and adjust multiqc input to enforce that it runs last
