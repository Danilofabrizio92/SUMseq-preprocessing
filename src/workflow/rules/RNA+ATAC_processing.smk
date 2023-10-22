
def multiqc_input(processRNA, processATAC):

    files = []
    if processRNA:
        end_RNA  = expand("{dir}/{sample}/Aligned.sortedByCoord.out.bam", dir = STARDir, sample = allSamplesUnique_RNA)
        files.extend(end_RNA)

    if processATAC:
        end_ATAC = expand("{dir}/allSamples_fragments.merged.s.bed.gz", dir = fragmentDir_ATAC)
        files.extend(end_ATAC)

    return files


# Taken from https://snakemake-wrappers.readthedocs.io/en/stable/wrappers/multiqc.html
# Adjust end so that multiqc always runs in the end
rule multiqc_dir:
    input: multiqc_input(config["general"]["processRNA"], config["general"]["processATAC"])
    output: multiqcDir + "/multiqc.html"
    log: logDir_both + "/multiqc.log"
    benchmark: benchmarkDir_both + "/multiqc_dir.benchmark"
    params:
        # extra = "--config  " + "resources/multiqc/multiqc_config.yaml"
    wrapper:
        "v2.6.0/bio/multiqc"


# DO NOT PUT RULES AFTER multiqc but before and adjust multiqc input to enforce that it runs last
