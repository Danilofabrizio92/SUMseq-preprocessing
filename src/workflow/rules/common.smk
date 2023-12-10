##### load config and sample sheets #####

# TODO: Implement later
# validate(config, schema="schemas/config.schema.yaml")

###########################################
# Onstart, onsuccess and onerror handlers #
###########################################

# The onsuccess handler is executed if the workflow finished without error.
onsuccess:
    print("\n\n###############################\n# Workflow finished, no error #\n###############################\n\n")

# Else, the onerror handler is executed.
onerror:
    print("\n\n#####################\n# An error occurred #\n#####################\n\n")

# onstart handler will be executed before the workflow starts. Note that dry-runs do not trigger any of the handlers
onstart:
    print("Reading samples and metadata....\n")
    if config["general"]["processRNA"]:  print ("Running workflow for the following samples for RNA:\n " + ' \n '.join(map(str, allSamplesUnique_RNA)))
    if config["general"]["processATAC"]: print ("Running workflow for the following samples for ATAC:\n " + ' \n '.join(map(str, allSamplesUnique_ATAC_orig)))

# Remove trailing slashes
ROOT_dir = os.path.normpath(config["general"]["outDir"])

logDir           = ROOT_dir + "/RNA/LOGS"
benchmarkDir     = ROOT_dir + "/RNA/benchmarks"
fastqDir         = ROOT_dir + "/RNA/1.fastq"
demuxDir         = ROOT_dir + "/RNA/2.Demux"
fastpDir         = ROOT_dir + "/RNA/QC/fastp"
fastqcDir        = ROOT_dir + "/RNA/QC/fastqc"
bcl2fastqqcDir   = ROOT_dir + "/RNA/QC/bcl2fastq"
STARDir          = ROOT_dir + "/RNA/3.STAR"
kneeplotDir      = ROOT_dir + "/RNA/QC/kneeplot"

logDir_ATAC      = ROOT_dir + "/ATAC/LOGS"
benchmarkDir_ATAC= ROOT_dir + "/ATAC/benchmarks"
demuxDir_ATAC    = ROOT_dir + "/ATAC/2.Demux"
bclConvertqc_ATAC= ROOT_dir + "/ATAC/QC/bclConvert"
fastpDir_ATAC    = ROOT_dir + "/ATAC/QC/fastp"
fastqcDir_ATAC   = ROOT_dir + "/ATAC/QC/fastqc"
ArchRQCDir_ATAC  = ROOT_dir + "/ATAC/QC/ArchR"
fragmentDir_ATAC = ROOT_dir + "/ATAC/3.fragmentDir"
ArchRDir_ATAC    = ROOT_dir + "/ATAC/4.ArchR_projectFolder"
logDir_both      = ROOT_dir + "/RNA+ATAC/LOGS"
benchmarkDir_both= ROOT_dir + "/RNA+ATAC/benchmarks"
multiqcDir       = ROOT_dir + "/RNA+ATAC/QC/multiqc"

#############
# FUNCTIONS #
#############


def generateAllInputFiles(includeRNA, includeATAC):
    """
    Function defining all requested inputs for the rule all except the multiqc output
    """

    wanted_input = []

    # RNA
    if includeRNA:
        wanted_input.extend(
            expand(
                [
                    "{dir}/{sample}/Aligned.sortedByCoord.out.bam",
                    "{dir}/{sample}/Solo.out/GeneFull/raw/{file}",
                    "{dir2}/{sample}.fastp.html",
                    "{dir3}/{sample}_{read}.html",
                    "{dir4}/kneeplot.pdf"
                ],
                dir = STARDir,
                dir2 = fastpDir,
                dir3 = fastqcDir,
                dir4 = kneeplotDir,
                sample = allSamplesUnique_RNA,
                file = ["features.tsv", "barcodes.tsv", "matrix.mtx"],
                read = ["R1", "R2"]
            )
        )

    # ATAC
    if includeATAC:
        wanted_input.extend(
            expand(
                [
                    "{dir}/{sample}_fragments.bed.gz",
                    "{dir2}/{sample}.fastp.html",
                    "{dir3}/{sample}_{read}.html",
                    "{dir4}/{sample}.arrow"
                ],
                dir = fragmentDir_ATAC,
                dir2 = fastpDir_ATAC,
                dir3 = fastqcDir_ATAC,
                dir4 = ArchRDir_ATAC + "/ArrowFiles",
                sample = allSamplesUnique_ATAC,
                read = ["R1_001", "R2_001"]
            )
        )

    return wanted_input
