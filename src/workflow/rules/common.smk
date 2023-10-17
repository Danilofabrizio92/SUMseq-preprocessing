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
    if config["general"]["processATAC"]: print ("Running workflow for the following samples for ATAC:\n " + ' \n '.join(map(str, allSamplesUnique_ATAC)))

# Remove trailing slashes
ROOT_dir = os.path.normpath(config["general"]["outDir"])

logDir   = ROOT_dir + "/RNA/LOGS"
fastqDir = ROOT_dir + "/RNA/1.fastq"
demuxDir = ROOT_dir + "/RNA/2.Demux"
fastpDir = ROOT_dir + "/RNA/QC/fastp"
STARDir  = ROOT_dir + "/RNA/3.STAR"

logDir_ATAC      = ROOT_dir + "/ATAC/LOGS"
demuxDir_ATAC    = ROOT_dir + "/ATAC/2.Demux"
fastpDir_ATAC    = ROOT_dir + "/ATAC/QC/fastp"
fragmentDir_ATAC = ROOT_dir + "/ATAC/4.fragmentDir"

# Define dirs and paths to files - These should be defined in your config file
#runID = config["general"]["runID"]  # Move it to the config file


#############
# FUNCTIONS #
#############

def generateAllInputFiles():
    """
    Function defining all requested inputs for the rule all.
    """

    wanted_input = []

    # RNA
    if config["general"]["processRNA"]:
        wanted_input.extend(
            expand(
                [
                    "{dir}/{sample}/Aligned.sortedByCoord.out.bam",
                    "{dir}/{sample}/Solo.out/GeneFull/raw/{file}",
                    "{dir2}/{sample}.html"
                ],
                dir = STARDir,
                dir2 = fastpDir,
                sample = allSamplesUnique_RNA,
                file = ["features.tsv.gz", "barcodes.tsv.gz", "matrix.mtx.gz"]
            )
        )

    # ATAC
    if config["general"]["processATAC"]:
        wanted_input.extend(
            expand(
                [
                    "{dir}/{sample}_fragments.bed",
                    "{dir2}/{sample}.html",
                ],
                dir = fragmentDir_ATAC,
                dir2 = fastpDir_ATAC,
                sample = allSamplesUnique_ATAC
            )
        )

    return wanted_input
