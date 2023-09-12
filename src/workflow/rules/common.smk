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
    print ("Running workflow for the following samples for RNA:\n " + ' \n '.join(map(str, allSamplesUnique_RNA)))

# TODO: Make clear thats RNA

# Remove trailing slashes
ROOT_dir = os.path.normpath(config["general"]["outDir"])

logDir   = ROOT_dir + "/RNA/LOGS"
fastqDir = ROOT_dir + "/RNA/1.fastq"
demuxDir = ROOT_dir + "/RNA/2.Demux"
fastpDir = ROOT_dir + "/RNA/QC/fastp"
STARDir  = ROOT_dir + "/RNA/3.STAR"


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

    # STAR output files
    wanted_input.extend(
        expand(
            [
                "{dir}/{sample}/Aligned.sortedByCoord.out.bam",
                "{dir}/{sample}/Solo.out/GeneFull/raw/{file}"
            ],
            dir = STARDir,
            sample = allSamplesUnique_RNA,
            file = ["features.tsv.gz", "barcodes.tsv.gz", "matrix.mtx.gz"]
        )
    )

    # fastp output files: Later make part of multiqc
    wanted_input.extend(
        expand("{dir}/{sample}.html", dir = fastpDir, sample = allSamplesUnique_RNA)
    )

    return wanted_input


# TODO change
def getFastqForSampleName(sampleName):
    """text"""
    inputFiles = []
    inputFiles.append(numpy.asarray(samplesData.loc[samplesData["sampleName"] == sampleName, "path_inputForward"]))
    inputFiles.append(numpy.asarray(samplesData.loc[samplesData["sampleName"] == sampleName, "path_inputReverse"]))
    return inputFiles
