##### load config and sample sheets #####

# TODO: Implement later
# validate(config, schema="schemas/config.schema.yaml")

# TODO: barcodes unknown here

# Sample table for barcodes
# BC = pandas.read_csv(barcodes,sep=" ", header=None)
# valid_idx = BC[0].notnull() & BC[1].notnull()
# BC.loc[valid_idx, "sample_barcode"] = BC[0][valid_idx] + "_" + BC[1][valid_idx]
# sampleBarcode = numpy.unique(BC["sample_barcode"].astype(str))
# print(sampleBarcode)


# Remove trailing slashes
ROOT_dir = os.path.normpath(config["general"]["outDir"])

logDir   = ROOT_dir + "/RNA/LOGS"
fastqDir = ROOT_dir + "/RNA/1.fastq"
demuxDir = ROOT_dir + "/RNA/2.Demux"
fastpDir = ROOT_dir + "/RNA/QC/fastp"
STARDir  = ROOT_dir + "/RNA/3.STAR"


# Define dirs and paths to files - These should be defined in your config file
#runID = config["general"]["runID"]  # Move it to the config file

#sampleSheet = config["RNA"]["sampleSheet"]

# TODO
allSamplesUnique = ["sample1", "sample2"]
allSamplesUnique = ["sample1"]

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
            sample = allSamplesUnique,
            file = ["features.tsv.gz", "barcodes.tsv.gz", "matrix.mtx.gz"]
        )
    )

    # fastp output files: Later make part of multiqc
    wanted_input.extend(
        expand("{dir}/{sample}.html", dir = fastpDir, sample = allSamplesUnique)
    )

    return wanted_input


# TODO change
def getFastqForSampleName(sampleName):
    """text"""
    inputFiles = []
    inputFiles.append(numpy.asarray(samplesData.loc[samplesData["sampleName"] == sampleName, "path_inputForward"]))
    inputFiles.append(numpy.asarray(samplesData.loc[samplesData["sampleName"] == sampleName, "path_inputReverse"]))
    return inputFiles
