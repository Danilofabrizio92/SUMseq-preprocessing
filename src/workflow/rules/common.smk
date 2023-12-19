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

# Singularity images
singularity_conda = "oras://registry.git.embl.de/grp-zaugg/singularity-reg/sumseq_conda:stable"
singularity_R     = "oras://registry.git.embl.de/grp-zaugg/singularity-reg/sumseq_r:stable"



# Remove trailing slashes
ROOT_dir = os.path.normpath(config["general"]["outDir"])

logDir           = ROOT_dir + "/RNA/LOGS"
benchmarkDir     = ROOT_dir + "/RNA/benchmarks"
fastqDir         = ROOT_dir + "/RNA/1.fastq"
demuxDir         = ROOT_dir + "/RNA/2.Demux"
bclConvertqc     = ROOT_dir + "/RNA/QC/bclConvert"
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


def readAndCheck_sampleTable(file_sampleTable):
    samples = pandas.read_table(file_sampleTable, header=None)

    # samples.columns = ['sampleName', 'barcode']


    samples = samples.rename({0: 'sampleName', 1: 'barcode'}, axis='columns') #.set_index("sampleName", drop=False)

    # Check whether all barcodes have the same length
    lengths = samples["barcode"].str.len()

    if not lengths.nunique() == 1:
         raise ValueError("The length of the sample index has to be identical for all samples. Check the RNA barcodes file.")

    sampleIndex_length = lengths.unique()[0]
    print("RNA: The sample indexes have a length of " + str(sampleIndex_length) + " bp.")

    # Create a modified version of the original sample names that include the "S_" suffix (bcl-convert has this suffix for each sample)

    samples["S_index"] = samples.reset_index().index + 1

    samples["sampleName_mod"] = samples["sampleName"] + "_S" + samples["S_index"].astype(str)

    suffixes = ["_R1_001.fastq.gz", "_R2_001.fastq.gz", "_I1_001.fastq.gz", "_I2_001.fastq.gz"]

    samples["R1"] = samples["sampleName_mod"] + suffixes[0]
    samples["R2"] = samples["sampleName_mod"] + suffixes[1]
    samples["I1"] = samples["sampleName_mod"] + suffixes[2]
    samples["I2"] = samples["sampleName_mod"] + suffixes[3]


    return samples


# Check https://support-docs.illumina.com/SW/DRAGEN_v41/Content/SW/DRAGEN/SampleSheet.htm?Highlight=sampleSheet for right format
def create_bcl_sampleSheet(sampleSheet_simple, sampleSheet_bcl, runInfo_xml):
    """Create a sample sheet as required by bcl-convert based on a simplified user format with just sample names and barcode"""

    # Read xml
    mytree = ET.parse(runInfo_xml)
    cycles_read1  = mytree.getroot().find("./Run/Reads/Read/[@Number='1'][@IsIndexedRead='N'][@IsReverseComplement='N']").attrib['NumCycles']
    cycles_index1 = mytree.getroot().find("./Run/Reads/Read/[@Number='2'][@IsIndexedRead='Y'][@IsReverseComplement='N']").attrib['NumCycles']
    cycles_index2 = mytree.getroot().find("./Run/Reads/Read/[@Number='3'][@IsIndexedRead='Y'][@IsReverseComplement='Y']").attrib['NumCycles']
    cycles_read2  = mytree.getroot().find("./Run/Reads/Read/[@Number='4'][@IsIndexedRead='N'][@IsReverseComplement='N']").attrib['NumCycles']


    # Read original file and transform
    samples = pandas.read_table(sampleSheet_simple, header=None)
    samples.columns = ['sampleName', 'barcode']
    samples["combined"] = samples['sampleName'] + "," + samples['barcode']

    if not os.path.exists(os.path.dirname(sampleSheet_bcl)):
        os.makedirs(os.path.dirname(sampleSheet_bcl))

    with open(sampleSheet_bcl, 'w') as file:
        file.write("[Header],\n")
        file.write("FileFormatVersion,2\n")
        file.write(",\n")
        file.write("[BCLConvert_Settings],\n")
        file.write("CreateFastqForIndexReads,1\n")
        file.write("TrimUMI,0\n")
        file.write("OverrideCycles,Y" + cycles_read1 + ";I" + cycles_index1 + ";U" + cycles_index2 + ";Y" + cycles_read2 + "\n")
        file.write(",\n")
        file.write("[BCLConvert_Data],\n")
        file.write("Sample_ID,index\n")

        for value in samples["combined"]:
                file.write(str(value) + '\n')

    print("Finished writing file " + sampleSheet_bcl)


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
