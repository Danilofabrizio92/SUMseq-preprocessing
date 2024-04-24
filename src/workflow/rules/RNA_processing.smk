#############
# FUNCTIONS #
#############


def getFastqForSampleName(barcodeTable_RNA, sampleName, readType):
    """text"""
    inputFile = []

    # Return either the R1, R2, I2 or I2 file
    inputFile.append(numpy.asarray(barcodeTable_RNA.loc[barcodeTable_RNA["sampleName"] == sampleName, readType]))

    return inputFile


def create_jeDemultiplex_sampleSheet(sampleSheet_table, file_sampleSheet, config):

    if not os.path.exists(os.path.dirname(file_sampleSheet)):
        os.makedirs(os.path.dirname(file_sampleSheet))

    # Save table to be used as input for je demultiplex
    barcodeTable_RNA_je = sampleSheet_table[['sampleName', 'barcode', 'R1', 'R2']]

    # Add Ns from dropletBarcode_length + UMI_length (usually 26) to the barcode  : 16
    barcodeTable_RNA_je = barcodeTable_RNA_je.iloc[:]
    barcodeTable_RNA_je["barcode"] = ("N" * (int(config["RNA"]["dropletBarcode_length"]) + int(config["RNA"]["spacer_length"]) + int(config["RNA"]["UMI_length"]))) + barcodeTable_RNA_je["barcode"]

    barcodeTable_RNA_je.to_csv(file_sampleSheet, sep='\t', index=False, header=False)
    print("Finished writing file " + file_sampleSheet)

def create_defastqDemultiplex_sampleSheet(barcode_table, file_sampleSheet, config):

    if not os.path.exists(os.path.dirname(file_sampleSheet)):
        os.makedirs(os.path.dirname(file_sampleSheet))

    # Save table to be used as input for je demultiplex
    barcodeTable_RNA_defastq = barcode_table[['sampleName', 'barcode']]

    barcodeTable_RNA_defastq.to_csv(file_sampleSheet, sep=',', index=False, header=False, quoting=csv.QUOTE_NONE)
    print("Finished writing file " + file_sampleSheet)



def create_bcl2fastqDemultiplex_sampleSheet(barcode_table, file_sampleSheet, config):

    if not os.path.exists(os.path.dirname(file_sampleSheet)):
        os.makedirs(os.path.dirname(file_sampleSheet))

    # [Data]
    # Lane,SampleID,Index
    # 1,index1,ATCACG
    # ...
    # 1,index10,TAGCTT
    with open(file_sampleSheet, 'w') as file:
        file.write("[Data]\n")
        file.write("Lane,SampleID,Index\n")

        for rowCur in list(range(0, barcode_table.shape[0])):
                file.write("1," + barcode_table.loc[rowCur, "sampleName"] + "," + barcode_table.loc[rowCur, "barcode"] + '\n')

    print("Finished writing file " + file_sampleSheet)


# import xml.etree.ElementTree as ET

# def getBarcodeLength(config, bardodeSampleIndex_length):
#     """
#     Retrieve the barcode length based on the input type for RNA.

#     Parameters:
#     - config (dict): Configuration dictionary containing RNA-related parameters.
#     - bardodeSampleIndex_length (int): Length of the sample index.

#     Returns:
#     - int: Barcode length.
#     """
#     if config["RNA"]["inputType_RNA"] == "bcl":
#         try:
#             # Read xml
#             runInfo_xml = config["RNA"]["bclDir"] + "/RunInfo.xml"
#             mytree = ET.parse(runInfo_xml)
#             cycles_index2 = int(mytree.getroot().find("./Run/Reads/Read[@Number='3'][@IsIndexedRead='Y'][@IsReverseComplement='Y']").attrib['NumCycles'])
#             cycles_read2 = int(mytree.getroot().find("./Run/Reads/Read[@Number='4'][@IsIndexedRead='N'][@IsReverseComplement='N']").attrib['NumCycles'])
#             barcodeReadLength = cycles_index2 + cycles_read2
#         except (FileNotFoundError, AttributeError, ValueError) as e:
#             # Handle exceptions (e.g., file not found, attribute not present, etc.)
#             print(f"Error reading RunInfo.xml: {e}")
#             return None
#     else:
#         dropletBarcode_length = int(config["RNA"]["dropletBarcode_length"])
#         UMI_length = int(config["RNA"]["UMI_length"])
#         barcodeReadLength = dropletBarcode_length + UMI_length + bardodeSampleIndex_length

#     return barcodeReadLength

def getBarcodeLength(config, bardodeSampleIndex_length):

    """Retrieve the correct barcode length from the RunInfo.xml files for bcl input or from the config file + the user-provided barcodes"""

    if config["RNA"]["inputType_RNA"] == "bcl":
        # Read xml
        runInfo_xml = config["RNA"]["bclDir"] + "/RunInfo.xml"
        mytree = ET.parse(runInfo_xml)
        cycles_index2 = int(mytree.getroot().find("./Run/Reads/Read/[@Number='3'][@IsIndexedRead='Y'][@IsReverseComplement='Y']").attrib['NumCycles'])
        cycles_read2  = int(mytree.getroot().find("./Run/Reads/Read/[@Number='4'][@IsIndexedRead='N'][@IsReverseComplement='N']").attrib['NumCycles'])

        barcodeReadLength = cycles_index2 + cycles_read2

    else:
        barcodeReadLength = int(config["RNA"]["dropletBarcode_length"]) + int(config["RNA"]["UMI_length"]) + bardodeSampleIndex_length


    return barcodeReadLength


def readAndCheck_sampleTable_bcl2fastq(file_sampleTable, file_schema, readDelim = "_"):

    print("Reading file " + file_sampleTable)
    samples = pandas.read_table(file_sampleTable, header=None)

    samples = samples.rename({0: 'sampleName', 1: 'barcode'}, axis='columns') #.set_index("sampleName", drop=False)
    validate(samples, file_schema)

    suffixesTemp = ["R1.fastq.gz", "R2.fastq.gz", "I1.fastq.gz", "I2.fastq.gz"]

    suffixes = [readDelim + string for string in suffixesTemp]

    samples["R1"] = samples["sampleName"] + suffixes[0]
    samples["R2"] = samples["sampleName"] + suffixes[1]
    samples["I1"] = samples["sampleName"] + suffixes[2]
    samples["I2"] = samples["sampleName"] + suffixes[3]


    return samples

def readAndCheck_I1_table(file_sampleTable, file_schema):

    print("Reading file " + file_sampleTable)
    barcodes = pandas.read_table(file_sampleTable, header=None)

    barcodes = barcodes.rename({0: 'sampleName', 1: 'barcode'}, axis='columns') #.set_index("sampleName", drop=False)
    validate(barcodes, file_schema)

    barcodes["S"] = "S" + (barcodes.reset_index().index+1).astype(str)
    barcodes["sampleName_bcl2fastq"] = barcodes["sampleName"] + "_" + barcodes["S"]

    return barcodes

def read_RNA_fastq_sampleTable(sampleSheet_fastq, file_schema):

    sampleTable_fastq = pandas.read_table(sampleSheet_fastq, sep="\t")

    validate(sampleTable_fastq, file_schema)


    return sampleTable_fastq

####################
#RNA PREPROCESSING #
####################

demultiplexProgram = config["RNA"]["demultiplexProgram"]

# Read and create a modified verison of the original sample names that include the "S_" suffix (bcl-convert has this suffix for each sample)

if demultiplexProgram == "defastq":
    readDelim = "."
elif demultiplexProgram == "je":
    readDelim = "_"
else:
    raise AssertionError("Only defastq or je can be used as demultiplexing choice (hard-coded)")

print("Use " + demultiplexProgram + " for demultiplexing reads based on R2/I2")
barcodeTable_RNA = readAndCheck_sampleTable_bcl2fastq(config["RNA"]["barcodes"], "../schemas/barcodes.RNA.schema.yaml", readDelim = readDelim)


# Optional: Demultiplexing by I1
if not "".__eq__(config["RNA"]["demultiplexI1"]):

    print("Demultiplex files by I1 because the parameter demultiplexI1 was not equal to the empty string")
    if config["RNA"]["inputType_RNA"] == "fastq":
        AssertionError("With I1 demultiplexing, input can not be in fastq format.")
    demultiplexI1 = True
    I1_table_RNA = readAndCheck_I1_table(config["RNA"]["demultiplexI1"], "../schemas/barcodes.RNA.schema.yaml")
    # Create sample sheet for bcl2fastq
    path_sampleTable_bcl2fastq =  demuxDir + "/bcl2fastq." + os.path.basename(config["RNA"]["demultiplexI1"]).removesuffix('.tsv') + ".csv"
    create_bcl2fastqDemultiplex_sampleSheet(I1_table_RNA, path_sampleTable_bcl2fastq, config)
    allCellTypesUnique_RNA = I1_table_RNA["sampleName"].tolist()
    allCellTypesUnique_RNA_bcl2fastq = I1_table_RNA["sampleName_bcl2fastq"].tolist()
    print("Recognized cell types: " + ''.join(allCellTypesUnique_RNA))
else:
    allCellTypesUnique_RNA = "Undetermined"
    allCellTypesUnique_RNA_bcl2fastq = "Undetermined_S0"
    demultiplexI1 = False
    I1_table_RNA = None


if demultiplexProgram == "defastq":

    # Create sample sheet for defastq
    path_sampleTable_defastq =  demuxDir + "/defastq." + os.path.basename(config["RNA"]["barcodes"])
    create_defastqDemultiplex_sampleSheet(barcodeTable_RNA, path_sampleTable_defastq, config)

elif demultiplexProgram == "je":

    # Create sample sheet for je demultiplex
    path_sampleTable_je =  demuxDir + "/je." + os.path.basename(config["RNA"]["barcodes"])
    create_jeDemultiplex_sampleSheet(barcodeTable_RNA, path_sampleTable_je, config)


allSamplesUnique_RNA = barcodeTable_RNA["sampleName"].tolist()

# Check barcodes
barcodeLengths = barcodeTable_RNA["barcode"].str.len()
if not barcodeLengths.nunique() == 1:
     raise ValueError("The length of the sample index has to be identical for all samples. Check the second column of the RNA barcodes file and verify there is no whitespaces or extra characters that may cause this error (" + config["RNA"]["barcodes"] + ")")

barcodeSampleIndex_length = int(barcodeLengths.unique()[0])

# The delimiter between sample name and R1 plays a role here and depends on which program for demultiplexing is used
files_demux_RNA = barcodeTable_RNA["R1"].tolist() + barcodeTable_RNA["R2"].tolist()


# Read fastq table in case it is fastq input
if config["RNA"]["inputType_RNA"] == "fastq":
    sampletable_fastq = read_RNA_fastq_sampleTable(config["RNA"]["fastq_sampleTable"], "../schemas/samples.fastq.RNA.schema.yaml")

    num_rows = sampletable_fastq.shape[0]

    if num_rows > 1:
        warnings.warn("More than one line found in the file " + config["RNA"]["fastq_sampleTable"] + ". Only 1 entry is supported, ignoring all others.")

    # The actual sample name is ignored here for now, because we dont need it at the moment - the names of the filenames appears in the barcode table
    # We nevertheless store it here to retrieve it when looking it up in the function
    allCellTypesUnique_RNA = sampletable_fastq["sampleName"].tolist()
    sampleName_RNA_fastq = allCellTypesUnique_RNA[0]


# print(allCellTypesUnique_RNA)

# Delete STAR temp directory before starting (STAR errors out otherwise if it already exists)
# if os.path.exists(config["Performance"]["STAR_tempDir"]):
#     shutil.rmtree(config["Performance"]["STAR_tempDir"])

# path = Path(config["Performance"]["STAR_tempDir"])
# path.mkdir(parents=True, exist_ok=True)

########
#RULES #
########

# runInfo file: S0 / 001, where this comes from
# no-lane-splitting: always S0 or 001


# Step 1: bcl2fastq to generate fastq files from bclfiles provided by the sequencing facility
if config["RNA"]["inputType_RNA"] == "bcl":
    rule bcl2fastq:
        input:
            configFile = config["RNA"]["bclDir"] + "/RunInfo.xml" # One exemplary file from the many files needed to run bcl2fastq
        output:
            all = expand("{dir}/{allCellTypes}_{readType}_001.fastq.gz", dir = fastqDir, allCellTypes = allCellTypesUnique_RNA_bcl2fastq, readType = ["I1", "I2", "R1", "R2"])
        log: logDir + "/bcl2fastq.log"
        benchmark: benchmarkDir + "/bcl2fastq.benchmark"
        message: "Running bcl2fastq for RNA modality"
        envmodules: "bcl2fastq2/2.20.0-GCC-11.2.0"
        conda: "../envs/bcl2fastq.yaml"
        singularity: singularity_conda
        threads: 16 # See also profile, can be overwritten there
        params:
            inputDir = config["RNA"]["bclDir"],
            sampleSheet = "--sample-sheet " + path_sampleTable_bcl2fastq if demultiplexI1 else "",
            OutDir =  fastqDir,
            mask = 0,
            otherOptions = "--create-fastq-for-index-reads --no-lane-splitting",
            sourceFolder_reports = fastqDir + "/Reports",
            sourceFolder_stats   = fastqDir + "/Stats",
            destFolder = bcl2fastqqcDir
        shell:
            """
            bcl2fastq -R {params.inputDir} \
            {params.sampleSheet} \
            -o {params.OutDir} \
            --mask-short-adapter-reads {params.mask} \
            -r {threads} -p {threads} -w {threads} \
            {params.otherOptions} &&
            mkdir -p {params.destFolder} &&
            ln -s {params.sourceFolder_reports} {params.destFolder} &&
            ln -s {params.sourceFolder_stats} {params.destFolder}
            """


    # TODO: Rule not ready
    # Create sample sheet for bcl convert
    # files_bcl_RNA   = sampleTable_ATAC["R1"].tolist() + sampleTable_ATAC["R2"].tolist() + sampleTable_ATAC["I1"].tolist() + sampleTable_ATAC["I2"].tolist()
    # path_sampleTable_bcl =  fastqDir + "/" + os.path.basename(config["RNA"]["barcodes"])
    # # create_bcl_sampleSheet(config["RNA"]["barcodes"], path_sampleTable_bcl, config["RNA"]["bclDir"] + "/RunInfo.xml")
    # rule bcl_convert_RNA:
    #     input:
    #         sampleTable = ancient(path_sampleTable_bcl), # As created anew with every run, make sure the timestamp is ignored and doesnt trigger a rerun
    #         configFile = config["RNA"]["bclDir"] + "/RunInfo.xml"
    #     output:
    #         allSamples = expand("{dir}/{sample}", dir = fastqDir, sample = files_demux_RNA),
    #         I1_read = fastqDir + "/Undetermined_S0_I1_001.fastq.gz",
    #         I2_read = fastqDir + "/Undetermined_S0_I2_001.fastq.gz",
    #         R1_read = fastqDir + "/Undetermined_S0_R1_001.fastq.gz",
    #         R2_read = fastqDir + "/Undetermined_S0_R2_001.fastq.gz"
    #     log: logDir  + "/bcl_convert_RNA.log"
    #     benchmark: benchmarkDir + "/bcl_convert_RNA.benchmark"
    #     message: "Running bcl_convert for RNA modality"
    #     envmodules: "bcl-convert/4.0.3-2el7.x86_64"
    #     threads: 16 # See also profile, can be overwritten there
    #     resources: #  \ #Minimum 64 GB RAM
    #     params:
    #         inputDir = config["RNA"]["bclDir"],
    #         outDir =  fastqDir,
    #         NoLaneSplitting = "true",
    #         sourceFolder = fastqDir + "/Reports",
    #         destFolder = bclConvertqc
    #     shell:
    #         """
    #         bcl-convert \
    #             --bcl-input-directory {params.inputDir} \
    #             --output-directory {params.outDir} \
    #             --force \
    #             --no-lane-splitting {params.NoLaneSplitting} \
    #             --sample-sheet {input.sampleTable} \
    #             --bcl-num-parallel-tiles {threads} \
    #             --bcl-num-conversion-threads {threads} \
    #             --bcl-num-compression-threads {threads} \
    #             --bcl-num-decompression-threads {threads} &&
    #         mkdir -p {params.destFolder} &&
    #         ln -s {params.sourceFolder} {params.destFolder}
    #         """

# Step 2: Join the Scifi and Bead barcodes in one fastq file

def getSampleName_bcl2fastq(cell_type, I1_table_RNA):

    # If no table was provided (no I1 demultiplexing, use the standard naming for bcl2fastq)
    if I1_table_RNA is None:
        return "Undetermined_S0"
    else:
        sampleName = I1_table_RNA.loc[I1_table_RNA["sampleName"] == cell_type, "sampleName_bcl2fastq"].values
        if not len(sampleName) == 1:
             raise ValueError("Expected to find exactly one row for " + cell_type + " in I1 barcode table, but found " + str(len(sampleName)))

        return sampleName[0]


rule joint_barcodes:
    input:
        # I2_read = rules.bcl2fastq.output.I2_read if config["RNA"]["inputType_RNA"] == "bcl" else getFastqForSampleName(sampletable_fastq, sampleName_RNA_fastq, "I2"),
        # R2_read = rules.bcl2fastq.output.R2_read if config["RNA"]["inputType_RNA"] == "bcl" else getFastqForSampleName(sampletable_fastq, sampleName_RNA_fastq, "R2")
        R2_read = lambda wc: fastqDir + "/" + getSampleName_bcl2fastq(wc.cell_type, I1_table_RNA) + "_R2_001.fastq.gz" if config["RNA"]["inputType_RNA"] == "bcl" else getFastqForSampleName(sampletable_fastq, sampleName_RNA_fastq, "R2"),
        I2_read = lambda wc: fastqDir + "/" + getSampleName_bcl2fastq(wc.cell_type, I1_table_RNA) + "_I2_001.fastq.gz" if config["RNA"]["inputType_RNA"] == "bcl" else getFastqForSampleName(sampletable_fastq, sampleName_RNA_fastq, "I2")
    output:
        R2_appended = fastqDir + "/{cell_type}/R2.appended.fastq.gz"
    log: logDir + "/{cell_type}/joint_barcodes.log"
    benchmark: benchmarkDir + "/{cell_type}/joint_barcodes.benchmark"
    message: "Merging fastq I2 and R2 barcode files  for {wildcards.cell_type}"
    threads: 16 # See also profile, can be overwritten there
    singularity: singularity_conda
    params:
    shell:
        # Use process substitution here to avoid unnecessary IO
        """
        paste -d '\\n' <(zcat {input.I2_read}) <(zcat {input.R2_read}) | sed -n 'p;n;n;N;s/\\n//p' | pigz -p{threads} > {output.R2_appended}
        """

# Step 3: Demultiplex based on the Scifi-sample barcode

# Step 3: Demultiplex based on the Scifi-sample barcode
barcodeStart = int(config["RNA"]["dropletBarcode_length"]) + int(config["RNA"]["UMI_length"]) + int(config["RNA"]["spacer_length"]) + 1
nameUnassigned = "undecoded"

if demultiplexProgram == "defastq":
    rule demultiplex_defastq :
        input:
            R1 = lambda wc: fastqDir + "/" + getSampleName_bcl2fastq(wc.cell_type, I1_table_RNA) + "_R1_001.fastq.gz" if config["RNA"]["inputType_RNA"] == "bcl" else getFastqForSampleName(sampletable_fastq, sampleName_RNA_fastq, "R1"),
            R2_appended = rules.joint_barcodes.output.R2_appended,
            sampleSheet = ancient(path_sampleTable_defastq)  # As created anew with every run, make sure the timestamp is ignored and doesnt trigger a rerun
        output:
            allSamples = expand("{dir}/{{cell_type}}/{sampleFiles}", dir = demuxDir, sampleFiles = files_demux_RNA),
            unassigned = expand("{dir}/{{cell_type}}/{nameUnassigned}.{readType}.fastq.gz", dir = demuxDir, nameUnassigned = nameUnassigned, readType = ["R1", "R2"])
        log: logDir + "/{cell_type}/defastq_demultiplex.log"
        benchmark: benchmarkDir + "/{cell_type}/defastq_demultiplex.benchmark"
        message: "Demultiplexing with defastq for files {input.R1} and {input.R2_appended} for {wildcards.cell_type} . Barcode length: " + str(barcodeSampleIndex_length) + ", Barcode start: " + str(barcodeStart)
        threads: 8
        #conda: "je.yml" # no conda environment available yet for this
        singularity: singularity_conda
        params:
            outDir = lambda wc: demuxDir + "/" + wc.cell_type,
            barcodeStart = barcodeStart,
            barcodeLength = barcodeSampleIndex_length,
            barcodePlace = "read2",
            allowedMismatches = 1,
            nameUndetermined = nameUnassigned
        shell:
            """
            defastq \
             --in1 {input.R1} \
             --in2 {input.R2_appended} \
             --barcode_place {params.barcodePlace} \
             --barcode_start {params.barcodeStart} \
             --barcode_length {params.barcodeLength} \
             --undecoded {params.nameUndetermined} \
             --index {input.sampleSheet} \
             --out_folder {params.outDir} \
             --allowed_mismatch {params.allowedMismatches} \
             --thread {threads}
            """
else:
    rule je_demultiplex:
        input:
            R1 = lambda wc: fastqDir + "/" + getSampleName_bcl2fastq(wc.cell_type, I1_table_RNA) + "_R1_001.fastq.gz" if config["RNA"]["inputType_RNA"] == "bcl" else getFastqForSampleName(sampletable_fastq, sampleName_RNA_fastq, "R1"),
            R2_appended = rules.joint_barcodes.output.R2_appended,
            sampleSheet = ancient(path_sampleTable_je)  # As created anew with every run, make sure the timestamp is ignored and doesnt trigger a rerun
        output:
            allSamples = expand("{dir}/{{cell_type}}/{sampleFiles}", dir = demuxDir, sampleFiles = files_demux_RNA),
            R1_unassignedFile = demuxDir + "/{cell_type}/unassigned_1.fastq.gz",
            R2_unassignedFile = demuxDir + "/{cell_type}/unassigned_2.fastq.gz"
        log: logDir + "/{cell_type}/je_demultiplex.log"
        benchmark: benchmarkDir + "/{cell_type}/je_demultiplex.benchmark"
        message: "Demultiplexing with je for {input.R1_read} and {input.R2_appended} for {wildcards.cell_type} "
        envmodules: "je/2.0.2.RC-Java"
        singularity: singularity_conda
        conda: "../envs/je.yaml"
        threads: 1  # See also profile, can be overwritten there
        params:
            demuxDir = lambda wc: demuxDir + "/" + {wc.cell_type},
            BPOS = "READ_2",
            BM = "READ_2",
            MM = 2,
            CLIP_BARCODE = False,
            KEEP_UNASSIGNED_READ = True,
            FORCE = True
        shell:
            """
            je demultiplex \
            F1={input.R1} \
            F2={input.R2_appended} \
            BF={input.sampleSheet} \
            BPOS={params.BPOS} \
            BM={params.BM} \
            MM={params.MM} \
            CLIP_BARCODE={params.CLIP_BARCODE} \
            KEEP_UNASSIGNED_READ={params.KEEP_UNASSIGNED_READ} \
            UNASSIGNED_FILE_NAME_1={output.R1_unassignedFile} \
            UNASSIGNED_FILE_NAME_2={output.R2_unassignedFile} \
            FORCE={params.FORCE} \
            O={params.demuxDir} >{log} 2>&1
            """



# Rule fastp: Quality profiling
rule fastp_RNA:
    input:
        sample=expand("{dir}/{{cell_type}}/{{sample}}{suffix}", dir = demuxDir, suffix = [readDelim + "R1.fastq.gz", readDelim + "R2.fastq.gz"]) # Only R1 and R2 here, last index is not included
    output:
        html= fastpDir + "/{cell_type}/{sample}.fastp.html",
        json= fastpDir + "/{cell_type}/{sample}.fastp.json"
    log: logDir  + "/{cell_type}/fastp/pe_wo_trimming/{sample}.log"
    benchmark: benchmarkDir + "/{cell_type}/fastp/pe_wo_trimming/{sample}.benchmark"
    message: "Run fastp for {wildcards.cell_type} and sample {wildcards.sample}"
    params:
        extra="--reads_to_process 100000000"
    threads: 8 # See also profile, can be overwritten there
    singularity: singularity_conda
    wrapper:
        "v2.6.0/bio/fastp"

# Rule fastp: Quality profiling
rule fastqc_RNA:
    input:
        sample=expand("{dir}/{{cell_type}}/{{sample}}{readDelim}{{read}}.fastq.gz", dir = demuxDir, readDelim = readDelim)
    output:
        html = fastqcDir + "/{cell_type}/{sample}_{read}.html",
        zip  = fastqcDir + "/{cell_type}/{sample}_{read}_fastqc.zip"
    log: logDir  + "/{cell_type}/fastqc/{sample}_{read}.log"
    benchmark: benchmarkDir + "/{cell_type}/fastqc/{sample}_{read}.benchmark"
    message: "Run fastqc for {wildcards.cell_type} and sample {wildcards.sample} and {wildcards.read}"
    params:
        extra = "--quiet"
    threads: 1 # See also profile, can be overwritten there
    singularity: singularity_conda
    wrapper:
        "v2.6.0/bio/fastqc"

# Rule STARsolo: Alignment and feature counting

#Alternative parameters

        #BCstart = 1,
        #BClen = 16,
        #UMIstart = 16 + 1,
        #UMIlen = 10,
        #barcodeReadLength = 37,

rule STARsolo:
    input:
        R1_R2 =  rules.fastp_RNA.input,
        whiteListFile = config["general"]["whiteList"],
        indexDir = config["RNA"]["STAR_index"]
    output:
        bamfile  = STARDir + "/{cell_type}/{sample}/Aligned.sortedByCoord.out.bam",
        features = STARDir + "/{cell_type}/{sample}/Solo.out/" + config["RNA"]["countQuantificationType"] + "/raw/features.tsv",
        barcode  = STARDir + "/{cell_type}/{sample}/Solo.out/" + config["RNA"]["countQuantificationType"] + "/raw/barcodes.tsv",
        matrix   = STARDir + "/{cell_type}/{sample}/Solo.out/" + config["RNA"]["countQuantificationType"] + "/raw/matrix.mtx",
        summary  = STARDir + "/{cell_type}/{sample}/Solo.out/" + config["RNA"]["countQuantificationType"] + "/Summary.csv",
        logfile =  STARDir + "/{cell_type}/{sample}/Log.final.out"
    log: logDir + "/{cell_type}/STARsolo/{sample}.log"
    benchmark: benchmarkDir + "/{cell_type}/STARsolo/{sample}.benchmark"
    message: "Aligning sample {wildcards.sample} for {wildcards.cell_type} with STAR..."
    envmodules: "STAR/2.7.11a-GCC-12.3.0"
    singularity: singularity_conda
    conda: "../envs/star.yaml"
    threads: 16 # See also profile, can be overwritten there
    params:
        ulimitMax = 10000,
        type = 'CB_UMI_Simple',
        cbFilter = '1MM_multi_Nbase_pseudocounts',
        BCstart = 1,
        BClen = int(config["RNA"]["dropletBarcode_length"]),
        UMIstart = int(config["RNA"]["dropletBarcode_length"]) + int(config["RNA"]["spacer_length"]) + 1, # TODO check
        UMIlen = config["RNA"]["UMI_length"],
        barcodeReadLength = "barcodeReadLength",
        filter = 'EmptyDrops_CR',
        featureQuantification = config["RNA"]["countQuantificationType"],
        UMIfiltering = 'MultiGeneUMI_CR',
        filterScoreMin = 30,
        dedup = '1MM_CR',
        multiMapper = "EM",
        clip3pAdapterSeq = "AAAAAAAA",
        outDir  = lambda wc: STARDir + '/' + wc.sample + "/"
        #tempDir = lambda wc: config["Performance"]["STAR_tempDir"] + '/' + wc.sample,

    shell:
        """
        ulimit -n {params.ulimitMax}  &&
        if [ -z "$TMPDIR" ]
            then
               STAR_TMPDIR_STR=""
            else
              STAR_TMPDIR_STR="--outTmpDir $TMPDIR/STAR"
              chmod 777 $TMPDIR
            fi &&
        mkdir -p {params.outDir} &&
        STAR \
          $STAR_TMPDIR_STR \
        --runThreadN {threads} \
        --genomeDir {input.indexDir} \
        --readFilesIn {input.R1_R2} \
        --soloCBwhitelist {input.whiteListFile} \
        --soloType {params.type} \
        --soloCBmatchWLtype {params.cbFilter} \
        --soloCBstart {params.BCstart} \
        --soloCBlen {params.BClen} \
        --soloUMIstart {params.UMIstart} \
        --soloBarcodeReadLength {params.barcodeReadLength} \
        --soloUMIlen {params.UMIlen} \
        --soloUMIfiltering {params.UMIfiltering} \
        --soloUMIdedup {params.dedup} \
        --soloCellFilter {params.filter} \
        --soloFeatures {params.featureQuantification} \
        --outFilterScoreMin {params.filterScoreMin} \
        --outFileNamePrefix {params.outDir} \
        --readFilesCommand zcat \
        --outSAMtype BAM SortedByCoordinate \
        --clip3pAdapterSeq {params.clip3pAdapterSeq} \
        --soloMultiMappers {params.multiMapper} \
        --quantMode GeneCounts
        """


rule kneeplot_cell_identification:
    input:
        features = expand('{dir}/{{cell_type}}/{sample}/Solo.out/' + config["RNA"]["countQuantificationType"] + "/raw/features.tsv", dir = STARDir, sample = allSamplesUnique_RNA),
        barcode  = expand('{dir}/{{cell_type}}/{sample}/Solo.out/' + config["RNA"]["countQuantificationType"] + "/raw/barcodes.tsv",  dir = STARDir, sample = allSamplesUnique_RNA),
        matrix   = expand('{dir}/{{cell_type}}/{sample}/Solo.out/' + config["RNA"]["countQuantificationType"] + "/raw/matrix.mtx",   dir = STARDir, sample = allSamplesUnique_RNA)
    output:
        dataframe = kneeplotDir + "/{cell_type}/merged_dataframe.qs",
        kneeplot  = kneeplotDir + "/{cell_type}/kneeplot.pdf",
        matrix_list  = kneeplotDir + "/{cell_type}/matrix_list.qs"
    benchmark: benchmarkDir + "/{cell_type}/kneeplot_cell_identification.benchmark"
    envmodules: "R-bundle-Bioconductor/3.16-foss-2022b-R-4.2.2"
    singularity: singularity_R
    threads: 16 # See also profile, can be overwritten there
    params:
        sampleNames = allSamplesUnique_RNA
    shell:
        """
        Rscript scripts/RNA/kneeplot.R \
         --features {input.features} \
         --barcode {input.barcode} \
         --matrix {input.matrix} \
         --sampleNames {params.sampleNames} \
         --output {output.kneeplot} \
         --dataframe {output.dataframe} \
         --list {output.matrix_list} \
         --cores {threads}
        """

rule heatmap_STARsolo_parce:
    input:
        logfile = expand('{dir}/{{cell_type}}/{sample}/Log.final.out', dir = STARDir, sample = allSamplesUnique_RNA),
        summary   = expand('{dir}/{{cell_type}}/{sample}/Solo.out/' + config["RNA"]["countQuantificationType"] + "/Summary.csv", dir = STARDir, sample = allSamplesUnique_RNA)
    output:
        heatmap  = heatmapDir + "/{cell_type}/heatmap.pdf",
        dataframe = heatmapDir + "/{cell_type}/dataframe.qs",
    benchmark: benchmarkDir + "/{cell_type}/heatmap_cell_identification.benchmark"
    envmodules: "R-bundle-Bioconductor/3.16-foss-2022b-R-4.2.2"
    singularity: singularity_R
    threads: 4 # See also profile, can be overwritten there
    params:
        sampleNames = allSamplesUnique_RNA,
        STARDir  = STARDir,
        quantType = config["RNA"]["countQuantificationType"]
    shell:
        """
        Rscript scripts/RNA/heatmap.R \
         --STARDir {params.STARDir} \
         --logfile {input.logfile} \
         --summaryfile {input.summary} \
         --sampleNames {params.sampleNames} \
         --output {output.heatmap} \
         --dataframe {output.dataframe} \
         --quantType {params.quantType} \
         --cores {threads}
        """
