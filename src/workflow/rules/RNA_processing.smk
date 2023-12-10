#############
# FUNCTIONS #
#############

def readAndCheck_sampleTable_RNA(file_sampleTable):
    """ TODO describe"""
    samples = pandas.read_table(file_sampleTable, header = None)
    # Rename first 2 columns
    samples = samples.rename({0: 'sampleName', 1: 'barcode'}, axis='columns').set_index("sampleName", drop=False)
    return samples

def getFastqForSampleName(sampleTable_RNA, sampleName, readType):
    """text"""
    inputFile = []

    # Return either the R1, R2, I2 or I2 file
    inputFile.append(numpy.asarray(sampleTable_RNA.loc[sampleTable_RNA["sampleName"] == sampleName, readType]))
    return inputFile

####################
#RNA PREPROCESSING #
####################

sampleTable_RNA = readAndCheck_sampleTable_RNA(config["RNA"]["barcodes"])

allSamplesUnique_RNA = sampleTable_RNA["sampleName"].tolist()

# Take original 2-column sample sheet table and extend to 4 columns to fix filenames and make it compatible with je-demultiplex
suffixes = ["_R1.fastq.gz", "_R2.fastq.gz", "_I1.fastq.gz", "_I2.fastq.gz"]


sampleTable_RNA["R1"] = sampleTable_RNA["sampleName"] + suffixes[0]
sampleTable_RNA["R2"] = sampleTable_RNA["sampleName"] + suffixes[1]
sampleTable_RNA["I1"] = sampleTable_RNA["sampleName"] + suffixes[2]
sampleTable_RNA["I2"] = sampleTable_RNA["sampleName"] + suffixes[3]

files_demux_RNA = sampleTable_RNA["R1"].tolist() + sampleTable_RNA["R2"].tolist()

path_sampleTable_mod =  fastqDir + "/" + os.path.basename(config["RNA"]["barcodes"])


if not os.path.exists(os.path.dirname(path_sampleTable_mod)):
    os.makedirs(os.path.dirname(path_sampleTable_mod))

# Save table to be used as input for je demultiplex
sampleTable_RNA_je = sampleTable_RNA[['sampleName', 'barcode', 'R1', 'R2']]
sampleTable_RNA_je.to_csv(path_sampleTable_mod, sep='\t', index=False, header=False)


# Delete STAR temp directory before starting (STAR errors out otherwise if it already exists)
if os.path.exists(config["Performance"]["STAR_tempDir"]):
    shutil.rmtree(config["Performance"]["STAR_tempDir"])

path = Path(config["Performance"]["STAR_tempDir"])
path.mkdir(parents=True, exist_ok=True)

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
        # see /scratch/pefstath/BM_Atlas/bcl2fastq_out/230708_VH00558_369_AAAWL7GHV
            I1_read = fastqDir + "/Undetermined_S0_I1_001.fastq.gz",
            I2_read = fastqDir + "/Undetermined_S0_I2_001.fastq.gz",
            R1_read = fastqDir + "/Undetermined_S0_R1_001.fastq.gz",
            R2_read = fastqDir + "/Undetermined_S0_R2_001.fastq.gz"
        log: logDir + "/bcl2fastq.log"
        benchmark: benchmarkDir + "/bcl2fastq.benchmark"
        message: "Running bcl2fastq for RNA modality"
        envmodules: "bcl2fastq2/2.20.0-GCC-11.2.0"
        conda: "../envs/bcl2fastq.yaml"
        threads: 16 # See also profile, can be overwritten there
        params:
            inputDir = config["RNA"]["bclDir"],
            OutDir =  fastqDir,
            mask = 0,
            otherOptions = "--create-fastq-for-index-reads --no-lane-splitting",
            sourceFolder_reports = fastqDir + "/Reports",
            sourceFolder_stats   = fastqDir + "/Stats",
            destFolder = bcl2fastqqcDir
        shell:
            """
            bcl2fastq -R {params.inputDir} \
            -o {params.OutDir} \
            --mask-short-adapter-reads {params.mask} \
            -r {threads} -p {threads} -w {threads} \
            {params.otherOptions} &&
            ln -s {params.sourceFolder_reports} {params.destFolder} &&
            ln -s {params.sourceFolder_stats} {params.destFolder}
            """

# Step 2: Join the Scifi and Bead barcodes in one fastq file
# Use process substitution here to avoid unnecessary IO
rule joint_barcodes:
    input:
        I2_read = rules.bcl2fastq.output.I2_read if config["RNA"]["inputType_RNA"] == "bcl" else lambda wc: getFastqForSampleName(sampleTable_RNA, wc.sample, "I2"),
        R2_read = rules.bcl2fastq.output.R2_read if config["RNA"]["inputType_RNA"] == "bcl" else lambda wc: getFastqForSampleName(sampleTable_RNA, wc.sample, "R2")
    output:
        R2_appended = fastqDir + "/R2.appended.fastq.gz"
    log: logDir + "/joint_barcodes.log"
    benchmark: benchmarkDir + "/joint_barcodes.benchmark"
    message: "Merging fastq I2 and R2 barcode files"
    threads: 16 # See also profile, can be overwritten there
    params:
    shell:
        """
        paste -d '\\n' <(zcat {input.I2_read}) <(zcat {input.R2_read}) | sed -n 'p;n;n;N;s/\\n//p' | pigz -p{threads} > {output.R2_appended}
        """

# Step 3: Demultiplex based on the Scifi-sample barcode

rule je_demultiplex:
    input:
        R1_read = rules.bcl2fastq.output.R1_read if config["RNA"]["inputType_RNA"] == "bcl" else lambda wc: getFastqForSampleName(sampleTable_RNA, wc.sample, "R1"),
        R2_appended = rules.joint_barcodes.output.R2_appended,
        sampleSheet = ancient(path_sampleTable_mod)  # As created anew with every run, make sure the timestamp is ignored and doesnt trigger a rerun
    output:
        allSamples = expand("{dir}/{sampleFiles}", dir = demuxDir, sampleFiles = files_demux_RNA),
        R1_unassignedFile = demuxDir + "/unassigned_1.fastq.gz",
        R2_unassignedFile = demuxDir + "/unassigned_2.fastq.gz"
    log: logDir + "/je_demultiplex.log"
    benchmark: benchmarkDir + "/je_demultiplex.benchmark"
    message: "Demultiplexing with je for {input.R1_read} and {input.R2_appended}"
    envmodules: "je/2.0.2.RC-Java"
    conda: "../envs/je.yaml"
    threads: 1  # See also profile, can be overwritten there
    params:
        demuxDir = demuxDir,
        BPOS = "READ_2",
        BM = "READ_2",
        MM = 2,
        CLIP_BARCODE = False,
        KEEP_UNASSIGNED_READ = True,
        FORCE = True
    shell:
        """
        je demultiplex \
        F1={input.R1_read} \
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
        sample=expand("{dir}/{{sample}}{suffix}", dir = demuxDir, suffix = suffixes[0:2]) # Only R1 and R2 here, last index is not included
    output:
        html= fastpDir + "/{sample}.fastp.html",
        json= fastpDir + "/{sample}.fastp.json"
    log: logDir  + "/fastp/pe_wo_trimming/{sample}.log"
    benchmark: benchmarkDir + "/fastp/pe_wo_trimming/{sample}.benchmark"
    message: "Run fastp for sample {wildcards.sample}"
    params:
        extra="--reads_to_process 100000000"
    threads: 8 # See also profile, can be overwritten there
    wrapper:
        "v2.6.0/bio/fastp"

# Rule fastp: Quality profiling
rule fastqc_RNA:
    input:
        sample=expand("{dir}/{{sample}}_{{read}}.fastq.gz", dir = demuxDir)
    output:
        html = fastqcDir + "/{sample}_{read}.html",
        zip  = fastqcDir + "/{sample}_{read}_fastqc.zip"
    log: logDir  + "/fastqc/{sample}_{read}.log"
    benchmark: benchmarkDir + "/fastqc/{sample}_{read}.benchmark"
    params:
        extra = "--quiet"
    threads: 1 # See also profile, can be overwritten there
    wrapper:
        "v2.6.0/bio/fastqc"

# Rule STARsolo: Alignment and feature counting
rule STARsolo:
    input:
        R1_R2 =  rules.fastp_RNA.input,
        whiteListFile = config["general"]["whiteList"],
        indexDir = config["RNA"]["STAR_index"]
    output:
        bamfile  = STARDir + "/{sample}/Aligned.sortedByCoord.out.bam",
        features = STARDir + "/{sample}/Solo.out/" + config["RNA"]["countQuantificationType"] + "/raw/features.tsv",
        barcode  = STARDir + "/{sample}/Solo.out/" + config["RNA"]["countQuantificationType"] + "/raw/barcodes.tsv",
        matrix   = STARDir + "/{sample}/Solo.out/" + config["RNA"]["countQuantificationType"] + "/raw/matrix.mtx"
    log: logDir + "/STARsolo/{sample}.log"
    benchmark: benchmarkDir + "/STARsolo/{sample}.benchmark"
    message: "Aligning sample {wildcards.sample} with STAR..."
    envmodules: "STAR/2.7.11a-GCC-12.3.0"
    conda: "../envs/star.yaml"
    threads: 16 # See also profile, can be overwritten there

    params:
        ulimitMax = 10000,
        type = 'CB_UMI_Simple',
        cbFilter = '1MM_multi_Nbase_pseudocounts',
        BCstart = 1,
        BClen = 16,
        UMIstart = 17,
        UMIlen = 10,
        barcodeReadLength = 37,
        filter = 'None',
        featureQuantification = config["RNA"]["countQuantificationType"],
        UMIfiltering = 'MultiGeneUMI_CR',
        filterScoreMin = 30,
        dedup = '1MM_CR',
        multiMapper = "EM",
        clip3pAdapterSeq = "AAAAAAAA",
        outDir  = lambda wc: STARDir + '/' + wc.sample + "/",
        tempDir = lambda wc: config["Performance"]["STAR_tempDir"] + '/' + wc.sample,

    shell:
        """
        ulimit -n {params.ulimitMax}  &&
        if [ -z "${{TMPDIR:-}}" ]
            then
               STAR_TMPDIR_STR=""
            else
              STAR_TMPDIR_STR="--outTmpDir {params.tempDir}"
              rm -rf {params.tempDir}
            fi &&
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
        features = expand('{dir}/{sample}/Solo.out/' + config["RNA"]["countQuantificationType"] + "/raw/features.tsv", dir = STARDir, sample = allSamplesUnique_RNA),
        barcode  = expand('{dir}/{sample}/Solo.out/' + config["RNA"]["countQuantificationType"] + "/raw/barcodes.tsv",  dir = STARDir, sample = allSamplesUnique_RNA),
        matrix   = expand('{dir}/{sample}/Solo.out/' + config["RNA"]["countQuantificationType"] + "/raw/matrix.mtx",   dir = STARDir, sample = allSamplesUnique_RNA)
    output:
        dataframe = kneeplotDir + "/merged_dataframe.qs",
        kneeplot  = kneeplotDir + "/kneeplot.pdf"
    benchmark: benchmarkDir + "/kneeplot_cell_identification.benchmark"
    envmodules: "R-bundle-Bioconductor/3.16-foss-2022b-R-4.2.2"
    threads: 4 # See also profile, can be overwritten there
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
         --cores {threads}
        """
