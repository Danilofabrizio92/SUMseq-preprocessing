
#############
# FUNCTIONS #
#############

def readAndCheck_sampleTable_ATAC(file_sampleTable):
    samples = pandas.read_table(file_sampleTable, header=None)
    samples.columns = ['sampleName', 'barcodes']
    return samples

# Check https://support-docs.illumina.com/SW/DRAGEN_v41/Content/SW/DRAGEN/SampleSheet.htm?Highlight=sampleSheet for right format
def create_bcl_sampleSheet(sampleSheet_simple, sampleSheet_bcl):
    """Create a sample sheet as required by bcl-convert based on a simplified user format with just sample names and barcode"""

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
        file.write("OverrideCycles,Y55;I11;U16;Y55\n")
        file.write(",\n")
        file.write("[BCLConvert_Data],\n")
        file.write("Sample_ID,index\n")

        for value in samples["combined"]:
                file.write(str(value) + '\n')



#####################
# ATAC PREPROCESSING #
#####################
sampleTable_ATAC = readAndCheck_sampleTable_ATAC(config["ATAC"]["barcodes"])

# Create a modified verison of the original sample names that include the "S_" suffix (bcl-convert has this suffix for each sample)

sampleTable_ATAC["S_index"] = sampleTable_ATAC.reset_index().index + 1
sampleTable_ATAC["sampleName_mod"] = sampleTable_ATAC["sampleName"] + "_S" + sampleTable_ATAC["S_index"].astype(str)

suffixes_ATAC = ["_R1_001.fastq.gz", "_R2_001.fastq.gz", "_I1_001.fastq.gz", "_I2_001.fastq.gz"]

sampleTable_ATAC["R1"] = sampleTable_ATAC["sampleName_mod"] + suffixes_ATAC[0]
sampleTable_ATAC["R2"] = sampleTable_ATAC["sampleName_mod"] + suffixes_ATAC[1]
sampleTable_ATAC["I1"] = sampleTable_ATAC["sampleName_mod"] + suffixes_ATAC[2]
sampleTable_ATAC["I2"] = sampleTable_ATAC["sampleName_mod"] + suffixes_ATAC[3]

allSamplesUnique_ATAC_orig = sampleTable_ATAC["sampleName"].tolist()
allSamplesUnique_ATAC = sampleTable_ATAC["sampleName_mod"].tolist()


files_demux_ATAC = sampleTable_ATAC["R1"].tolist() + sampleTable_ATAC["R2"].tolist() + sampleTable_ATAC["I1"].tolist() + sampleTable_ATAC["I2"].tolist()

# Modify the original barcodes file and make it compatible with bcl-convert
path_sampleTable_mod =  demuxDir_ATAC + "/" + os.path.basename(config["ATAC"]["barcodes"])
create_bcl_sampleSheet(config["ATAC"]["barcodes"], path_sampleTable_mod)



if config["ATAC"]["inputType_ATAC"] == "bcl":
    rule bcl_convert:
        input:
            sampleTable = ancient(path_sampleTable_mod), # As created anew with every run, make sure the timestamp is ignored and doesnt trigger a rerun
            configFile = config["ATAC"]["bclDir"] + "/RunInfo.xml"
        output:
            allSamples = expand("{dir}/{sample}", dir = demuxDir_ATAC, sample = files_demux_ATAC),
            I1_read = demuxDir_ATAC + "/Undetermined_S0_I1_001.fastq.gz",
            I2_read = demuxDir_ATAC + "/Undetermined_S0_I2_001.fastq.gz",
            R1_read = demuxDir_ATAC + "/Undetermined_S0_R1_001.fastq.gz",
            R2_read = demuxDir_ATAC + "/Undetermined_S0_R2_001.fastq.gz"
        log: logDir_ATAC  + "/bcl_convert.log"
        benchmark: benchmarkDir_ATAC + "/bcl_convert.benchmark"
        message: "Running bcl_convert for ATAC modality"
        envmodules: "bcl-convert/4.0.3-2el7.x86_64"
        threads: 16 # See also profile, can be overwritten there
        resources: #  \ #Minimum 64 GB RAM
        params:
            inputDir = config["ATAC"]["bclDir"],
            outDir =  demuxDir_ATAC,
            NoLaneSplitting = "true",
            sourceFolder = demuxDir_ATAC + "/Reports",
            destFolder = bclConvertqc_ATAC
        shell:
            """
            bcl-convert \
                --bcl-input-directory {params.inputDir} \
                --output-directory {params.outDir} \
                --force \
                --no-lane-splitting {params.NoLaneSplitting} \
                --sample-sheet {input.sampleTable} \
                --bcl-num-parallel-tiles {threads} \
                --bcl-num-conversion-threads {threads} \
                --bcl-num-compression-threads {threads} \
                --bcl-num-decompression-threads {threads} &&
            ln -s {params.sourceFolder} {params.destFolder}
            """


rule fastp_ATAC:
    input:
        #rules.bcl_convert.output.allSamples
        sample=expand("{dir}/{{sample}}_{suffix}.fastq.gz", dir = demuxDir_ATAC, suffix = ["R1_001", "R2_001"])
    output:
        html= fastpDir_ATAC + "/{sample}.fastp.html",
        json= fastpDir_ATAC + "/{sample}.fastp.json"
    log: logDir_ATAC  + "/fastp/pe_wo_trimming/{sample}.log"
    benchmark: benchmarkDir_ATAC + "/fastp/pe_wo_trimming/{sample}.benchmark"
    message: "Run fastp for sample {wildcards.sample}"
    params:
       extra="--reads_to_process 100000000"
    threads: 8 # See also profile, can be overwritten there
    wrapper:
        "v2.6.0/bio/fastp"

# Rule fastp: Quality profiling
rule fastqc_ATAC:
    input:
        sample=expand("{dir}/{{sample}}_{{read}}.fastq.gz", dir = demuxDir_ATAC)
    output:
        html = fastqcDir_ATAC + "/{sample}_{read}.html",
        zip  = fastqcDir_ATAC + "/{sample}_{read}_fastqc.zip"
    log: logDir_ATAC  + "/fastqc/{sample}_{read}.log"
    benchmark: benchmarkDir_ATAC + "/fastqc/{sample}_{read}.benchmark"
    params:
        extra = "--quiet"
    threads: 1 # See also profile, can be overwritten there
    wrapper:
        "v2.6.0/bio/fastqc"


rule chromap:
    input:
        cellBarcode = demuxDir_ATAC + '/{sample}_I2_001.fastq.gz',
        R1 =          demuxDir_ATAC + '/{sample}_R1_001.fastq.gz',
        R2 =          demuxDir_ATAC + '/{sample}_R2_001.fastq.gz',
        whiteListFile = config["general"]["whiteList"],
        genomeFasta = config["general"]["genomeFasta"],
        chromapIndex = config["ATAC"]["chromapIndex"]
    output:
        bed = temp(fragmentDir_ATAC  + '/{sample}_fragments.bed')
    message: "Generating fragment file for sample {wildcards.sample} with Chromap..."
    threads: 16 # See also profile, can be overwritten there
    conda: "../envs/chromap.yaml"
    log:  logDir_ATAC + "/chromap/{sample}.log"
    benchmark: benchmarkDir_ATAC + "/chromap/{sample}.benchmark"
    params:
        bcErrorThreshold = "2",
        preset = "atac"
    shell:
        """
        chromap \
        --preset {params.preset} \
        -x {input.chromapIndex} \
        -r {input.genomeFasta} \
        -1 {input.R1} \
        -2 {input.R2} \
        -o {output.bed} \
        -b {input.cellBarcode} \
        --barcode-whitelist {input.whiteListFile} \
        --bc-error-threshold {params.bcErrorThreshold} \
        -t {threads}
        """

rule indexFragmentFiles:
    input:
        bed = rules.chromap.output.bed
    output:
        gz    = fragmentDir_ATAC  + '/{sample}_fragments.bed.gz',
        index = fragmentDir_ATAC  + '/{sample}_fragments.bed.gz.tbi'
    message: "Index fragment files"
    threads: 16 # See also profile, can be overwritten there
    log:  logDir_ATAC + "/indexFragmentFiles/{sample}.log"
    benchmark: benchmarkDir_ATAC + "/indexFragmentFiles/{sample}.benchmark"
    envmodules: "HTSlib/1.18-GCC-12.3.0" # for bgzip
    conda: "../envs/htslib.yaml"
    params:
    shell:
        """
        bgzip --keep -@ {threads} --force {input.bed} > {output.gz} &&
        tabix -p bed --force {output.gz}
        """

# Mikaels original version, let's keep this here for now in case we need to revert back
# rule mergeFragmentFiles:
#     input:
#         bed  = expand('{dir}/{sample}_fragments.bed', dir = fragmentDir_ATAC, sample = allSamplesUnique_ATAC)
#     output:
#         bed  = fragmentDir_ATAC  + '/allSamples_fragments.merged.bed'
#     message: "Merged fragment file for all samples"
#     threads: 16
#     log:  logDir_ATAC + "/mergeFragmentFiles.log"
#     params:
#     shell:
#         """
#         Rscript scripts/ATAC/mergeFragmentFiles.R \
#          --input {input.bed} \
#          --output {output.bed} \
#          --threads {threads}
#         """

# I transformed Mikaels R solution to a pure shell version, simpler and hopefully also quicker / less memory consuming
rule mergeFragmentFiles:
    input:
        bed      = expand('{dir}/{sample}_fragments.bed', dir = fragmentDir_ATAC, sample = allSamplesUnique_ATAC)
    output:
        bed      = fragmentDir_ATAC  + '/allSamples_fragments.merged.s.bed.gz',
        bedIndex = fragmentDir_ATAC  + '/allSamples_fragments.merged.s.bed.gz.tbi'
    message: "Processing fragment files and concatanate them"
    threads: 16 # See also profile, can be overwritten there
    log:  logDir_ATAC + "/processFragmentFiles.log"
    benchmark: benchmarkDir_ATAC + "/processFragmentFiles.benchmark"
    envmodules: "HTSlib/1.18-GCC-12.3.0" # for bgzip
    conda: "../envs/htslib.yaml"
    params: tempDir = fragmentDir_ATAC
    shell:
        """
        awk -v OFS='\\t' '{{print $1, $2, $3, $4"_"FILENAME, $5}}' {input.bed} | sort --temporary-directory {params.tempDir} --parallel {threads} -k 1,1 -k2,2n | bgzip -@ {threads} > {output.bed} &&
        tabix -p bed --force {output.bed}
        """

minFrags_ArchR = 500

# general ArchR object generation
rule create_ArchR_project:
    input:
        mergedFragmentFile = rules.mergeFragmentFiles.output.bed,
        fragmentFiles = expand('{dir}/{sample}_fragments.bed.gz', dir = fragmentDir_ATAC, sample = allSamplesUnique_ATAC)
    output:
        arrowFiles = expand('{dir}/{sample}.arrow', dir = ArchRDir_ATAC + "/ArrowFiles", sample = allSamplesUnique_ATAC),
        # The following redundant array files from the original folder can be deleted here as they are copied to the ArchR project folder in the script
        arrowFilesTemp = temp(expand('{dir}/{sample}.arrow', dir = ArchRDir_ATAC, sample = allSamplesUnique_ATAC)),
        ArchR__object = ArchRDir_ATAC + "/ArchRProject.minFrags" + str(minFrags_ArchR) + ".qs"
    log:  logDir_ATAC + "/create_ArchR_project.log"
    benchmark: benchmarkDir_ATAC + "/create_ArchR_project.benchmark"
    envmodules: "R-bundle-Bioconductor/3.16-foss-2022b-R-4.2.2"
    threads: 1 # See also profile, can be overwritten there
    params:
        genome = config["general"]["genome"],
        minFrags = minFrags_ArchR,
        sampleNames = allSamplesUnique_ATAC,
        other = "", # "--useMergedFragmentFile",
        outputFolder = ArchRDir_ATAC,
        sourceFolder = ArchRDir_ATAC + "/QualityControl",
        destFolder = ArchRQCDir_ATAC
    shell:
        """
        HDF5_USE_FILE_LOCKING=FALSE RHDF5_USE_FILE_LOCKING=FALSE Rscript scripts/ATAC/createArchR.R \
         --inputMerged {input.mergedFragmentFile} \
         --input {input.fragmentFiles} \
         --sampleNames {params.sampleNames} \
         --outputDir {params.outputFolder} \
         --log {log} \
         --genome {params.genome} \
         --minFrags {params.minFrags} \
         {params.other} \
         --threads {threads} &&
         ln -s {params.sourceFolder} {params.destFolder}
        """
