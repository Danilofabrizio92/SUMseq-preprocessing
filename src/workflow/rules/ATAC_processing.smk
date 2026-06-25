if config["general"]["processATAC"]:
    #############
    # FUNCTIONS #
    #############

    def check_fastq_input (dir_fastq, file_sampleTable, file_suffix):

        sampletable_fastq = read_fastq_sampleTable(config["ATAC"]["fastq_sampleTable"], "../schemas/samples.fastq.ATAC.schema.yaml")

        # 1. Collect all unique sample names
        allSampleNamesUnique = sampletable_fastq["sampleName"].tolist()

        # 2. For each of them, check whether I2, R1 and R2 are present
        for sample in allSampleNamesUnique:

            for read in ["_R1", "_R2", "_I2"]:
                filenameCur = dir_fastq + "/" + sample + read + file_suffix + ".fastq.gz"
                if not os.path.isfile(filenameCur):
                    raise AssertionError("File " + filenameCur + " for sample " + sample + " is missing but required for ATAC processing.")

        print("Successfully parsed and checked input files for the following specified samples: " +  ', '.join(allSampleNamesUnique))

        return allSampleNamesUnique

    def readAndCheck_sampleTable(file_sampleTable, file_schema):

        print("Reading file " + file_sampleTable)
        samples = pandas.read_table(file_sampleTable, header=None)

        samples = samples.rename({0: 'sampleName', 1: 'barcode'}, axis='columns') #.set_index("sampleName", drop=False)
        validate(samples, file_schema)

        # Check whether all barcodes have the same length
        lengths = samples["barcode"].str.len()

        if not lengths.nunique() == 1:
             raise ValueError("The length of the sample index has to be identical for all samples. Check the ATAC barcodes file.")

        sampleIndex_length = lengths.unique()[0]
        print(" The sample indexes have a length of " + str(sampleIndex_length) + " bp.")

        # Create a modified version of the original sample names that include the "S_" suffix (bcl-convert has this suffix for each sample)

        samples["S_index"] = samples.reset_index().index + 1

        samples["sampleName_mod"] = samples["sampleName"] + "_S" + samples["S_index"].astype(str)

        suffixes = ["_R1_001.fastq.gz", "_R2_001.fastq.gz", "_I1_001.fastq.gz", "_I2_001.fastq.gz"]

        samples["R1"] = samples["sampleName_mod"] + suffixes[0]
        samples["R2"] = samples["sampleName_mod"] + suffixes[1]
        samples["I1"] = samples["sampleName_mod"] + suffixes[2]
        samples["I2"] = samples["sampleName_mod"] + suffixes[3]


        return samples


    #####################
    # ATAC PREPROCESSING #
    #####################

    downloadChromapIndex = False
    chromapURL = ""
    if len(config["ATAC"]["chromapIndex"]) == 0:
        downloadChromapIndex = True
        chromapURL = "s3.embl.de/zaugg-web/SUMseq/resources/" + config["general"]["genome"] + "/Chromap/index"

    if downloadChromapIndex:
        rule downloadChromapIndex:
            input:
                HTTPRemoteProvider().remote(chromapURL, keep_local=True)
            output:
                index = resourcesDir_ATAC + "/Chromap/index",
            log: logDir_ATAC  + "/downloadChromapIndex.log"
            benchmark: benchmarkDir_ATAC + "/downloadChromapIndex.benchmark"
            message: "Downloading Chromap index from " + chromapURL
            threads: 1 # See also profile, can be overwritten there
            shell: """cp {input} {output.index}"""

    downloadGenomeFasta = False
    genomeFastaURL = ""
    if len(config["general"]["genomeFasta"]) == 0:
        downloadGenomeFasta = True
        GenomeFastaURL = "s3.embl.de/zaugg-web/SUMseq/resources/" + config["general"]["genome"] + "/" + config["general"]["genome"] + ".fa.gz"



    if downloadGenomeFasta:
        rule downloadGenomeFasta:
            input:
                HTTPRemoteProvider().remote(GenomeFastaURL, keep_local=True)
            output:
                index = resourcesDir_ATAC + "/" + config["general"]["genome"] + ".fa.gz"
            log: logDir_ATAC  + "/downloadGenomeFasta.log"
            benchmark: benchmarkDir_ATAC + "/downloadGenomeFasta.benchmark"
            message: "Downloading genome fasta from " + GenomeFastaURL
            threads: 1 # See also profile, can be overwritten there
            shell: """cp {input} {output}"""



    if config["ATAC"]["inputType_ATAC"] == "bcl":
        # Read and create a modified verison of the original sample names that include the "S_" suffix (bcl-convert has this suffix for each sample)
        sampleTable_ATAC = readAndCheck_sampleTable(config["ATAC"]["barcodes"], "../schemas/barcodes.ATAC.schema.yaml")

        allSamplesUnique_ATAC_orig = sampleTable_ATAC["sampleName"].tolist()
        allSamplesUnique_ATAC = sampleTable_ATAC["sampleName_mod"].tolist()

        files_demux_ATAC = sampleTable_ATAC["R1"].tolist() + sampleTable_ATAC["R2"].tolist() + sampleTable_ATAC["I1"].tolist() + sampleTable_ATAC["I2"].tolist()

        # Modify the original barcodes file and make it compatible with bcl-convert
        path_sampleTable_mod =  demuxDir_ATAC + "/" + os.path.basename(config["ATAC"]["barcodes"])
        create_bcl_sampleSheet(config["ATAC"]["barcodes"], path_sampleTable_mod, config["ATAC"]["bclDir"] + "/RunInfo.xml")

        demuxFolder = demuxDir_ATAC
        suffixFiles_ATAC  = "_001"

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
            singularity: singularity_conda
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
                mkdir -p {params.destFolder} &&
                ln -fs {params.sourceFolder} {params.destFolder}
                """

    else: # fastq input

        suffixFiles_ATAC  = config["ATAC"]["fastq_fileSuffix"]
        demuxFolder = config["ATAC"]["fastq_inputFolder"]
        allSamplesUnique_ATAC = check_fastq_input(demuxFolder, config["ATAC"]["fastq_sampleTable"], suffixFiles_ATAC)

        # Make sure this is also defined because the bcl branch defines it and it is referenced in the common.smk file
        allSamplesUnique_ATAC_orig = allSamplesUnique_ATAC

        # TODO: Make a new case and rule if demultiplexing is wanted for fastq also



    rule fastp_ATAC:
        input:
            sample=expand("{dir}/{{sample}}_{reads}{suffix}.fastq.gz", dir = demuxFolder, reads = ["R1", "R2"], suffix = suffixFiles_ATAC)
        output:
            html= fastpDir_ATAC + "/{sample}.fastp.html",
            json= fastpDir_ATAC + "/{sample}.fastp.json"
        log: logDir_ATAC  + "/fastp/pe_wo_trimming/{sample}.log"
        benchmark: benchmarkDir_ATAC + "/fastp/pe_wo_trimming/{sample}.benchmark"
        message: "Run fastp for sample {wildcards.sample}"
        params:
           extra="--reads_to_process 100000000"
        threads: 8 # See also profile, can be overwritten there
        singularity: singularity_conda
        wrapper:
            "v2.6.0/bio/fastp"

    # Rule fastp: Quality profiling
    rule fastqc_ATAC:
        input:
            sample=expand("{dir}/{{sample}}_{{readSuffix}}.fastq.gz", dir = demuxFolder)
        output:
            html = fastqcDir_ATAC + "/{sample}_{readSuffix}.html",
            zip  = fastqcDir_ATAC + "/{sample}_{readSuffix}_fastqc.zip"
        log: logDir_ATAC  + "/fastqc/{sample}_{readSuffix}.log"
        benchmark: benchmarkDir_ATAC + "/fastqc/{sample}_{readSuffix}.benchmark"
        params:
            extra = "--quiet"
        threads: 1 # See also profile, can be overwritten there
        singularity: singularity_conda
        wrapper:
            "v2.6.0/bio/fastqc"


    rule chromap:
        input:
            cellBarcode = demuxFolder + '/{sample}_I2' + suffixFiles_ATAC + '.fastq.gz',
            R1 =          demuxFolder + '/{sample}_R1' + suffixFiles_ATAC + '.fastq.gz',
            R2 =          demuxFolder + '/{sample}_R2' + suffixFiles_ATAC + '.fastq.gz',
            whiteListFile = config["general"]["whiteList"],
            genomeFasta = config["general"]["genomeFasta"] if not downloadGenomeFasta else rules.downloadGenomeFasta.output,
            chromapIndex = config["ATAC"]["chromapIndex"] if not downloadChromapIndex else rules.downloadChromapIndex.output.index
        output:
            bed = temp(fragmentDir_ATAC  + '/{sample}_fragments.bed')
        message: "Generating fragment file for sample {wildcards.sample} with Chromap..."
        threads: 16 # See also profile, can be overwritten there
        conda: "../envs/chromap.yaml"
        singularity: singularity_conda
        log:  logDir_ATAC + "/chromap/{sample}.log"
        benchmark: benchmarkDir_ATAC + "/chromap/{sample}.benchmark"
        params:
            bcErrorThreshold = "1",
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
        singularity: singularity_conda
        params:
        shell:
            """
            bgzip --keep -@ {threads} --force {input.bed} > {output.gz} &&
            tabix -p bed --force {output.gz}
            """



    # I transformed Mikaels R solution to a pure shell version, simpler and hopefully also quicker / less memory consuming
    # rule mergeFragmentFiles:
    #     input:
    #         bed      = expand('{dir}/{sample}_fragments.bed', dir = fragmentDir_ATAC, sample = allSamplesUnique_ATAC)
    #     output:
    #         bed      = fragmentDir_ATAC  + '/allSamples_fragments.merged.s.bed.gz',
    #         bedIndex = fragmentDir_ATAC  + '/allSamples_fragments.merged.s.bed.gz.tbi'
    #     message: "Processing fragment files and concatanate them"
    #     threads: 16 # See also profile, can be overwritten there
    #     log:  logDir_ATAC + "/processFragmentFiles.log"
    #     benchmark: benchmarkDir_ATAC + "/processFragmentFiles.benchmark"
    #     envmodules: "HTSlib/1.18-GCC-12.3.0" # for bgzip
    #     conda: "../envs/htslib.yaml"
    #     params: tempDir = fragmentDir_ATAC
    #     shell:
    #         """
    #         awk -v OFS='\\t' '{{print $1, $2, $3, $4"_"FILENAME, $5}}' {input.bed} | sort --temporary-directory {params.tempDir} --parallel {threads} -k 1,1 -k2,2n | bgzip -@ {threads} > {output.bed} &&
    #         tabix -p bed --force {output.bed}
    #         """

    # no filtering to prevent ArchR to crash with bad samples
    minFrags = 0

    # general ArchR object generation
    rule create_ArchR_project:
        input:
            # mergedFragmentFile = rules.mergeFragmentFiles.output.bed,
            fragmentFiles = expand('{dir}/{sample}_fragments.bed.gz', dir = fragmentDir_ATAC, sample = allSamplesUnique_ATAC)
        output:
            arrowFiles = expand('{dir}/{sample}.arrow', dir = ArchRDir_ATAC + "/ArrowFiles", sample = allSamplesUnique_ATAC),
            # The following redundant array files from the original folder can be deleted here as they are copied to the ArchR project folder in the script
            arrowFilesTemp = temp(expand('{dir}/{sample}.arrow', dir = ArchRDir_ATAC, sample = allSamplesUnique_ATAC)),
            ArchR__object = ArchRDir_ATAC + "/ArchRProject.minFrags" + str(minFrags) + ".rds"
        log:  logDir_ATAC + "/create_ArchR_project.log"
        benchmark: benchmarkDir_ATAC + "/create_ArchR_project.benchmark"
        envmodules: "R-bundle-Bioconductor/3.16-foss-2022b-R-4.2.2"
        singularity: singularity_R
        threads: 1 # See also profile, can be overwritten there
        params:
            genome = config["general"]["genome"],
            minFrags = minFrags,
            sampleNames = allSamplesUnique_ATAC,
            other = "", # "--useMergedFragmentFile",
            outputFolder = ArchRDir_ATAC,
            sourceFolder = ArchRDir_ATAC + "/QualityControl",
            destFolder = ArchRQCDir_ATAC
        shell:
            """
            HDF5_USE_FILE_LOCKING=FALSE RHDF5_USE_FILE_LOCKING=FALSE Rscript scripts/ATAC/createArchR.R \
             --input {input.fragmentFiles} \
             --sampleNames {params.sampleNames} \
             --outputDir {params.outputFolder} \
             --log {log} \
             --genome {params.genome} \
             --minFrags {params.minFrags} \
             {params.other} \
             --threads {threads} &&
             mkdir -p {params.destFolder} &&
             ln -fs {params.sourceFolder} {params.destFolder}
            """
