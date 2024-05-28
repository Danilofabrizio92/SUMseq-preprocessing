if config["general"]["processATAC"]:

    #############
    # FUNCTIONS #
    #############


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


    # Read and create a modified verison of the original sample names that include the "S_" suffix (bcl-convert has this suffix for each sample)
    sampleTable_ATAC = readAndCheck_sampleTable(config["ATAC"]["barcodes"], "../schemas/barcodes.ATAC.schema.yaml")

    allSamplesUnique_ATAC_orig = sampleTable_ATAC["sampleName"].tolist()
    allSamplesUnique_ATAC = sampleTable_ATAC["sampleName_mod"].tolist()

    files_demux_ATAC = sampleTable_ATAC["R1"].tolist() + sampleTable_ATAC["R2"].tolist() + sampleTable_ATAC["I1"].tolist() + sampleTable_ATAC["I2"].tolist()

    # Modify the original barcodes file and make it compatible with bcl-convert
    path_sampleTable_mod =  demuxDir_ATAC + "/" + os.path.basename(config["ATAC"]["barcodes"])
    create_bcl_sampleSheet(config["ATAC"]["barcodes"], path_sampleTable_mod, config["ATAC"]["bclDir"] + "/RunInfo.xml")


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
        singularity: singularity_conda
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
        singularity: singularity_conda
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

    minFrags_ArchR = 500

    # general ArchR object generation
    rule create_ArchR_project:
        input:
            # mergedFragmentFile = rules.mergeFragmentFiles.output.bed,
            fragmentFiles = expand('{dir}/{sample}_fragments.bed.gz', dir = fragmentDir_ATAC, sample = allSamplesUnique_ATAC)
        output:
            arrowFiles = expand('{dir}/{sample}.arrow', dir = ArchRDir_ATAC + "/ArrowFiles", sample = allSamplesUnique_ATAC),
            # The following redundant array files from the original folder can be deleted here as they are copied to the ArchR project folder in the script
            arrowFilesTemp = temp(expand('{dir}/{sample}.arrow', dir = ArchRDir_ATAC, sample = allSamplesUnique_ATAC)),
            ArchR__object = ArchRDir_ATAC + "/ArchRProject.minFrags" + str(minFrags_ArchR) + ".qs"
        log:  logDir_ATAC + "/create_ArchR_project.log"
        benchmark: benchmarkDir_ATAC + "/create_ArchR_project.benchmark"
        envmodules: "R-bundle-Bioconductor/3.16-foss-2022b-R-4.2.2"
        singularity: singularity_R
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
             --input {input.fragmentFiles} \
             --sampleNames {params.sampleNames} \
             --outputDir {params.outputFolder} \
             --log {log} \
             --genome {params.genome} \
             --minFrags {params.minFrags} \
             {params.other} \
             --threads {threads} &&
             mkdir -p {params.destFolder} &&
             ln -s {params.sourceFolder} {params.destFolder}
            """
