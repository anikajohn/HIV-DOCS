#TODO: actually it is really storage inefficient that this is redone for each subtype
rule adaptor_trimming:
    input:
        R1=f"{config['input_dir']}/{{libary}}/{{subtype}}/{{sample}}/R1.fastq.gz",
        R2=f"{config['input_dir']}/{{libary}}/{{subtype}}/{{sample}}/R2.fastq.gz"
    output:
        R1_trim="{result}/{libary}/{subtype}/{sample}/QC/R1.trimmed.fastq.gz",
        R2_trim="{result}/{libary}/{subtype}/{sample}/QC/R2.trimmed.fastq.gz",
        R1_un_trim="{result}/{libary}/{subtype}/{sample}/QC/R1_1un.trimmed.fastq.gz",
        R2_un_trim="{result}/{libary}/{subtype}/{sample}/QC/R2_2un.trimmed.fastq.gz"
    conda:
        "../envs/pipeline.yml"
    params:
    #TODO: needs to be adjustable in confing
        adaptors_to_trim="ILLUMINACLIP:NexteraPE-PE.fa:2:40:15"
    shell:
        """
        fastqc {input.R1} {input.R2}
        trimmomatic PE -threads 4 {input.R1} {input.R2} \
            {output.R1_trim} {output.R1_un_trim} \
            {output.R2_trim} {output.R2_un_trim} \
            {params.adaptors_to_trim}

        fastqc {output.R1_trim} {output.R2_trim}
        """

rule filter_base_quality:
    input:
        R1="{result}/{libary}/{subtype}/{sample}/QC/R1.trimmed.fastq.gz",
        R2="{result}/{libary}/{subtype}/{sample}/QC/R2.trimmed.fastq.gz"
    output:
        R1_filt="{result}/{libary}/{subtype}/{sample}/QC/good_reads_1.fastq.gz",
        R2_filt="{result}/{libary}/{subtype}/{sample}/QC/good_reads_2.fastq.gz"
    conda:
        "../envs/pipeline.yml"
    params:
        R1_unzip="{result}/{libary}/{subtype}/{sample}/QC/R1.trimmed.fastq",
        R2_unzip="{result}/{libary}/{subtype}/{sample}/QC/R2.trimmed.fastq",
        R1_filt_unzip="{result}/{libary}/{subtype}/{sample}/QC/good_reads_1.fastq",
        R2_filt_unzip="{result}/{libary}/{subtype}/{sample}/QC/good_reads_2.fastq",
        good_reads="{result}/{libary}/{subtype}/{sample}/QC/good_reads",
        bad_reads="{result}/{libary}/{subtype}/{sample}/QC/*bad*",
        #TODO: find out how to set defaults
        min_len={config['min_read_length']},
        max_gc={config['max_read_gc']},
        min_qual_mean={config['min_read_qual_mean']}
    shell:
        """
        fastqc {input.R1} {input.R2}

        gunzip {input.R1} 
        gunzip {input.R2}

        prinseq-lite.pl -fastq {params.R1_unzip} -fastq2 {params.R2_unzip} \
        -out_good {params.good_reads} \
        -out_format 3 \
        -min_len {params.min_len} \
        -max_gc {params.max_gc} \
        -min_qual_mean {params.min_qual_mean} \
        -trim_ns_right 6
        
        gzip {params.R1_filt_unzip}
        gzip {params.R2_filt_unzip}

        fastqc {output.R1_filt} {output.R2_filt}

        rm {params.R1_filt_unzip} {params.R2_filt_unzip}
        rm {params.bad_reads}
        """

rule bwa_align:
    input:
        R1="{result}/{libary}/{subtype}/{sample}/QC/good_reads_1.fastq.gz",
        R2="{result}/{libary}/{subtype}/{sample}/QC/good_reads_2.fastq.gz",
        reference={config['reference_sequence']}
    output:
        bam="{result}/{libary}/{subtype}/{sample}/alignment/REF_aln.bam"
    conda:
        "../envs/pipeline.yml"
    params:
        temp="{result}/{libary}/{subtype}/{sample}/alignment/tmp_aln.bam",
    shell:
        """
        #TODO: indexing should probs individual rule
        bwa index {input.reference}
        bwa mem -t 2 {input.reference} {input.R1} {input.R2} | samtools sort -o {params.temp}
        #exclude supplementary and not primary alignment (later important if multiple sequnces)
        samtools view -h -F 2304 -o {output.bam} {params.temp}
        samtools index {output.bam}
        rm {params.temp}
        """
    
rule extract_unmappedReads:
    input:
        bam="{result}/{libary}/{subtype}/{sample}/alignment/REF_aln.bam"
    output:
        unmapped_mates="{result}/{libary}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    conda:
        "../envs/pipeline.yml"
    shell:
        """
        # fully not mapped reads = truely foreign
        samtools view -h -f 12 {input} | samtools fasta > {output} 
        """
#TODO: Output should be compressed
rule diamond:
    input:
        unmapped_mates="{result}/{libary}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    output:
        diamond_results="{result}/{libary}/{subtype}/{sample}/diamond/search_results_mates.tsv.bgz"
    params:
        database=config['diamond_db'],
        perc_hits=config['Perc_top_hits'],
        eValue_thres=config['e_threshold'],
        temp="{result}/{libary}/{subtype}/{sample}/diamond/temp.tsv"
    resources:
        runtime=10000,
        mem_mb_per_cpu=10000   
    log:
        "{result}/logs/blast/{libary}/{subtype}/{sample}.log"
    conda:
        "../envs/pipeline.yml"
    threads: 64
    shell:
        """
        (
            ./scripts/diamond blastx --threads {threads} \
            --query {input} --db {params.database} \
            --outfmt 6 qseqid stitle evalue bitscore staxids sscinames sskingdoms \
            --out {params.temp} \
            --index-chunks 1 \
            --block-size 24.0 \
            --evalue {params.eValue_thres} \
            --top {params.perc_hits}

            # better compression than gzip format that can be achieved through --compress
            # TODO: still not most elegant way to do it
            bgzip -@ 32 -c {params.temp} > {output}
            rm {params.temp}
        ) &> {log}
        """

# rule compressing:
#     input:
#         diamond_results="{result}/{libary}/{subtype}/{sample}/diamond/search_results_mates.tsv"
#     output:
#         diamond_comp="{result}/{libary}/{subtype}/{sample}/diamond/search_results_mates.tsv.bgz"
#     log:
#         "{result}/logs/blast/{libary}/{subtype}/{sample}.log"
#     resources:
#         runtime=600,
#          mem_mb_per_cpu=1000   
#     threads: 64
#     shell:
#         """
#         bgzip -@ 32 -c {input} > {output}
#         rm {input}
#         """
    

#TODO: Make more efficient (memory wise)
rule preprocessing_output:
    input:
        diamond_comp="{result}/{libary}/{subtype}/{sample}/diamond/search_results_mates.tsv.bgz"
    #TODO: revert back to 'diamond' after comparing outputs
    output:
        kingdom_results="{result}/{libary}/{subtype}/{sample}/diamond_Hom/kingdom_summary.csv.gz",
        species_results="{result}/{libary}/{subtype}/{sample}/diamond_Hom/species_summary.csv.gz"
        #stats_results="{result}/{libary}/{subtype}/{sample}/diamond_Hom/summary_stats.csv"
    params:
        libary="{libary}",
        sample="{sample}"
    resources:
        runtime=600,
        mem_mb_per_cpu=5000  
    log:
        "{result}/logs/preprocessing/{libary}/{subtype}/{sample}.log"
    #TODO: Update pipeline.yml; tqdm added in preprocessing_chunks.py
    # conda:
    #     "../envs/pipeline.yml"
    threads: 8
    shell:
        """
        python ./scripts/preprocessing_chunks.py -f {input} \
        -m {params.libary} \
        -s {params.sample} \
        -o1 {output[0]} \
        -o2 {output[1]} 2> {log}
        """

rule read_summary_stats:
    input:
        rawReads_R1=f"{config['input_dir']}/{{libary}}/{{subtype}}/{{sample}}/R1.fastq.gz",
        rawReads_R2=f"{config['input_dir']}/{{libary}}/{{subtype}}/{{sample}}/R2.fastq.gz",
        filtRead_R1="{result}/{libary}/{subtype}/{sample}/QC/good_reads_1.fastq.gz",
        filtRead_R2="{result}/{libary}/{subtype}/{sample}/QC/good_reads_2.fastq.gz",
        alnReads="{result}/{libary}/{subtype}/{sample}/alignment/REF_aln.bam"
    conda:
        "../envs/pipeline.yml"
    output:
        stats="{result}/{libary}/{subtype}/{sample}/read_summary_stats.csv"
    params:
        sample_name="{sample}",
        library_name="{libary}"
    shell:
        r"""
        rawRead_count_R1=$(( $(zcat {input.rawReads_R1} | wc -l) / 4 ))
        rawRead_count_R2=$(( $(zcat {input.rawReads_R2} | wc -l) / 4 ))
        rawRead_count=$(($rawRead_count_R1 + $rawRead_count_R2))

        filtRead_count_R1=$(( $(zcat {input.filtRead_R1} | wc -l) / 4 ))
        filtRead_count_R2=$(( $(zcat {input.filtRead_R2} | wc -l) / 4 ))
        filtRead_count=$(($filtRead_count_R1 + $filtRead_count_R2))
        
        #exclude unmapped (12), not primary alignment (256) and Supplementary alignment (2048)
        #no primary b.c. only care about best alignment
        alnRead_count=$(samtools view -F 2316 -c {input.alnReads})
        unalnRead_count=$(samtools view -f 12 -c {input.alnReads})

        awk -v var1="$rawRead_count" -v var2="$filtRead_count" -v var3="$alnRead_count" -v var4="$unalnRead_count" -v var5={params.sample_name} -v var6={params.library_name} 'BEGIN {{print "RawReads" ";" "FiltReads" ";" "AlignedReads" ";" "UnAlignedReads" ";" "sample" ";" "library"}} {{print var1 ";" var2 ";" var3 ";" var4 ";" var5 ";" var6}}' <<< "" > {output.stats}

        """
