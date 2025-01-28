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
        bwa mem -t 2 {input.reference} {input.R1} {input.R2} | samtools sort -o {params.temp}
        #exclude supplementary and not primary alignment (latter important if multiple sequnces)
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

rule diamond:
    input:
        unmapped_mates="{result}/{libary}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    output:
        diamond_results="{result}/{libary}/{subtype}/{sample}/diamond/search_results_mates.tsv"
    params:
        database=config['diamond_db'],
        perc_hits=config['Perc_top_hits'],
        eValue_thres=config['e_threshold']
    resources:
        runtime=10000,
        mem_mb_per_cpu=4000   
    log:
        "{result}/logs/blast/{libary}/{subtype}/{sample}.log"
    conda:
        "../envs/pipeline.yml"
    threads: 64
    shell:
        """
        ./scripts/diamond blastx --threads {threads} \
        --query {input} --db {params.database} \
        --outfmt 6 qseqid stitle evalue bitscore staxids sscinames sskingdoms \
        --out {output} \
        --index-chunks 1 \
        --block-size 24.0 \
        --evalue {params.eValue_thres} \
        --top {params.perc_hits}

        """

rule preprocessing_output:
    input:
        diamond_results="{result}/{libary}/{subtype}/{sample}/diamond/search_results_mates.tsv"
    #TODO: revert back to 'diamond' after comparing outputs
    output:
        kingdom_results="{result}/{libary}/{subtype}/{sample}/diamond_Hom/kingdom_summary.csv",
        species_results="{result}/{libary}/{subtype}/{sample}/diamond_Hom/species_summary.csv",
        stats_results="{result}/{libary}/{subtype}/{sample}/diamond_Hom/summary_stats.csv"
    params:
        libary="{libary}",
        sample="{sample}"
    resources:
        runtime=600,
        mem_mb_per_cpu=4000   
    log:
        "{result}/logs/preprocessing/{libary}/{subtype}/{sample}.log"
    conda:
        "../envs/pipeline.yml"
    threads: 64
    shell:
        """
        python ./scripts/preprocessing.py -f {input} \
        -m {params.libary} \
        -s {params.sample} \
        -o1 {output[0]} \
        -o2 {output[1]} \
        -o3 {output[2]}
        """