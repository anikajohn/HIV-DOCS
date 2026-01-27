rule adaptor_trimming:
    input:
        R1=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/R1.fastq.gz",
        R2=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/R2.fastq.gz"
    output:
        R1_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R1.trimmed.fastq.gz",
        R2_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R2.trimmed.fastq.gz",
        R1_un_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R1_1un.trimmed.fastq.gz",
        R2_un_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R2_2un.trimmed.fastq.gz"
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
        R1="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R1.trimmed.fastq.gz",
        R2="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R2.trimmed.fastq.gz"
    output:
        R1_filt="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_1.fastq.gz",
        R2_filt="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_2.fastq.gz"
    conda:
        "../envs/pipeline.yml"
    params:
    #TODO: find out how to set defaults
        min_len={config['min_read_length']},
        max_gc={config['max_read_gc']},
        min_qual_mean={config['min_read_qual_mean']}
    shell:
        """
        fastqc {input.R1} {input.R2}

        prinseq-lite.pl -fastq {input.R1} -fastq2 {input.R2} \
        -out_good "good_reads" \
        -out_format 3 \
        -min_len {params.min_len} \
        -max_gc {params.max_gc} \
        -min_qual_mean {params.min_qual_mean} \
        -trim_ns_right 6
        
        gzip {output.R1_filt}
        gzip {output.R2_filt}
        rm good_reads_1.fastq good_reads_2.fastq

        fastqc {output.R1_filt} {output.R2_filt}
        """

rule bwa_align:
    input:
        R1="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_1.fastq.gz",
        R2="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_2.fastq.gz",
        reference={config['reference_sequence']}
    output:
        bam="{result}/{libary}/{batch}/{subtype}/{sample}/alignment/REF_aln.bam"
    conda:
        "../envs/pipeline.yml"
    params:
        temp="{result}/{libary}/{batch}/{subtype}/{sample}/alignment/tmp_aln.bam",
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
        bam="{result}/{libary}/{batch}/{subtype}/{subtype}/{sample}/alignment/REF_aln.bam"
    output:
        unmapped_mates="{result}/{libary}/{batch}/{subtype}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    conda:
        "../envs/pipeline.yml"
    shell:
        """
        # fully not mapped reads = truely foreign
        samtools view -h -f 12 {input} | samtools fasta > {output} 
        """

rule diamond:
    input:
        unmapped_mates="{result}/{libary}/{batch}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    output:
        diamond_results="{result}/{libary}/{batch}/{subtype}/{sample}/diamond/search_results_mates.tsv"
    params:
        database=config['diamond_db'],
        perc_hits=config['Perc_top_hits'],
        eValue_thres=config['e_threshold']
    resources:
        runtime=10000,
        mem_mb_per_cpu=4000   
    log:
        "{result}/logs/blast/{libary}/{batch}/{subtype}/{sample}.log"
    conda:
        "../envs/pipeline.yml"
    threads: 64
    shell:
        """
        ./diamond blastx --threads {threads} \
        --query {input} --db {params.database} \
        --outfmt 6 qseqid sscinames sskingdoms \
        --out {output} \
        --index-chunks 1 \
        --block-size 24.0 \
        --evalue {params.eValue_thres} \
        --top {params.perc_hits}
        """

rule extract_kingdom:
    input:
        diamond_results="{config['scratch_dir']}/{config['result_dir']}/{libary}/{batch}/{subtype}/{sample}/diamond/search_results_mates.tsv",
        unmapped_mates="{config['result_dir']}/{libary}/{batch}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    output:
        zoom_names=f"{config['result_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/blast_zoom_{config['kingdom_to_zoom']}/names.txt",
        zoom_fasta=f"{config['result_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/blast_zoom_{config['kingdom_to_zoom']}/fasta.fa"
    log:
        "logs/blast_euk/{libary}/{batch}/{sample}.log"
    conda:
        "../envs/pipeline.yml"
    params:
        kingdom=config['kingdom_to_zoom']
    resources:
        runtime=180
    shell:
        """
        cat {input[0]} | grep -w {params.kingdom} | awk '{{print $1}}' | sort | uniq > {output[0]}
        grep -A 1 -f {output[0]} {input[1]} | grep -v "^--$" > {output[1]}
        """

rule blast_zoom:
    input:
        zoom_fasta=f"{config['result_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/blast_zoom_{config['kingdom_to_zoom']}/fasta.fa"
    output:
        zoom_blast_results=f"{config['result_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/blast_zoom_{config['kingdom_to_zoom']}/search_results_mates.tsv"
    params:
        database=config['blast_db_zoom'],
        perc_hits=config['Perc_top_hits'],
        eValue_thres=config['e_threshold'],
        format='"6 qseqid stitle evalue bitscore staxids sscinames sskingdoms"'
    resources:
        runtime=10000,
        mem_mb_per_cpu=4000   
    conda:
        "../envs/pipeline.yml"
    threads: 64
    shell:
        """
        blastn -db {params.database} \
        -query {input} \
        -outfmt {params.format} \
        -evalue {params.eValue_thres} \
        -out {output} \
        -num_threads {threads}
        """

rule preprocessing_output_blast:
    input:
        zoom_blast_results=f"{config['result_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/blast_zoom_{config['kingdom_to_zoom']}/search_results_mates.tsv" 
    output:
        blast_summary=f"{config['result_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/blast_zoom_{config['kingdom_to_zoom']}/accession_summary.csv"
    resources:
        runtime=120,
        mem_mb_per_cpu=20000   
    log:
        "logs/preprocessing/{libary}/{batch}/{subtype}/{sample}.log"
    conda:
        "../envs/pipeline.yml"
    shell:
        """
        python ./scripts/preprocess_blast_zoom.py -f {input} \
        -o {output} 
        """
