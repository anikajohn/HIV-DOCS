#TODO: actually it is really storage inefficient that this is redone for each subtype
rule adaptor_trimming:
    input:
        R1=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/R1.fastq.gz",
        R2=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/R2.fastq.gz",
        adapters=lambda wildcards: (
            "TruSeq.fa" 
            if wildcards.libary in ["InHouse", "Agilent", "Twist"] 
            else "TruSeq_AmpliSeq.fa"
        )
    output:
        R1_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R1.trimmed.fastq.gz",
        R2_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R2.trimmed.fastq.gz",
        R1_un_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R1_1un.trimmed.fastq.gz",
        R2_un_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R2_2un.trimmed.fastq.gz"
    conda:
        "../envs/pipeline.yml"
    resources:
        runtime=1000
    shell:
        """
        #below is a work-around cause error with compiling
        #export JAVA_TOOL_OPTIONS="-Djava.compiler=NONE"
        fastqc {input.R1} {input.R2}
        trimmomatic PE -threads 4 {input.R1} {input.R2} \
            {output.R1_trim} {output.R1_un_trim} \
            {output.R2_trim} {output.R2_un_trim} \
            ILLUMINACLIP:{input.adapters}:2:40:15

        fastqc {output.R1_trim} {output.R2_trim}
        """
#TODO: use prinseq ++ instead
rule filter_base_quality:
    input:
        R1="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R1.trimmed.fastq.gz",
        R2="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R2.trimmed.fastq.gz"
    output:
        R1_filt="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_1.fastq.gz",
        R2_filt="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_2.fastq.gz"
    conda:
        "../envs/pipeline.yml"
    log:
        "{result}/logs/filter/{libary}/{batch}/{subtype}/{sample}.log"
    resources:
        runtime=800
    params:
        R1_unzip="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R1.trimmed.fastq",
        R2_unzip="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R2.trimmed.fastq",
        R1_filt_unzip="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_1.fastq",
        R2_filt_unzip="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_2.fastq",
        good_reads="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads",
        bad_reads="{result}/{libary}/{batch}/{subtype}/{sample}/QC/*bad*",
        #TODO: find out how to set defaults
        min_len={config['min_read_length']},
        max_gc={config['max_read_gc']},
        min_qual_mean={config['min_read_qual_mean']}
    shell:
        """
        (
        gunzip -f {input.R1} 
        gunzip -f {input.R2}

        prinseq-lite.pl -fastq {params.R1_unzip} -fastq2 {params.R2_unzip} \
        -out_good {params.good_reads} \
        -out_format 3 \
        -min_len {params.min_len} \
        -max_gc {params.max_gc} \
        -min_qual_mean {params.min_qual_mean} \
        -trim_ns_right 6
        
        gzip {params.R1_filt_unzip}
        gzip {params.R2_filt_unzip}

        gzip {params.R1_unzip}
        gzip {params.R2_unzip}

        fastqc {output.R1_filt} {output.R2_filt}

        rm {params.bad_reads}) &> {log}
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
        temp="{result}/{libary}/{batch}/{subtype}/{sample}/alignment/tmp_aln.bam"
    resources:
        runtime=6000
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

rule samtools_depth:
    input:
        bam="{result}/{libary}/{batch}/{subtype}/{sample}/alignment/REF_aln.bam"
    output:
        depth="{result}/{libary}/{batch}/{subtype}/{sample}/alignment/basecnt.txt"
    conda:
        "../envs/pipeline.yml"
    resources:
        runtime=5000
    shell:
        """
        REF_NAME=$(samtools view -H {input.bam} | grep '^@SQ' | head -n1 | awk '{{print $2}}' | cut -d: -f2)
        REF_LEN=$(samtools view -H {input.bam} | grep '^@SQ' | head -n1 | awk '{{print $3}}' | cut -d: -f2)

        #avoids problems with soft-clipped reads
        samtools depth -a -r $REF_NAME:1-$REF_LEN {input.bam} > {output.depth}
        """
    
rule extract_unmappedReads:
    input:
        bam="{result}/{libary}/{batch}/{subtype}/{sample}/alignment/REF_aln.bam"
    output:
        unmapped_mates="{result}/{libary}/{batch}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    conda:
        "../envs/pipeline.yml"
    shell:
        """
        # fully not mapped reads = truely foreign
        samtools view -h -f 12 {input} | samtools fasta > {output} 
        """

rule kraken2:
    input:
        unmapped_mates="{result}/{libary}/{batch}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    output:
        kraken2_results="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/classifications.txt.gz",
        kraken2_report="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/report.txt"
    params:
        database=config['kraken2_db'],
        temp_classifications="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/classifications.txt"
    conda:
        "../envs/pipeline_update.yml"
    resources:
        runtime=10000,
        mem_mb_per_cpu=10000
    log:
        "{result}/logs/kraken2/{libary}/{batch}/{subtype}/{sample}.log"
    threads: 64
    shell:
        """
        (
            kraken2 --db {params.database} \
                --threads {threads} \
                --report-zero-counts \
                --output {params.temp_classifications} \
                --report {output.kraken2_report} \
                {input.unmapped_mates}
            
            gzip {params.temp_classifications}
            
        ) &> {log}
        """

rule bracken_domain:
    input:
        kraken2_report="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/report.txt"
    output:
        bracken_species="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/bracken_domain.txt",
        bracken_report="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/bracken_domain_report.txt"
    params:
        database=config['kraken2_db'],
        read_length=config.get('read_length', 150),
        threshold=config.get('bracken_threshold', 10)
    conda:
        "../envs/pipeline_update.yml"
    resources:
        runtime=1000,
        mem_mb_per_cpu=4000
    log:
        "{result}/logs/bracken/{libary}/{batch}/{subtype}/{sample}.log"
    shell:
        """
        (
            bracken -d {params.database} \
                -i {input.kraken2_report} \
                -o {output.bracken_species} \
                -w {output.bracken_report} \
                -r {params.read_length} \
                -l R2
        ) &> {log}
        """

rule bracken_species:
    input:
        kraken2_report="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/report.txt"
    output:
        bracken_species="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/bracken_species.txt",
        bracken_report="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/bracken_species_report.txt"
    params:
        database=config['kraken2_db'],
        read_length=config.get('read_length', 150),
        threshold=config.get('bracken_threshold', 10)
    conda:
        "../envs/pipeline_update.yml"
    resources:
        runtime=1000,
        mem_mb_per_cpu=4000
    log:
        "{result}/logs/bracken/{libary}/{batch}/{subtype}/{sample}.log"
    shell:
        """
        (
            bracken -d {params.database} \
                -i {input.kraken2_report} \
                -o {output.bracken_species} \
                -w {output.bracken_report} \
                -r {params.read_length} \
                -l S
        ) &> {log}
        """

rule read_summary_stats:
    input:
        rawReads_R1=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/R1.fastq.gz",
        rawReads_R2=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/R2.fastq.gz",
        filtRead_R1="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_1.fastq.gz",
        filtRead_R2="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_2.fastq.gz",
        R1_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R1.trimmed.fastq.gz",
        R2_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R2.trimmed.fastq.gz",
        alnReads="{result}/{libary}/{batch}/{subtype}/{sample}/alignment/REF_aln.bam",
        kraken2_results="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/classifications.txt.gz",
        unmapped_mates="{result}/{libary}/{batch}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    conda:
        "../envs/pipeline_update.yml"
    output:
        stats="{result}/{libary}/{batch}/{subtype}/{sample}/read_summary_stats.csv"
    params:
        sample_name="{sample}",
        library_name="{libary}"
    resources:
        runtime=1000
    shell:
        r"""
        rawRead_count_R1=$(seqkit stats -T {input.rawReads_R1} | awk 'NR==2{{print $4}}')
        rawRead_count_R2=$(seqkit stats -T {input.rawReads_R2} | awk 'NR==2{{print $4}}')
        rawRead_count=$((rawRead_count_R1 + rawRead_count_R2))

        filtRead_count_R1=$(seqkit stats -T {input.filtRead_R1} | awk 'NR==2{{print $4}}')
        filtRead_count_R2=$(seqkit stats -T {input.filtRead_R2} | awk 'NR==2{{print $4}}')
        filtRead_count=$((filtRead_count_R1 + filtRead_count_R2))

        #exclude unmapped (12), not primary alignment (256) and Supplementary alignment (2048)
        #no primary b.c. only care about best alignment
        alnRead_count=$(samtools view -F 2316 -c {input.alnReads})
        unalnRead_count=$(samtools view -f 12 -c {input.alnReads})

        #identify classified and unclassifies reads

        #uniq_R1_mapping=$(cat {input.kraken2_results} | awk -F"\t" '$1 != "U" && $2 ~ /1$/ {{seen[$2]++}} END{{print length(seen)}}')
        #uniq_R2_mapping=$(cat {input.kraken2_results} | awk -F"\t" '$1 != "U" && $2 ~ /2$/ {{seen[$2]++}} END{{print length(seen)}}')
        #uniq_mapping=$(cat {input.kraken2_results} | awk -F"\t" '$1 != "U" {{seen[$2]++}} END{{print length(seen)}}')
        
        # Fast unique counts in one pass for kraken2 classified reads
        read uniq_R1_mapping uniq_R2_mapping uniq_mapping < <(
            zcat {input.kraken2_results} | awk -F"\t" '
                $1 != "U" && $2 ~ /1$/ {{seen1[$2]}}
                $1 != "U" && $2 ~ /2$/ {{seen2[$2]}}
                $1 != "U" {{seen[$2]}}
                END {{print length(seen1), length(seen2), length(seen)}}
            '
        )

        awk \
        -v var1="$rawRead_count" \
        -v var2="$filtRead_count" \
        -v var3="$alnRead_count" \
        -v var4="$unalnRead_count" \
        -v var5="$uniq_R1_mapping" \
        -v var6="$uniq_R2_mapping" \
        -v var7="$uniq_mapping" \
        -v var8={params.sample_name} \
        -v var9={params.library_name} \
        'BEGIN {{print "RawReads;FiltReads;AlignedReads;UnAlignedReads;uniq_R1_mapping;uniq_R2_mapping;uniq_mapping;sample;library"}} \
                {{print var1 ";" var2 ";" var3 ";" var4 ";" var5 ";" var6 ";" var7 ";" var8 ";" var9}}' \
        <<< "" > {output.stats}
        """

rule qc_read_summary_stats:
    input:
        rawReads_R1=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/R1.fastq.gz",
        rawReads_R2=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/R2.fastq.gz",
        filtRead_R1="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_1.fastq.gz",
        filtRead_R2="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_2.fastq.gz",
        R1_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R1.trimmed.fastq.gz",
        R2_trim="{result}/{libary}/{batch}/{subtype}/{sample}/QC/R2.trimmed.fastq.gz",
        unmapped_mates="{result}/{libary}/{batch}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    conda:
        "../envs/pipeline_update.yml"
    log:
        "{result}/logs/qc_read_summary_stats/{libary}/{batch}/{subtype}/{sample}.log"
    output:
        QC_stats="{result}/{libary}/{batch}/{subtype}/{sample}/qc_read_summary_stats.csv"
    resources:
        runtime=1000
    shell:
        r"""
        seqkit stats -a {input.rawReads_R1} \
        {input.rawReads_R2} \
        {input.filtRead_R1} \
        {input.filtRead_R2} \
        {input.R1_trim} \
        {input.R2_trim} \
        {input.unmapped_mates} > {output.QC_stats} 2> {log}
        """