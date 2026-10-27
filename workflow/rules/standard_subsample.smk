rule sub_sample:
    input:
        R1=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/QC/good_reads_1.fastq.gz",
        R2=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/QC/good_reads_2.fastq.gz"
    output:
        R1_sub="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_1.sub.fastq.gz",
        R2_sub="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_2.sub.fastq.gz"
    conda:
        "blast"
    log:
        "{result}/logs/subsample/{libary}/{batch}/{subtype}/{sample}.log"
    resources:
        runtime=800
    params:
        subsample_size={config['subsample_size']}
    shell:
        """
        seqtk sample -s42 {input.R1} {params.subsample_size} | gzip > {output.R1_sub}
        seqtk sample -s42 {input.R2} {params.subsample_size} | gzip > {output.R2_sub}
        """

rule bwa_align:
    input:
        R1="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_1.sub.fastq.gz",
        R2="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_2.sub.fastq.gz",
        reference={config['reference_sequence']}
    output:
        bam="{result}/{libary}/{batch}/{subtype}/{sample}/alignment/REF_aln.bam"
    conda:
        "blast"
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
        "blast"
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
        "blast"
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
        "blast"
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
        "blast"
    resources:
        runtime=10000,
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
        "blast"
    resources:
        runtime=10000,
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
        alnReads="{result}/{libary}/{batch}/{subtype}/{sample}/alignment/REF_aln.bam",
        kraken2_results="{result}/{libary}/{batch}/{subtype}/{sample}/kraken2/classifications.txt.gz",
        unmapped_mates="{result}/{libary}/{batch}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    conda:
        "blast"
    output:
        stats="{result}/{libary}/{batch}/{subtype}/{sample}/read_summary_stats.csv"
    params:
        sample_name="{sample}",
        library_name="{libary}"
    resources:
        runtime=10000
    shell:
        r"""

        #exclude unmapped (12), not primary alignment (256) and Supplementary alignment (2048)
        #no primary b.c. only care about best alignment
        alnRead_count=$(samtools view -F 2316 -c {input.alnReads})
        unalnRead_count=$(samtools view -f 12 -c {input.alnReads})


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
        filtRead_R1=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/QC/good_reads_1.fastq.gz",
        filtRead_R2=f"{config['input_dir']}/{{libary}}/{{batch}}/{{subtype}}/{{sample}}/QC/good_reads_2.fastq.gz",
        subRead_R1="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_1.sub.fastq.gz",
        subRead_R2="{result}/{libary}/{batch}/{subtype}/{sample}/QC/good_reads_2.sub.fastq.gz",
        unmapped_mates="{result}/{libary}/{batch}/{subtype}/{sample}/unmapped/unmapped_read_mates.fasta"
    conda:
        "blast"
    log:
        "{result}/logs/qc_read_summary_stats/{libary}/{batch}/{subtype}/{sample}.log"
    output:
        QC_stats="{result}/{libary}/{batch}/{subtype}/{sample}/qc_read_summary_stats.csv"
    resources:
        runtime=1000
    shell:
        r"""
        seqkit stats -a {input.filtRead_R1} \
        {input.filtRead_R2} \
        {input.subRead_R1} \
        {input.subRead_R2} \
        {input.unmapped_mates} > {output.QC_stats} 2> {log}
        """
