rule trim_galore:
    input:
        fq1="fastq/{sample}/{sample}_R1.fastq.gz",
        fq2="fastq/{sample}/{sample}_R2.fastq.gz"
    output:
        "trim/{sample}_R1_val_1.fq.gz",
        "trim/{sample}_R2_val_2.fq.gz"
    message:"trim_galore"
    log:
        "logs/trim/{sample}_trim.log"
    threads:10
    shell:
        """
        trim_galore --paired {input.fq1} {input.fq2} \
                --illumina \
                --fastqc \
                --phred33 \
                --gzip \
                -j {threads} \
                -o trim \
                >{log} 2>&1
        """

rule bwa_mem_map:
    input:
        rules.trim_galore.output
    output:
        "mapped/{sample}_sorted.bam"
    message:"mapping reads to genome using bwa"
    log:
        "logs/bwa/{sample}_map.log"
    threads:10
    params:10
    shell:
        """
        bwa mem \
                -t {threads} \
                {hg38_BWAIndex_PATH} \
                {input} \
                | samtools view -Sb - | samtools sort -@ {params} -o {output} -
        """

