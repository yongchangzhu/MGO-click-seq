# vim: ft=python

rule filterReads:
    input:
        "mapped/{sample}_sorted.bam"
    output:
        "mapped/{sample}.filtered.bam"
    message:"filtering Reads for sample {wildcards.sample}"
    threads: 10
    shell:
        """
        samtools view -@ {threads} -h -f 2 -F 256 -F 4 -F 2048 -q 30 -b {input} > {output}
        """
rule markdup:
    input:
        rules.filterReads.output
    output:
        "mapped/{sample}.filtered.markedDup.bam"
    message:"markdup for sample {wildcards.sample}"
    threads: 10
    shell:
        """
        sambamba markdup -t {threads} {input} {output}
        """
rule rmDupAndIndex:
    input:
        rules.markdup.output
    output:
        bam="mapped/{sample}.filtered.rmdup.bam",
        bai="mapped/{sample}.filtered.rmdup.bam.bai"
    message:"removing duplicates + indexing for sample {wildcards.sample}"
    threads: 10
    shell:
        """
        sambamba view -f bam -t {threads} -F "not duplicate" {input} > {output.bam}
        sambamba index -t {threads} {output.bam}
        """
rule rmBlacklist:
    input:
        bam=rules.rmDupAndIndex.output.bam,
        bai=rules.rmDupAndIndex.output.bai
    output:
        bam="mapped/{sample}.clean.bam",
        bai="mapped/{sample}.clean.bam.bai"
    threads: 10
    shell:
        """
        samtools view -@ {threads} -b -f 2 -U {output.bam} -L {blackListFile} {input.bam} > /dev/null
        samtools index {output.bam}
        """

rule total_reads:
    input:
        bam = "mapped/{sample}.clean.bam"
    output:
        reads = "mapped/{sample}.total_reads.txt"
    threads: 10
    shell:
        """
        samtools view -c -F 4 {input.bam} > {output.reads}
        """
