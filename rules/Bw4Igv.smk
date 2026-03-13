rule bamCoverageBw4Igv:
    input:
        bam="mapped/{sample}.clean.bam"
    output:
        "Bw4Igv/{sample}.bw"
    message:"Bw4Igv"
    threads:4
    shell:
        """
        bamCoverage \
                --bam {input.bam} \
                --outFileName {output} \
                --outFileFormat bigwig \
                -p {threads} \
                --binSize 500 \
                --smoothLength 1500 \
                --normalizeUsing RPKM \
                --extendReads
        """

