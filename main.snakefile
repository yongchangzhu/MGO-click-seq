# vim: ft=python
# This is a snakefile based on python
# For MGO-click-seq
# written by Yongchang Zhu


import os
# prevent numpy/scipy (MKL/OpenBLAS/OMP) from oversubscribing CPU cores
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

pwd = os.getcwd()

# load Samples-prefix
SAMPLES=[line.rstrip() for line in open("conf/sm.list")]

# loadConfig
include: "conf/config"
include: "rules/trimMap.smk"
include: "rules/clean.smk"

include: "rules/Bw4Igv.smk"
include: "rules/profile50Reference-point.smk"
include: "rules/plotViolin.smk"
include: "rules/profile50FGt1HmlReference-point.smk"
include: "rules/plotViolin_FpkmGt1_Tss1kTes1kGebodyHml.smk"

include: "rules/ChromatinStateProfile.smk"
include: "rules/ChromatinState_Violin.smk"

include: "rules/DSprofile50Reference-point.smk"
include: "rules/DSChromatinStateProfile.smk"

# main workflow

rule all:
    input:
        "done.snakemake.done"
rule done:
    input:
        expand("Bw4Igv/{sample}.bw", sample=SAMPLES),
        expand("profile50Reference-point/{pair}.profile50Reference-pointTss_py.pdf",pair=SAMPLE_PAIRS.keys()),
        expand("profile50Reference-point/{pair}.profile50Reference-pointTes_py.pdf",pair=SAMPLE_PAIRS.keys()),
        expand(f"plotViolin_pairs/plots/{{pair}}.violin_rpkm.csv", pair=PAIR_KEYS),
        expand(f"plotViolin_pairs/plots/{{pair}}.violin.pdf", pair=PAIR_KEYS),
        expand("profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTss_py.pdf",pair=SAMPLE_PAIRS.keys()),
        expand("profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTes_py.pdf",pair=SAMPLE_PAIRS.keys()),
        expand("plotViolin_FpkmGt1_Tss1kTes1kGebodyHml/plots/{pair}.violin.pdf",pair=PAIR_KEYS),
        expand("ChromatinStateProfile/{pair}.ChromatinStateProfile_py.3x3.pdf",pair=SAMPLE_PAIRS.keys()),
        expand(f"ChromatinState_Violin/plots/{{pair}}.chromatinStates.violin.pdf", pair=PAIR_KEYS),
        expand("DSprofile50Reference-point/{pair}.profile50Reference-pointTss_py.pdf",pair=SAMPLE_PAIRS.keys()),
        expand("DSprofile50Reference-point/{pair}.profile50Reference-pointTes_py.pdf",pair=SAMPLE_PAIRS.keys()),
        expand("DSChromatinStateProfile/{pair}.ChromatinStateProfile_py.3x3.pdf",pair=SAMPLE_PAIRS.keys())
    output:
        touch("done.snakemake.done")
