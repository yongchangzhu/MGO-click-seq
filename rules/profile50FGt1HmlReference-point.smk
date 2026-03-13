rule bamCoverageP50FGt1HmlRp:
    input:
        bam="mapped/{sample}.clean.bam"
    output:
        "profile50FGt1HmlReference-point/{sample}.bw"
    message:"bamCoverage and RPKM for sample {wildcards.sample}"
    threads:10
    shell:
        """
        bamCoverage \
        --bam {input.bam} \
        --outFileName {output} \
        --outFileFormat bigwig \
        -p {threads} \
        --binSize 500 \
        --normalizeUsing RPKM \
        --effectiveGenomeSize 2913022398 \
        --smoothLength 1500 \
        """
rule computeMatrixP50FGt1HmlRpTss:
    input:
        lambda wc: [
            f"profile50FGt1HmlReference-point/{SAMPLE_PAIRS[wc.pair][0]}.bw",
            f"profile50FGt1HmlReference-point/{SAMPLE_PAIRS[wc.pair][1]}.bw",
        ]
    output:
        gz="profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTss_computeMatrix.gz",
        tab="profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTss_computeMatrix.tab"
    message:
        "computeMatrix"
    threads: 10
    shell:
        """
        computeMatrix reference-point \
        --scoreFileName {input} \
        --regionsFileName {BedFpkmGt1Lgt50kHighEx} {BedFpkmGt1Lgt50kMediumEx} {BedFpkmGt1Lgt50kLowEx} \
        --outFileName {output.gz} \
        --outFileNameMatrix {output.tab} \
        --referencePoint TSS \
        --beforeRegionStartLength 10000 \
        --afterRegionStartLength 40000 \
        --numberOfProcessors {threads} \
        --smartLabels \
        --binSize 500
        """
rule plotProfileP50FGt1HmlRpTss:
    input:
        "profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTss_computeMatrix.gz"
    output:
        "profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTss.pdf"
    message:
        "plotProfileRp"
    shell:
        """
        plotProfile \
                --matrixFile {input} \
                --outFileName {output}\
                --yAxisLabel RPKM \
                --perGroup \
                --regionsLabel "High" "Medium" "Low" \
                --plotHeight 6 \
                --plotWidth 6 \
                --colors "#1F4E79" "#8B0000"
        """

rule plotProfileP50FGt1HmlRpTss_py:
    input:
        tab="profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTss_computeMatrix.tab"
    output:
        pdf="profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTss_py.pdf"
    message:
        "Plot 1x3 expression-stratified profiles from computeMatrix .tab (Python)"
    threads: 1
    params:
        upstream=10000,
        downstream=40000,
        bin_size=500,
        reference_label="TSS",
        y_min=0.35,
        y_max=0.7,

        groups=[
            ("High",        830), 
            ("Medium",  830), 
            ("Low",      830), 
        ],


        color0="#1F4E79",
        color1="#8B0000",

        figsize=(9.6, 3.2),
        linewidth=2,
        vline_style="--",
        vline_width=1,
    run:
        import os
        import numpy as np
        import pandas as pd
        import matplotlib.pyplot as plt

        tab = input.tab
        out_pdf = output.pdf

        upstream = int(params.upstream)
        downstream = int(params.downstream)
        bin_size = int(params.bin_size)
        ref_label = str(params.reference_label)
        groups = list(params.groups)


        s0, s1 = SAMPLE_PAIRS[wildcards.pair]
        colors = {s0: str(params.color0), s1: str(params.color1)}

        figsize = tuple(params.figsize)
        lw = float(params.linewidth)

        if (upstream + downstream) % bin_size != 0:
            raise ValueError(
                f"(upstream+downstream) must be divisible by bin_size. "
                f"Got upstream={upstream}, downstream={downstream}, bin_size={bin_size}."
            )
        n_bins = (upstream + downstream) // bin_size
        expected_nrow = sum(n for _, n in groups)

        with open(tab, "r") as f:
            _ = f.readline()
            _ = f.readline()
            header_fields = f.readline().rstrip("\n").split("\t")
        
        n_groups = len(groups)
        expected_header_cols = n_groups + 2 * n_bins
        if len(header_fields) != expected_header_cols:
            raise ValueError(
                f"Unexpected header field count: {len(header_fields)} "
                f"(expected {expected_header_cols})."
            )
        colnames = header_fields[n_groups:]

        df = pd.read_csv(tab, sep="\t", header=None, skiprows=3, engine="python")

        expected_ncol = 2 * n_bins
        if df.shape[1] != expected_ncol:
            raise ValueError(
                f"Unexpected data ncol={df.shape[1]} (expected {expected_ncol})."
            )
        df.columns = colnames

        if df.shape[0] != expected_nrow:
            raise ValueError(f"Unexpected nrow={df.shape[0]} (expected {expected_nrow}).")

        x_kb = (np.arange(-upstream, downstream, bin_size) + bin_size / 2) / 1000.0

        #  1×3
        fig, axes = plt.subplots(1, 3, figsize=figsize, sharex=True, sharey=True)

        row_start = 0
        for ax, (gname, n_rows) in zip(axes, groups):
            row_end = row_start + n_rows

            mat0 = df.iloc[row_start:row_end, 0:n_bins].apply(pd.to_numeric, errors="coerce")
            mat1 = df.iloc[row_start:row_end, n_bins:2*n_bins].apply(pd.to_numeric, errors="coerce")

            mean0 = mat0.mean(axis=0).to_numpy()
            mean1 = mat1.mean(axis=0).to_numpy()

            ax.plot(x_kb, mean0, color=colors[s0], lw=lw, label=s0)
            ax.plot(x_kb, mean1, color=colors[s1], lw=lw, label=s1)


            ax.set_ylim(float(params.y_min), float(params.y_max))
            ax.set_xlim(-upstream / 1000.0, downstream / 1000.0)

            step_kb = 10
            ticks = np.arange(-upstream / 1000.0, downstream / 1000.0 + 1e-9, step_kb)
            ticklabels = [ref_label if abs(t) < 1e-9 else f"{int(t)}" for t in ticks]
            ax.set_xticks(ticks)
            ax.set_xticklabels(ticklabels)

            ax.set_title(gname, fontsize=10)
            row_start = row_end

        axes[0].set_ylabel("Signal (RPKM)")
        for ax in axes:
            ax.set_xlabel("Distance from reference point (kb)")

        axes[0].legend(frameon=False, loc="best")

        plt.tight_layout()
        os.makedirs(os.path.dirname(out_pdf), exist_ok=True)
        plt.savefig(out_pdf)
        plt.close(fig)
rule computeMatrixP50FGt1HmlRpTes:
    input:
        lambda wc: [
            f"profile50FGt1HmlReference-point/{SAMPLE_PAIRS[wc.pair][0]}.bw",
            f"profile50FGt1HmlReference-point/{SAMPLE_PAIRS[wc.pair][1]}.bw",
        ]
    output:
        gz="profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTes_computeMatrix.gz",
        tab="profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTes_computeMatrix.tab"
    message:
        "computeMatrix"
    threads: 10
    shell:
        """
        computeMatrix reference-point \
        --scoreFileName {input} \
        --regionsFileName {BedFpkmGt1Lgt50kHighEx} {BedFpkmGt1Lgt50kMediumEx} {BedFpkmGt1Lgt50kLowEx} \
        --outFileName {output.gz} \
        --outFileNameMatrix {output.tab} \
        --referencePoint TES \
        --beforeRegionStartLength 25000 \
        --afterRegionStartLength 25000 \
        --numberOfProcessors {threads} \
        --smartLabels \
        --binSize 500
        """
rule plotProfileP50FGt1HmlRpTes:
    input:
        "profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTes_computeMatrix.gz"
    output:
        "profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTes.pdf"
    message:
        "plotProfileRp"
    shell:
        """
        plotProfile \
                --matrixFile {input} \
                --outFileName {output}\
                --yAxisLabel RPKM \
                --perGroup \
                --regionsLabel "High" "Medium" "Low" \
                --plotHeight 6 \
                --plotWidth 6 \
                --colors "#1F4E79" "#8B0000"
        """


rule plotProfileP50FGt1HmlRpTes_py:
    input:
        tab="profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTes_computeMatrix.tab"
    output:
        pdf="profile50FGt1HmlReference-point/{pair}.profile50Reference-pointTes_py.pdf"
    message:
        "Plot 1x3 expression-stratified profiles from computeMatrix .tab (Python)"
    threads: 1
    params:
        upstream=25000,
        downstream=25000,
        bin_size=500,
        reference_label="TES",
        y_min=0.35,
        y_max=0.7,

        groups=[
            ("High",        830),  
            ("Medium",  830),  
            ("Low",      830), 
        ],


        color0="#1F4E79",
        color1="#8B0000",


        figsize=(9.6, 3.2),
        linewidth=2,
        vline_style="--",
        vline_width=1,
    run:
        import os
        import numpy as np
        import pandas as pd
        import matplotlib.pyplot as plt

        tab = input.tab
        out_pdf = output.pdf

        upstream = int(params.upstream)
        downstream = int(params.downstream)
        bin_size = int(params.bin_size)
        ref_label = str(params.reference_label)
        groups = list(params.groups)

        s0, s1 = SAMPLE_PAIRS[wildcards.pair]
        colors = {s0: str(params.color0), s1: str(params.color1)}

        figsize = tuple(params.figsize)
        lw = float(params.linewidth)

        if (upstream + downstream) % bin_size != 0:
            raise ValueError(
                f"(upstream+downstream) must be divisible by bin_size. "
                f"Got upstream={upstream}, downstream={downstream}, bin_size={bin_size}."
            )
        n_bins = (upstream + downstream) // bin_size
        expected_nrow = sum(n for _, n in groups)

        with open(tab, "r") as f:
            _ = f.readline()
            _ = f.readline()
            header_fields = f.readline().rstrip("\n").split("\t")
        
        n_groups = len(groups)
        expected_header_cols = n_groups + 2 * n_bins
        if len(header_fields) != expected_header_cols:
            raise ValueError(
                f"Unexpected header field count: {len(header_fields)} "
                f"(expected {expected_header_cols})."
            )
        colnames = header_fields[n_groups:]

        df = pd.read_csv(tab, sep="\t", header=None, skiprows=3, engine="python")

        expected_ncol = 2 * n_bins
        if df.shape[1] != expected_ncol:
            raise ValueError(
                f"Unexpected data ncol={df.shape[1]} (expected {expected_ncol})."
            )
        df.columns = colnames

        if df.shape[0] != expected_nrow:
            raise ValueError(f"Unexpected nrow={df.shape[0]} (expected {expected_nrow}).")

        x_kb = (np.arange(-upstream, downstream, bin_size) + bin_size / 2) / 1000.0

        #  1×3
        fig, axes = plt.subplots(1, 3, figsize=figsize, sharex=True, sharey=True)

        row_start = 0
        for ax, (gname, n_rows) in zip(axes, groups):
            row_end = row_start + n_rows

            mat0 = df.iloc[row_start:row_end, 0:n_bins].apply(pd.to_numeric, errors="coerce")
            mat1 = df.iloc[row_start:row_end, n_bins:2*n_bins].apply(pd.to_numeric, errors="coerce")

            mean0 = mat0.mean(axis=0).to_numpy()
            mean1 = mat1.mean(axis=0).to_numpy()

            ax.plot(x_kb, mean0, color=colors[s0], lw=lw, label=s0)
            ax.plot(x_kb, mean1, color=colors[s1], lw=lw, label=s1)

#            ax.axvline(0, ls=str(params.vline_style), lw=float(params.vline_width))
            ax.set_ylim(float(params.y_min), float(params.y_max))
            ax.set_xlim(-upstream / 1000.0, downstream / 1000.0)

            ticks = [-20, -10, 0, 10, 20]
            ticklabels = ["-20", "-10", ref_label, "10", "20"]
            ax.set_xticks(ticks)
            ax.set_xticklabels(ticklabels)

            ax.set_title(gname, fontsize=10)
            row_start = row_end

        axes[0].set_ylabel("Signal (RPKM)")
        for ax in axes:
            ax.set_xlabel("Distance from reference point (kb)")

        axes[0].legend(frameon=False, loc="best")

        plt.tight_layout()
        os.makedirs(os.path.dirname(out_pdf), exist_ok=True)
        plt.savefig(out_pdf)
        plt.close(fig)
