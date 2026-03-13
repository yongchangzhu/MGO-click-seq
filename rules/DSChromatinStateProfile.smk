

CHROM_STATE_DIR = "chromatinState/"

# ---- individual BED paths----
BED_TSSA     = f"{CHROM_STATE_DIR}/HEK293T.hg38.TssA.merged.bed"
BED_TX       = f"{CHROM_STATE_DIR}/HEK293T.hg38.Tx.merged.bed"
BED_TXWK     = f"{CHROM_STATE_DIR}/HEK293T.hg38.TxWk.merged.sub20000.stratified.seed1.bed"

BED_ENHA     = f"{CHROM_STATE_DIR}/HEK293T.hg38.EnhA_ComEnhA1AndEnhA2.merged.bed"
BED_ENHWK    = f"{CHROM_STATE_DIR}/HEK293T.hg38.EnhWk.merged.sub20000.stratified.seed1.bed"

BED_REPRPC   = f"{CHROM_STATE_DIR}/HEK293T.hg38.ReprPC.merged.bed"
BED_REPRPCWK= f"{CHROM_STATE_DIR}/HEK293T.hg38.ReprPCWk.merged.bed"

BED_HET      = f"{CHROM_STATE_DIR}/HEK293T.hg38.Het.merged.sub20000.stratified.seed1.bed"
BED_QUIES    = f"{CHROM_STATE_DIR}/HEK293T.hg38.Quies.sub20000.stratified.seed1.bed"

# ---- list used by rules ----
CHROMATIN_STATES = [
    BED_TSSA,
    BED_TX,
    BED_TXWK,
    BED_ENHA,
    BED_ENHWK,
    BED_REPRPC,
    BED_REPRPCWK,
    BED_QUIES,
    BED_HET,
]



rule bamCoverageChromatinStateProfile:
    input:
        bam="mapped/{sample}.ds.clean.bam"
    output:
        "DSChromatinStateProfile/{sample}.bw"
    message:"bamCoverageChromatinStateProfile"
    threads:5
    shell:
        """
        bamCoverage \
        --bam {input.bam} \
        --outFileName {output} \
        --outFileFormat bigwig \
        -p {threads} \
        --binSize 100 \
        --normalizeUsing RPKM \
        --effectiveGenomeSize 2913022398
        """

rule computeMatrixChromatinStateProfile:
    input:
        bw=lambda wc: [
            f"DSChromatinStateProfile/{SAMPLE_PAIRS[wc.pair][0]}.bw",
            f"DSChromatinStateProfile/{SAMPLE_PAIRS[wc.pair][1]}.bw",
           ],
        bed=CHROMATIN_STATES
    output:
        gz="DSChromatinStateProfile/{pair}.computeMatrix.gz",              
    message:
        "computeMatrix"
    threads: 5
    shell:
        """
        computeMatrix scale-regions \
        --scoreFileName {input.bw} \
        --regionsFileName {input.bed} \
        --outFileName {output.gz} \
        --startLabel Start \
        --beforeRegionStartLength 500 \
        --regionBodyLength 1500 \
        --endLabel End \
        --afterRegionStartLength 500 \
        --numberOfProcessors {threads} \
        --smartLabels \
        --binSize 100
        """

rule plotProfileChromatinStateProfile:
    input:
        "DSChromatinStateProfile/{pair}.computeMatrix.gz"
    output:
        pdf="DSChromatinStateProfile/{pair}.ChromatinStateProfile.pdf",
        tab="DSChromatinStateProfile/{pair}.ChromatinStateProfile.tab"
    message:
        "plotProfile"
    shell:
        """
        plotProfile \
                --matrixFile {input} \
                --outFileName {output.pdf} \
                --yAxisLabel RPKM \
                --perGroup \
                --regionsLabel "TSSA" "Tx" "TxWk" "EnhA" "EnhWk" "ReprPC" "ReprPCWk" "Quies" "Het" \
                --colors "#1F4E79" "#8B0000" \
                --outFileNameData {output.tab} \
                --startLabel Start \
                --endLabel End
        """

rule plotChromatinStateProfile_py:
    input:
        tab="DSChromatinStateProfile/{pair}.ChromatinStateProfile.tab"
    output:
        pdf="DSChromatinStateProfile/{pair}.ChromatinStateProfile_py.3x3.pdf"
    params:
        upstream=500,
        body=1500,
        downstream=500,
        bin_size=100,
        states=["TSSA","Tx","TxWk","EnhA","EnhWk","ReprPC","ReprPCWk","Quies","Het"],
        state_labels={
            "TSSA":     "Active TSS",
            "Tx":       "Strong transcription",
            "TxWk":     "Weak transcription",
            "EnhA":     "Active enhancer",
            "EnhWk":    "Weak enhancer",
            "ReprPC":   "Polycomb repressed",
            "ReprPCWk": "Weak polycomb repressed",
            "Quies":    "Quiescent / Low",
            "Het":      "Heterochromatin",
        },
        colors=["#1F4E79", "#8B0000"],
        y_label="RPKM",
        title="Chromatin state profiles (3×3)",
         y_min=0.8,
        y_max=1.53,
        y_pad_frac=0.05
    run:
        import numpy as np
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.ticker import AutoMinorLocator

        y_min_param = params.y_min
        y_max_param = params.y_max

        tab_path = input.tab
        out_pdf = output.pdf

        upstream   = int(params.upstream)
        body       = int(params.body)
        downstream = int(params.downstream)
        bin_size   = int(params.bin_size)

        states = list(params.states)
        state_labels = dict(params.state_labels)
        colors = list(params.colors)
        y_label = str(params.y_label)
        suptitle = str(params.title)
        y_pad_frac = float(params.y_pad_frac)

        expected_bins = (upstream + body + downstream) // bin_size
        if expected_bins <= 0:
            raise ValueError(f"expected_bins <= 0: {expected_bins}")

        rows = []
        with open(tab_path, "r") as f:
            _ = f.readline()
            _ = f.readline()
            for line in f:
                line = line.rstrip("\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue

                sample = parts[0]
                state = parts[1]

                vals = []
                for x in parts[2:]:
                    try:
                        vals.append(float(x))
                    except ValueError:
                        vals.append(np.nan)

                if len(vals) < expected_bins:
                    vals.extend([np.nan] * (expected_bins - len(vals)))
                elif len(vals) > expected_bins:
                    vals = vals[:expected_bins]

                rows.append((sample, state, np.array(vals, dtype=float)))

        if not rows:
            raise RuntimeError(f"No data rows found in {tab_path}")

        samples_in_order = []
        seen = set()
        for s, st, v in rows:
            if s not in seen:
                samples_in_order.append(s)
                seen.add(s)

        # state -> sample -> vec
        data = {st: {} for st in states}
        for sample, state, vec in rows:
            if state in data:
                data[state][sample] = vec

        x_bp = (np.arange(expected_bins) + 0.5) * bin_size - upstream
        x_kb = x_bp / 1000.0
        start_kb = 0.0
        end_kb = body / 1000.0
        xtick_pos_kb = [
            - upstream / 1000.0,           # -0.5 kb
            0.0,                            # Start
            body / 1000.0,                  # End
            (body + downstream) / 1000.0    # +0.5 kb
        ]
        
        xtick_labels = [
            f"-{upstream/1000:.1f}",
            "Start",
            "End",
            f"{downstream/1000:.1f}"
        ]
        all_vals = []
        for st in states:
            for sample in samples_in_order:
                if sample in data[st]:
                    vec = data[st][sample]
                    if vec is not None:
                        all_vals.append(vec)

        if len(all_vals) == 0:
            raise RuntimeError(f"No matching states/samples found in {tab_path}")
        if y_min_param is not None or y_max_param is not None:
            y_min = float(y_min_param) if y_min_param is not None else None
            y_max = float(y_max_param) if y_max_param is not None else None
        else:
            all_concat = np.concatenate(all_vals)
            finite = all_concat[np.isfinite(all_concat)]
        
            if finite.size == 0:
                y_min, y_max = 0.0, 1.0
            else:
                y_min = float(np.min(finite))
                y_max = float(np.max(finite))
                if y_max == y_min:
                    eps = 0.1 if y_max == 0 else abs(y_max) * 0.1
                    y_min -= eps
                    y_max += eps
                else:
                    pad = (y_max - y_min) * y_pad_frac
                    y_min -= pad
                    y_max += pad
        fig, axes = plt.subplots(3, 3, figsize=(11, 9))
        axes = axes.flatten()

        for i, st in enumerate(states):
            ax = axes[i]

            for si, sample in enumerate(samples_in_order):
                if sample not in data[st]:
                    continue
                vec = data[st][sample]
                ax.plot(
                    x_kb, vec,
                    lw=1.8,
                    label=sample,
                    color=colors[si % len(colors)]
                )

            ax.set_title(state_labels.get(st, st))
            ax.axvline(start_kb, ls="--", lw=1, color="black", alpha=0.6)
            ax.axvline(end_kb,   ls="--", lw=1, color="black", alpha=0.6)
            ax.set_xlabel("Position (kb)")
            ax.set_xticks(xtick_pos_kb)
            ax.set_xticklabels(xtick_labels)
            ax.set_ylabel(y_label)

            ax.set_ylim(y_min, y_max)
            ax.yaxis.set_minor_locator(AutoMinorLocator(2))
            ax.tick_params(axis="y", which="minor", length=3, width=0.8)
            ax.tick_params(axis="y", which="major", length=6, width=1.2)


        for j in range(len(states), len(axes)):
            axes[j].axis("off")

        handles, labels = axes[0].get_legend_handles_labels()
        if handles:
            fig.legend(handles, labels, loc="upper center",
                       ncol=min(4, len(labels)), frameon=False)

        fig.suptitle(suptitle, y=1.02, fontsize=14)
        fig.tight_layout(rect=[0, 0, 1, 0.95])
        fig.savefig(out_pdf)
        plt.close(fig)

