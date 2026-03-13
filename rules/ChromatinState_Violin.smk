# vim: ft=python
# Snakefile: chromatin states (BED) -> multiBamSummary rawCounts -> per-pair violin (RPKM)
# =========================
# 1) Chromatin state BEDs
# =========================
CHROM_STATE_DIR = "chromatinState/"

STATE_BEDS = {
    "TSSA":     f"{CHROM_STATE_DIR}/HEK293T.hg38.TssA.merged.bed",
    "Tx":       f"{CHROM_STATE_DIR}/HEK293T.hg38.Tx.merged.bed",
    "TxWk":     f"{CHROM_STATE_DIR}/HEK293T.hg38.TxWk.merged.sub20000.stratified.seed1.bed",
    "EnhA":     f"{CHROM_STATE_DIR}/HEK293T.hg38.EnhA_ComEnhA1AndEnhA2.merged.bed",
    "EnhWk":    f"{CHROM_STATE_DIR}/HEK293T.hg38.EnhWk.merged.sub20000.stratified.seed1.bed",
    "ReprPC":   f"{CHROM_STATE_DIR}/HEK293T.hg38.ReprPC.merged.bed",
    "ReprPCWk": f"{CHROM_STATE_DIR}/HEK293T.hg38.ReprPCWk.merged.bed",
    "Quies":    f"{CHROM_STATE_DIR}/HEK293T.hg38.Quies.sub20000.stratified.seed1.bed",
    "Het":      f"{CHROM_STATE_DIR}/HEK293T.hg38.Het.merged.sub20000.stratified.seed1.bed",
}

STATE_FULLNAME = {
    "TSSA":     "Active TSS",
    "Tx":       "Strong transcription",
    "TxWk":     "Weak transcription",
    "EnhA":     "Active enhancer",
    "EnhWk":    "Weak enhancer",
    "ReprPC":   "Polycomb repressed",
    "ReprPCWk": "Weak polycomb repressed",
    "Quies":    "Quiescent / Low",
    "Het":      "Heterochromatin",
}

STATES = list(STATE_BEDS.keys()) 

# =========================
# 2) Samples / pairs
# =========================

PAIR_KEYS = list(SAMPLE_PAIRS.keys())
PAIR_SAMPLES = sorted({s for a, b in SAMPLE_PAIRS.values() for s in (a, b)})

# =========================
# 4) multiBamSummary per state
# =========================
rule multi_summary_stateChromatinState_Violin:
    input:
        bams = lambda wc: expand("mapped/{sample}.clean.bam", sample=SAMPLES),
        bed  = lambda wc: STATE_BEDS[wc.state]
    output:
        raw = f"ChromatinState_Violin/rawCounts/{{state}}.rawCounts.tab"
    threads: 10
    shell:
        r"""
        mkdir -p ChromatinState_Violin/rawCounts
        multiBamSummary BED-file \
            --bamfiles {input.bams} \
            --BED {input.bed} \
            --outRawCounts {output.raw} \
            --smartLabels \
            -p {threads}
        """

# =========================
# 5) Plot per pair: 3x3 violins (RPKM) across states
# =========================
CACHE_DIR = f"ChromatinState_Violin/cache"


rule compute_pair_ChromatinState_cache:
    input:
        raw_counts = expand(f"ChromatinState_Violin/rawCounts/{{state}}.rawCounts.tab", state=STATES),
        reads = expand("mapped/{sample}.total_reads.txt", sample=PAIR_SAMPLES)
    output:
        cache = f"ChromatinState_Violin/cache/{{pair}}.chromatinStates.rpkm_ylims.pkl"
    threads: 1
    run:
        import os
        import pickle
        import pandas as pd
        import numpy as np

        pair_key = wildcards.pair
        if pair_key not in SAMPLE_PAIRS:
            raise KeyError(f"pair {pair_key} not found in SAMPLE_PAIRS")
        sA, sB = SAMPLE_PAIRS[pair_key]

        # ---- total reads ----
        total_reads = {}
        for read_file in input.reads:
            base = os.path.basename(read_file).replace(".total_reads.txt", "")
            with open(read_file) as f:
                total_reads[base] = int(f.read().strip())

        for x in (sA, sB):
            if x not in total_reads:
                raise KeyError(f"Missing total_reads for sample {x} (pair {pair_key})")

        # ---- read each state's rawCounts -> RPKM for (sA,sB) ----
        state_rpkm = {}
        for rc_path, state in zip(input.raw_counts, STATES):
            df = pd.read_csv(rc_path, sep="\t", header=0)

            region_len = df.iloc[:, 2] - df.iloc[:, 1]
            if not (region_len > 0).all():
                raise ValueError(f"Non-positive region length in {rc_path}")

            rpkm_df = pd.DataFrame(index=df.index)

            for col in df.columns[3:]:
                clean = str(col).strip('"').strip("'")
                last = os.path.basename(clean)
                base = last.split(".")[0]

                if base not in (sA, sB):
                    continue

                rpkm_df[base] = df[col] * 1e9 / (total_reads[base] * region_len)

            missing = [x for x in (sA, sB) if x not in rpkm_df.columns]
            if missing:
                raise KeyError(
                    f"state={state}, pair={pair_key}: missing samples in rawCounts: {missing}\n"
                    f"Tip: check header of {rc_path} to see actual column names."
                )

            state_rpkm[state] = rpkm_df[[sA, sB]].replace([np.inf, -np.inf], np.nan)

        # ---- pooled y-lims (robust): 1%~99% quantiles ----
        pooled = pd.concat([state_rpkm[s].stack() for s in STATES], axis=0).dropna()
        if pooled.empty:
            raise ValueError("All values are NaN after RPKM calculation.")
        ylo, yhi = pooled.quantile(0.01), pooled.quantile(0.99)
        if not np.isfinite(ylo) or not np.isfinite(yhi) or yhi <= ylo:
            ylo, yhi = pooled.min(), pooled.max()
        pad = (yhi - ylo) * 0.10 if yhi > ylo else 1.0
        yminset, ymaxset = max(0, ylo - pad), yhi + pad

        os.makedirs(os.path.dirname(output.cache), exist_ok=True)

        payload = {
            "pair": pair_key,
            "sA": sA,
            "sB": sB,
            "states": STATES,
            "ymin": float(yminset),
            "ymax": float(ymaxset),
            "state_rpkm": state_rpkm,   # dict[state] -> DataFrame([sA,sB])
        }

        with open(output.cache, "wb") as f:
            pickle.dump(payload, f, protocol=pickle.HIGHEST_PROTOCOL)


#Y axes min max for each pair
PAIR_YLIMS = {
    "A":   (0.0, 1.3),
    "B":   (0.0, 1.4),
    "C": (0.0, 1.2),
    "D":  (0.0, 1.6),
}

rule plot_pair_ChromatinState_Violin:
    input:
        cache = f"ChromatinState_Violin/cache/{{pair}}.chromatinStates.rpkm_ylims.pkl"
    output:
        pdf = f"ChromatinState_Violin/plots/{{pair}}.chromatinStates.violin.pdf"
    threads: 1
    run:
        import os
        import pickle
        import numpy as np
        from datetime import datetime
        import matplotlib as mpl
        mpl.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
        from matplotlib.lines import Line2D
        from scipy.stats import wilcoxon
        import subprocess

        plt.rcParams.update({
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans"],

            "font.size": 7,
            "axes.titlesize": 7,
            "axes.labelsize": 7,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
        })

        # ---- load cache ----
        with open(input.cache, "rb") as f:
            obj = pickle.load(f)

        pair_key = obj["pair"]
        sA, sB = obj["sA"], obj["sB"]
        yminset, ymaxset = obj["ymin"], obj["ymax"]
        # ---- pair-specific y-lims override (plot-only) ----
        if pair_key in PAIR_YLIMS:
            ymin_override, ymax_override = PAIR_YLIMS[pair_key]
            if ymin_override is not None:
                yminset = ymin_override
            if ymax_override is not None:
                ymaxset = ymax_override

        state_rpkm = obj["state_rpkm"]

        # ---- add tiny jitter for smoother KDE (violin only) ----
        def add_jitter(x, eps=0.0, seed=1):
            rng = np.random.default_rng(seed)
            x = np.asarray(x, dtype=float)
            return x + rng.normal(0, eps, size=x.shape)

        def to_superscript(n: int) -> str:
            return str(n).translate(str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻"))

        # ---- plot: 3x3 panel ----
        n = len(STATES)
        ncols = 3
        nrows = int(np.ceil(n / ncols))

        fig_width_mm = 149
        fig_height_mm = 162

        fig, axes = plt.subplots(
            nrows, ncols,
            figsize=(fig_width_mm / 25.4, fig_height_mm / 25.4),
            squeeze=False
        )

        #
        axes = axes.flatten()

        for i, state in enumerate(STATES):
            ax = axes[i]
            rpkm_df = state_rpkm[state]

            # ---- original (no jitter) for box/median/stats ----
            vA = rpkm_df[sA].dropna()
            vB = rpkm_df[sB].dropna()
            vals_raw = [vA, vB]

            # ---- jittered for violin only ----
            vals_violin = [
                add_jitter(vA.values, eps=0, seed=1),
                add_jitter(vB.values, eps=0, seed=2),
            ]

            vp = ax.violinplot(
                vals_violin,
                showmeans=False,
                showmedians=False,
                showextrema=False,
                points=400,
                widths=0.45,
                bw_method=0.3,
            )
            for body in vp["bodies"]:
                body.set_edgecolor("gray")
                body.set_linewidth(0.5)

            # box + median (manual) using RAW values
            w = 0.08
            for xi, series in enumerate(vals_raw, start=1):
                if series.empty:
                    continue
                q1, q3 = series.quantile([0.25, 0.75])
                iqr = q3 - q1
                low = series[series >= q1 - 1.5 * iqr].min()
                high = series[series <= q3 + 1.5 * iqr].max()
                med = series.median()

                ax.add_patch(Rectangle((xi - w/2, q1), w, iqr, fill=True,
                                       facecolor="dimgray", edgecolor="none"))
                ax.add_line(Line2D([xi, xi], [low, q1], linewidth=0.5, alpha=0.6))
                ax.add_line(Line2D([xi, xi], [q3, high], linewidth=0.5, alpha=0.6))
                #Median wihite dot
                ax.plot(xi, med, marker="o", markersize=w * 30,
                        markerfacecolor="white", markeredgecolor="black", markeredgewidth=0.5, zorder=5)

                # median value label
                ax.text(
                    xi + 0.08,
                    med,
                    f"{med:.3f}",
                    va="center",
                    ha="left",
                    fontsize=7,
                    zorder=6,
                    clip_on=False
                )

            # p-value (paired Wilcoxon across regions) using RAW (no jitter)
            s1 = rpkm_df[sA]
            s2 = rpkm_df[sB]
            valid = s1.notna() & s2.notna()
            try:
                stat, p = wilcoxon(s1[valid], s2[valid])
                #
                if np.isfinite(p):
                    if p >= 1e-3:
                        p_str = f"p = {p:.3f}"
                    elif p >= 1e-300:
                        p_str = f"p = {p:.2e}"
                    else:
                        p_str = "p < 1.00e-300"

                    span = (ymaxset - yminset) if (ymaxset > yminset) else 1.0
                    line_y = ymaxset + 0.02 * span
                    line_h = 0.02 * span

                    ax.plot([1, 1, 2, 2],
                            [line_y, line_y + line_h, line_y + line_h, line_y],
                            lw=0.8, c="black", zorder=10, clip_on=False)

                    ax.text(1.5, line_y + line_h, p_str,
                            ha="center", va="bottom",
                            fontsize=8, zorder=11, clip_on=False)



            except Exception:
                pass

            ax.set_title(STATE_FULLNAME.get(state, state), pad=22)
            ax.set_xticks([1, 2])
            ax.set_xticklabels(["0 h", "8 h"], rotation=0, ha="right") #name of x axes
            ax.set_ylim(yminset, ymaxset)
            #minor ticks
            from matplotlib.ticker import MultipleLocator, AutoMinorLocator

            ax.yaxis.set_major_locator(MultipleLocator(0.2))

#            ax.yaxis.set_minor_locator(AutoMinorLocator(2)) 


            ax.tick_params(axis="y", which="minor",
                           length=2,
                           width=0.4,
                           direction="out")

            #
            ax.set_xlim(0.5, 2.5)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

            if i % ncols == 0:
                ax.set_ylabel("RPKM")

        for j in range(len(STATES), len(axes)):
            axes[j].axis("off")

        out_dir = os.path.dirname(output.pdf)
        os.makedirs(out_dir, exist_ok=True)

        fig.suptitle(pair_key, y=0.995, fontsize=9)
        fig.tight_layout(rect=[0, 0, 1, 0.98])
        fig.savefig(output.pdf)
