# vim: ft=python
# Snakefile: multiBamSummary(BED-file) -> rawCounts -> violin (RPKM) per pair (PDF per pair)

import os

GROUPS = ["FpkmGt1", "Fpkm01t1", "FpkmLt01"]

BED_FILES = {
    "FpkmGt1": "annotation/HEK293Tregions/FpkmGt1_0.1-1_Lesst0.1/Lgt5k/Tss1kTes1kGebody/HEK293T_highestFPKMperGene_Hg38.0base_FpkmGt1_Dgt2kclean_Lgt5kb_Tss1kTes1kGebody.bed",
    "Fpkm01t1": "annotation/HEK293Tregions/FpkmGt1_0.1-1_Lesst0.1/Lgt5k/Tss1kTes1kGebody/HEK293T_highestFPKMperGene_Hg38.0base_Fpkm0.1-1clean2_Lgt5kb_Tss1kTes1kGebody.bed",
    "FpkmLt01": "annotation/HEK293Tregions/FpkmGt1_0.1-1_Lesst0.1/Lgt5k/Tss1kTes1kGebody/HEK293T_highestFPKMperGene_Hg38.0base_FpkmLesst0.1_clean_Lgt5kb_Tss1kTes1kGebody.bed"
}

PAIR_KEYS = list(SAMPLE_PAIRS.keys())
PAIR_SAMPLES = sorted({s for a, b in SAMPLE_PAIRS.values() for s in (a, b)})


rule multi_summary:
    input:
        bams = expand("mapped/{sample}.clean.bam", sample=SAMPLES),
        bed  = lambda wc: BED_FILES[wc.group]
    output:
        raw = f"plotViolin_pairs/rawCounts/{{group}}.rawCounts.tab"
    threads: 3
    shell:
        r"""
        multiBamSummary BED-file \
            --bamfiles {input.bams} \
            --BED {input.bed} \
            --outRawCounts {output.raw} \
            --smartLabels \
            -p {threads}
        """

rule plot_pair_violin:
    input:
        raw_counts = expand(f"plotViolin_pairs/rawCounts/{{group}}.rawCounts.tab", group=GROUPS),
        reads = expand("mapped/{sample}.total_reads.txt", sample=PAIR_SAMPLES)
    output:
        pdf = f"plotViolin_pairs/plots/{{pair}}.violin.pdf",
        csv = f"plotViolin_pairs/plots/{{pair}}.violin_rpkm.csv"
    threads: 1
    run:
        import os
        import pandas as pd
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
            "font.size": 8,
            "axes.titlesize": 8,
            "axes.labelsize": 8,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "legend.fontsize": 8,
        })

        yminset = 0
        ymaxset = 0.8

        group_title_map = {
            "FpkmGt1": "FPKM ≥ 1",
            "Fpkm01t1": "0.1 ≤ FPKM < 1",
            "FpkmLt01": "FPKM < 0.1",
        }

        pair_title_map = {
            "MGan": "MG-an",
            "MGclick-seq_NEB": "MGclick-seq (NEB)",
            "NvpMG": "Nvp + MG-an",
        }
        pair_key = wildcards.pair
        if pair_key not in SAMPLE_PAIRS:
            raise KeyError(f"pair {pair_key} not found in SAMPLE_PAIRS")
        sA, sB = SAMPLE_PAIRS[pair_key]

        def pretty_sample(s: str) -> str:
            if s.endswith("0h"): return "0 h"
            if s.endswith("8h"): return "8 h"
            return s

        out_dir = os.path.dirname(output.pdf)
        os.makedirs(out_dir, exist_ok=True)

        total_reads = {}
        for read_file in input.reads:
            base = os.path.basename(read_file).replace(".total_reads.txt", "")
            with open(read_file) as f:
                total_reads[base] = int(f.read().strip())

        for x in (sA, sB):
            if x not in total_reads:
                raise KeyError(f"Missing total_reads for sample {x} (pair {pair_key})")

        group_rpkm = {}
        for rc, group in zip(input.raw_counts, GROUPS):
            df = pd.read_csv(rc, sep="\t", header=0)

            region_len = df.iloc[:, 2] - df.iloc[:, 1]
            if not (region_len > 0).all():
                raise ValueError(f"Non-positive region length in {rc}")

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
                    f"group={group}, pair={pair_key}: missing samples in rawCounts: {missing}\n"
                    f"Tip: check header of {rc} to see actual column names."
                )

            group_rpkm[group] = rpkm_df[[sA, sB]]
            export_df = df.iloc[:, 0:3].copy()
            export_df.columns = ["chr", "start", "end"]
            export_df["region_length"] = region_len
            export_df[sA] = rpkm_df[sA]
            export_df[sB] = rpkm_df[sB]

            group_rpkm[group + "__export"] = export_df
        export_list = []
        for group in GROUPS:
            tmp = group_rpkm[group + "__export"].copy()
            tmp.insert(0, "group", group)
            export_list.append(tmp)

        export_df = pd.concat(export_list, axis=0, ignore_index=True)
        export_df.to_csv(output.csv, index=False)
        fig, axes = plt.subplots(1, len(GROUPS), figsize=(2.5 * len(GROUPS), 3), squeeze=False)
        axes = axes[0]

        def to_superscript(n: int) -> str:
            return str(n).translate(str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻"))

        for idx, group in enumerate(GROUPS):
            ax = axes[idx]
            rpkm_df = group_rpkm[group]

            plot_order = [sA, sB]
            vals = [rpkm_df[sA], rpkm_df[sB]]

            vp = ax.violinplot(vals, showmeans=False, showmedians=False, showextrema=False)
            for body in vp["bodies"]:
                body.set_edgecolor("gray")
                body.set_linewidth(0.5)

            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

            # box + median
            w = 0.09
            for i, s in enumerate(plot_order, start=1):
                series = rpkm_df[s].replace([np.inf, -np.inf], np.nan).dropna()
                if series.empty:
                    continue
                q1, q3 = series.quantile([0.25, 0.75])
                iqr = q3 - q1
                low = series[series >= q1 - 1.5 * iqr].min()
                high = series[series <= q3 + 1.5 * iqr].max()
                med = series.median()

                ax.add_patch(Rectangle((i - w/2, q1), w, iqr, fill=True, facecolor="dimgray", edgecolor="none"))
                ax.add_line(Line2D([i, i], [low, q1], linewidth=0.5, alpha=0.6))
                ax.add_line(Line2D([i, i], [q3, high], linewidth=0.5, alpha=0.6))
                ax.plot(i, med, marker="o", markersize=w * 50, markerfacecolor="white", markeredgecolor="black")
                ax.text(i + 0.1, med, f"{med:.3f}", va="center", fontsize=8)

            # y + p
            ax.set_ylim(yminset, ymaxset)
            span = ymaxset - yminset if ymaxset > yminset else 1.0
            line_y = ymaxset + 0.02 * span
            line_h = 0.02 * span

            s1 = rpkm_df[sA].replace([np.inf, -np.inf], np.nan)
            s2 = rpkm_df[sB].replace([np.inf, -np.inf], np.nan)
            valid = s1.notna() & s2.notna()

            try:
                stat, p = wilcoxon(s1[valid], s2[valid])
                if not np.isnan(p):
                    ax.plot([1, 1, 2, 2], [line_y, line_y + line_h, line_y + line_h, line_y],
                            lw=0.8, c="black", zorder=10, clip_on=False)
                    if p > 1e-2:
                        p_str = rf"$\mathit{{p}}$ = {p:.2f}"
                    elif p >= 1e-300:
                        sci = f"{p:.2e}"
                        base_str, exp_str = sci.split("e")
                        exp_int = int(exp_str)
                        p_str = rf"$\mathit{{p}}$ = {base_str}×10{to_superscript(exp_int)}"
                    else:
                        p_str = r"$\mathit{p}$ < 1.00×10⁻³⁰⁰"

                    ax.text(1.5, line_y + line_h, p_str, ha="center", va="bottom",
                            fontsize=8, zorder=11, clip_on=False)
            except Exception as e:
                print(f"Could not compute Wilcoxon for pair={pair_key}, group={group}: {e}")

            ax.set_xticks([1, 2])
            ax.set_xticklabels([pretty_sample(sA), pretty_sample(sB)], rotation=0, ha="right")
            ax.set_title(group_title_map.get(group, group), pad=30)
            ax.set_ylabel("RPKM")

        fig.suptitle(pair_title_map.get(pair_key, pair_key), y=1.02, fontsize=9)
        fig.tight_layout()
        fig.savefig(output.pdf)

        backup = output.pdf.replace(".pdf", "_" + datetime.now().strftime("%Y%m%d_%H%M%S") + ".pdf")
        subprocess.run(["cp", output.pdf, backup], check=True)

