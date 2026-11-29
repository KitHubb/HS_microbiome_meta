from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]


def paired_forest():
    source = ROOT / "05_ppt" / "04_final_tables" / "paired_hsl_hsn_random_effects_meta.tsv"
    output = ROOT / "04_Analysis" / "microbiome_pilot" / "outputs" / "forest_hsl_vs_hsn_clean.png"
    d = pd.read_csv(source, sep="\t").sort_values(["fdr_meta", "p_value"]).head(15)
    d = d.sort_values("pooled_effect_clr").reset_index(drop=True)
    y = range(len(d))
    colors = ["#d62728" if x > 0 else "#1f77b4" for x in d["pooled_effect_clr"]]
    fig, ax = plt.subplots(figsize=(7.0, 6.2))
    ax.axvline(0, color="#888888", lw=0.8)
    ax.hlines(y, d["ci_low"], d["ci_high"], color=colors, lw=1.2)
    ax.scatter(d["pooled_effect_clr"], y, c=colors, s=28, zorder=3)
    ax.set_yticks(list(y), d["genus"])
    ax.set_xlabel("Pooled within-subject CLR difference (HSL - HSN)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", color="#e7e7e7", lw=0.6)
    fig.tight_layout()
    fig.savefig(output, dpi=240, facecolor="white")


if __name__ == "__main__":
    paired_forest()
