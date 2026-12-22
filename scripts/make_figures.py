#!/usr/bin/env python3
"""Draw the three README figures from the validation outputs."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

out = Path("docs/figures")
out.mkdir(parents=True, exist_ok=True)
g = pd.read_csv("results/validation/gene_results.csv").dropna(subset=["rho_raw", "rho_pam50_purity"])
p = pd.read_csv("results/validation/pathway_concordance.csv")


def save(fig, name):
    fig.tight_layout()
    fig.savefig(out / name, dpi=200)
    plt.close(fig)


fig, ax = plt.subplots(figsize=(7, 4.5))
bins = np.linspace(-1, 1, 81)
for col, label, color in (("rho_raw", "Raw", "#0072B2"), ("rho_pam50_purity", "PAM50 + purity adjusted", "#D55E00")):
    ax.hist(g[col], bins=bins, histtype="step", linewidth=1.8, color=color, label=f"{label} (median {g[col].median():.3f})")
    ax.axvline(g[col].median(), color=color, linestyle="--", linewidth=1)
ax.set(xlabel="Gene-wise RNA-protein correlation", ylabel="Genes", title=f"{len(g):,} genes")
ax.legend(frameon=False, fontsize=8, loc="upper left")
save(fig, "correlation_distribution.png")

fig, ax = plt.subplots(figsize=(6, 5))
hb = ax.hexbin(g.rho_raw, g.rho_pam50_purity, gridsize=60, bins="log", cmap="viridis")
ax.plot([-.5, 1], [-.5, 1], color="black", linewidth=.8)
ax.set(xlabel="Raw Spearman rho", ylabel="Adjusted partial rho", title="Effect of adjustment")
fig.colorbar(hb, label="Genes (log scale)")
save(fig, "raw_vs_adjusted.png")

sig = p[p.fdr < 0.05].sort_values("rank_biserial")
top = pd.concat([sig[sig.rank_biserial < 0].head(10), sig[sig.rank_biserial > 0].tail(10)])
fig, ax = plt.subplots(figsize=(8, 6.5))
ax.barh(top.pathway, top.rank_biserial, color=np.where(top.rank_biserial < 0, "#D55E00", "#0072B2"))
ax.axvline(0, color="black", linewidth=.8)
ax.set(xlabel="Rank-biserial effect (pathway genes vs all others)", title="KEGG pathways with lowest and highest concordance")
ax.tick_params(axis="y", labelsize=8)
save(fig, "pathway_concordance.png")
print(f"Figures written to {out}")
