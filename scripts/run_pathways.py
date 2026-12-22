#!/usr/bin/env python3
"""KEGG-wise comparison of adjusted RNA-protein correlations against all other tested genes."""
import pandas as pd
from validate_concordance import enrich

g = pd.read_csv("results/validation/gene_results.csv", index_col=0, keep_default_na=False, na_values=[""])
g.index = g.index.astype(str).str.strip().str.upper()
r = enrich(g, "rho_pam50_purity", "data/input/KEGG_2021_Human.gmt")
r.to_csv("results/validation/pathway_concordance.csv", index=False)
sig = r[r.fdr < 0.05]
print(f"{len(sig)} pathways with FDR<0.05: {(sig.rank_biserial < 0).sum()} lower, {(sig.rank_biserial > 0).sum()} higher")
