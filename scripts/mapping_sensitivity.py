#!/usr/bin/env python3
"""Do the adjusted correlation results depend on identifier-mapping quality?"""
import argparse
import pandas as pd
from scipy import stats

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--genes", default="results/validation/gene_results.csv")
ap.add_argument("--mapping", default="results/mapping/identifier_mapping_report.csv")
ap.add_argument("--model", default="pam50_purity")
ap.add_argument("--out", default="results/mapping/sensitivity_analysis.csv")
a = ap.parse_args()

g = pd.read_csv(a.genes, keep_default_na=False, na_values=[""])
m = pd.read_csv(a.mapping, keep_default_na=False, na_values=[""])
g["symbol"] = g["gene"].astype(str).str.strip().str.upper()
d = g.merge(m[["symbol", "status", "match_type"]], on="symbol", how="left", validate="one_to_one")
if d.status.isna().any():
    raise SystemExit(f"{int(d.status.isna().sum())} genes missing from the mapping report")
d = d[d[f"p_{a.model}"].notna()]

scenarios = {
    "all_shared": d.status.notna(),
    "unique_only": d.status.eq("unique"),
    "approved_symbol_only": d.status.eq("unique") & d.match_type.eq("approved"),
    "not_unique": d.status.ne("unique"),
}
rows = []
for name, keep in scenarios.items():
    s = d[keep]
    if len(s):
        fdr = stats.false_discovery_control(s[f"p_{a.model}"], method="bh")   # redone per scenario
        rows.append((name, len(s), s[f"rho_{a.model}"].median(), int((fdr < .05).sum()), (fdr < .05).mean()))
out = pd.DataFrame(rows, columns=["scenario", "genes_tested", "median_rho", "significant", "sig_fraction"])
out.to_csv(a.out, index=False)
print(out.to_string(index=False))
