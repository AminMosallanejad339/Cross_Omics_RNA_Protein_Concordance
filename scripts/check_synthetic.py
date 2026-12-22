#!/usr/bin/env python3
"""Synthetic check: genes 0-199 truly linked, 200-399 share only purity/subtype."""
import subprocess, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd

rng = np.random.default_rng(0)
n, g = 122, 400
ids = [f"S{i}" for i in range(n)]
pam = rng.choice(["LumA", "LumB", "Her2", "Basal", "Normal-like"], n, p=[.4, .25, .12, .19, .04])
pur = rng.uniform(.2, .9, n)
conf = 4 * pur + pd.factorize(pam)[0] * .7
x = rng.normal(size=(g, n)) + conf
y = rng.normal(size=(g, n)) + conf
y[:200] += 1.0 * (x[:200] - conf)
x[rng.random(x.shape) < .1] = np.nan
genes = [f"G{i}" for i in range(g)]
with tempfile.TemporaryDirectory() as d:
    d = Path(d)
    for name, m in (("rna", x), ("prot", y)):
        pd.DataFrame(m, genes, ids).to_csv(d / f"{name}.tsv", sep="\t")
    pd.DataFrame({"PAM50": pam, "TumorPurity": pur}, ids).to_csv(d / "clin.tsv", sep="\t")
    (d / "sets.gmt").write_text("linked\tna\t" + "\t".join(genes[:100]) + "\n")
    here = Path(__file__).resolve().parent
    subprocess.run([sys.executable, str(here / "validate_concordance.py"), "--rna", str(d / "rna.tsv"),
                    "--protein", str(d / "prot.tsv"), "--clinical", str(d / "clin.tsv"),
                    "--gmt", str(d / "sets.gmt"), "--permutations", "2000", "--out", str(d / "out")],
                   check=True, stdout=subprocess.DEVNULL)
    r = pd.read_csv(d / "out/gene_results.csv", index_col=0).loc[genes]
    e = pd.read_csv(d / "out/pathway_enrichment.csv")
for m in ("raw", "pam50_purity", "perm"):
    s = r[f"fdr_{m}"] < .05
    print(f"{m:14s} power={s[:200].mean():.3f} false_positive={s[200:].mean():.3f}")
assert (r.fdr_raw[200:] < .05).mean() > .5, "confounding should show up in raw"
assert (r.fdr_pam50_purity[200:] < .05).mean() < .05
assert (r.fdr_perm[200:] < .05).mean() < .05
assert (r.fdr_perm[:200] < .05).mean() > .95
assert e.fdr[0] < .05
print("PASS")
