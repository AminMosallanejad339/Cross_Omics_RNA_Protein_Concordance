#!/usr/bin/env python3
"""Validation and completion steps for a gene-wise RNA-protein Spearman analysis.

Matrices: tab/comma separated, genes in rows, samples in columns, gene symbol first.
Clinical: one row per sample (use --transpose-clinical for LinkedOmics .tsi files).
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats


def read_table(path):
    sep = "," if str(path).endswith((".csv", ".csv.gz")) else "\t"
    return pd.read_csv(path, sep=sep, index_col=0, low_memory=False)


def read_matrix(path):
    m = read_table(path)
    if m.index.duplicated().any() or m.columns.duplicated().any():
        sys.exit(f"{path}: duplicated gene or sample IDs")
    m = m.apply(pd.to_numeric, errors="coerce")
    return m.replace([np.inf, -np.inf], np.nan)


def bh(p):
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        q[ok] = stats.false_discovery_control(p[ok], method="bh")
    return q


def design(clin, terms):
    """Intercept + covariates. Categorical terms become dummy columns."""
    cols = [pd.Series(1.0, index=clin.index, name="intercept")]
    for name, kind in terms:
        if kind == "cat":
            cols.append(pd.get_dummies(clin[name], prefix=name, drop_first=True, dtype=float))
        else:
            cols.append(pd.to_numeric(clin[name]).rank())
    return pd.concat(cols, axis=1).to_numpy(float)


def orth_basis(Z):
    u, s, _ = np.linalg.svd(Z, full_matrices=False)
    return u[:, s > s.max() * 1e-10]


def partial_spearman(x, y, Z):
    """Rank, residualize both on Z, correlate. df = n - 2 - (rank(Z) - 1)."""
    Q = orth_basis(Z)
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    ex, ey = rx - Q @ (Q.T @ rx), ry - Q @ (Q.T @ ry)
    den = np.sqrt((ex @ ex) * (ey @ ey))
    df = len(x) - 1 - Q.shape[1]
    if den < 1e-8 or df < 3:
        return np.nan, np.nan, None
    r = float(np.clip(ex @ ey / den, -1, 1))
    t = r * np.sqrt(df / max(1 - r * r, 1e-15))
    return r, float(2 * stats.t.sf(abs(t), df)), (Q, ex, ey)


def freedman_lane(r, parts, blocks, B, rng):
    """Two-sided permutation p-value; residuals are shuffled within blocks."""
    Q, ex, ey = parts
    n = len(ex)
    idx = np.tile(np.arange(n), (B, 1))
    for b in np.unique(blocks):
        pos = np.flatnonzero(blocks == b)
        idx[:, pos] = rng.permuted(idx[:, pos], axis=1)
    E = ey[idx]
    E -= (E @ Q) @ Q.T          # refit the nuisance model on each permutation
    rp = (E @ ex) / np.sqrt((E * E).sum(1) * (ex @ ex))
    return (1 + np.sum(np.abs(rp) >= abs(r) - 1e-12)) / (B + 1)


def enrich(genes, col, gmt, min_size=10, max_size=500):
    """Competitive rank test: are a set's correlations higher/lower than the rest?"""
    v = genes[col].dropna()
    rows = []
    for line in Path(gmt).read_text().splitlines():
        parts = line.split("\t")
        inside = v.index.isin(parts[2:])
        k = int(inside.sum())
        if min_size <= k <= max_size and k < len(v):
            u, p = stats.mannwhitneyu(v[inside], v[~inside])
            rows.append((parts[0], k, v[inside].median(), v[~inside].median(),
                         2 * u / (k * (len(v) - k)) - 1, p))
    out = pd.DataFrame(rows, columns=["pathway", "n_genes", "median_in", "median_out", "rank_biserial", "p"])
    out["fdr"] = bh(out["p"])
    return out.sort_values("p")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rna", required=True)
    ap.add_argument("--protein", required=True)
    ap.add_argument("--clinical", required=True)
    ap.add_argument("--transpose-clinical", action="store_true")
    ap.add_argument("--pam50-col", default="PAM50")
    ap.add_argument("--purity-col", default="TumorPurity")
    ap.add_argument("--batch-col", help="e.g. the TMT plex column")
    ap.add_argument("--min-n", type=int, default=30)
    ap.add_argument("--permutations", type=int, default=10000, help="0 to skip")
    ap.add_argument("--gmt", help="pathway gene sets, e.g. KEGG with gene symbols")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="results")
    a = ap.parse_args()

    rna, prot = read_matrix(a.rna), read_matrix(a.protein)
    clin = read_table(a.clinical)
    if a.transpose_clinical:
        clin = clin.T
    samples = [s for s in rna.columns if s in prot.columns and s in clin.index]
    need = [a.pam50_col, a.purity_col] + ([a.batch_col] if a.batch_col else [])
    clin = clin.loc[samples, need].copy()
    clin[a.purity_col] = pd.to_numeric(clin[a.purity_col], errors="coerce")
    clin = clin.dropna()
    samples = list(clin.index)
    if not samples:
        sys.exit("No sample has matching IDs and complete covariates")
    genes = rna.index.intersection(prot.index)
    X, Y = rna.loc[genes, samples].to_numpy(float), prot.loc[genes, samples].to_numpy(float)

    pam, pur = (a.pam50_col, "cat"), (a.purity_col, "num")
    models = {"raw": [], "pam50": [pam], "purity": [pur], "pam50_purity": [pam, pur]}
    if a.batch_col:
        models["pam50_purity_batch"] = [pam, pur, (a.batch_col, "cat")]
    main_model = list(models)[-1]
    normal = clin[a.pam50_col].astype(str).str.lower().str.replace("[^a-z]", "", regex=True).eq("normallike").to_numpy()

    rng = np.random.default_rng(a.seed)
    rows = {}
    for i, g in enumerate(genes):
        m = np.isfinite(X[i]) & np.isfinite(Y[i])
        n = int(m.sum())
        row = {"n": n}
        if n >= a.min_n:
            x, y, c = X[i, m], Y[i, m], clin[m]
            for name, terms in models.items():
                r, p, parts = partial_spearman(x, y, design(c, terms))
                row[f"rho_{name}"], row[f"p_{name}"] = r, p
                if name == main_model and a.permutations and parts:
                    blocks = c[a.batch_col].to_numpy().astype(str) if a.batch_col else np.zeros(n)
                    row["p_perm"] = freedman_lane(r, parts, blocks, a.permutations, rng)
            keep = m & ~normal
            if normal.any() and keep.sum() >= a.min_n:
                r, p, _ = partial_spearman(X[i, keep], Y[i, keep], design(clin[keep], models[main_model]))
                row["rho_no_normal"] = r
        rows[g] = row
        if i and i % 1000 == 0:
            print(f"{i}/{len(genes)} genes", file=sys.stderr)

    res = pd.DataFrame.from_dict(rows, orient="index")
    res.index.name = "gene"
    for c in [c for c in res.columns if c.startswith("p_")]:
        res["fdr_" + c[2:]] = bh(res[c])

    summary = {"samples_used": len(samples), "shared_genes": len(genes), "models": {}, "thresholds": {}}
    for name in models:
        if f"rho_{name}" not in res:
            sys.exit("No gene reached --min-n")
        r, q = res[f"rho_{name}"], res[f"fdr_{name}"]
        summary["models"][name] = {
            "tested": int(r.notna().sum()), "mean_rho": float(r.mean()), "median_rho": float(r.median()),
            "sig_positive": int(((q < .05) & (r > 0)).sum()), "sig_negative": int(((q < .05) & (r < 0)).sum())}
    r0, r1 = res["rho_raw"], res[f"rho_{main_model}"]
    both = r0.notna() & r1.notna()
    summary["raw_vs_adjusted"] = {
        "sign_concordance": float((np.sign(r0[both]) == np.sign(r1[both])).mean()),
        "median_delta_rho": float((r1 - r0)[both].median())}
    if "p_perm" in res:
        s0, s1 = res[f"fdr_{main_model}"] < .05, res["fdr_perm"] < .05
        summary["t_approx_vs_permutation"] = {
            "sig_t": int(s0.sum()), "sig_perm": int(s1.sum()), "sig_both": int((s0 & s1).sum())}
    if "rho_no_normal" in res:
        d = (res["rho_no_normal"] - r1).abs().dropna()
        summary["without_normal_like"] = {"median_abs_delta_rho": float(d.median()),
                                          "genes_delta_over_0.1": int((d > .1).sum())}
    for t in (30, 50, 80):
        sub = res[(res["n"] >= t) & r1.notna()]
        if len(sub):
            q = bh(sub[f"p_{main_model}"])
            summary["thresholds"][t] = {"tested": len(sub), "sig_fraction": float((q < .05).mean()),
                                        "median_rho": float(sub[f"rho_{main_model}"].median())}
    # is missingness tied to abundance (i.e. not missing at random)?
    summary["missingness"] = {}
    for label, M in (("rna", X), ("protein", Y)):
        frac = np.isnan(M).mean(1)
        mean = pd.DataFrame(M).mean(axis=1)
        ok = mean.notna()
        summary["missingness"][label] = {
            "missing_fraction": float(frac.mean()), "zero_fraction": float((M == 0).mean()),
            "spearman_missing_vs_mean": float(stats.spearmanr(frac[ok], mean[ok]).statistic)}

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "gene_results.csv")
    if a.gmt:
        enrich(res, f"rho_{main_model}", a.gmt).to_csv(out / "pathway_enrichment.csv", index=False)
    (out / "summary.json").write_text(json.dumps({**summary, "parameters": vars(a)}, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
