import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata, t as student_t
from statsmodels.stats.multitest import multipletests

def bh_adjust(values):
    values = pd.Series(values, copy=True, dtype=float)
    adjusted = pd.Series(np.nan, index=values.index, dtype=float)
    valid = values.notna() & np.isfinite(values)
    if valid.any():
        adjusted.loc[valid] = multipletests(values.loc[valid].to_numpy(), method="fdr_bh")[1]
    return adjusted

def spearman_one(x, y, min_n):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    valid = np.isfinite(x) & np.isfinite(y)
    n = int(valid.sum())
    if n < min_n:
        return n, np.nan, np.nan, "insufficient_samples"
    xx, yy = x[valid], y[valid]
    if np.ptp(xx) == 0 or np.ptp(yy) == 0:
        return n, np.nan, np.nan, "constant"
    result = spearmanr(xx, yy)
    return n, float(result.statistic), float(result.pvalue), "tested"

def run_raw(rna, protein, genes, min_n):
    rows = []
    for gene in genes:
        n, rho, p, status = spearman_one(rna.loc[gene], protein.loc[gene], min_n)
        rows.append((gene, n, rho, p, status))
    result = pd.DataFrame(rows, columns=["gene_symbol", "n_samples", "rho", "p_value", "status"])
    result["padj"] = bh_adjust(result["p_value"])
    result["analysis"] = "raw_spearman"
    return result

def run_adjusted(rna, protein, clinical, genes, min_n):
    """Rank-residual partial Spearman; p-values use an approximate t reference."""
    required = ["PAM50", "ESTIMATE.TumorPurity"]
    missing = [col for col in required if col not in clinical.columns]
    if missing:
        raise ValueError(f"Clinical covariate(s) missing: {', '.join(missing)}")
    purity_all = pd.to_numeric(clinical["ESTIMATE.TumorPurity"], errors="coerce").to_numpy(float)
    pam_all = clinical["PAM50"].astype("string").to_numpy()
    rows = []
    for gene in genes:
        x = rna.loc[gene].to_numpy(float)
        y = protein.loc[gene].to_numpy(float)
        valid = np.isfinite(x) & np.isfinite(y) & np.isfinite(purity_all) & pd.notna(pam_all)
        n = int(valid.sum())
        if n < min_n:
            rows.append((gene, n, np.nan, np.nan, "insufficient_samples"))
            continue
        xv, yv, purity, pam = x[valid], y[valid], purity_all[valid], pam_all[valid]
        if np.ptp(xv) == 0 or np.ptp(yv) == 0:
            rows.append((gene, n, np.nan, np.nan, "constant"))
            continue
        xr, yr, pr = rankdata(xv), rankdata(yv), rankdata(purity)
        dummy = pd.get_dummies(pd.Series(pam), drop_first=True, dtype=float)
        design = np.column_stack([np.ones(n), dummy.to_numpy(), pr])
        rank_design = np.linalg.matrix_rank(design)
        rx = xr - design @ np.linalg.lstsq(design, xr, rcond=None)[0]
        ry = yr - design @ np.linalg.lstsq(design, yr, rcond=None)[0]
        if np.ptp(rx) == 0 or np.ptp(ry) == 0:
            rows.append((gene, n, np.nan, np.nan, "zero_residual_variance"))
            continue
        rho = float(np.corrcoef(rx, ry)[0, 1])
        df = n - rank_design - 1
        if df <= 0 or abs(rho) >= 1:
            p = np.nan
        else:
            statistic = rho * np.sqrt(df / max(1e-15, 1.0 - rho * rho))
            p = float(2 * student_t.sf(abs(statistic), df))
        rows.append((gene, n, rho, p, "tested"))
    result = pd.DataFrame(rows, columns=["gene_symbol", "n_samples", "rho", "p_value", "status"])
    result["padj"] = bh_adjust(result["p_value"])
    result["analysis"] = "pam50_tumour_purity_adjusted_partial_spearman"
    result["p_value_method"] = "approximate_t_reference_after_rank_residualization"
    return result
