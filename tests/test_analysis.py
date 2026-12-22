import numpy as np
import pandas as pd
from src.correlation import spearman_one, bh_adjust

def test_spearman_monotonic():
    x = np.arange(40, dtype=float)
    y = x ** 2
    n, rho, p, status = spearman_one(x, y, 30)
    assert n == 40
    assert status == "tested"
    assert rho > 0.99
    assert p < 1e-10

def test_spearman_pairwise_missingness():
    x = np.array([1, 2, np.nan, 4, 5], dtype=float)
    y = np.array([2, 4, 3, 8, np.nan], dtype=float)
    n, rho, p, status = spearman_one(x, y, 3)
    assert n == 3
    assert status == "tested"
    assert rho > 0.99

def test_bh_adjust_preserves_missing():
    p = pd.Series([0.001, 0.02, np.nan])
    q = bh_adjust(p)
    assert q.iloc[0] <= q.iloc[1]
    assert np.isnan(q.iloc[2])
