import pandas as pd
from .correlation import run_raw

def run_sensitivity(rna, protein, genes, thresholds):
    pieces = []
    for threshold in thresholds:
        result = run_raw(rna, protein, genes, int(threshold))
        result["minimum_samples_threshold"] = int(threshold)
        pieces.append(result)
    return pd.concat(pieces, ignore_index=True) if pieces else pd.DataFrame()
