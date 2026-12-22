import numpy as np
import pandas as pd

def build_qc(rna, protein):
    layer_rows = []
    for name, matrix in (("RNA", rna), ("Protein", protein)):
        values = matrix.to_numpy(dtype=float)
        layer_rows.append({
            "layer": name,
            "n_features": int(matrix.shape[0]),
            "n_samples": int(matrix.shape[1]),
            "missing_fraction": float(np.isnan(values).mean()),
            "finite_fraction": float(np.isfinite(values).mean())
        })
    layer = pd.DataFrame(layer_rows)
    sample = pd.DataFrame({
        "sample_id": rna.columns,
        "rna_missing_fraction": rna.isna().mean(axis=0).to_numpy(),
        "protein_missing_fraction": protein.isna().mean(axis=0).to_numpy()
    })
    feature = pd.DataFrame({
        "gene_symbol": rna.index.intersection(protein.index),
        "rna_missing_fraction": rna.loc[rna.index.intersection(protein.index)].isna().mean(axis=1).to_numpy(),
        "protein_missing_fraction": protein.loc[rna.index.intersection(protein.index)].isna().mean(axis=1).to_numpy()
    })
    return layer, sample, feature
