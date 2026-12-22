from pathlib import Path
import pandas as pd
import numpy as np

def read_cct(path: Path) -> pd.DataFrame:
    """Read LinkedOmics tab-delimited feature-by-sample CCT matrix."""
    frame = pd.read_csv(path, sep="\t", index_col=0, na_values=["NA", "NaN", ""])
    if frame.empty or frame.shape[1] == 0:
        raise ValueError(f"{path.name}: matrix has no data columns.")
    frame.index = frame.index.astype(str).str.strip()
    frame.columns = frame.columns.astype(str).str.strip()
    if frame.index.isna().any() or (frame.index == "").any():
        raise ValueError(f"{path.name}: empty feature identifiers detected.")
    if frame.columns.has_duplicates:
        raise ValueError(f"{path.name}: duplicate sample identifiers detected.")
    if frame.index.has_duplicates:
        raise ValueError(f"{path.name}: duplicate feature identifiers detected.")
    frame = frame.apply(pd.to_numeric, errors="coerce")
    return frame.replace([np.inf, -np.inf], np.nan)

def read_tsi(path: Path) -> pd.DataFrame:
    """Read LinkedOmics clinical TSI; the second physical row is the type row."""
    frame = pd.read_csv(path, sep="\t", index_col=0, skiprows=[1], na_values=["NA", "NaN", ""])
    frame.index = frame.index.astype(str).str.strip()
    frame.columns = frame.columns.astype(str).str.strip()
    if frame.index.has_duplicates:
        raise ValueError(f"{path.name}: duplicate clinical sample identifiers.")
    return frame

def sha256_file(path: Path) -> str:
    digest = __import__("hashlib").sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
