from pathlib import Path
import pandas as pd
from src.io import read_cct

def test_read_cct(tmp_path: Path):
    file = tmp_path / "toy.cct"
    file.write_text("IDX\tS1\tS2\nGENE1\t1.0\tNA\nGENE2\t2.0\t3.0\n", encoding="utf-8")
    frame = read_cct(file)
    assert frame.shape == (2, 2)
    assert pd.isna(frame.loc["GENE1", "S2"])
