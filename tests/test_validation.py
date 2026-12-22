import pandas as pd
from src.validation import validate_and_align, normalize_gene_symbols

def test_exact_sample_alignment_preserves_rna_order():
    rna = pd.DataFrame([[1, 2]], index=["A"], columns=["S2", "S1"])
    protein = pd.DataFrame([[3, 4]], index=["A"], columns=["S1", "S2"])
    clinical = pd.DataFrame({"PAM50": ["LumA", "Basal"]}, index=["S1", "S2"])
    r, p, c, match = validate_and_align(rna, protein, clinical)
    assert list(r.columns) == ["S2", "S1"]
    assert list(p.columns) == ["S2", "S1"]
    assert list(c.index) == ["S2", "S1"]
    assert len(match) == 2

def test_symbol_normalization():
    assert list(normalize_gene_symbols([" brca1 ", "Tp53"])) == ["BRCA1", "TP53"]
