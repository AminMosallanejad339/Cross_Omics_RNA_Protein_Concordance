import pandas as pd

def normalize_gene_symbols(index):
    """Conservative symbol normalization: trim whitespace and uppercase."""
    return pd.Index([str(x).strip().upper() for x in index], dtype="object")

def validate_and_align(rna, protein, clinical):
    """Validate IDs and align all tables to the RNA-order exact sample intersection."""
    for label, obj, axis in [
        ("RNA", rna, "columns"), ("Protein", protein, "columns"), ("Clinical", clinical, "index")
    ]:
        ids = obj.columns if axis == "columns" else obj.index
        if len(ids) == 0 or any((str(x).strip() == "" for x in ids)):
            raise ValueError(f"{label}: empty sample identifiers.")
        if getattr(ids, "has_duplicates", False):
            raise ValueError(f"{label}: duplicate sample identifiers.")
    shared = set(rna.columns) & set(protein.columns) & set(clinical.index)
    ordered = [sample for sample in rna.columns if sample in shared]
    if len(ordered) == 0:
        raise ValueError("No exact sample IDs are shared across RNA, protein and clinical tables.")
    rna_aligned = rna.loc[:, ordered]
    protein_aligned = protein.loc[:, ordered]
    clinical_aligned = clinical.loc[ordered, :]
    matching = pd.DataFrame({
        "sample_id_rna": ordered,
        "sample_id_protein": ordered,
        "sample_id_clinical": ordered,
        "match_status": "exact_id_match",
        "clinical_available": True
    })
    return rna_aligned, protein_aligned, clinical_aligned, matching
