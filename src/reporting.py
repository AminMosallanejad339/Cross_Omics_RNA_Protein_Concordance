from pathlib import Path

def write_report(path: Path, summary: dict):
    lines = [
        "# Cross-Omics Pipeline Run Report",
        "",
        f"- Samples analyzed: {summary['n_samples']}",
        f"- RNA features: {summary['rna_features']}",
        f"- Protein features: {summary['protein_features']}",
        f"- Shared gene symbols: {summary['shared_genes']}",
        f"- Raw tests completed: {summary['raw_tested']}",
        f"- Raw BH-FDR < 0.05: {summary['raw_fdr']}",
        f"- Adjusted tests completed: {summary['adjusted_tested']}",
        f"- Adjusted BH-FDR < 0.05: {summary['adjusted_fdr']}",
        "",
        "## Interpretation and limitations",
        "",
        "These are cross-sample associations in processed CPTAC-BRCA data. They do not establish causality,",
        "mechanism, or that RNA abundance predicts protein abundance. Adjustment for PAM50 and tumour purity",
        "does not eliminate all confounding, including batch and cellular-composition effects.",
        "Adjusted p-values use an approximate t reference after rank residualization and require inferential",
        "validation before publication-level claims. Missing values are not imputed.",
        "",
        "Pathway enrichment is not run in this workflow until its biological contrast, tested-gene universe,",
        "identifier mapping policy and pathway database release are explicitly specified."
    ]
    path.write_text("\\n".join(lines) + "\\n", encoding="utf-8")
