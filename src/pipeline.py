from __future__ import annotations
import json
import logging
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
import yaml
import numpy as np
import pandas as pd
import scipy
import statsmodels

from .io import read_cct, read_tsi, sha256_file
from .validation import validate_and_align, normalize_gene_symbols
from .quality_control import build_qc
from .correlation import run_raw, run_adjusted
from .sensitivity import run_sensitivity
from .reporting import write_report

ROOT = Path(__file__).resolve().parents[1]

def load_config():
    config_path = ROOT / "config.yaml"
    with config_path.open("r", encoding="utf-8") as stream:
        return yaml.safe_load(stream)

def configure_logging(log_dir):
    log_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[logging.FileHandler(log_dir / "pipeline.log", encoding="utf-8"), logging.StreamHandler(sys.stdout)],
        force=True
    )

def main():
    config = load_config()
    input_dir = ROOT / "data" / "input"
    output_dir = ROOT / config["output"]["directory"]
    log_dir = ROOT / config["logging"]["directory"]
    output_dir.mkdir(parents=True, exist_ok=True)
    configure_logging(log_dir)
    logger = logging.getLogger("cross_omics")
    names = config["inputs"]
    paths = {key: input_dir / filename for key, filename in names.items()}
    missing = [str(path.name) for path in paths.values() if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            "Required input file(s) not found in data/input: " + ", ".join(missing)
        )
    logger.info("Reading LinkedOmics input matrices.")
    rna = read_cct(paths["rna"])
    protein = read_cct(paths["protein"])
    clinical = read_tsi(paths["clinical"])

    # Normalize source symbols conservatively; fail on collisions rather than silently merging.
    rna.index = normalize_gene_symbols(rna.index)
    protein.index = normalize_gene_symbols(protein.index)
    if rna.index.has_duplicates or protein.index.has_duplicates:
        raise ValueError("Gene-symbol normalization created duplicate IDs; resolve ambiguity explicitly.")

    rna, protein, clinical, matching = validate_and_align(rna, protein, clinical)
    matching.to_csv(output_dir / "sample_matching.csv", index=False)
    genes = sorted(set(rna.index).intersection(protein.index))
    if not genes:
        raise ValueError("No shared gene symbols between RNA and protein.")
    rna_common, protein_common = rna.loc[genes], protein.loc[genes]

    layer_qc, sample_qc, feature_qc = build_qc(rna, protein)
    layer_qc.to_csv(output_dir / "qc_summary.csv", index=False)
    sample_qc.to_csv(output_dir / "sample_missingness.csv", index=False)
    feature_qc.to_csv(output_dir / "gene_missingness.csv", index=False)

    min_n = int(config["analysis"]["primary_min_samples"])
    logger.info("Running raw gene-wise Spearman correlations (minimum n=%s).", min_n)
    raw = run_raw(rna_common, protein_common, genes, min_n)
    logger.info("Running PAM50/tumour-purity adjusted partial Spearman correlations.")
    adjusted = run_adjusted(rna_common, protein_common, clinical, genes, min_n)
    raw.to_csv(output_dir / "gene_level_spearman_raw.csv", index=False)
    adjusted.to_csv(output_dir / "gene_level_spearman_adjusted.csv", index=False)

    comparison = raw[["gene_symbol", "n_samples", "rho", "padj"]].merge(
        adjusted[["gene_symbol", "n_samples", "rho", "padj"]],
        on="gene_symbol", suffixes=("_raw", "_adjusted")
    )
    comparison["delta_rho_adjusted_minus_raw"] = comparison["rho_adjusted"] - comparison["rho_raw"]
    comparison.to_csv(output_dir / "raw_vs_adjusted_comparison.csv", index=False)

    thresholds = config["analysis"]["sensitivity_min_samples"]
    sensitivity = run_sensitivity(rna_common, protein_common, genes, thresholds)
    sensitivity.to_csv(output_dir / "correlation_sensitivity_min_n.csv", index=False)

    manifest = {
        "project": config["project"],
        "run_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "numpy": np.__version__, "pandas": pd.__version__,
        "scipy": scipy.__version__, "statsmodels": statsmodels.__version__,
        "pyyaml": yaml.__version__,
        "parameters": config["analysis"],
        "n_samples": int(len(rna.columns)),
        "rna_features": int(rna.shape[0]),
        "protein_features": int(protein.shape[0]),
        "shared_genes": int(len(genes)),
        "input_files": {
            key: {"name": path.name, "bytes": path.stat().st_size, "sha256": sha256_file(path)}
            for key, path in paths.items()
        },
        "scientific_notes": [
            "Input matrices are processed LinkedOmics data, not raw sequencing or raw mass-spectrometry data.",
            "Gene-level matching uses normalized source gene symbols; pathway mapping is separate.",
            "Missing values are not imputed; pairwise complete observations are used.",
            "Adjusted p-values are approximate after rank residualization.",
            "Exact sample ID matching establishes table alignment, not independent proof of aliquot identity.",
            "No pathway enrichment is run pending pre-specified biological contrast and gene universe."
        ]
    }
    (output_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    summary = {
        "n_samples": len(rna.columns), "rna_features": rna.shape[0],
        "protein_features": protein.shape[0], "shared_genes": len(genes),
        "raw_tested": int((raw["status"] == "tested").sum()),
        "raw_fdr": int((raw["padj"] < float(config["analysis"]["fdr_threshold"])).sum()),
        "adjusted_tested": int((adjusted["status"] == "tested").sum()),
        "adjusted_fdr": int((adjusted["padj"] < float(config["analysis"]["fdr_threshold"])).sum())
    }
    write_report(output_dir / "report.md", summary)
    logger.info("Pipeline completed. Results: %s", output_dir)
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
