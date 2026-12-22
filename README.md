# Cross-Omics ID Integration & Biological Concordance

A Python workflow that integrates processed CPTAC-BRCA transcriptome and proteome matrices, harmonizes gene identifiers and measures gene- and pathway-level RNA-protein concordance.

## Research question

Are RNA level and protein abundance of the same gene associated across breast tumours, and does the association persist after adjusting for PAM50 subtype and tumour purity?

This is a cross-sample correlation study. It is not a tumour-versus-normal comparison.

## Key results

| Item                                       | Result                   |
| ------------------------------------------ | ------------------------ |
| Tumour samples present in all three inputs | 122                      |
| Genes: RNA / protein / shared              | 23,121 / 12,621 / 12,324 |
| Genes tested (n >= 30)                     | 10,697                   |
| Significant, raw Spearman (BH FDR < 0.05)  | 8,129 (median rho 0.409) |
| Significant, PAM50 + purity adjusted       | 7,641 (median rho 0.365) |

### Robustness

- Freedman-Lane permutation (10,000 per gene): 7,634 significant genes, 7,627 shared with the t approximation.
- Raw and adjusted correlations have the same sign for 96.6% of genes.
- Excluding Normal-like samples: median absolute change in rho 0.010; 16 genes change by more than 0.1.

| Model          | Median rho | Significant genes |
| -------------- | ---------- | ----------------- |
| Raw            | 0.409      | 8,129             |
| Purity         | 0.395      | 8,005             |
| PAM50          | 0.382      | 7,810             |
| PAM50 + purity | 0.365      | 7,641             |

| Minimum n (adjusted model) | Genes tested | Fraction significant |
| -------------------------- | ------------ | -------------------- |
| 30                         | 10,697       | 71.4%                |
| 50                         | 9,951        | 74.9%                |
| 80                         | 8,990        | 78.9%                |

![Correlation distribution](docs/figures/correlation_distribution.png)

*Gene-wise correlations before and after adjustment (10,697 genes).*

![Raw versus adjusted](docs/figures/raw_vs_adjusted.png)

*Points below the diagonal are genes whose adjusted correlation is lower than the raw one.*

### Genes most affected by adjustment

Among the 20 largest drops in rho, two patterns appeared. Subtype-associated genes (e.g. FOXA1, FOXC1, CDC20) lost concordance mainly after PAM50 adjustment, whereas immune/stromal genes (e.g. ZEB2, FLI1, GMFG) lost it mainly after purity adjustment. This is descriptive and partly circular: PAM50 and ESTIMATE are themselves derived from expression data.

### Identifier harmonization

Symbols were mapped with the HGNC complete set (downloaded 2026-12-22).

| Status    | All genes (23,418) | Shared genes (12,324) |
| --------- | ------------------ | --------------------- |
| unique    | 21,759             | 12,301                |
| unmapped  | 1,368              | 10                    |
| collision | 283                | 10                    |
| ambiguous | 8                  | 3                     |

1,746 genes were matched through a previous symbol. Restricting the analysis to uniquely mapped genes left the results essentially unchanged (7,634 of 10,681 significant; median rho 0.365).

### Pathways

Each KEGG 2021 pathway was compared with all other tested genes (Mann-Whitney test on adjusted rho, BH FDR). 151 pathways differed: 30 lower and 121 higher.

- Lower concordance: Ribosome (median rho 0.08), Proteasome (0.14), Oxidative phosphorylation (0.16), Spliceosome (0.23).
- Higher concordance: Glutathione metabolism (0.62), Fatty acid degradation (0.59), Valine, leucine and isoleucine degradation (0.59).

Disease-named pathways (for example neurodegeneration or coronavirus disease) probably reflect shared ribosomal, proteasomal and mitochondrial genes. They are not evidence of a link between breast cancer and those diseases.

![Pathway concordance](docs/figures/pathway_concordance.png)

*Ten lowest and ten highest of the 151 significant pathways, ranked by rank-biserial effect.*

### Exploratory: acetylproteome

The same workflow on gene-level acetylation (2,818 genes tested) gave weaker RNA concordance (median adjusted rho 0.16 vs 0.37 for the proteome). It uses the same patients and is not an independent validation.

## Data

Download from LinkedOmics (CPTAC-BRCA) into `data/input/`:

- `HS_CPTAC_BRCA_2018_RNA_GENE.cct`
- `HS_CPTAC_BRCA_2018_Proteome_Ratio_Norm_gene_Median.cct`
- `HS_CPTAC_BRCA_2018_CLI.tsi`
- `HS_CPTAC_BRCA_2018_Acetylome_Ratio_Norm_Gene_Median.cct` (optional, exploratory analysis only)

RNA values are gene-median-normalized log2(FPKM); proteome values are TMT log2 ratios.

## Installation (Windows PowerShell)

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt

Invoke-WebRequest "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" -OutFile data\input\hgnc_complete_set.txt
Invoke-WebRequest "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human" -OutFile data\input\KEGG_2021_Human.gmt
```

## Run

Run from the project root, in this order.

```powershell
python run_pipeline.py
python scripts\validate_concordance.py --rna data\input\HS_CPTAC_BRCA_2018_RNA_GENE.cct --protein data\input\HS_CPTAC_BRCA_2018_Proteome_Ratio_Norm_gene_Median.cct --clinical data\input\HS_CPTAC_BRCA_2018_CLI.tsi --purity-col ESTIMATE.TumorPurity --out results\validation
python scripts\build_database.py --rna data\input\HS_CPTAC_BRCA_2018_RNA_GENE.cct --protein data\input\HS_CPTAC_BRCA_2018_Proteome_Ratio_Norm_gene_Median.cct --clinical data\input\HS_CPTAC_BRCA_2018_CLI.tsi
python scripts\map_identifiers.py --hgnc data\input\hgnc_complete_set.txt
python scripts\mapping_sensitivity.py
python scripts\run_pathways.py
python scripts\make_figures.py
```

Optional acetylproteome run:

```powershell
python scripts\validate_concordance.py --rna data\input\HS_CPTAC_BRCA_2018_RNA_GENE.cct --protein data\input\HS_CPTAC_BRCA_2018_Acetylome_Ratio_Norm_Gene_Median.cct --clinical data\input\HS_CPTAC_BRCA_2018_CLI.tsi --purity-col ESTIMATE.TumorPurity --permutations 1000 --out results\acetylome
```

Tests (the second command is a check on synthetic data with known answers):

```powershell
python -m pytest -q
python scripts\check_synthetic.py
```

## Structure

| Path                                                         | Content                                                |
| ------------------------------------------------------------ | ------------------------------------------------------ |
| `run_pipeline.py`, `src/`                                    | QC, raw and adjusted correlations, report              |
| `scripts/validate_concordance.py`                            | Permutation test, covariate models, sensitivity checks |
| `scripts/build_database.py`                                  | SQLite database `data/processed/cross_omics.db`        |
| `scripts/map_identifiers.py`, `scripts/mapping_sensitivity.py` | HGNC mapping and its effect on results                 |
| `scripts/run_pathways.py`, `scripts/make_figures.py`         | Pathway comparison and figures                         |
| `scripts/check_synthetic.py`, `tests/`                       | Synthetic-data check and unit tests                    |

The database stores one row per observed value; a missing row means a missing value. The view `paired` returns RNA and protein values by gene and sample. The correlation scripts read the source files directly, not the database.

## Limitations

- Inputs are processed abundance and ratio matrices, not raw sequencing or mass spectrometry data.
- Exact sample-ID matching does not prove aliquot equivalence.
- Batch effects (for example TMT plex) are not modelled.
- ESTIMATE purity is inferred from expression data, so it is not independent of the RNA layer.
- The pathway test treats genes as independent, and pathways overlap; its p-values are optimistic.
- Genes with little between-sample variation may show low correlation for that reason alone.
- There is no independent validation cohort.
- Correlation does not imply causation or direct regulation.

## References

- Krug K. et al. Proteogenomic landscape of breast cancer tumorigenesis and targeted therapy. *Cell* 183:1436-1456 (2020).
- Vasaikar S.V. et al. LinkedOmics: analyzing multi-omics data within and across 32 cancer types. *Nucleic Acids Research* 46:D956-D963 (2018).

## Citation

If you use this software, please cite version 1.0.0:

Mosallanejad, A. (2026). *Cross-Omics ID Integration & Biological Concordance* (v1.0.0). GitHub. https://github.com/AminMosallanejad339/Cross_Omics_RNA_Protein_Concordance/releases/tag/v1.0.0

Citation metadata is provided in [CITATION.cff](CITATION.cff). A Zenodo DOI will be added here after the Zenodo archive has been created.
