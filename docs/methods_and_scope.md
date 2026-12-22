# Methods and scope

## Data
Processed LinkedOmics CPTAC-BRCA gene-level RNA and proteome matrices and the corresponding clinical table. The workflow is not a raw-data processing pipeline.

## Sample alignment
The exact intersection of RNA, protein and clinical sample identifiers is used, preserving RNA column order. The resulting table documents exact ID matches. This is not independent verification of specimen or aliquot provenance.

## Gene identifiers
The source row identifiers are treated as gene symbols. The workflow trims whitespace and uppercases symbols, and stops if normalization creates duplicate IDs. It does not map gene symbols to KEGG/Entrez before gene-wise correlation.

## Missingness
Missing and non-finite values are represented as missing. No zero imputation is performed. Correlations use pairwise complete observations and report the gene-specific n.

## Association
Raw Spearman correlation is calculated per shared gene. Adjusted partial Spearman is approximated by ranking RNA, protein and tumour purity, residualizing ranked RNA and protein against an intercept, PAM50 indicators and ranked purity, then correlating residuals. The t-reference p-value is approximate; it should be checked with a suitable permutation or other validated inferential procedure before publication-level claims.

## Multiplicity
Benjamini-Hochberg adjustment is applied separately across tested genes for raw and adjusted analyses.

## Sensitivity
Raw associations are repeated at configured minimum sample thresholds. This evaluates dependence on per-gene sample availability, not all forms of model robustness.

## Pathways
Pathway enrichment is intentionally excluded from the current core workflow. Correlation significance is not a differential-expression contrast. A pathway analysis must define its biological question, ranking/statistic, background universe, identifier mapping and pathway database release before implementation.
