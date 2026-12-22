#!/usr/bin/env python3
"""Map gene symbols in the database to stable IDs using the HGNC complete set.

Status: unique (approved, previous or alias symbol pointing to one gene),
ambiguous (several genes), collision (several source symbols -> one gene), unmapped.
"""
import argparse, sqlite3
from collections import Counter, defaultdict
from pathlib import Path
import pandas as pd

ID_COLS = ["hgnc_id", "ensembl_gene_id", "entrez_id", "uniprot_ids", "refseq_accession"]


def build_index(hgnc):
    index = {k: defaultdict(set) for k in ("approved", "previous", "alias")}
    columns = {"approved": "symbol", "previous": "prev_symbol", "alias": "alias_symbol"}
    for i, row in hgnc.iterrows():
        for match, col in columns.items():
            for s in str(row[col]).split("|"):
                s = s.strip().strip('"').upper()
                if s:
                    index[match][s].add(i)
    return index


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--db", default="data/processed/cross_omics.db")
    ap.add_argument("--hgnc", required=True, help="hgnc_complete_set.txt")
    ap.add_argument("--out", default="results/mapping")
    a = ap.parse_args()

    hgnc = pd.read_csv(a.hgnc, sep="\t", dtype=str, low_memory=False).fillna("")
    index = build_index(hgnc)
    con = sqlite3.connect(a.db)
    genes = pd.read_sql("""SELECT g.gene_id, g.symbol,
        EXISTS(SELECT 1 FROM feature f WHERE f.gene_id=g.gene_id AND f.layer='rna') AS in_rna,
        EXISTS(SELECT 1 FROM feature f WHERE f.gene_id=g.gene_id AND f.layer='protein') AS in_protein
        FROM gene g""", con)

    rows = []
    for symbol in genes["symbol"]:
        status, match, hit = "unmapped", "", None
        for kind in ("approved", "previous", "alias"):      # first level with a hit wins
            found = index[kind].get(symbol)
            if found:
                match = kind
                status = "unique" if len(found) == 1 else "ambiguous"
                hit = next(iter(found)) if len(found) == 1 else None
                break
        ids = {c: (hgnc.at[hit, c] if hit is not None and c in hgnc else "") for c in ID_COLS}
        rows.append({"status": status, "match_type": match, **ids})
    out = pd.concat([genes, pd.DataFrame(rows)], axis=1)

    # an approved symbol keeps its gene; renamed symbols landing on the same gene are flagged
    counts = Counter(out.loc[out.status == "unique", "hgnc_id"])
    clash = (out.status == "unique") & (out.match_type != "approved") & out.hgnc_id.map(lambda h: counts[h] > 1)
    out.loc[clash, "status"] = "collision"

    with con:
        out.to_sql("identifier_map", con, if_exists="replace", index=False)
    con.close()
    d = Path(a.out)
    d.mkdir(parents=True, exist_ok=True)
    out.to_csv(d / "identifier_mapping_report.csv", index=False)
    shared = out[(out.in_rna == 1) & (out.in_protein == 1)]
    summary = pd.DataFrame({"all_genes": out.status.value_counts(), "shared_genes": shared.status.value_counts()})
    summary = summary.fillna(0).astype(int)
    summary.to_csv(d / "mapping_summary.csv")
    print(summary)
    print("\nmatch type:\n" + out.match_type.replace("", "none").value_counts().to_string())


if __name__ == "__main__":
    main()
