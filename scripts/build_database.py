#!/usr/bin/env python3
"""Load LinkedOmics RNA / protein / clinical files into one SQLite database.

Missing values are not stored: no row in `measurement` means missing.
"""
import argparse, hashlib, sqlite3, sys
from pathlib import Path
import numpy as np
import pandas as pd

SCHEMA = """
CREATE TABLE source_file(layer TEXT PRIMARY KEY, file_name TEXT, sha256 TEXT);
CREATE TABLE sample(sample_id TEXT PRIMARY KEY);
CREATE TABLE gene(gene_id INTEGER PRIMARY KEY, symbol TEXT NOT NULL UNIQUE);
CREATE TABLE feature(layer TEXT REFERENCES source_file, gene_id INTEGER REFERENCES gene,
  source_symbol TEXT NOT NULL, PRIMARY KEY(layer, gene_id)) WITHOUT ROWID;
CREATE TABLE layer_sample(layer TEXT REFERENCES source_file, sample_id TEXT REFERENCES sample,
  PRIMARY KEY(layer, sample_id)) WITHOUT ROWID;
CREATE TABLE measurement(gene_id INTEGER REFERENCES gene, layer TEXT REFERENCES source_file,
  sample_id TEXT REFERENCES sample, value REAL NOT NULL,
  PRIMARY KEY(gene_id, layer, sample_id)) WITHOUT ROWID;
CREATE TABLE clinical(sample_id TEXT REFERENCES sample, variable TEXT, value TEXT,
  PRIMARY KEY(sample_id, variable)) WITHOUT ROWID;
CREATE VIEW paired AS
  SELECT g.symbol, r.sample_id, r.value AS rna, p.value AS protein
  FROM measurement r
  JOIN measurement p ON p.gene_id = r.gene_id AND p.sample_id = r.sample_id AND p.layer = 'protein'
  JOIN gene g ON g.gene_id = r.gene_id
  WHERE r.layer = 'rna';
CREATE VIEW shared_gene AS
  SELECT g.gene_id, g.symbol FROM gene g
  JOIN feature r ON r.gene_id = g.gene_id AND r.layer = 'rna'
  JOIN feature p ON p.gene_id = g.gene_id AND p.layer = 'protein';
"""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def unique_ids(values, label):
    out = [str(v).strip() for v in values]
    if len(set(out)) != len(out):
        sys.exit(f"{label}: duplicated IDs")
    return out


def register(con, layer, path, samples):
    con.execute("INSERT INTO source_file VALUES (?,?,?)", (layer, Path(path).name, sha256(path)))
    con.executemany("INSERT OR IGNORE INTO sample VALUES (?)", [(s,) for s in samples])
    con.executemany("INSERT INTO layer_sample VALUES (?,?)", [(layer, s) for s in samples])


def load_matrix(con, layer, path):
    m = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    samples = unique_ids(m.columns, path)
    source = [str(s) for s in m.index]
    symbols = unique_ids([s.strip().upper() for s in source], path)
    register(con, layer, path, samples)
    con.executemany("INSERT OR IGNORE INTO gene(symbol) VALUES (?)", [(s,) for s in symbols])
    ids = dict(con.execute("SELECT symbol, gene_id FROM gene"))
    gene_ids = np.array([ids[s] for s in symbols])
    con.executemany("INSERT INTO feature VALUES (?,?,?)",
                    [(layer, int(g), s) for g, s in zip(gene_ids, source)])
    values = m.apply(pd.to_numeric, errors="coerce").to_numpy(float)
    rows, cols = np.nonzero(np.isfinite(values))
    con.executemany("INSERT INTO measurement VALUES (?,?,?,?)",
                    ((int(gene_ids[i]), layer, samples[j], float(values[i, j])) for i, j in zip(rows, cols)))


def load_clinical(con, path):
    c = pd.read_csv(path, sep="\t", index_col=0, dtype=str)
    c = c[c.index != "IDX"]          # LinkedOmics type row
    c.index = unique_ids(c.index, path)
    register(con, "clinical", path, c.index)
    con.executemany("INSERT INTO clinical VALUES (?,?,?)",
                    [(s, v, x) for s, row in c.iterrows() for v, x in row.items() if pd.notna(x)])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rna", required=True)
    ap.add_argument("--protein", required=True)
    ap.add_argument("--clinical", required=True)
    ap.add_argument("--db", default="data/processed/cross_omics.db")
    a = ap.parse_args()
    db = Path(a.db)
    db.parent.mkdir(parents=True, exist_ok=True)
    tmp = db.with_name(db.name + ".tmp")
    tmp.unlink(missing_ok=True)
    con = sqlite3.connect(tmp)
    try:
        con.execute("PRAGMA foreign_keys = ON")
        con.executescript(SCHEMA)
        with con:
            load_matrix(con, "rna", a.rna)
            load_matrix(con, "protein", a.protein)
            load_clinical(con, a.clinical)
        one = lambda q: con.execute(q).fetchone()[0]
        report = {
            "genes_total": one("SELECT count(*) FROM gene"),
            "genes_shared": one("SELECT count(*) FROM shared_gene"),
            "samples_in_all_layers": one("SELECT count(*) FROM (SELECT sample_id FROM layer_sample "
                                         "GROUP BY sample_id HAVING count(*) = 3)"),
        }
        for layer in ("rna", "protein"):
            report[f"{layer}_values"] = one(f"SELECT count(*) FROM measurement WHERE layer='{layer}'")
    finally:
        con.close()
    tmp.replace(db)                  # the old database survives a failed build
    for k, v in report.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
