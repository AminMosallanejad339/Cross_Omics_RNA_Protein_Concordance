import sqlite3, subprocess, sys
from pathlib import Path
import pandas as pd


def test_statuses(tmp_path):
    here = Path(__file__).resolve().parents[1] / "scripts"
    (tmp_path / "rna.cct").write_text("IDX\tS1\nGOOD\t1\nOLDNAME\t1\nSHARED\t1\nNOPE\t1\nOLD2\t1\n")
    (tmp_path / "prot.cct").write_text("IDX\tS1\nGOOD\t2\n")
    (tmp_path / "cli.tsi").write_text("Sample.ID\tPAM50\nS1\tLumA\n")
    (tmp_path / "hgnc.txt").write_text(
        "hgnc_id\tsymbol\tprev_symbol\talias_symbol\tensembl_gene_id\n"
        "H1\tGOOD\tOLD2\t\tE1\nH2\tNEWNAME\tOLDNAME\tSHARED\tE2\nH3\tOTHER\t\tSHARED\tE3\n")
    db = tmp_path / "x.db"
    run = lambda *x: subprocess.run([sys.executable, *map(str, x)], check=True)
    run(here / "build_database.py", "--rna", tmp_path / "rna.cct", "--protein", tmp_path / "prot.cct",
        "--clinical", tmp_path / "cli.tsi", "--db", db)
    for _ in range(2):   # rerunning must be safe
        run(here / "map_identifiers.py", "--db", db, "--hgnc", tmp_path / "hgnc.txt", "--out", tmp_path / "o")
    con = sqlite3.connect(db)
    got = dict(con.execute("SELECT symbol, status FROM identifier_map"))
    con.close()
    assert got == {"GOOD": "unique", "OLDNAME": "unique", "SHARED": "ambiguous",
                   "NOPE": "unmapped", "OLD2": "collision"}
