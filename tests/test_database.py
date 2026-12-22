import sqlite3, subprocess, sys
from pathlib import Path


def test_build(tmp_path):
    (tmp_path / "rna.cct").write_text("IDX\tS1\tS2\n a1bg \t1.5\tNA\nONLYRNA\t2\t3\n")
    (tmp_path / "prot.cct").write_text("IDX\tS2\tS1\nA1BG\t7\t5\n")
    (tmp_path / "cli.tsi").write_text("Sample.ID\tPAM50\nIDX\tCAT\nS1\tLumA\nS2\tNA\n")
    db = tmp_path / "x.db"
    subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1] / "scripts" / "build_database.py"),
                    "--rna", str(tmp_path / "rna.cct"), "--protein", str(tmp_path / "prot.cct"),
                    "--clinical", str(tmp_path / "cli.tsi"), "--db", str(db)], check=True)
    con = sqlite3.connect(db)
    assert con.execute("SELECT * FROM paired").fetchall() == [("A1BG", "S1", 1.5, 5.0)]
    assert con.execute("SELECT count(*) FROM shared_gene").fetchone()[0] == 1
    assert con.execute("SELECT count(*) FROM clinical").fetchone()[0] == 1
    assert con.execute("PRAGMA foreign_key_check").fetchall() == []
    con.close()
