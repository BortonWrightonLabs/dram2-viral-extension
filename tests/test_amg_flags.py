"""Check the Hook script's flags and scores on the synthetic fixture.

Run it with the pipeline's own environment, which has polars:
    pixi run --manifest-path /path/to/DRAM/pixi.toml pytest tests
"""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data"

# The fixture's 12 genes on one 20 kb contig: genes 3-5 carry potential_amg KOs (M, and
# B for three in a row), gene 7 a transposon Pfam (T on the whole contig), gene 8 a
# cell-entry CAZy (A), gene 9 a viral peptidase (P), gene 10 an Xr/Xs VOG (V). Genes
# 1-6 start within 5 kb of the contig's start (F).
FLAGS = {
    1: "TF", 2: "TF", 3: "MTFB", 4: "MTFB", 5: "MTFB", 6: "TF",
    7: "T", 8: "AT", 9: "PT", 10: "VT", 11: "T", 12: "T",
}
# Without geNomad every gene scores 5, as DRAM v1 does without VirSorter.
NO_GENOMAD = dict.fromkeys(range(1, 13), 5)
# With genes 2 and 11 called hallmark, the genes between them score 1; a gene with
# hallmark on one side only scores 4, and the B flag holds genes 3-5 at 4.
GENOMAD = {1: 5, 2: 4, 3: 4, 4: 4, 5: 4, 6: 1, 7: 1, 8: 1, 9: 1, 10: 1, 11: 4, 12: 5}


def run(tmp_path, genomad):
    out = tmp_path / "OUT"
    out.mkdir()
    command = [
        sys.executable, str(ROOT / "bin" / "amg_flags.py"),
        str(DATA / "annotations"), str(out), str(ROOT / "data"),
        str(DATA / "vog_annotations.tsv.gz"), str(DATA / "fastas"),
    ]
    if genomad:
        command.append(str(DATA / "genomad"))
    subprocess.run(command, check=True)
    with open(out / "raw-annotations.tsv") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def gene_number(row):
    return int(row["query_id"].rsplit("_", 1)[1])


@pytest.mark.parametrize("genomad,scores", [(False, NO_GENOMAD), (True, GENOMAD)])
def test_flags_and_scores(tmp_path, genomad, scores):
    rows = run(tmp_path, genomad)
    assert len(rows) == 12
    assert {gene_number(r): r["amg_flags"] for r in rows} == FLAGS
    assert {gene_number(r): int(r["auxiliary_score"]) for r in rows} == scores


def test_keeps_the_columns_dram_needs(tmp_path):
    rows = run(tmp_path, genomad=False)
    assert rows[0]["input_fasta"] == "viral_01"
    transposons = {gene_number(r) for r in rows if r["is_transposon"] == "true"}
    assert transposons == {7}
