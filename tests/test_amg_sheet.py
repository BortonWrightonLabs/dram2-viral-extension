"""The committed Visualize Sheet must match what bin/make_amg_sheet.py writes."""

import csv
import importlib.util
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "bin"))  # make_amg_sheet imports amg_flags
spec = importlib.util.spec_from_file_location("make_amg_sheet", ROOT / "bin" / "make_amg_sheet.py")
make_amg_sheet = importlib.util.module_from_spec(spec)
spec.loader.exec_module(make_amg_sheet)


def test_the_committed_sheet_matches_potential_amg_tsv(tmp_path):
    out = tmp_path / "amg_heatmap.tsv"
    make_amg_sheet.main(out, ROOT / "data" / "potential_amg.tsv")
    assert out.read_text() == (ROOT / "data" / "amg_heatmap.tsv").read_text(), (
        "data/amg_heatmap.tsv is out of date: run python bin/make_amg_sheet.py"
    )


def test_every_rule_has_a_unique_name():
    names = [r["name"] for r in make_amg_sheet.sheet(ROOT / "data" / "potential_amg.tsv")]
    assert len(names) == len(set(names)) and all(names)


def test_every_ec_number_in_the_data_has_its_prefix():
    """DRAM writes EC:1.3.1.57, and the Hook matches ids exactly: a bare one never sets M."""
    for name in ("potential_amg.tsv", "amg_database.tsv"):
        with open(ROOT / "data" / name, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                for cell in (row.get("gene_id"), row.get("EC")):
                    for gene_id in (cell or "").split(";"):
                        assert not re.match(r"\d+\.\d", gene_id.strip()), f"{name}: {gene_id}"
