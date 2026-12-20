"""The committed Visualize Sheet must match what bin/make_amg_sheet.py writes."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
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


def test_refine_splits_the_column_every_rule_reads():
    """dramv.config's --split_column must name the Hook's column, or no rule matches a
    gene with several ids."""
    import re

    [column] = re.findall(r"--split_column (\w+)=';'", (ROOT / "dramv.config").read_text())
    rules = [r["rule"] for r in make_amg_sheet.sheet(ROOT / "data" / "potential_amg.tsv")]
    assert all(r.startswith(f"{column}@[") for r in rules)
    assert f"{column}=pl.when(POTENTIAL_AMG)" in (ROOT / "bin" / "amg_flags.py").read_text()
