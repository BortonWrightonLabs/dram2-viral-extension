import re
import sys
from pathlib import Path

import polars as pl
from dram_rules.rules_api import CompiledRules, Hits

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "bin"))

from amg_flags import amg_entries

SHEET = CompiledRules.from_rules(ROOT / "data" / "amg_heatmap.tsv")


def test_potential_amg_eligibility():
    rows = pl.DataFrame({
        "amg_flags": ["M", "MK", "", "M", "MA", "MP", "MT", "MN"],
        "auxiliary_score": [3, 1, 1, 4, 1, 1, 1, 1],
    })
    eligible = SHEET.row_filter("PotentialAMG", columns=rows.columns)
    assert rows.filter(eligible)["amg_flags"].to_list() == ["M", "MK"]


def test_each_module_matches_any_of_its_metabolic_ids_on_one_potential_amg():
    passing = pl.DataFrame({
        "test_id": sorted(SHEET.needed_features_raw),
        "amg_flags": "M",
        "auxiliary_score": 3,
        "contig": "passing",
    })
    excluded = passing.with_columns(contig=pl.lit("excluded"), amg_flags=pl.lit("MA"))
    no_id = excluded.head(1).with_columns(amg_flags=pl.lit("M"), test_id=pl.lit(""))
    rows = pl.concat([passing, excluded, no_id]).with_row_index("query_id")
    hits = Hits.load(rows.with_columns(pl.col("query_id").cast(pl.String)), [SHEET],
                     fasta_column="contig")
    counts = pl.concat(hits.evaluate(SHEET, "gene").values())
    assert SHEET.features_by_rules
    assert dict(counts.select("name", "gene_count").iter_rows()) == {
        name: {"passing": len(ids), "excluded": 0}
        for name, ids in SHEET.features_by_rules.items()
    }


def test_every_ec_number_in_the_data_has_its_prefix():
    reported = set(amg_entries(ROOT / "data" / "amg_database.tsv")["gene_id"])
    for gene_id in SHEET.needed_features_raw | reported:
        assert not re.match(r"\d+\.\d", gene_id), gene_id
