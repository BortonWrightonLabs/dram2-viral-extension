import re
import sys
from pathlib import Path

from dram_rules.rule_parser.rules import Alias, And, GeneGroup, Name, Or, gene_ids, load_rules

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "bin"))

from amg_flags import EXCLUDING_FLAGS, MAX_AUXILIARY_SCORE, amg_ids

ALIASES, RULES, _ = load_rules(ROOT / "data" / "amg_heatmap.tsv")


def test_potential_amg_alias_matches_the_hook():
    assert str(ALIASES["PotentialAMG"]) == (
        f'not(filter_contains(amg_flags, "{EXCLUDING_FLAGS}", regex=true))'
        f" & filter_compare(auxiliary_score, <=, {MAX_AUXILIARY_SCORE})"
    )


def test_each_module_matches_any_of_its_metabolic_ids_on_one_potential_amg():
    assert RULES
    for name, rule in RULES.items():
        match rule:
            case GeneGroup(And((Alias("PotentialAMG"), ids))):
                parts = ids.parts if isinstance(ids, Or) else (ids,)
                assert all(isinstance(p, Name) and not p.qualifier for p in parts), name
            case _:
                raise AssertionError(f"{name} must match {{@PotentialAMG & (ID1 | ID2)}}")


def test_every_ec_number_in_the_data_has_its_prefix():
    reported, _, _ = amg_ids(ROOT / "data" / "amg_database.tsv")
    metabolic = set().union(*(gene_ids(rule) for rule in RULES.values()))
    for gene_id in metabolic | reported:
        assert not re.match(r"\d+\.\d", gene_id), gene_id
