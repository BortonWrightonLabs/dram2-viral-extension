#!/usr/bin/env python3
"""Write data/amg_heatmap.tsv, the Visualize Sheet behind DRAM-v's AMG heatmap.

One rule per DRAM v1 sheet and module in data/potential_amg.tsv: the contig has a
potential AMG with one of that module's gene ids. Each rule is a gene group,
`{@PotentialAMG & (...)}`, so one gene must be the potential AMG and carry the id. The
sheet's first row defines @PotentialAMG from amg_flags.py's constants.

Run it after editing data/potential_amg.tsv; tests/test_amg_sheet.py fails if the
committed sheet no longer matches.

    python bin/make_amg_sheet.py
"""

import csv
import sys
from pathlib import Path

from amg_flags import EXCLUDING_FLAGS, MAX_AUXILIARY_SCORE

DATA = Path(__file__).resolve().parent.parent / "data"

# amg_flags.py's POTENTIAL_AMG, as row filters. It leaves out the M flag, since every id in
# the rules is a metabolic one. A helper alias: it has no name, so no row in the heatmap.
POTENTIAL_AMG = {
    "alias": "PotentialAMG",
    "rule": f'not(filter_contains(amg_flags, "{EXCLUDING_FLAGS}", regex=true))'
    f" & filter_compare(auxiliary_score, <=, {MAX_AUXILIARY_SCORE})",
}


def sheet(functions_tsv):
    """The rows of amg_heatmap.tsv: name, rule, group."""
    modules = {}
    with open(functions_tsv, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            modules.setdefault((row["sheet"], row["module"]), set()).add(row["gene_id"])
    rows = []
    for (group, module), ids in modules.items():
        rows.append({
            "name": module or f"{group} (no module)",
            # Any one of the ids: `|`, as a comma would need every one.
            "rule": f"{{@PotentialAMG & ({' | '.join(sorted(ids))})}}",
            "group": group,
        })
    # Rule names must be unique, and one module appears under two of v1's sheets.
    seen = [r["name"] for r in rows]
    for row in rows:
        if seen.count(row["name"]) > 1:
            row["name"] = f"{row['name']} ({row['group']})"
    return rows


def main(out=DATA / "amg_heatmap.tsv", functions_tsv=DATA / "potential_amg.tsv"):
    rows = sheet(functions_tsv)
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, ["name", "alias", "rule", "group"], delimiter="\t")
        writer.writeheader()
        writer.writerow(POTENTIAL_AMG)
        writer.writerows(rows)
    print(f"{out}: {len(rows)} rules")


if __name__ == "__main__":
    main(*[Path(a) for a in sys.argv[1:]])
