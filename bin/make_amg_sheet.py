#!/usr/bin/env python3
"""Write data/amg_heatmap.tsv, the Visualize Sheet behind DRAM-v's AMG heatmap.

One rule per DRAM v1 sheet and module in data/potential_amg.tsv: the contig has a
potential AMG with one of that module's gene ids. The Hook writes those ids to
`amg_id`, and each rule is scoped to it (`amg_id@[...]`), so it counts only potential
AMGs, not every gene with the id. dramv.config passes `--split_column amg_id=';'` to
Refine, since a gene has several ids there.

Run it after editing data/potential_amg.tsv; tests/test_amg_sheet.py fails if the
committed sheet no longer matches.

    python bin/make_amg_sheet.py
"""

import csv
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"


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
            "rule": f"amg_id@[{' | '.join(sorted(ids))}]",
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
        writer = csv.DictWriter(handle, ["name", "rule", "group"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{out}: {len(rows)} rules")


if __name__ == "__main__":
    main(*[Path(a) for a in sys.argv[1:]])
