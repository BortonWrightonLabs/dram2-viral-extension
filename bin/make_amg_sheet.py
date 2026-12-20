#!/usr/bin/env python3
"""Write data/amg_heatmap.tsv, the Visualize Sheet behind DRAM-v's AMG heatmap.

One rule per DRAM v1 sheet and module in data/potential_amg.tsv: the contig has a
potential AMG with one of that module's gene ids. The Hook writes those ids to
`amg_genes`, so the rules count only potential AMGs; a plain gene-id rule would count
every gene with the id, because DRAM's rules look an id up in every column.

Run it after editing data/potential_amg.tsv; tests/test_amg_sheet.py fails if the
committed sheet no longer matches.

    python bin/make_amg_sheet.py
"""

import csv
import json
import re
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
        # The ids are ';'-joined in amg_genes, so match a whole item.
        pattern = "(^|;)(" + "|".join(re.escape(i) for i in sorted(ids)) + ")(;|$)"
        rows.append({
            "name": module or f"{group} (no module)",
            "rule": f"filter_contains(amg_genes, {json.dumps(pattern)}, regex=true) -> count_rows(>=, 1)",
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
