#!/usr/bin/env python3
"""DRAM-v's AMG flags, is_transposon and auxiliary_score, as a DRAM after_combine Hook.

Run by DRAM as `amg_flags.py IN OUT DATA_DIR VOG_ANNOTATIONS [GENOMAD_DIR]`,
where IN holds
raw-annotations.tsv. Writes OUT/raw-annotations.tsv with three columns added:

  is_transposon  the gene's Pfam hits are in TRANSPOSON_PFAMS
  amg_flags      M K E V A P T F B, in DRAM v1's order, then N
  auxiliary_score  1-5; how confidently the gene sits in viral sequence

The flag and score semantics are DRAM v1's (mag_annotator/annotate_vgfs.py, commit
6cd68f9) by way of tpall's DRAM2-v (bin/dramv_flags.py, release dram2v-1.0), which
added the N flag (amg_database.tsv rows with essential_viral_function=TRUE, after
Martin et al. 2025, doi:10.1038/s41564-025-02095-4) and the geNomad adapter.

N is informational: it doesn't imply M.

Also writes, for DRAM to publish under HOOKS/after_combine/amg_flags/:

  extras/amg_summary.tsv  each potential AMG (POTENTIAL_AMG below), one row per
                          amg_database.tsv entry its ids match
  extras/vMAG_stats.tsv   per contig: DRAM v1's vMAG_stats.tsv, without its VirSorter
                          category, circular and prophage columns, which v1 read from
                          VirSorter's contig names
  extras/product.html     DRAM v1's product.html as a plain HTML table: each contig's
                          potential AMG count beside which functions (DRAM v1's distill
                          sheet and module, from potential_amg.tsv) its potential AMGs have
"""

import html
import re
import sys
from pathlib import Path

import polars as pl

# Reference sets ported verbatim from DRAM v1 (mag_annotator/annotate_vgfs.py, commit
# 6cd68f9) by way of DRAM2-v's bin/utils/dramv_constants.py. Inlined because DRAM stages a
# Hook's script as a lone file, so it can't import a module beside it.
# Pfam ids used to mark genes as transposons (T flag).
TRANSPOSON_PFAMS = {
    "PF01609", "PF00872", "PF01610", "PF01527", "PF02371", "PF01710",
    "PF01385", "PF01548", "PF01526", "PF01797", "PF02899", "PF05717",
    "PF07592", "PF03050", "PF04754", "PF04986", "PF03400",
}

# CAZy families that mediate viral attachment / host cell entry (A flag).
CELL_ENTRY_CAZYS = {
    "CBM50", "GH102", "GH103", "GH104", "GH108", "GH18", "GH19", "GH22",
    "GH23", "GH24", "GH25", "GH73", "PL9", "CBM12", "CBM14", "CBM18",
    "CBM19", "AA15", "AA10", "GH32", "GH58", "PL16",
}

# MEROPS peptidase families typical of viruses (P flag).
VIRAL_PEPTIDASES_MEROPS = {
    "A02H", "A02G", "A02F", "A02E", "A02D", "A02C", "A02B", "A02A",
    "A03B", "A03A", "A11B", "A11A", "A22B", "A22A", "A33",
    "C01B", "C01A", "C02B", "C02A", "C03H", "C03G", "C03F", "C03E",
    "C03D", "C03C", "C03B", "C03A", "C04", "C05", "C06", "C07", "C08",
    "C09", "C104", "C105", "C107", "C108", "C113", "C14B", "C14A",
    "C16B", "C16A", "C18", "C19", "C21", "C23", "C24", "C26", "C27",
    "C28", "C30", "C31", "C32", "C33", "C36", "C37", "C39", "C40",
    "C42", "C44", "C46", "C48", "C49", "C51", "C53", "C57", "C59",
    "C60B", "C60A", "C62", "C63", "C71", "C74", "C76", "C85B", "C85A",
    "C87", "C89", "C97", "C99",
    "G02",
    "I02", "I04", "I08", "I24", "I25C", "I25B", "I25A", "I29", "I32",
    "I36", "I43", "I50B", "I50A", "I51", "I63", "I75", "I87", "I91",
    "M03C", "M03B", "M03A", "M10C", "M10B", "M10A", "M12C", "M12B",
    "M12A", "M13", "M14C", "M14D", "M14B", "M14A", "M15D", "M15C",
    "M15B", "M15A", "M16C", "M16B", "M16A", "M20E", "M20A", "M20D",
    "M20F", "M20B", "M20C", "M23B", "M23A", "M27", "M38", "M41", "M42",
    "M43B", "M43A", "M44", "M48C", "M48B", "M48A", "M56", "M60",
    "M67C", "M67B", "M67A", "M78", "M79", "M86",
    "N01", "N02", "N04", "N05", "N07", "N08", "N09", "N10E", "N10D",
    "N10C", "N10B", "N11",
    "S01F", "S01E", "S01D", "S01C", "S01B", "S01A", "S03", "S06", "S07",
    "S08C", "S08B", "S08A", "S09D", "S09C", "S09B", "S09A", "S11", "S12",
    "S14", "S16", "S21", "S24", "S26C", "S26B", "S26A", "S28", "S29",
    "S30", "S31", "S32", "S33", "S49C", "S49B", "S49A", "S50", "S53",
    "S54", "S62", "S65", "S69", "S73", "S74", "S75", "S77", "S78",
    "S80", "S81",
    "T01B", "T01A", "T03",
    "U32",
    "U40",
}

# VOGdb functional categories that make a gene viral (V): Xr replication, Xs virion
# structure. A category cell can hold several codes, so match on substring.
V_CATEGORIES = ("Xr", "Xs")

# VirSorter's categories, which the auxiliary score reads: 0 and 3 are hallmark genes
# (phage and prophage), 1 and 4 viral-like. The geNomad adapter emits only 0 and 1,
# because the score treats each pair alike.
HALLMARK = frozenset({"0", "3"})
VIRAL_LIKE = frozenset({"1", "4"})

# DRAM-v's names for VOGdb's functional categories (DRAM v1's VOGDB_TYPE_NAMES).
VOG_CATEGORY_NAMES = {
    "Xr": "Viral replication genes", "Xs": "Viral structure genes",
    "Xh": "Viral genes with host benefits", "Xp": "Viral genes with viral benefits",
    "Xu": "Viral genes with unknown function", "Xx": "Viral hypothetical genes",
}

# A potential AMG: metabolic, and not a cell-entry CAZy, viral peptidase, transposon
# contig or essential viral function, with an auxiliary score of at most 3 (DRAM2-v's
# --amg_only; DRAM v1's default maximum score).
MAX_AUXILIARY_SCORE = 3
POTENTIAL_AMG = (
    pl.col("amg_flags").str.contains("M")
    & ~pl.col("amg_flags").str.contains("[APTN]")
    & (pl.col("auxiliary_score") <= MAX_AUXILIARY_SCORE)
)

LENGTH_FROM_END = 5000  # F flag: this close to either end of its contig

# Columns holding the ids the flags match: every database's hits, not the gene itself.
# Derived from the column names, so a database DRAM adds needs no change here.
ID_COLUMN = re.compile(r"_(id|ids|EC|family|hits)$")
PFAM_VERSION = re.compile(r"^(PF\d+)\.\d+$")  # DRAM writes PF00015.24


def gene_ids(annotations):
    """A list[str] column `_ids` of every database id on each gene."""
    columns = [
        c for c in annotations.columns if ID_COLUMN.search(c) and c != "query_id"
    ]
    if not columns:
        return annotations.with_columns(
            pl.Series("_ids", [[]] * annotations.height, dtype=pl.List(pl.Utf8))
        )
    split = (
        pl.concat_str([pl.col(c).cast(pl.Utf8).fill_null("") for c in columns], separator=";")
        .str.replace_all(r"[\[\]]", "")  # pfam_hits writes "description [PF02662.19]"
        .str.split(";")
    )
    return annotations.with_columns(
        split.list.eval(
            pl.element().str.strip_chars().str.replace(PFAM_VERSION.pattern, "$1")
        )
        .list.unique()
        .alias("_ids")
    )


def read_ids(path, column="gene_id"):
    """The non-empty values of `column`, split on ';'."""
    table = pl.read_csv(path, separator="\t", infer_schema_length=10_000)
    found = set()
    for cell in table[column].drop_nulls():
        found.update(part.strip() for part in str(cell).split(";") if part.strip())
    return found


def amg_ids(amg_database):
    """(every id, verified ids, essential-viral-function ids) from amg_database.tsv."""
    table = pl.read_csv(amg_database, separator="\t", infer_schema_length=10_000)

    def ids(rows):
        found = set()
        for column in ("KO", "EC", "PFAM"):
            for cell in rows[column].drop_nulls():
                found.update(p.strip() for p in str(cell).split(";") if p.strip())
        return found

    def flagged(column):
        if column not in table.columns:
            return set()
        true = pl.col(column).cast(pl.Utf8).str.strip_chars().str.to_uppercase() == "TRUE"
        return ids(table.filter(true))

    return ids(table), flagged("verified"), flagged("essential_viral_function")


def vog_categories(vog_annotations):
    """{VOG id: its functional category cell, e.g. 'Xr' or 'XrXs'}."""
    table = pl.read_csv(vog_annotations, separator="\t", infer_schema_length=10_000)
    name, category = table.columns[0], table.columns[3]
    return {
        str(v): str(c) for v, c in table.select(name, category).drop_nulls().iter_rows()
    }


def viral_vogs(vog_annotations):
    """VOG ids whose functional category is Xr or Xs."""
    return {
        v for v, c in vog_categories(vog_annotations).items()
        if any(code in c for code in V_CATEGORIES)
    }


def genomad_categories(genomad_dir):
    """{gene: VirSorter category} from geNomad's <sample>_genes.tsv files.

    A hallmark gene, by the virus_hallmark column or a .VV/.Vv marker, is '0'; a
    .vV/.vv marker is '1'; anything else is dropped. shortcut: no provirus offset
    join and no sample-prefix catalog mode (dram2v-1.0 has both); add them when the
    Extension meets CheckV-trimmed proviruses or a renamed multi-sample catalog.
    """
    categories = {}
    for table in sorted(Path(genomad_dir).glob("*genes.tsv")):
        genes = pl.read_csv(table, separator="\t", infer_schema_length=10_000,
                            null_values=["NA", ""])
        for row in genes.iter_rows(named=True):
            gene = str(row.get("gene") or "").strip()
            if not gene:
                continue
            marker = str(row.get("marker") or "").strip()
            suffix = marker.rsplit(".", 1)[-1] if "." in marker else ""
            if str(row.get("virus_hallmark") or "").strip().upper() in ("1", "TRUE"):
                categories[gene] = "0"
            elif suffix in ("VV", "Vv"):
                categories[gene] = "0"
            elif suffix in ("vV", "vv"):
                categories[gene] = "1"
    return categories


def auxiliary_scores(genes, categories):
    """{gene: 1-5} for one contig's genes, in start order (DRAM v1's algorithm).

    A gene scores on what flanks it: hallmark both sides is 1, hallmark and viral-like
    2, viral-like both sides 3, anything on one side only 4, and a hallmark or
    viral-like gene alone on its contig 4. Everything else, including every gene
    without geNomad input, is 5. The first and last gene of a contig are always 5.
    """
    scores = {}
    for i, gene in enumerate(genes):
        if i == 0 or i == len(genes) - 1:
            scores[gene] = 5
            continue
        left = {categories[g] for g in genes[:i] if g in categories}
        right = {categories[g] for g in genes[i + 1:] if g in categories}
        own = categories.get(gene)
        if left & HALLMARK and right & HALLMARK:
            scores[gene] = 1
        elif (left & HALLMARK and right & VIRAL_LIKE) or (left & VIRAL_LIKE and right & HALLMARK):
            scores[gene] = 2
        elif left & VIRAL_LIKE and right & VIRAL_LIKE:
            scores[gene] = 3
        elif left & (HALLMARK | VIRAL_LIKE) or right & (HALLMARK | VIRAL_LIKE):
            scores[gene] = 4
        elif own in HALLMARK or own in VIRAL_LIKE:
            scores[gene] = 4
        else:
            scores[gene] = 5
    return scores


def flags(annotations, data_dir, vog_annotations, genomad_dir):
    """raw-annotations.tsv with is_transposon, amg_flags and auxiliary_score added."""
    data = Path(data_dir)
    amgs, verified, essential = amg_ids(data / "amg_database.tsv")
    metabolic = read_ids(data / "potential_amg.tsv")
    viral = viral_vogs(vog_annotations)
    categories = genomad_categories(genomad_dir) if genomad_dir else {}

    # DRAM names a gene <contig>_<number>, and raw-annotations.tsv has no contig column.
    df = gene_ids(annotations).with_columns(
        pl.col("query_id").str.replace(r"_\d+$", "").alias("_contig")
    )

    def has(ids):
        if not ids:
            return pl.lit(False)
        return pl.col("_ids").list.eval(pl.element().is_in(list(ids))).list.any().fill_null(False)

    df = df.with_columns(
        _M=has(metabolic),
        _K=has(amgs),
        _E=has(verified),
        _V=has(viral),
        _A=has(CELL_ENTRY_CAZYS),
        _P=has(VIRAL_PEPTIDASES_MEROPS),
        _N=has(essential),
        is_transposon=has(TRANSPOSON_PFAMS),
    )
    df = df.with_columns(_M=pl.col("_M") | pl.col("_K"))  # a reported AMG is metabolic
    # T: a transposon anywhere on the contig. F: within LENGTH_FROM_END of either end.
    df = df.with_columns(
        _T=pl.col("is_transposon").any().over("_contig"),
    )
    df = df.with_columns(
        _F=(
            (pl.col("start_position") < LENGTH_FROM_END)
            | (pl.col("stop_position") > pl.col("scaffold_length") - LENGTH_FROM_END)
        ).fill_null(False)
    )
    # B: three metabolic genes in a row on a contig, all three flagged.
    df = df.sort(["_contig", "start_position"])
    window = pl.col("_M").cast(pl.Int32).rolling_sum(window_size=3, min_samples=3).over("_contig")
    df = df.with_columns(
        _B=pl.any_horizontal(
            [(window == 3), (window.shift(-1).over("_contig") == 3), (window.shift(-2).over("_contig") == 3)]
        ).fill_null(False)
    )
    df = df.with_columns(
        amg_flags=pl.concat_str(
            [
                pl.when(pl.col(f"_{flag}")).then(pl.lit(flag)).otherwise(pl.lit(""))
                for flag in "MKEVAPTFBN"
            ]
        )
    )

    scores = {}
    for (contig,), genes in df.group_by("_contig", maintain_order=True):
        scores.update(auxiliary_scores(genes["query_id"].to_list(), categories))
    df = df.with_columns(
        auxiliary_score=pl.col("query_id").replace_strict(scores, return_dtype=pl.Int64)
    )
    # v1 trusts a B-flagged gene less: its score is at worst 4.
    df = df.with_columns(
        auxiliary_score=pl.when(pl.col("_B") & (pl.col("auxiliary_score") < 4))
        .then(4)
        .otherwise(pl.col("auxiliary_score"))
    )
    return df.drop([c for c in df.columns if c.startswith("_")])


def amg_summary(df, amg_database):
    """Each potential AMG, one row per amg_database.tsv entry its ids match."""
    table = pl.read_csv(amg_database, separator="\t", infer_schema_length=10_000)
    entries = (
        table.unpivot(index=[c for c in table.columns if c not in ("KO", "EC", "PFAM")],
                      on=["KO", "EC", "PFAM"], value_name="gene_id")
        .drop("variable")
        .with_columns(pl.col("gene_id").cast(pl.Utf8).str.split(";"))
        .explode("gene_id")
        .with_columns(pl.col("gene_id").str.strip_chars())
        .filter(pl.col("gene_id") != "")
        .rename({"gene": "gene_description"})
    )
    amgs = (
        gene_ids(df.filter(POTENTIAL_AMG))
        .select("query_id", "input_fasta",
                pl.col("query_id").str.replace(r"_\d+$", "").alias("contig"),
                "auxiliary_score", "amg_flags",
                pl.col("_ids").alias("gene_id"))
        .explode("gene_id")
    )
    # A gene M-flagged only by potential_amg.tsv matches no entry; keep it, with no gene_id.
    matched = amgs.join(entries, on="gene_id", how="inner")
    unmatched = (
        amgs.filter(~pl.col("query_id").is_in(matched["query_id"].implode()))
        .unique("query_id", maintain_order=True)
        .with_columns(pl.lit(None, dtype=pl.Utf8).alias("gene_id"))
    )
    return pl.concat([matched, unmatched], how="diagonal").sort("query_id", "gene_id")


def vmag_stats(df, categories):
    """Per contig: gene count, strand switches, potential AMGs, transposase, VOG categories.

    VOGdb runs a VOG's categories together (XhXrXs). A gene's category is the first code of
    its first VOG (sorted), as v1 took the first; a gene with no VOG counts as Xx. 'Possible Non-Viral Contig' is the share
    of the contig's genes in Xh, as v1 computes it.
    """
    genes = (
        gene_ids(df)
        .with_columns(
            pl.col("query_id").str.replace(r"_\d+$", "").alias("contig"),
            pl.col("_ids").list.eval(pl.element().replace_strict(categories, default=None))
            .list.drop_nulls().list.sort().list.first().str.slice(0, 2)
            .fill_null("Xx").alias("vog_category"),
            POTENTIAL_AMG.alias("potential_amg"),
        )
        .sort("contig", "start_position")
    )
    stats = genes.group_by("contig", maintain_order=True).agg(
        pl.col("input_fasta").first(),
        pl.len().alias("Gene count"),
        (pl.col("strandedness") != pl.col("strandedness").shift(1)).sum().alias("Strand switches"),
        pl.col("potential_amg").sum().alias("potential AMG count"),
        pl.col("is_transposon").any().alias("Transposase present"),
        (pl.col("vog_category") == "Xh").mean().alias("Possible Non-Viral Contig"),
    )
    counts = (
        genes.group_by("contig", "vog_category").len()
        .with_columns(pl.col("vog_category").replace_strict(VOG_CATEGORY_NAMES, default=pl.col("vog_category")))
        .pivot(on="vog_category", index="contig", values="len")
    )
    return stats.join(counts, on="contig", how="left", maintain_order="left").fill_null(0)


def product_html(df, functions_tsv):
    """DRAM v1's product.html: potential AMG count and functions per contig, as a table.

    Contigs are ordered as v1 orders them: by the sum of 1/auxiliary_score over their
    potential AMGs, then by count. Columns are v1's distill sheets (categories) and their
    modules (functions), only those some contig has. A cell's tooltip names the genes.
    """
    amgs = gene_ids(df.filter(POTENTIAL_AMG)).with_columns(
        pl.col("query_id").str.replace(r"_\d+$", "").alias("contig")
    )
    contigs = (
        amgs.group_by("contig")
        .agg((1 / pl.col("auxiliary_score")).sum().alias("score"), pl.len().alias("count"))
        .sort(["score", "count", "contig"], descending=[True, True, False])
    )
    functions = pl.read_csv(functions_tsv, separator="\t", infer_schema_length=10_000)
    hits = (
        amgs.explode("_ids")
        .join(functions.select("gene_id", "sheet", "module"), left_on="_ids", right_on="gene_id")
        .group_by("contig", "sheet", "module")
        .agg(pl.col("query_id").unique().sort(), pl.col("_ids").unique().sort())
        .sort("sheet", "module")
    )
    columns = hits.select("sheet", "module").unique(maintain_order=True).rows()
    present = {(c, sh, m): (genes, ids) for c, sh, m, genes, ids in hits.iter_rows()}
    e = html.escape

    head1 = "".join(
        f'<th colspan="{sum(1 for sh, _ in columns if sh == sheet)}">{e(sheet)}</th>'
        for sheet in dict.fromkeys(sh for sh, _ in columns)
    )
    head2 = "".join(f'<th class="f"><div>{e(m)}</div></th>' for _, m in columns)
    rows = []
    for contig, _, count in contigs.iter_rows():
        cells = []
        for sheet, module in columns:
            if (contig, sheet, module) in present:
                genes, ids = present[(contig, sheet, module)]
                tip = f"{contig}\n{sheet}: {module}\nAMG genes: {', '.join(genes)}\nPresent: {', '.join(ids)}"
                cells.append(f'<td class="y" title="{e(tip)}"></td>')
            else:
                cells.append("<td></td>")
        rows.append(f"<tr><th>{e(contig)}</th><td class=\"n\">{count}</td>{''.join(cells)}</tr>")
    body = (
        f"<table><tr><th></th><th></th>{head1}</tr>"
        f"<tr><th>Contig</th><th>AMG count</th>{head2}</tr>{''.join(rows)}</table>"
        if rows else "<p>No potential AMGs.</p>"
    )
    return f"""<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>DRAM-v potential AMGs</title><style>
body {{ font-family: sans-serif; font-size: 12px; }}
table {{ border-collapse: collapse; }}
th, td {{ border: 1px solid #ddd; padding: 2px 4px; }}
th.f {{ height: 160px; vertical-align: bottom; }}
th.f div {{ writing-mode: vertical-rl; transform: rotate(180deg); white-space: nowrap; }}
td {{ width: 12px; background: #e5f5f9; }}
td.y {{ background: #2ca25f; }}
td.n {{ background: none; text-align: right; }}
</style></head><body>
<h1>Potential AMGs</h1>
<p>Each contig's potential AMGs and the functions they have. Hover a filled cell for its genes.</p>
{body}
</body></html>
"""


def main(in_dir, out_dir, data_dir, vog_annotations, genomad_dir=None):
    annotations = pl.read_csv(
        Path(in_dir) / "raw-annotations.tsv", separator="\t", infer_schema_length=10_000
    )
    if "scaffold_length" not in annotations.columns:
        sys.exit("raw-annotations.tsv has no scaffold_length, which the F flag needs: "
                 "run DRAM with --annotate and --input_fasta.")
    out = flags(annotations, data_dir, vog_annotations, genomad_dir)
    out.write_csv(Path(out_dir) / "raw-annotations.tsv", separator="\t")
    extras = Path(out_dir) / "extras"
    extras.mkdir(exist_ok=True)
    amg_summary(out, Path(data_dir) / "amg_database.tsv").write_csv(
        extras / "amg_summary.tsv", separator="\t")
    vmag_stats(out, vog_categories(vog_annotations)).write_csv(
        extras / "vMAG_stats.tsv", separator="\t")
    (extras / "product.html").write_text(
        product_html(out, Path(data_dir) / "potential_amg.tsv"))


if __name__ == "__main__":
    if not 4 <= len(sys.argv) - 1 <= 5:
        sys.exit(f"usage: {sys.argv[0]} IN OUT DATA_DIR VOG_ANNOTATIONS [GENOMAD_DIR]")
    main(*sys.argv[1:])
