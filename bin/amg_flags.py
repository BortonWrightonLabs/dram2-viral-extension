#!/usr/bin/env python3
"""DRAM-v's AMG flags, is_transposon and auxiliary_score, as a DRAM after_combine Hook.

Run by DRAM as `amg_flags.py IN OUT DATA_DIR [GENOMAD_DIR]`, where IN holds
raw-annotations.tsv. Writes OUT/raw-annotations.tsv with three columns added:

  is_transposon  the gene has one of flag_ids.tsv's T ids (transposon Pfams)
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
and one column for DRAM's own Refine, which draws DRAM v1's product.html as a heatmap
from data/amg_heatmap.tsv (see the README):

  contig         the gene's contig, with its genome's name, for --fasta_column
"""

import sys
from pathlib import Path

import polars as pl

from dram_rules.rule_parser.functions import cluster
from dram_rules.rules_api import GeneSetGenes, Rows, id_columns, match_key, parse_ids

# VOGdb functional categories that make a gene viral (V): Xr replication, Xs virion
# structure. A category cell can hold several codes (XhXrXs), so match on substring.
V_CATEGORIES = "Xr|Xs"
# The category of a gene's best VOG hit, which dramv.config has DRAM's VOG search publish.
VOG_CATEGORY = "vogdb_FunctionalCategory"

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
# --amg_only; DRAM v1's default maximum score). bin/make_amg_sheet.py writes the heatmap's
# @PotentialAMG from these constants.
EXCLUDING_FLAGS = "[APTN]"
MAX_AUXILIARY_SCORE = 3
POTENTIAL_AMG = (
    pl.col("amg_flags").str.contains("M")
    & ~pl.col("amg_flags").str.contains(EXCLUDING_FLAGS)
    & (pl.col("auxiliary_score") <= MAX_AUXILIARY_SCORE)
)

LENGTH_FROM_END = 5000  # F flag: this close to either end of its contig

def gene_ids(annotations):
    """A list[str] column `_ids`: each gene's ids as dram-rules reads them, as match keys."""
    # id_columns can't tell which columns name the genome and contig
    columns = [c for c in id_columns(annotations.columns) if c not in ("input_fasta", "contig")]
    return annotations.with_columns(
        _ids=pl.concat_list(parse_ids(c) for c in columns)
        .list.eval(match_key(pl.element()))
        .list.unique()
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


def flags(annotations, data_dir, genomad_dir):
    """raw-annotations.tsv with is_transposon, amg_flags and auxiliary_score added."""
    data = Path(data_dir)
    amgs, verified, essential = amg_ids(data / "amg_database.tsv")
    metabolic = read_ids(data / "potential_amg.tsv")
    listed = {
        flag: set(rows["gene_id"])
        for (flag,), rows in pl.read_csv(data / "flag_ids.tsv", separator="\t").group_by("flag")
    }
    categories = genomad_categories(genomad_dir) if genomad_dir else {}

    # --rename prefixes a contig with its genome, and DRAM's scaffold column drops that
    # prefix, so two genomes can share a scaffold name: the contig is (input_fasta, scaffold).
    # Refine's --fasta_column needs one column, so contig joins them back up.
    df = gene_ids(annotations).with_columns(
        contig=pl.concat_str("input_fasta", "scaffold", separator="_")
    )

    def has(ids):
        keys = pl.Series(list(ids), dtype=pl.Utf8).to_frame("id").select(match_key(pl.col("id")))
        return pl.col("_ids").list.eval(pl.element().is_in(keys["id"].to_list())).list.any()

    df = df.with_columns(
        _M=has(metabolic),
        _K=has(amgs),
        _E=has(verified),
        _V=pl.col(VOG_CATEGORY).str.contains(V_CATEGORIES).fill_null(False),
        _A=has(listed["A"]),
        _P=has(listed["P"]),
        _N=has(essential),
        is_transposon=has(listed["T"]),
    )
    df = df.with_columns(_M=pl.col("_M") | pl.col("_K"))  # a reported AMG is metabolic
    # T: a transposon anywhere on the contig. F: within LENGTH_FROM_END of either end.
    df = df.with_columns(
        _T=pl.col("is_transposon").any().over("contig"),
    )
    df = df.with_columns(
        _F=(
            (pl.col("start_position") < LENGTH_FROM_END)
            | (pl.col("stop_position") > pl.col("scaffold_length") - LENGTH_FROM_END)
        ).fill_null(False)
    )
    # B: three metabolic genes in a row on a contig, all three flagged.
    genes = df.with_columns(genome="input_fasta")
    metabolic = genes.filter("_M").select("contig", "genome", "query_id", part=pl.lit(0))
    in_a_row = cluster(
        Rows(genes, "contig", []), 3, GeneSetGenes(metabolic, ("metabolic",)), n=3, mode="COUNTS"
    )
    df = df.join(
        in_a_row.select("contig", "query_id", _B=pl.lit(True)).unique(),
        on=["contig", "query_id"], how="left",
    ).with_columns(pl.col("_B").fill_null(False)).sort("contig", "start_position")
    df = df.with_columns(
        amg_flags=pl.concat_str(
            [
                pl.when(pl.col(f"_{flag}")).then(pl.lit(flag)).otherwise(pl.lit(""))
                for flag in "MKEVAPTFBN"
            ]
        )
    )

    scores = {}
    for (contig,), genes in df.group_by("contig", maintain_order=True):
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
        .with_columns(_key=match_key(pl.col("gene_id")))
    )
    amgs = (
        gene_ids(df.filter(POTENTIAL_AMG))
        .select("query_id", "input_fasta",
                "contig",
                "auxiliary_score", "amg_flags",
                pl.col("_ids").alias("_key"))
        .explode("_key")
    )
    # A gene M-flagged only by potential_amg.tsv matches no entry; keep it, with no gene_id.
    matched = amgs.join(entries, on="_key", how="inner")
    unmatched = amgs.join(matched, on="query_id", how="anti").unique("query_id")
    columns = [*amgs.columns[:-1], "gene_id"]
    return (
        pl.concat([matched, unmatched], how="diagonal")
        .select(*columns, pl.exclude(*columns, "_key"))
        .sort("query_id", "gene_id")
    )


def vmag_stats(df):
    """Per contig: gene count, strand switches, potential AMGs, transposase, VOG categories.

    VOGdb runs a VOG's categories together (XhXrXs). A gene's category is the first code of
    its best VOG hit, as v1 took the first; a gene with no VOG counts as Xx. 'Possible
    Non-Viral Contig' is the share of the contig's genes in Xh, as v1 computes it.
    """
    genes = df.with_columns(
        pl.col(VOG_CATEGORY).str.slice(0, 2).fill_null("Xx").alias("vog_category"),
        POTENTIAL_AMG.alias("potential_amg"),
    ).sort("contig", "start_position")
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


def main(in_dir, out_dir, data_dir, genomad_dir=None):
    annotations = pl.read_csv(
        Path(in_dir) / "raw-annotations.tsv", separator="\t", infer_schema_length=10_000
    )
    missing = {"scaffold", "gene_number", "scaffold_length"} - set(annotations.columns)
    if missing:
        sys.exit(f"raw-annotations.tsv has no {', '.join(sorted(missing))}, which the flags "
                 "need: run DRAM with --annotate and --input_fasta.")
    if VOG_CATEGORY not in annotations.columns:
        if "vogdb_id" in annotations.columns:
            sys.exit(f"raw-annotations.tsv has VOG hits but no {VOG_CATEGORY}, which the V flag "
                     "needs: annotate with dramv.config, and with VOGdb's "
                     "vog_annotations_latest.tsv.gz at --vog_list.")
        annotations = annotations.with_columns(pl.lit(None, dtype=pl.Utf8).alias(VOG_CATEGORY))
    out = flags(annotations, data_dir, genomad_dir)
    out.write_csv(Path(out_dir) / "raw-annotations.tsv", separator="\t")
    extras = Path(out_dir) / "extras"
    extras.mkdir(exist_ok=True)
    amg_summary(out, Path(data_dir) / "amg_database.tsv").write_csv(
        extras / "amg_summary.tsv", separator="\t")
    vmag_stats(out).write_csv(extras / "vMAG_stats.tsv", separator="\t")


if __name__ == "__main__":
    if not 3 <= len(sys.argv) - 1 <= 4:
        sys.exit(f"usage: {sys.argv[0]} IN OUT DATA_DIR [GENOMAD_DIR]")
    main(*sys.argv[1:])
