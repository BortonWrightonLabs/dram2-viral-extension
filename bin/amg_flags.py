#!/usr/bin/env python3
"""DRAM-v's AMG flags, is_transposon and auxiliary_score, as a DRAM after_combine Hook.

Run by DRAM as `amg_flags.py IN OUT DATA_DIR [GENOMAD_DIR]`, where IN holds
raw-annotations.tsv. Writes OUT/raw-annotations.tsv with four columns added:

  is_transposon  the gene has one of flag_ids.tsv's T ids (transposon Pfams) in its
                 best hits or any of its Pfam hits
  amg_flags      M K E V A P T F B, in DRAM v1's order, then N
  auxiliary_score  1-5; how confidently the gene sits in viral sequence
  potential_amg  the gene passes data/amg_heatmap.tsv's PotentialAMG alias

The flag and score semantics are DRAM v1's (mag_annotator/annotate_vgfs.py, commit
6cd68f9) by way of tpall's DRAM2-v (bin/dramv_flags.py, release dram2v-1.0), which
added the N flag (amg_database.tsv rows with essential_viral_function=TRUE, after
Martin et al. 2025, doi:10.1038/s41564-025-02095-4) and the geNomad adapter.

N is informational: it doesn't imply M.

Also writes, for DRAM to publish under HOOKS/after_combine/amg_flags/:

  extras/amg_summary.tsv  each potential AMG (the PotentialAMG alias), one row per
                          amg_database.tsv entry its ids match
  extras/vMAG_stats.tsv   per contig: DRAM v1's vMAG_stats.tsv, without its VirSorter
                          category, circular and prophage columns, which v1 read from
                          VirSorter's contig names
and one column for DRAM's own Refine, which draws DRAM v1's product.html as a heatmap
from data/amg_heatmap.tsv (see the README):

  contig         the gene's contig, with its genome's name, for --fasta_column
"""

import sys
from collections import ChainMap
from pathlib import Path

import polars as pl

from dram_rules.rules_api import (
    CompiledRules,
    GeneSetGenes,
    Rows,
    RuleError,
    cluster,
    find_all,
    id_columns,
    match_key,
    parse_ids,
    split_on,
)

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

# Every significant Pfam hit, which DRAM publishes but doesn't parse: T reads them all,
# as DRAM v1 did, since any domain can mark a transposase.
ALL_PFAM_HITS = "pfam_ids"
LENGTH_FROM_END = 5000  # F flag: this close to either end of its contig
# raw-annotations.tsv columns the flags need, beyond DRAM's keys
REQUIRED = ("query_id", "input_fasta", "scaffold", "gene_number", "scaffold_length",
            "start_position", "stop_position", "strandedness")


def read_tsv(path, **kwargs):
    """Every column as text, so values the Hook passes through come back as written."""
    return pl.read_csv(path, separator="\t", infer_schema=False, **kwargs)


def number(column):
    return pl.col(column).cast(pl.Int64)


def gene_ids(annotations):
    """A list[str] column `_ids`: each gene's ids as dram-rules reads them, as match keys."""
    # id_columns can't tell which columns name the genome and contig
    columns = [c for c in id_columns(annotations.columns) if c not in ("input_fasta", "contig")]
    return annotations.with_columns(
        _ids=pl.concat_list(parse_ids(c) for c in columns)
        .list.eval(match_key(pl.element()))
        .list.unique()
    )


def amg_entries(amg_database):
    table = read_tsv(amg_database)
    fields = ("KO", "EC", "PFAM")
    return (
        table.unpivot(index=[c for c in table.columns if c not in fields],
                      on=fields, value_name="gene_id")
        .drop("variable")
        .with_columns(parse_ids("gene_id", split_on(";")))
        .explode("gene_id")
        .drop_nulls("gene_id")
        .rename({"gene": "gene_description"})
        .with_columns(_key=match_key(pl.col("gene_id")))
    )


def genomad_categories(genomad_dir, genomes):
    """{genome: {gene: VirSorter category}} from geNomad's <sample>_genes.tsv files.

    geNomad names a table by its input FASTA, as DRAM names a genome, so a table whose
    sample is in `genomes` names only that genome's genes. Any other table, such as one
    geNomad run on every genome's contigs, is filed under None: its genes are matched by
    name alone.

    A hallmark gene, by the virus_hallmark column or a .VV/.Vv marker, is '0'; a
    .vV/.vv marker is '1'; anything else is dropped. shortcut: no provirus offset
    join and no sample-prefix catalog mode (dram2v-1.0 has both); add them when the
    Extension meets CheckV-trimmed proviruses or a renamed multi-sample catalog.
    """
    categories = {}
    tables = sorted(Path(genomad_dir).glob("*genes.tsv"))
    if not tables:
        sys.exit(f"{genomad_dir}: no geNomad <sample>_genes.tsv files")
    for table in tables:
        sample = table.name.removesuffix("genes.tsv").removesuffix("_")
        own = categories.setdefault(sample if sample in genomes else None, {})
        genes = read_tsv(table, null_values=["NA", ""])
        if "gene" not in genes.columns:
            sys.exit(f"{table}: no gene column; is it geNomad's <sample>_genes.tsv?")
        for row in genes.iter_rows(named=True):
            gene = str(row.get("gene") or "").strip()
            if not gene:
                continue
            marker = str(row.get("marker") or "").strip()
            suffix = marker.rsplit(".", 1)[-1] if "." in marker else ""
            hallmark = str(row.get("virus_hallmark") or "").strip().upper()
            if hallmark in ("1", "TRUE") or suffix in ("VV", "Vv"):
                category = "0"
            elif suffix in ("vV", "vv"):
                category = "1"
            else:
                continue
            if own.setdefault(gene, category) != category:
                sys.exit(f"{table}: conflicting geNomad categories for gene {gene!r}")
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


def flags(annotations, data, genomad_dir, sheet, entries):
    """Flagged annotations and their matching keys in the same row order."""
    listed = pl.read_csv(data / "flag_ids.tsv", separator="\t").with_columns(
        _key=match_key(pl.col("gene_id"))
    )
    by_flag = {flag: rows["_key"] for (flag,), rows in listed.group_by("flag")}
    genomes = set(annotations["input_fasta"])
    categories = genomad_categories(genomad_dir, genomes) if genomad_dir else {}
    pooled = categories.get(None, {})
    ambiguous = (
        annotations.filter(pl.col("query_id").is_in(list(pooled)))
        .group_by("query_id").agg(pl.col("input_fasta").unique().sort())
        .filter(pl.col("input_fasta").list.len() > 1)
        .sort("query_id")
    )
    if ambiguous.height:
        gene, genomes = ambiguous.row(0)
        more = f" (and {ambiguous.height - 1} more genes)" if ambiguous.height > 1 else ""
        sys.exit(f"geNomad gene {gene!r} names a gene in each of {', '.join(genomes)}{more}, "
                 "and its table's name is no genome's: run geNomad on each genome's FASTA, "
                 "or DRAM with --rename and geNomad on the renamed contigs.")

    # --rename prefixes a contig with its genome, and DRAM's scaffold column drops that
    # prefix, so two genomes can share a scaffold name: the contig is (input_fasta, scaffold).
    # Refine's --fasta_column needs one column, so contig joins them back up.
    annotations = annotations.with_columns(
        contig=pl.concat_str("input_fasta", "scaffold", separator="_")
    ).sort("contig", number("start_position"))
    # Once each name is one contig, grouping by the name is grouping by (genome, scaffold).
    clashes = (
        annotations.select("contig", "input_fasta", "scaffold").unique().drop_nulls("contig")
        .filter(pl.len().over("contig") > 1)
        .sort("contig", "input_fasta")
    )
    if clashes.height:
        contig = clashes["contig"][0]
        pairs = ", ".join(f"({g}, {s})" for _, g, s in clashes.filter(contig=contig).iter_rows())
        sys.exit(f"Contigs {pairs} would all be named {contig}: the contig column, which "
                 "Refine reports by, joins genome and scaffold with _. Rename the genomes "
                 "or contigs so that no two pairs join to the same name.")
    df = gene_ids(annotations)

    def has(keys, ids=pl.col("_ids")):
        return ids.list.eval(pl.element().is_in(keys.implode())).list.any()

    all_pfams = (
        parse_ids(ALL_PFAM_HITS, find_all(r"PF\d{5}")) if ALL_PFAM_HITS in df.columns
        else pl.lit([], dtype=pl.List(pl.String))
    )

    def flagged(column):
        if column not in entries.columns:
            return pl.lit(False)
        true = pl.col(column).cast(pl.String).str.strip_chars().str.to_uppercase() == "TRUE"
        return has(entries.filter(true)["_key"])

    metabolic_ids = pl.DataFrame({"id": list(sheet.needed_features_raw)}, schema={"id": pl.String})
    df = df.with_columns(
        _M=has(metabolic_ids.select(match_key(pl.col("id")))["id"]),
        _K=has(entries["_key"]),
        _E=flagged("verified"),
        _V=pl.col(VOG_CATEGORY).str.contains(V_CATEGORIES).fill_null(False),
        _A=has(by_flag["A"]),
        _P=has(by_flag["P"]),
        _N=flagged("essential_viral_function"),
        is_transposon=has(by_flag["T"]) | has(by_flag["T"], all_pfams.list.eval(match_key(pl.element()))),
    )
    df = df.with_columns(_M=pl.col("_M") | pl.col("_K"))  # a reported AMG is metabolic
    # T: a transposon anywhere on the contig. F: within LENGTH_FROM_END of either end.
    df = df.with_columns(
        _T=pl.col("is_transposon").any().over("contig"),
        _F=(
            (number("start_position") < LENGTH_FROM_END)
            | (number("stop_position") > number("scaffold_length") - LENGTH_FROM_END)
        ).fill_null(False)
    )
    # B: three metabolic genes in a row on a contig, all three flagged.
    genes = df.with_columns(genome="input_fasta")
    metabolic = genes.filter("_M").select("contig", "genome", "query_id", part=pl.lit(0))
    in_a_row = cluster(
        Rows(genes, "contig", []), 3, GeneSetGenes(metabolic, ("metabolic",)), n=3, mode="COUNTS"
    )
    clustered = in_a_row.select("contig", "query_id").to_struct()
    df = df.with_columns(_B=pl.struct("contig", "query_id").is_in(clustered.implode()))
    df = df.with_columns(
        amg_flags=pl.concat_str(
            [
                pl.when(pl.col(f"_{flag}")).then(pl.lit(flag)).otherwise(pl.lit(""))
                for flag in "MKEVAPTFBN"
            ]
        )
    )

    # By contig and gene: two genomes may share a gene name, and the contig holds the genome.
    scores = {}
    for (contig,), genes in df.group_by("contig", maintain_order=True):
        own = ChainMap(categories.get(genes["input_fasta"][0], {}), pooled)
        for gene, score in auxiliary_scores(genes["query_id"].to_list(), own).items():
            scores[contig, gene] = score
    df = df.with_columns(auxiliary_score=pl.Series(
        [scores[key] for key in df.select("contig", "query_id").iter_rows()], dtype=pl.Int64
    ))
    # v1 trusts a B-flagged gene less: its score is at worst 4.
    df = df.with_columns(
        auxiliary_score=pl.when(pl.col("_B") & (pl.col("auxiliary_score") < 4))
        .then(4)
        .otherwise(pl.col("auxiliary_score"))
    )
    out = annotations.with_columns(df["is_transposon"], df["amg_flags"], df["auxiliary_score"])
    return out, df["_ids"]


def amg_summary(df, entries):
    """Each potential AMG, one row per amg_database.tsv entry its ids match."""
    amgs = (
        df.filter("potential_amg")
        .select("query_id", "input_fasta",
                "contig",
                "auxiliary_score", "amg_flags",
                pl.col("_ids").alias("_key"))
        .explode("_key")
    )
    gene = ["input_fasta", "query_id"]  # two genomes may share a gene name
    matched = amgs.join(entries, on="_key", how="inner")
    unmatched = amgs.join(matched, on=gene, how="anti").unique(gene)
    columns = [*amgs.columns[:-1], "gene_id"]
    return (
        pl.concat([matched, unmatched], how="diagonal")
        .select(*columns, pl.exclude(*columns, "_key"))
        .sort(*gene, "gene_id")
    )


def vmag_stats(df):
    """Per contig: gene count, strand switches, potential AMGs, transposase, VOG categories.

    VOGdb runs a VOG's categories together (XhXrXs). A gene's category is the first code of
    its best VOG hit, as v1 took the first; a gene with no VOG counts as Xx. 'Possible
    Non-Viral Contig' is the share of the contig's genes in Xh, as v1 computes it.
    """
    genes = df.with_columns(
        pl.col(VOG_CATEGORY).str.slice(0, 2).fill_null("Xx").alias("vog_category"),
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
        .pivot(on="vog_category", index="contig", values="len", sort_columns=True)
    )
    return stats.join(counts, on="contig", how="left", maintain_order="left").fill_null(0)


def main(in_dir, out_dir, data_dir, genomad_dir=None):
    annotations = read_tsv(Path(in_dir) / "raw-annotations.tsv")
    missing = set(REQUIRED) - set(annotations.columns)
    if missing:
        sys.exit(f"raw-annotations.tsv has no {', '.join(sorted(missing))}, which the flags "
                 "need: run DRAM with --annotate and --input_fasta.")
    if VOG_CATEGORY not in annotations.columns:
        if "vogdb_id" in annotations.columns:
            sys.exit(f"raw-annotations.tsv has VOG hits but no {VOG_CATEGORY}, which the V flag "
                     "needs: annotate with dramv.config, and with VOGdb's "
                     "vog_annotations_latest.tsv.gz at --vog_list.")
        annotations = annotations.with_columns(pl.lit(None, dtype=pl.Utf8).alias(VOG_CATEGORY))
    data = Path(data_dir)
    sheet = CompiledRules.from_rules(data / "amg_heatmap.tsv")
    entries = amg_entries(data / "amg_database.tsv")
    out, ids = flags(annotations, data, genomad_dir, sheet, entries)
    out = out.with_columns(potential_amg=sheet.row_filter("PotentialAMG", columns=out.columns))
    out.write_csv(Path(out_dir) / "raw-annotations.tsv", separator="\t")
    reports = out.with_columns(ids)
    extras = Path(out_dir) / "extras"
    extras.mkdir(exist_ok=True)
    amg_summary(reports, entries).write_csv(extras / "amg_summary.tsv", separator="\t")
    vmag_stats(reports).write_csv(extras / "vMAG_stats.tsv", separator="\t")


if __name__ == "__main__":
    if not 3 <= len(sys.argv) - 1 <= 4:
        sys.exit(f"usage: {sys.argv[0]} IN OUT DATA_DIR [GENOMAD_DIR]")
    try:
        main(*sys.argv[1:])
    except RuleError as error:
        sys.exit(f"amg_heatmap.tsv: {error}")
