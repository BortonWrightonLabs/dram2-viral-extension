"""Check the Hook script's flags and scores on the synthetic fixture.

Run it with DRAM's own environment and dram-rules (see the README).
"""

import csv
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from dram_rules.rules_api import CompiledRules, Hits

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data"

# The fixture's 12 genes on one 20 kb contig: genes 3-5 carry potential_amg KOs (M, and
# B for three in a row), gene 7 a transposon Pfam (T on the whole contig), gene 8 a
# cell-entry CAZy (A), gene 9 a viral peptidase (P), gene 10 an Xr/Xs VOG (V). Genes
# 1-6 start within 5 kb of the contig's start (F).
FLAGS = {
    1: "TF", 2: "TF", 3: "MTFB", 4: "MTFB", 5: "MTFB", 6: "TF",
    7: "T", 8: "AT", 9: "PT", 10: "VT", 11: "T", 12: "T",
}
# Without geNomad every gene scores 5, as DRAM v1 does without VirSorter.
NO_GENOMAD = dict.fromkeys(range(1, 13), 5)
# With genes 2 and 11 called hallmark, the genes between them score 1; a gene with
# hallmark on one side only scores 4, and the B flag holds genes 3-5 at 4.
GENOMAD = {1: 5, 2: 4, 3: 4, 4: 4, 5: 4, 6: 1, 7: 1, 8: 1, 9: 1, 10: 1, 11: 4, 12: 5}


def run(tmp_path, genomad):
    out = tmp_path / "OUT"
    out.mkdir()
    command = [
        sys.executable, str(ROOT / "bin" / "amg_flags.py"),
        str(DATA / "annotations"), str(out), str(ROOT / "data"),
    ]
    if genomad:
        command.append(str(DATA / "genomad"))
    subprocess.run(command, check=True)
    with open(out / "raw-annotations.tsv") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def in_genome(row, genome):
    """The fixture's row as another genome's, with the contig DRAM would give it."""
    return {**row, "input_fasta": genome, "contig": f"{genome}_{row['scaffold']}"}


def gene_number(row):
    return int(row["query_id"].rsplit("_", 1)[1])


@pytest.mark.parametrize("genomad,scores", [(False, NO_GENOMAD), (True, GENOMAD)])
def test_flags_and_scores(tmp_path, genomad, scores):
    rows = run(tmp_path, genomad)
    assert len(rows) == 12
    assert {gene_number(r): r["amg_flags"] for r in rows} == FLAGS
    assert {gene_number(r): int(r["auxiliary_score"]) for r in rows} == scores


def test_keeps_the_columns_dram_needs(tmp_path):
    rows = run(tmp_path, genomad=False)
    assert rows[0]["input_fasta"] == "viral_01"
    transposons = {gene_number(r) for r in rows if r["is_transposon"] == "true"}
    assert transposons == {7}


def extras(out, name):
    with open(out / "extras" / name) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_vmag_stats_of_the_fixture(tmp_path):
    run(tmp_path, genomad=False)
    (contig,) = extras(tmp_path / "OUT", "vMAG_stats.tsv")
    assert contig["contig"] == "viral_01_contig_0001"
    assert contig["Gene count"] == "12"
    assert contig["Strand switches"] == "0"
    assert contig["potential AMG count"] == "0"  # every gene is on a transposon contig
    assert contig["Transposase present"] == "true"
    # Gene 10's VOG is XhXrXs: its first code, Xh, counts; the other 11 have no VOG.
    assert contig["Viral genes with host benefits"] == "1"
    assert contig["Viral hypothetical genes"] == "11"
    assert list(contig)[-2:] == ["Viral genes with host benefits", "Viral hypothetical genes"]
    assert float(contig["Possible Non-Viral Contig"]) == pytest.approx(1 / 12)


def run_variant(tmp_path, edits, extra=(), genomad=DATA / "genomad", data=ROOT / "data"):
    """Run the Hook, with geNomad, on the fixture with `edits` ({gene number: {column: value}, or None to drop it})."""
    with open(DATA / "annotations" / "raw-annotations.tsv") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields, rows = reader.fieldnames, list(reader)
    rows = [{**r, **edits.get(gene_number(r), {})} for r in rows
            if edits.get(gene_number(r), {}) is not None]
    edits = {n: edit for n, edit in edits.items() if edit}
    rows += extra
    annotations = tmp_path / "IN"
    annotations.mkdir(parents=True)
    with open(annotations / "raw-annotations.tsv", "w", newline="") as handle:
        fields += sorted({c for edit in edits.values() for c in edit} - set(fields))
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    out = tmp_path / "OUT"
    out.mkdir()
    subprocess.run([
        sys.executable, str(ROOT / "bin" / "amg_flags.py"), str(annotations), str(out),
        str(data), *([str(genomad)] if genomad else []),
    ], check=True)
    return out


# No transposon, so no T; gene 5 loses its KO, so no B; gene 4 gets an amg_database KO;
# gene 6 is on the other strand. With geNomad, genes 3 and 4 then score 1.
TWO_AMGS = {4: {"kofam_id": "K00616"}, 5: {"kofam_id": ""}, 6: {"strandedness": "-1"},
            7: {"pfam_id": ""}}


def test_potential_amgs(tmp_path):
    out = run_variant(tmp_path, TWO_AMGS)

    summary = extras(out, "amg_summary.tsv")
    assert [(gene_number(r), r["gene_id"]) for r in summary] == [(3, ""), (4, "K00616")]
    assert summary[1]["gene_description"] == "talC; transaldolase"
    assert summary[1]["amg_flags"] == "MKEF"
    (contig,) = extras(out, "vMAG_stats.tsv")
    assert contig["potential AMG count"] == "2"
    assert contig["Strand switches"] == "2"
    assert contig["Transposase present"] == "false"


def potential_amgs(out):
    with open(out / "raw-annotations.tsv") as handle:
        return {gene_number(r) for r in csv.DictReader(handle, delimiter="\t")
                if r["potential_amg"] == "true"}


def test_the_potential_amg_column_is_what_the_reports_count(tmp_path):
    out = run_variant(tmp_path, TWO_AMGS)
    assert potential_amgs(out) == {3, 4}


def test_editing_the_alias_changes_the_column_and_both_reports(tmp_path):
    data = tmp_path / "data"
    shutil.copytree(ROOT / "data", data)
    sheet = data / "amg_heatmap.tsv"
    sheet.write_text(sheet.read_text().replace("[APTN]", "[APTNK]", 1))

    out = run_variant(tmp_path, TWO_AMGS, data=data)

    assert potential_amgs(out) == {3}
    assert [gene_number(r) for r in extras(out, "amg_summary.tsv")] == [3]
    (contig,) = extras(out, "vMAG_stats.tsv")
    assert contig["potential AMG count"] == "1"


def test_the_columns_refine_reads(tmp_path):
    out = run_variant(tmp_path, TWO_AMGS)
    with open(out / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    # --fasta_column needs contigs unique across genomes; the fixture's already has its genome
    assert {r["contig"] for r in rows} == {"viral_01_contig_0001"}


def test_the_heatmap_counts_only_potential_amgs(tmp_path):
    # Gene 8 has a sheet KO too, but its cell-entry CAZy (A) keeps it from being one.
    out = run_variant(tmp_path, {**TWO_AMGS, 8: {"kofam_id": "K02567"}})
    sheet = CompiledRules.from_rules(ROOT / "data" / "amg_heatmap.tsv")
    hits = Hits.load(out / "raw-annotations.tsv", [sheet], fasta_column="contig")
    result = hits.evaluate(sheet, "genome")
    present = {gene_id for group in result.values()
               for gene_id in group.filter("present")["gene_ids_present"]}
    assert present == {"K00370", "K00616"}


def flags_of(out):
    with open(out / "raw-annotations.tsv") as handle:
        return {gene_number(r): r["amg_flags"] for r in csv.DictReader(handle, delimiter="\t")}


def test_only_the_best_hit_counts(tmp_path):
    out = run_variant(tmp_path, {11: {"kofam_ids": "K99999; K00370"}})
    assert flags_of(out)[11] == "T"


def test_a_transposon_pfam_that_is_not_the_best_hit_counts(tmp_path):
    out = run_variant(tmp_path, {**TWO_AMGS, 7: {"pfam_id": "PF00001.1",
                                                 "pfam_ids": "PF00001.1; PF00872.20"}})
    with open(out / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {gene_number(r) for r in rows if r["is_transposon"] == "true"} == {7}
    assert all("T" in r["amg_flags"] for r in rows)


def test_a_metabolic_pfam_that_is_not_the_best_hit_does_not_count(tmp_path):
    out = run_variant(tmp_path, {11: {"pfam_ids": "PF00001.1; PF00504.2"}})
    assert flags_of(out)[11] == "T"


def test_a_gene_between_three_metabolic_ones_breaks_the_row(tmp_path):
    """Gene 5 is dropped from the annotations, so 3, 4 and 6 are neighbours only in the table."""
    out = run_variant(tmp_path, {5: None, 6: {"kofam_id": "K00374"}})
    assert not any("B" in f for f in flags_of(out).values())


def test_vog_hits_without_their_category_stop_the_hook(tmp_path):
    with open(DATA / "annotations" / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with open(tmp_path / "raw-annotations.tsv", "w", newline="") as handle:
        fields = [f for f in rows[0] if f != "vogdb_FunctionalCategory"]
        writer = csv.DictWriter(handle, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    result = subprocess.run([
        sys.executable, str(ROOT / "bin" / "amg_flags.py"), str(tmp_path), str(tmp_path),
        str(ROOT / "data"),
    ], capture_output=True, text=True)
    assert result.returncode and "vogdb_FunctionalCategory" in result.stderr


def test_a_gene_with_several_kos_is_matched_by_each(tmp_path):
    """DRAM writes a gene's several KOs as K1/K2 in kofam_id; each one must match."""
    out = run_variant(tmp_path, {**TWO_AMGS, 4: {"kofam_id": "K02031/K00616"}})
    summary = extras(out, "amg_summary.tsv")
    assert [(gene_number(r), r["gene_id"]) for r in summary] == [(3, ""), (4, "K00616")]


def test_a_cazy_subfamily_counts_as_its_family(tmp_path):
    out = run_variant(tmp_path, {11: {"dbcan_id": "PL9_2"}, 12: {"dbcan_id": "GH18_e3"}})
    flags = flags_of(out)
    assert "A" in flags[11] and "A" in flags[12]


def test_an_ec_number_alone_makes_a_gene_metabolic(tmp_path):
    out = run_variant(tmp_path, {11: {"kegg_EC": "EC:1.3.1.57"}})
    flags = flags_of(out)
    assert flags[11] == "MT"


def test_two_genomes_may_share_a_scaffold_name(tmp_path):
    """DRAM's scaffold column drops the genome prefix, so the contig is both columns:
    grouping on the scaffold alone would spread genome 1's transposon over genome 2."""
    with open(DATA / "annotations" / "raw-annotations.tsv") as handle:
        clean = [{**in_genome(r, "viral_02"), "pfam_id": ""} for r in
                 csv.DictReader(handle, delimiter="\t")]
    out = run_variant(tmp_path, {}, extra=clean, genomad=None)
    with open(out / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    by_genome = {g: {r["amg_flags"] for r in rows if r["input_fasta"] == g}
                 for g in ("viral_01", "viral_02")}
    assert all("T" in f for f in by_genome["viral_01"])
    assert not any("T" in f for f in by_genome["viral_02"])
    assert {r["contig"] for r in rows} == {"viral_01_contig_0001", "viral_02_contig_0001"}


def test_database_entries_supply_flags_and_summary_ids(tmp_path):
    out = run_variant(tmp_path, {**TWO_AMGS, 8: {"dbcan_id": "", "kegg_EC": "EC:1.1.1.363"},
                                 10: {"kofam_id": "K00525"}})
    flags = flags_of(out)
    assert flags[8] == "MKE"
    assert "N" in flags[10]
    summary = extras(out, "amg_summary.tsv")
    assert {r["gene_id"] for r in summary if gene_number(r) == 8} == {"EC:1.1.1.363"}
    assert all(gene_number(r) != 10 for r in summary)


def test_preserves_other_hooks_columns(tmp_path):
    previous = {"_note": "kept", "_ids": "original", "_B": "earlier"}
    out = run_variant(tmp_path, {3: previous})
    with open(out / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    gene = next(r for r in rows if gene_number(r) == 3)
    assert previous.items() <= gene.items()
    assert gene["amg_flags"] == FLAGS[3]
    assert {c for c in gene if c.startswith("_")} == set(previous)


def test_conflicting_genomad_categories_stop_the_hook(tmp_path, capfd):
    gene = "viral_01_contig_0001_2"
    for name, marker in [("a", "x.VV"), ("b", "x.Vv"), ("c", "x.vv")]:
        (tmp_path / f"{name}_genes.tsv").write_text(f"gene\tmarker\n{gene}\t{marker}\n")
    with pytest.raises(subprocess.CalledProcessError):
        run_variant(tmp_path, {}, genomad=tmp_path)
    error = capfd.readouterr().err
    assert "conflicting geNomad categories" in error
    assert gene in error and "c_genes.tsv" in error


def test_every_value_the_hook_does_not_add_is_kept_as_written(tmp_path):
    texts = {"code": "000123", "kofam_evalue": "1E-5", "kofam_bitScore": "50.0", "note": "TRUE"}
    edits = {n: {"scaffold": "00001", **(texts if n == 3 else dict.fromkeys(texts, ""))}
             for n in range(1, 13)}
    out = run_variant(tmp_path, edits)
    with open(tmp_path / "IN" / "raw-annotations.tsv") as handle:
        before = {r["query_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    with open(out / "raw-annotations.tsv") as handle:
        after = {r["query_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    assert after.keys() == before.keys()
    for gene, row in before.items():
        assert row.items() <= after[gene].items(), gene


def run_hook(in_dir, out, genomad=None):
    command = [sys.executable, str(ROOT / "bin" / "amg_flags.py"), str(in_dir), str(out),
               str(ROOT / "data")]
    return subprocess.run(command + ([str(genomad)] if genomad else []),
                          capture_output=True, text=True)


def test_missing_columns_are_named_together(tmp_path):
    with open(DATA / "annotations" / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    fields = [f for f in rows[0] if f not in ("scaffold_length", "gene_number", "contig")]
    with open(tmp_path / "raw-annotations.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    result = run_hook(tmp_path, tmp_path)
    assert result.returncode
    assert all(c in result.stderr for c in ("gene_number", "scaffold_length", "contig"))
    assert "2.0.0-beta48" in result.stderr


def test_a_genomad_folder_without_gene_tables_stops_the_hook(tmp_path):
    empty = tmp_path / "genomad"
    empty.mkdir()
    result = run_hook(DATA / "annotations", tmp_path, genomad=empty)
    assert result.returncode and str(empty) in result.stderr


def test_a_genomad_table_without_a_gene_column_stops_the_hook(tmp_path):
    (tmp_path / "x_genes.tsv").write_text("name\tmarker\ng\tx.VV\n")
    out = tmp_path / "OUT"
    out.mkdir()
    result = run_hook(DATA / "annotations", out, genomad=tmp_path)
    assert result.returncode and "x_genes.tsv" in result.stderr and "gene" in result.stderr


def by_gene(out, name):
    with open(out / name) as handle:
        return sorted(tuple(sorted(r.items())) for r in csv.DictReader(handle, delimiter="\t"))


def test_genomes_sharing_gene_names_get_what_each_gets_alone(tmp_path):
    """Two genomes may name genes alike (DRAM's gene key is the genome and query_id).
    viral_02 is the fixture with TWO_AMGS's hits under the same gene names, without
    genes 2, 6 and 11, the genes geNomad names: so its genes score differently from viral_01's."""
    with open(DATA / "annotations" / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    second = [{**in_genome(r, "viral_02"), **TWO_AMGS.get(gene_number(r), {})}
              for r in rows if gene_number(r) not in (2, 6, 11)]
    first_alone = run_variant(tmp_path / "a", {})
    second_alone = run_variant(tmp_path / "b", dict.fromkeys(range(1, 13)), extra=second)
    both = run_variant(tmp_path / "both", {}, extra=second)
    for name in ("raw-annotations.tsv", "extras/amg_summary.tsv"):
        assert by_gene(both, name) == sorted(by_gene(first_alone, name)
                                             + by_gene(second_alone, name)), name


def test_a_shared_gene_name_matched_in_one_genome_is_unmatched_in_the_other(tmp_path):
    """Gene 4 is talC (an amg_database.tsv KO) in viral_01, and a sheet KO amg_database.tsv
    lacks in viral_02: each genome's summary row is its own. viral_02's genes that geNomad
    names have their own names, so geNomad's gene names stay unambiguous."""
    with open(DATA / "annotations" / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    renamed = {2: "viral_02_hallmark_a", 6: "viral_02_viral_like", 11: "viral_02_hallmark_b"}
    second = [{**in_genome(r, "viral_02"), **TWO_AMGS.get(gene_number(r), {}),
               "query_id": renamed.get(gene_number(r), r["query_id"])} for r in rows]
    second[3]["kofam_id"] = "K00370"
    genomad = pooled_genomad(tmp_path, f"{renamed[2]}\t0\t0\t1\tNA\n{renamed[11]}\t0\t0\t1\tNA\n"
                                       f"{renamed[6]}\t0\t0\t0\tVOG0001.vv\n")
    out = run_variant(tmp_path, TWO_AMGS, extra=second, genomad=genomad)
    summary = {(r["input_fasta"], gene_number(r), r["gene_id"])
               for r in extras(out, "amg_summary.tsv")}
    assert summary == {("viral_01", 3, ""), ("viral_01", 4, "K00616"),
                       ("viral_02", 3, ""), ("viral_02", 4, "")}


def pooled_genomad(tmp_path, extra_lines=""):
    """The fixture's geNomad table under a name that is no genome's, as from one geNomad run on all genomes."""
    genomad = tmp_path / "genomad"
    genomad.mkdir(parents=True)
    table = (DATA / "genomad" / "viral_01_genes.tsv").read_text()
    (genomad / "catalog_genes.tsv").write_text(table + extra_lines)
    return genomad


def test_each_genomes_genomad_table_scores_only_its_genes(tmp_path):
    """viral_02 is the fixture with TWO_AMGS's hits under the same gene names; its own
    geNomad table calls only gene 6 viral-like, so its genes score unlike viral_01's."""
    with open(DATA / "annotations" / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    second = [{**in_genome(r, "viral_02"), **TWO_AMGS.get(gene_number(r), {})} for r in rows]
    own = tmp_path / "viral_02_only"
    own.mkdir()
    (own / "viral_02_genes.tsv").write_text(
        "gene\tstart\tend\tvirus_hallmark\tmarker\nviral_01_contig_0001_6\t4501\t5301\t0\tVOG0001.vv\n")
    genomad = tmp_path / "genomad"
    genomad.mkdir()
    shutil.copy(DATA / "genomad" / "viral_01_genes.tsv", genomad)
    shutil.copy(own / "viral_02_genes.tsv", genomad)
    first_alone = run_variant(tmp_path / "a", {})
    second_alone = run_variant(tmp_path / "b", dict.fromkeys(range(1, 13)), extra=second,
                               genomad=own)
    both = run_variant(tmp_path / "both", {}, extra=second, genomad=genomad)
    assert by_gene(both, "raw-annotations.tsv") == sorted(
        by_gene(first_alone, "raw-annotations.tsv") + by_gene(second_alone, "raw-annotations.tsv"))
    with open(both / "raw-annotations.tsv") as handle:
        scores = {(r["input_fasta"], gene_number(r)): r["auxiliary_score"]
                  for r in csv.DictReader(handle, delimiter="\t")}
    assert scores["viral_01", 7] == "1" and scores["viral_02", 7] == "4"


def test_a_genomad_gene_name_two_genomes_share_stops_the_hook(tmp_path, capfd):
    with open(DATA / "annotations" / "raw-annotations.tsv") as handle:
        second = [in_genome(r, "viral_02") for r in csv.DictReader(handle, delimiter="\t")]
    with pytest.raises(subprocess.CalledProcessError):
        run_variant(tmp_path, {}, extra=second, genomad=pooled_genomad(tmp_path))
    error = capfd.readouterr().err
    assert "'viral_01_contig_0001_11' names a gene in each of viral_01, viral_02" in error
    assert "--rename" in error


def test_the_contig_is_drams_as_written(tmp_path):
    """DRAM names the contig (and stops on two contigs given one name): the Hook groups by it."""
    out = run_variant(tmp_path, dict.fromkeys(range(1, 13), {"contig": "as_dram_wrote_it"}),
                      genomad=None)
    with open(out / "raw-annotations.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {r["contig"] for r in rows} == {"as_dram_wrote_it"}
    assert [r["amg_flags"] for r in sorted(rows, key=gene_number)] == [FLAGS[n] for n in range(1, 13)]
