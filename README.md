# DRAM-v as a DRAM Extension

DRAM-v's per-gene AMG flags, `is_transposon` and `auxiliary_score`, as an Extension of
[DRAM](https://github.com/BortonWrightonLabs/DRAM): a config file and one script, with no
fork of DRAM and no changes to it.

A **proof of concept**, not a maintained tool. It exists to show that DRAM-v's work fits
DRAM's extension points, so it can live and be developed outside the pipeline.

## Credit

The flag and score semantics are DRAM v1's
(`mag_annotator/annotate_vgfs.py`, commit `6cd68f9`), by way of **[tpall](https://github.com/tpall)'s
DRAM2-v** ([release `dram2v-1.0`](https://github.com/tpall/DRAM/releases/tag/dram2v-1.0),
offered upstream in [DRAM#520](https://github.com/BortonWrightonLabs/DRAM/issues/520)), which this
Extension's script is trimmed from. DRAM2-v added the `N` flag, after
[Martin et al. 2025](https://doi.org/10.1038/s41564-025-02095-4), and the geNomad adapter
that lets `auxiliary_score` work without VirSorter. GPL-3.0, as DRAM and DRAM2-v are.

## What it does

One `after_combine` Hook reads DRAM's `raw-annotations.tsv` and adds five columns:

| Column | What it holds |
| --- | --- |
| `is_transposon` | The gene's Pfam hits are transposon families |
| `amg_flags` | `M` metabolic, `K` a reported AMG, `E` experimentally verified, `V` a viral replication or structure VOG, `A` a cell-entry CAZy, `P` a viral peptidase, `T` a transposon on the contig, `F` within 5 kb of a contig end, `B` three metabolic genes in a row, `N` an essential viral function |
| `auxiliary_score` | 1-5: how confidently the gene sits in viral sequence, from what flanks it |
| `potential_amg` | `true` if the gene passes the `PotentialAMG` alias in `data/amg_heatmap.tsv` |
| `contig` | `<genome>_<scaffold>`: the gene's contig, which Refine reports by (`--fasta_column contig`) |

`N` marks an essential viral function: an `amg_database.tsv` entry with
`essential_viral_function` TRUE, after Martin et al. 2025. `N` itself doesn't make a gene
metabolic, but its entries are in `amg_database.tsv`, so today an `N` gene also has `K`,
and so `M`. `N` keeps it out of the potential AMGs.

A gene is its genome and `query_id`, as in DRAM: two genomes may have genes of the same
name. DRAM's `scaffold` drops the genome's name, so `contig` joins the two. If two
genome/scaffold pairs would join to the same name, such as (`A_B`, `C`) and (`A`, `B_C`),
the Hook stops and names them.

The Hook and Refine use [dram-rules](https://github.com/BortonWrightonLabs/dram-rules)
to read and match gene IDs from each database's best hit. `is_transposon` also reads
every Pfam hit in DRAM's `pfam_ids`, which DRAM publishes but doesn't parse.

## Differences from tpall's DRAM2-v

- **Flag order.** Like DRAM v1, the Extension gives every reported AMG (`K`) the
  metabolic flag (`M`) before checking for three consecutive metabolic genes (`B`).
  DRAM2-v adds that `M` afterward. A gene that gets `M` only through `K` can therefore
  complete a triple here. All three genes get `B`, which raises scores below 4 to 4
  and can change which genes appear in the AMG summary and heatmap.
- **Adjacency.** The Extension uses `cluster()` and consecutive `gene_number` values
  within a contig. DRAM2-v checks consecutive rows sorted by start position.
  If gene 5 is missing from the table, genes 3, 4 and 6 can form a triple in DRAM2-v.
  The Extension preserves the gap, provided the original gene numbers are intact.
- **VOG matching.** DRAM v1 selected the significant hit with the lowest full E-value
  and considered all categories on that hit. The Extension checks all categories on
  DRAM's best hit. DRAM2-v also checks secondary hits, so a gene with `Xr` or `Xs`
  only on a secondary hit loses `V` here. The Hook uses `V` for reporting only.
  It has no effect on the auxiliary score or potential AMG filter.
- **Transposon Pfams.** Like DRAM v1, `is_transposon` and `T` read every Pfam hit, so a
  transposase domain that isn't a gene's best hit still counts. DRAM2-v reads only the
  best Pfam hit on DRAM2 output. `M` and the heatmap read only the best hit here too.

## Running it

```bash
nextflow run BortonWrightonLabs/DRAM -r dev -c dramv.config \
    --input_fasta /path/to/contigs --outdir out --annotate --visualize \
    --dramv_dir /path/to/dram-v-extension \
    --dramv_genomad /path/to/genomad_gene_tables
```

| Option | Why |
| --- | --- |
| `--dramv_dir` | This folder. Nextflow gives a config file no way to find its own folder |
| `--dramv_genomad` | Optional: a folder of geNomad `<sample>_genes.tsv`. Without it every gene scores 5, as DRAM v1 does without VirSorter |

`--visualize` is what draws the AMG heatmap; leave it out for the annotation columns alone.
The Hook and its tests use only the public [`dram_rules.rules_api`](https://github.com/BortonWrightonLabs/dram-rules/blob/main/docs/python_api.md)
interface to dram-rules. They need DRAM's `dev` from 73325c64 (DRAM#616) on, whose
dram-rules has `CompiledRules.row_filter`: no DRAM release has it yet (the latest is
`v2.0.0-beta47`).

`dramv.config` also sets `--gene_caller pyrodigal_gv`, the viral databases, and the Refine
options behind the heatmap (`--fasta_column contig`, `--viz_custom`, `--ecos none`,
`--topics none`), so Refine reports per viral contig and draws no other sheet. The `V` flag
reads VOGdb's functional category from `vogdb_FunctionalCategory`, which `dramv.config` has
DRAM publish (`ext.extra_columns`) and which needs VOGdb's `vog_annotations_latest.tsv.gz` at
`--vog_list`. The `F` flag reads contig lengths from `raw-annotations.tsv`'s `scaffold_length`, which DRAM writes with
`--annotate` and `--input_fasta`.

Run geNomad on each genome's FASTA, the files given to DRAM. DRAM names a gene
`<contig>_<number>`, and the adapter matches geNomad's gene ids against those names.
geNomad names its table `<sample>_genes.tsv` after the FASTA, as DRAM names the genome,
so a table whose sample is a genome scores only that genome's genes, and genomes may
share gene names. If `--rename` is used, run geNomad on the **renamed** contigs.

A table whose sample is no genome's, such as one geNomad run on all genomes' contigs
together, is matched by gene name alone. A gene name in it that two genomes share stops
the Hook: run geNomad per genome, or use `--rename` to make the names unique. The Hook
also stops if the tables give a gene different scoring categories, or if
`--dramv_genomad` has no `<sample>_genes.tsv`, naming the gene or the file.

## This Extension's data

- `data/amg_database.tsv`: DRAM v1's AMG database with DRAM2-v's `essential_viral_function` column.
- `data/flag_ids.tsv`: DRAM v1's ids behind the `T` (transposon Pfams), `A` (cell-entry CAZy
  families) and `P` (viral peptidases) flags. A gene with any one of them gets the flag.
- `data/amg_heatmap.tsv` drives both the `M` flag and the heatmap. Its groups and rules
  come from the sheets and modules marked `potential_amg` in DRAM v1.5's
  `genome_summary_form.tsv`. Edit the rules directly. The Hook uses every gene ID in
  the compiled rules for `M`, even without `--visualize`. Keep each module in the form
  `{@PotentialAMG & (ID1 | ID2)}` with unscoped IDs. The `PotentialAMG` alias defines eligibility for
  the heatmap, the AMG summary and the per-contig counts. Change the criteria there
  and the Hook will use the same filter.

The `potential_amg` column is that alias's result, published so the potential AMGs
can be filtered in `raw-annotations.tsv` without dram-rules. It isn't a second place to
change the criteria: edit the alias.

dram-rules supplies gene descriptions for derived summaries. The Hook's
`amg_summary.tsv` still gets its descriptions from `data/amg_database.tsv`.

## Tests

```bash
PYTHONPATH=/path/to/DRAM/bin/rules/src pixi run --manifest-path /path/to/DRAM/pixi.toml pytest tests
```

Tests over a synthetic 12-gene contig: every flag fires on the gene meant to carry it,
the scores are checked with and without geNomad input, `amg_summary.tsv`, `vMAG_stats.tsv`
and the columns Refine reads are checked on the fixture and on a variant with two potential
AMGs. Others check that columns the Hook doesn't add come back as written, that two
genomes sharing gene names get what each gets alone, and that bad input stops the Hook. The sheet tests evaluate the rules in memory and check that each match
and its eligibility come from the same gene.

`tests/data/NC_001422.fasta` (phiX174) is there for an end-to-end run through DRAM, which
checks the plumbing, not the biology: phiX174 has no AMGs.

## Not done

- No VirSorter `affi-contigs.tab` reader. DRAM v1's only input; this reads geNomad, as DRAM2-v does.
- The geNomad adapter matches gene IDs exactly. It lacks DRAM2-v's optional sample
  prefixes for renamed catalogs and its fallback to overlapping coordinates on a
  parent contig for trimmed proviruses. Unmatched records provide no scoring context.
- `amg_summary.tsv` and `vMAG_stats.tsv` are published under `HOOKS/after_combine/amg_flags/`.
  `vMAG_stats.tsv` lacks v1's VirSorter category, circular and prophage columns, which v1 read
  from VirSorter's contig names.
  Both tables name a contig `<genome>_<scaffold>`, as the heatmap does, where v1 named it by
  the scaffold alone: two genomes of a run may share a scaffold name.
- DRAM v1's `product.html` is DRAM's own heatmap here, at
  `VISUALIZE/amg_heatmap/heatmap_genome_presence_coverage.html` with `--visualize`, so the file
  name differs from v1's.
- The `T` flag reads only each gene's best Pfam hit, which is all DRAM keeps in `raw-annotations.tsv`: a
  transposase domain that isn't a gene's best hit is missed.
- DRAM's E-value cutoffs and DRAM2-v's bit-score floor can also change which VOG
  hits are available, independently of how the Hook handles secondary hits.
