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

One `after_combine` Hook reads DRAM's `raw-annotations.tsv` and adds three columns:

| Column | What it holds |
| --- | --- |
| `is_transposon` | The gene's Pfam hits are transposon families |
| `amg_flags` | `M` metabolic, `K` a reported AMG, `E` experimentally verified, `V` a viral replication or structure VOG, `A` a cell-entry CAZy, `P` a viral peptidase, `T` a transposon on the contig, `F` within 5 kb of a contig end, `B` three metabolic genes in a row, `N` an essential viral function |
| `auxiliary_score` | 1-5: how confidently the gene sits in viral sequence, from what flanks it |

`N` is informational: it doesn't imply `M`. A gene with it isn't a potential AMG.

The flags match each database's best hit, as DRAM v1 and DRAM's Refine do. Gene ids are read
and matched by [dram-rules](https://github.com/BortonWrightonLabs/dram-rules), DRAM's Refine,
so a flag and a heatmap rule see the same ids on a gene. `B` is dram-rules' `cluster` function,
over the genes with `M`.

`V` reads only the best VOG hit, as DRAM v1 did, where DRAM2-v reads every VOG hit: a gene
whose replication or structure VOG isn't its best hit has no `V`.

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
interface to dram-rules. Use a DRAM checkout that supplies `CompiledRules.row_filter`
in the Hook environment.

`dramv.config` also sets `--gene_caller pyrodigal_gv`, the viral databases, and the Refine
options behind the heatmap (`--fasta_column contig`, `--viz_custom`, `--ecos none`,
`--topics none`), so Refine reports per viral contig and draws no other sheet. The `V` flag
reads VOGdb's functional category from `vogdb_FunctionalCategory`, which `dramv.config` has
DRAM publish (`ext.extra_columns`) and which needs VOGdb's `vog_annotations_latest.tsv.gz` at
`--vog_list`. The `F` flag reads contig lengths from `raw-annotations.tsv`'s `scaffold_length`, which DRAM writes with
`--annotate` and `--input_fasta`.

If `--rename` is used, run geNomad on the **renamed** contigs: DRAM names a gene
`<contig>_<number>`, and the adapter matches geNomad's gene ids against those names.
If two records assign different scoring categories to the same gene ID, the Hook
stops and reports the conflicting gene and file.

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

Alternatively, `bin/amg_flags.py` could define eligibility and publish it as a
`potential_amg` column in `raw-annotations.tsv`. The heatmap and both reports
could then read that column directly.

dram-rules supplies gene descriptions for derived summaries. The Hook's
`amg_summary.tsv` still gets its descriptions from `data/amg_database.tsv`.

## Tests

```bash
PYTHONPATH=/path/to/DRAM/bin/rules/src pixi run --manifest-path /path/to/DRAM/pixi.toml pytest tests
```

Tests over a synthetic 12-gene contig: every flag fires on the gene meant to carry it,
the scores are checked with and without geNomad input, `amg_summary.tsv`, `vMAG_stats.tsv`
and the columns Refine reads are checked on the fixture and on a variant with two potential
AMGs. The sheet tests evaluate the rules in memory and check that each match
and its eligibility come from the same gene.

`tests/data/NC_001422.fasta` (phiX174) is there for an end-to-end run through DRAM, which
checks the plumbing, not the biology: phiX174 has no AMGs.

## Not done

- No VirSorter `affi-contigs.tab` reader. DRAM v1's only input; this reads geNomad, as DRAM2-v does.
- The geNomad adapter has no provirus offset join and no sample-prefix catalog mode. DRAM2-v has both.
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
- DRAM's E-value cut-offs are kept, where DRAM2-v uses a bit-score floor of 10 for every HMM
  database. VOG hits, and so `V` flags, will be fewer here than in DRAM2-v's published results.
