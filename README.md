# eris-validation

Validates how well [eris](https://github.com/Victoriasja18/eris) reports, for each insertion sequence (IS), which CDS lies
**upstream** and **downstream** and **how far** away. For every assembly it gives precision, recall and F1 for side
and distance, confusion matrices, and a row-level table of every wrong prediction.

Two scores, both reading only eris's output files, so any eris version can be validated:

- The **assignment score** (main, always run) asks "did eris attach its own genes to the right side of the right IS?".
  Its answer key is the nearest gene eris itself called on each side of each truth IS copy (a BED), so gene-calling
  errors cannot count against eris.
- The **curated score** (optional, `curated: true`) asks "are these the right genes?" against IS–CDS relations curated
  outside this repo, so gene-calling errors do count. Effects (disrupted, truncated) are not scored; they are only
  carried into its `relations.tsv`.

Design: [docs/design.md](docs/design.md). Terms: [CONTEXT.md](CONTEXT.md).

## Setup

With [uv](https://docs.astral.sh/uv/):

```bash
uv sync
```

or with conda:

```bash
conda env create -f environment.yaml && conda activate eris-validation
```

The workflow clones and installs eris itself (at the commit in `config/config.yaml`), so eris does not need to be
installed. Genome data is not in git; the example sample sheet expects it in `../data/`.

## Run

```bash
uv run snakemake --cores 4                         # the assignment score
uv run snakemake --cores 4 --config curated=true   # the curated score as well
```

Per assembly, eris runs twice: the scored run (`hops: 3`) and a reach run (`reach_hops: 20`) used only to tell budget
misses from the others. Set `outdir` in `config/config.yaml`, or per run with `--config outdir=results`.

- Assignment score: `<outdir>/<genome>/<assembly_type>/assignment/`, every assembly combined in
  `<outdir>/assignment/metrics.tsv` and `<outdir>/assignment/details.tsv`.
- Curated score (if on): `<outdir>/<genome>/<assembly_type>/`, combined in `<outdir>/metrics.tsv` and
  `<outdir>/details.tsv`. Set `curated: true` in `config/config.yaml` to run it every time.

To score an eris run you already have, without Snakemake:

```bash
uv run erisval assign --report run_report.tsv --assembly asm.gfa --assembly-gff run_assembly.gff \
    --loci-fasta run_loci.fasta --reference ref.fa --is-bed is_copies.bed --groups isoform_groups.tsv \
    -o results/my_run/assignment
uv run erisval score --report run_report.tsv --cds run_cds.fna --reference ref.fa --truth truth.tsv \
    --groups isoform_groups.tsv -o results/my_run
```

`--groups` is eris's `tests/isoform_groups.tsv`. For `assign`, add `--reach-report` for miss causes; without
`--loci-fasta` (or with an eris whose `_loci.fasta` header has no locus location) `undetected` is not computed. For
`score`, add `--reach-report`/`--reach-cds` for miss causes, and `--assembly`/`--assembly-gff` (the assembly and eris's
`_assembly.gff`) so `not_called` is told from `not_reported`.

## Adding a genome

1. Prepare a BED6 of the truth IS copies on the reference (replicon, start, end, name, strand), for the assignment
   score. Only for the curated score: also a truth TSV in the schema in
   [docs/design.md](docs/design.md#truth-schema), checked with
   `uv run erisval check-truth --truth truth.tsv --reference ref.fa --groups isoform_groups.tsv`
2. Add a row per assembly to `config/samples.tsv`:

   | column | meaning |
   |---|---|
   | `genome` | e.g. `EC958` |
   | `assembly_type` | `complete`, `simulated` or `real` |
   | `assembly` | FASTA or GFA given to eris |
   | `reference` | complete reference genome FASTA |
   | `is_bed` | truth IS copies (BED6), for the assignment score; for a chromosome-only assembly, a chromosome-only BED |
   | `truth` | relation truth TSV, for the curated score; may be empty while `curated` is off |
   | `replicons` | optional, comma-separated: score only these replicons (e.g. a chromosome-only assembly); curated score only |

## Outputs

Both scores write the same five tables, the assignment score into `assignment/`. Below are the curated score's
columns and reasons; the assignment score's (`overcall`, `undetected`, `not_nearest_gene`, the headline that leaves
the IS-detection errors out) are in [docs/design.md](docs/design.md#assignment-score).

| file | content |
|---|---|
| `metrics.tsv` | the quick summary: `genome, assembly_type, dimension, class, TP, FN, TP_calls, FP, precision, recall, f1`, one row per class (side: upstream/downstream/both; distance: overlapping/near/far_151-300/far_301-500/far_over_500) |
| `details.tsv` | further statistics, `dimension, class, metric, value`: pooled recall, wrong-side, wrong-IS and miss counts, unplaceable genes, distance band agreement and errors |
| `relations.tsv` | one row per truth relation (`TP`, `FN`) and per false first flank (`FP`), with a `reason` for FN and FP (FN: `wrong_side`, `wrong_IS`, `not_found`; FP: `unplaceable`, `wrong_side`, `wrong_IS`, `not_in_truth`), both distances and effects (unscored), `distance_band_ok`, `distance_error`, `nucleotide_ok` and, for FN, `miss_cause` (`budget`, `not_reported`, `not_called`) |
| `side_confusion.tsv` | truth side × eris side |
| `distance_confusion.tsv` | truth distance band × eris band, for relations found on their side |

In `metrics.tsv`, recall = TP / (TP + FN) over the truth relations, and precision = TP_calls / (TP_calls + FP) over
eris's calls. For side the calls are eris's first flank per side per graph branch, while recall accepts
the true CDS at any flank, so TP_calls is usually lower than TP: when a wrong gene (often the IS's own transposase or
a short ORF) sits nearer the IS than the true CDS, the true CDS still counts as found, but eris's call is an FP. For
distance they are the same relations.

Every FN gets a miss cause, checked in order: `budget` (the `reach_hops` run reports it), `not_reported` (pyfgs called
a gene that is the truth CDS, but eris does not report it as a flank of that IS on that side), `not_called` (no gene
pyfgs called is the truth CDS). Every called gene is cut from the assembly by eris's `_assembly.gff`; without
`--assembly-gff` the genes in `_cds.fna` are used, which only holds every called gene for older eris versions.
This workflow only reports; it never fails on low scores.

## Tests

```bash
uv run python -m pytest
```
