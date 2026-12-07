# eris-validation: design

Agreed 2026-11-03 by Victoria Sjalim with Claude (design review, five rounds). Revised the same day: the truth is
always supplied from outside; this repo only validates.

## Goal

Measure how well eris reports, for each IS, which CDS lies upstream and downstream and how far away it is. Report
precision, recall and F1 for side and distance, and a row-level table of every wrong prediction. Run it on any genome
with Snakemake. (Effect, i.e. disrupted, was scored until 2026-11-11 and is now left out as not a priority; the truth
may still carry it.)

Two scores answer two questions. The **assignment score** ([below](#assignment-score)) is the main one and always
runs: it asks "did eris attach its own genes to the right side of the right IS?", with an answer key built from eris's
own genes so that gene-calling errors cannot cause a mismatch. The **curated score** (most of this document) is
optional (`curated: true` in `config/config.yaml`, or `--config curated=true`): it asks "are these the right genes?"
against curated RefSeq relations. (Decided 2026-12-07.)

Terms are defined in [CONTEXT.md](../CONTEXT.md). Why the scorer lives here and not in eris:
[ADR 0001](adr/0001-independent-scorer.md). Why the assignment score's answer key comes from eris's own genes:
[ADR 0002](adr/0002-answer-key-from-eris-genes.md).

## Inputs

Per assembly, one row of `config/samples.tsv`:

| column | meaning |
|---|---|
| `genome` | e.g. `EC958` |
| `assembly_type` | `complete`, `simulated` or `real` |
| `assembly` | FASTA or GFA given to eris |
| `reference` | complete reference genome FASTA, used to place eris genes |
| `truth` | relation truth TSV, curated outside this repo (schema below); curated score only, may be empty while it is off |
| `replicons` | optional; limit the truth to these replicons (simulated EC958 GFA is chromosome-only); curated score only |
| `is_bed` | truth IS copies for the assignment score: replicon, start, end, name, strand (BED6). Complete and real EC958 use `complete_ec958_IS.reanotated.sorted.bed`; simulated uses the chromosome-only `ec958_IS.reannotated.sorted.bed` |

`config/config.yaml` holds everything that is not per assembly:

- `eris`: git URL and commit to install (default `Victoriasja18/eris` main). The commit is written into every metrics row.
- `is_db`: ISfinder minimap2 index (`data/IS_n.mmi`). The workflow stops if it holds only a handful of sequences
  (the EC958 genome index `data/IS.mmi` was once used by mistake and made a GFA run hang).
- eris settings: collapse mode, `min_coverage 0.30`, scored run `hops 3`, reach run `hops 20`.
- Scoring thresholds (Dimas's values, so results compare with eris's own benchmark): placement overlap ≥ 50% of the
  shorter gene, near band ≤ 150 bp, nucleotide check ≥ 99% identity and ≥ 80% CDS coverage.

Isoform groups are fetched as data from `tests/isoform_groups.tsv` at the pinned eris commit.

### Truth schema

One row per IS–CDS relation, tab-separated, with a header. Same schema as `ec958_IS_cds_relations.tsv`.

| column | required | meaning |
|---|---|---|
| `is_id` | yes | IS name, optionally with a copy suffix (`IS26_6`) |
| `replicon` | yes | sequence id in the reference FASTA |
| `side` | yes | `upstream` or `downstream`, relative to the IS's strand; other values (e.g. `inside`) are ignored |
| `locus_tag` | yes | the CDS's identifier |
| `cds_start`, `cds_end` | yes | 0-based, half-open |
| `cds_strand` | yes | `+` or `-` |
| `distance_bp` | yes | gap between the IS and the CDS; negative when they overlap |
| `effect` | yes | `disrupted` or `none` are scored; anything else (`uncertain`, `upregulated`) is kept but unscored |
| `partial`, `pseudo` | no | `True`/`False`; a partial or pseudo CDS skips the coverage part of the nucleotide check |
| `inside_is` | no | set when the CDS lies inside a neighbouring IS; its effect is then unscored |

Other columns (`gene`, `product`, `note`, IS coordinates) are carried into `relations.tsv` untouched. The workflow
checks the schema first and stops on a missing column, an unknown replicon or a bad side. Two rows with the same
relation key (e.g. two copies of one IS with the same flank) are kept as one, the nearer.

## Steps

1. **Install eris** at the pinned commit (conda env).
2. **Check truth** (curated score only): schema and replicons as above; limit to `replicons` if given.
3. **Run eris** twice per assembly (hops 3 scored, hops 20 reach), producing `_report.tsv`, `_cds.fna`, `_assembly.gff`
   and `_loci.fasta`.
4. **Assign** (`erisval assign`), always: see [Assignment score](#assignment-score).
5. **Score** (`erisval score`), only when `curated` is on: reads `_report.tsv`, `_cds.fna`, `_assembly.gff`, the assembly, the reference and the truth. Does not import eris.
   - Join report genes to `_cds.fna`: by `gene_id` (`<contig>_<start>_<end>`, 0-based) when records carry it, else by
     the coordinates in older pyfgs-style records (`<contig>_FGS_<n>`, 1-based). A reported gene missing from the FASTA
     stops the run.
   - Place each gene on the reference with minimap2; very short genes by exact search. A gene with several equally good
     placements matches if any of them does.
   - Match: same replicon, same strand, overlap ≥ 50% of the shorter of the two.
   - IS names: copy suffix stripped, then mapped to their isoform group. No family fallback.
6. **Combine** every assembly's metrics, per score.

## Scoring rules

- **Relation key:** (isoform group, side, locus tag).
- **Recall:** truth relations found on their side. Pooled recall also accepts the wrong side.
- **Precision:** over first flanks only (nearest flank per side per graph branch), because the truth holds only the
  nearest CDS.
- **Status and reason:** every truth relation is TP or FN, every false first flank is FP. FN and FP carry one
  `reason`, checked in this order, so each points at one kind of bug:

  | status | reason | meaning |
  |---|---|---|
  | FN | `wrong_side` | its own IS reports the CDS only on the other side |
  | FN | `wrong_IS` | only a differently named IS reports the CDS, on the same side |
  | FN | `not_found` | not reported (`miss_cause` says budget or gene) |
  | FP | `unplaceable` | the gene has no placement on the reference |
  | FP | `wrong_side` | a truth CDS of its IS, but on the other side |
  | FP | `wrong_IS` | a truth CDS on the same side, but of a differently named IS |
  | FP | `not_in_truth` | in no truth relation |

- **Wrong side** is strict: FN on the true side and FP on the reported side.
- **Wrong IS** only says the gene belongs to another IS's relation; whether eris misnamed the IS or found a real
  neighbouring IS is judged per case, with `distance_error` as a hint (a small error means the same IS position).
- **Unplaceable genes** count as FP.
- **Distance:** on relations found on their side, truth and eris distances binned into overlapping (< 0, or eris overlap
  context), near (0–150 bp), far_151-300, far_301-500, far_over_500 (> 500 bp). P/R/F1 per band, band agreement, and absolute error (median, max, share
  within 10 and 50 bp). eris reports overlaps as 0.
- **Effect:** not scored (since 2026-11-11). Truth and eris effects are carried into `relations.tsv` only.
- (Formerly: only disrupted was scored. eris `DISRUPTED` or `TRUNCATED` counted as disrupted. Upregulated was shown in the
  matrix, not scored.)
- **Miss cause:** a miss found by the hops-20 run is `budget`; otherwise `not_reported` when a gene pyfgs called
  (any CDS in `_assembly.gff`, cut from the assembly) places on the truth CDS, else `not_called`. `_cds.fna`
  holds only the reported genes since eris `0aac337`, so it can't stand in for the called genes.
- **Reports only:** no pass/fail. eris's own EC958 ratchet stays the only gate.

## Outputs

Per assembly in `<outdir>/<genome>/<assembly_type>/` (`outdir` in `config/config.yaml`):

| file | content |
|---|---|
| `side_confusion.tsv` | truth side (upstream, downstream, no_truth) × eris side (upstream, downstream, not_reported) |
| `distance_confusion.tsv` | truth band × eris band |
| `metrics.tsv` | quick summary, one row per class: `dimension, class, TP, FN, TP_calls, FP, precision, recall, f1` |
| `details.tsv` | further statistics, long format: `dimension, class, metric, value` |
| `relations.tsv` | one row per truth relation and per false flank: status, reason, IS, side, locus tag, eris gene, both distances, both effects (unscored), `distance_band_ok`, miss cause, nucleotide check |

`<outdir>/metrics.tsv` and `<outdir>/details.tsv` combine every assembly, with `genome, assembly_type` columns.
Recall is TP / (TP + FN) over truth relations; precision is TP_calls / (TP_calls + FP) over eris's first flanks (side)
or the found relations (distance).

## Assignment score

Agreed 2026-11-17 by Victoria Sjalim with Claude (grilling, four rounds), from the handoff of 2026-11-13. Run by
`erisval assign`, its own subcommand and Snakemake rule (`assign`, the workflow's default target); it shares the eris
runs with the curated score but not its truth.

### Answer key

1. **IS copies**: every row of `is_bed`, MITEs and fragments included. The group is the name with the copy suffix
   stripped (`IS26_6` → `IS26`), mapped to its isoform group, or itself when it has none. Positions and strands come
   from the BED, never from eris's IS ends, so an IS eris reads on the wrong strand cannot hide its own side errors.
2. **Gene universe**: every gene in `_assembly.gff`, cut from the assembly and placed on the reference with
   `GenePlacer`, on every replicon (not limited by the BED or `replicons`). Unplaceable genes are dropped; all equally
   good placements are kept. Genes lying entirely inside any IS copy are dropped, so a neighbouring IS's transposase
   is not the expected gene. Genes that only partly overlap an IS end always stay.
3. **Expected relations**: for each IS copy and side (read along the BED strand), the universe genes with the smallest
   distance from that end, with no cap; negative when a gene crosses the end. Replicons are circular. Ties keep every
   gene. Rows are merged by (group, side, gene ID), uniting their copies and distances, so a collapsed repeat of k
   copies expects the set of nearest genes over all k. A gene equally near copies of two groups is expected for both.
4. **Neighbour genes** (decided 2026-12-02, replacing the `any_copy` / `own_copy` edge rules): when another IS copy
   lies at least as near on that side as the expected gene, the nearest gene(s) inside it are kept on the relation as
   `neighbour_genes` and also accepted. eris's flank walk reports every gene it meets, so reporting the neighbour's
   transposase is a TP (`via_neighbour`), its distance scored against that gene's own distance; reporting the gene
   beyond the neighbour is a TP too. `details.tsv` counts `found_via_neighbour`.

### Matching

A reported flank matches an expected relation by **gene ID** only: no overlap or strand rule, because both sides come
from the same pyfgs run. Gene IDs are keys and never parsed for coordinates. Check that `_assembly.gff` `ID=` equals the
report's `gene_id` on the pinned eris.

### Status and reason

Precision is over first flanks (`first_flanks`); recall is over expected relations, found at any hop. Reasons are
checked in this order:

| status | reason | meaning |
|---|---|---|
| FP | `unplaceable` | the gene has no placement |
| FP | `overcall` | the locus's group has no IS copy in the BED (IS-detection error) |
| FP | `wrong_side` | an expected gene of this group, but for the other side |
| FP | `wrong_IS` | an expected gene of another group |
| FP | `not_nearest_gene` | placed, real group, but not the nearest eris gene on that side |
| FN | `undetected` | no locus of the group covers that IS copy (IS-detection error) |
| FN | `wrong_side` | a locus of the group reports it only on the other side |
| FN | `wrong_IS` | only another group's locus reports it |
| FN | `not_found` | `miss_cause` `budget` (the hops-20 run finds it on that side) or `not_reported` |

`not_in_truth` and `not_called` cannot occur here. The hops-20 run only sets `miss_cause`, never the status.

**Covers** (for `undetected` only): a locus's IS segment of its own group, placed on the reference, overlaps the copy
by at least half of the shorter of the two. Segments come from the `_loci.fasta` header (see
[Separate work](#separate-work)), which reads `>locus_id targets contig:start-end strand=±` for a local locus (0-based,
half-open) and `>locus_id targets 123456+,123330-` (its contig path) for a stitched one:

- a local locus is cut from the assembly with 1 kb of its contig on each side, placed, and only the IS part projected;
- a stitched locus has no coordinates, so its `_loci.fasta` sequence itself is placed, without context.

A segment that places equally well on several identical copies (e.g. 8 × IS26) covers all of them. Output from an eris
whose header has no locus location (the older `path=` header) is still scored: `undetected` is not computed, those
relations fall through to the later reasons, and the metrics carry `undetected = NA`, so headline recall is a lower
bound.

### Headline

IS-detection errors are left out, so the numbers mean "assignment, given the IS was found":

- precision = TP first flanks / (first flanks − `overcall`)
- recall = TP / (expected relations − `undetected`)

`details.tsv` also carries the `overcall` and `undetected` counts and the inclusive precision and recall.

### Distance

Scored on found relations (revised 2026-11-18; first agreed as information only). On a found relation the expected
gene and eris's reported gene are the same pyfgs gene, so the difference between `expected_distance` (smallest gap
from any copy in the relation to the gene) and `eris_distance` is only where eris puts the IS end against the BED;
gene calling cannot cause it. Each found relation gets `expected_band`, `eris_band` (overlapping, near ≤ 150 bp,
far_151-300, far_301-500, far_over_500; an eris overlap context is overlapping), `distance_band_ok` and `distance_error` = |eris − max(0, expected)|,
since eris reports an overlap as 0. `metrics.tsv` gets precision, recall and F1 per band; `details.tsv` gets band
agreement and the median, max, within-10 bp and within-50 bp error. Multi-hop flanks on a graph carry the summed
contig and link lengths, so their errors are larger.

### Outputs

Per assembly in `<outdir>/<genome>/<assembly_type>/assignment/`: `metrics.tsv`,
`details.tsv`, `relations.tsv`, `side_confusion.tsv`, `distance_confusion.tsv`, with the curated score's file names
and columns where they apply (`metrics.tsv` rows carry `dimension` = side or distance). Combined in
`<outdir>/assignment/metrics.tsv` and `details.tsv`, with
`genome, assembly_type` columns.

### Tests and sanity check

Built test-first: one synthetic case per FP and FN reason, plus a shared-flank repeat, a circular-origin case and an
adjacent-IS pair that tells the edge rules apart. On complete EC958 headline precision and recall should be about 0.95
or higher; read every remaining error before trusting the fragmented assemblies.

## Layout

```
eris-validation/
  workflow/Snakefile, rules/*.smk, envs/*.yaml
  config/config.yaml, samples.tsv
  src/eris_validation/   truth.py (read + check), place.py, score.py, tables.py, cli.py
  tests/                 synthetic genome + unit tests; EC958 end-to-end (skipped without data/)
  docs/design.md, docs/adr/
  CONTEXT.md, README.md
```

Python with pandas, mappy and Biopython; Snakemake ≥ 8 with conda. Genome data stays out of git. Built test-first:
a tiny synthetic genome (about three IS on both strands, flanks on each side, one overlapping, one far) with a
hand-written eris report containing known errors, whose P/R/F1 is worked out by hand.

GitHub: `Victoriasja18/eris-validation`.

## Separate work

- `eris` fork (branch `feat/loci-fasta-location`): put each locus's location in its `_loci.fasta` header, for the
  assignment score's `undetected`: `contig:start-end strand=±` for a local locus, the contig path (`123456+,123330-`)
  for a stitched one. Its own PR, then re-pin `eris.commit` in `config.yaml`.

- `eris` fork: write an extra `_report.gff` holding only the CDS in `_report.tsv` (the full `_assembly.gff` stays).
  Its own PR, then merged into `eris-combined`. Not needed by the scorer.
- PR #29 (`synonyms.py`) is superseded by Dimas's isoform groups (#40–42): close it, or cut it down to
  `--merge-synonyms` if eris still needs that for copy counts.
