# eris-validation

Scores eris's IS–CDS relations in two ways: the **assignment score** (main, always run) against an answer key built
from eris's own genes, and the **curated score** (optional) against a relation truth set curated outside this repo. Terms owned by eris itself (flank,
relation, context, effect, disrupted, truncated, upregulated) keep eris's meaning.

## Language

**Curated score**:
Asks "are these the right genes?": eris's flanks against curated RefSeq truth relations. Gene-calling errors count
against it.

**Assignment score**:
Asks "did eris attach its own genes to the right side of the right IS?": eris's flanks against **expected relations**.
Self-consistent, not biological: when gene calling misses the real neighbour, the next eris gene out is expected.
_Avoid_: gene-independent score (gene calling still decides what is expected)

**IS copy**:
One row of the truth IS BED: replicon, start, end, name, strand. Every row counts, MITEs and fragments included; its
group is the name with the copy suffix stripped, mapped to its **isoform group** (or itself when it has none). Its side
is read along the BED strand, never eris's.

**Expected relation**:
The nearest eris gene(s) on one side of an IS copy, merged by (isoform group, side, gene ID) across copies. Ties keep
every gene, including a gene equally near copies of two groups, which is expected for both. Matched by gene ID only.
_Avoid_: truth relation (that is the curated score's)

**Gene universe**:
Every gene eris called (`_assembly.gff`) that places on the reference, at all its equally good placements, minus genes
lying entirely inside any IS copy, so the expected gene is the first one beyond a neighbouring IS. Genes that only
partly overlap an IS end always stay.

**Neighbour gene**:
When an IS copy has a neighbouring IS copy at least as near as its expected gene, the nearest gene inside that
neighbour (usually its transposase). Also accepted: eris reporting it finds the relation, scored at its own distance.
_Avoid_: edge rule, `any_copy`, `own_copy` (the two rules this replaced, 2026-12-02)

**Truth relation**:
One CDS on one side of one IS in the reference, with its distance and effect, used by the **curated score**. Always
supplied from outside, never built here.
_Avoid_: ground truth row, expected flank

**Relation key**:
What makes two relations the same: isoform group, side and locus tag. IS copies are not told apart.

**Isoform group**:
ISfinder names that denote the same element (synonyms and isoforms), scored as one name. Never inferred from look-alike names.
_Avoid_: synonym, family

**Side**:
Upstream or downstream, read in the direction of the IS's own strand.

**First flank**:
eris's nearest reported flank on one side of one graph branch; the only flanks precision is computed over.

**Reason**:
Why an FN or FP is wrong, one per row, checked in order. Status stays TP / FN / FP.
- **Curated score**: FN `wrong_side`, `wrong_IS`, `not_found`; FP `unplaceable`, `wrong_side`, `wrong_IS`,
  `not_in_truth`.
- **Assignment score**: FN `undetected`, `wrong_side`, `wrong_IS`, `not_found`; FP `unplaceable`, `overcall`,
  `wrong_side`, `wrong_IS`, `not_nearest_gene`. `not_in_truth` and the miss cause `not_called` cannot occur.

**Undetected**:
An expected relation whose IS copy no eris locus of its group covers: an IS-detection error, left out of the
assignment score's headline recall and counted beside it.

**Overcall**:
A first flank of a locus whose isoform group has no IS copy in the BED: an IS-detection error, left out of the
assignment score's headline precision and counted beside it.

**Not nearest gene**:
A first flank that places, belongs to a real group, but is not the nearest eris gene on that side of any copy of it.

**Covers**:
An eris locus covers an IS copy when its IS segment of the same group, placed on the reference, overlaps the copy by at
least half of the shorter of the two. A segment that places equally well on several identical copies covers all of them.
_Avoid_: FN_wrong_side, FP_wrong_side, FP_unplaceable (old status names)

**Wrong side**:
A truth CDS that its own IS reports on the opposite side; an FN on its true side and an FP on the reported one.

**Wrong IS**:
A truth CDS that eris reports on the right side but under a differently named IS (another isoform group). Whether eris
misnamed the IS or found a real neighbouring IS is judged per case.

**Unplaceable gene**:
An eris gene that cannot be aligned to the reference, so it can match no truth relation.

**Distance band**:
Overlapping, near (0–150 bp), far_151-300, far_301-500 or far_over_500 (> 500 bp); the classes distance is scored in, by both scores. In the **assignment score**
a distance error is only where eris puts the IS end, since the expected and reported gene are the same.

**Miss cause**:
Why a truth relation was not found, checked in order: **budget** (found with a larger hops budget), **not_reported**
(pyfgs called the gene, but eris does not report it as a flank of that IS on that side), **not_called** (pyfgs called
no gene that is the truth CDS).
_Avoid_: gene (the old catch-all for not_reported and not_called)

## Relationships

- A **truth relation** is found when an eris flank of the same **isoform group**, on the same **side**, places onto its CDS.
- Precision counts **first flanks**; recall counts **truth relations**, found at any flank. A truth relation is still found when a wrong gene sits nearer the IS than its CDS, while that wrong gene is the first flank and counts against precision.

## Flagged ambiguities

- "Synonym" was used for both ISfinder synonyms and isoforms; resolved: both are one **isoform group**.
- "Scorer" meant Dimas's benchmark inside eris; here it is this repo's own, which reads eris's output files only.
