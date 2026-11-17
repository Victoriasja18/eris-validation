# Build the assignment score's answer key from eris's own genes

The curated score matches eris's pyfgs genes to RefSeq CDS by overlap and strand, so a short spurious ORF, a gene that
misses the 50% overlap, or a CDS pyfgs never called is scored as an eris flank error. To measure eris's flank
assignment on its own, the assignment score builds its answer key on every run from the truth IS copies (a BED) and the
nearest gene eris itself called on each side, and matches flanks by gene ID. Gene-calling errors then appear on both
sides of the comparison and cannot cause a mismatch.

## Considered options

- Loosen the curated matching (lower overlap, ignore strand): still scores gene-calling errors, only fewer of them.
- Replace the curated score: would lose the question "are these the right genes?", which the curated score still
  answers.

## Consequences

The score is self-consistent, not biological: when pyfgs misses the real neighbour, the next eris gene out is expected
and eris is right to report it. Both scores are kept and read together. A reader who sees a high assignment score with
a low curated score should look at gene calling, not at eris's flank logic.
