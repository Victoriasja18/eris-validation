"""
The assignment score on hand-worked cases: the answer key (expected relations) is built from IS copies and eris's own
genes placed on a 10 kb circular replicon `chr`, and eris's flanks are scored against it by gene ID.
"""
import random

import pytest

from eris_validation.assign import (ISCopy, assign, covered_copies, distance_metrics, distance_summary,
                                    expected_relations, headline, read_is_bed, read_loci)
from eris_validation.eris_output import ErisOutputError, Flank
from eris_validation.place import GenePlacer, Placement

LENGTHS = {"chr": 10_000}


def copy(name, start, end, strand="+", group=None):
    return ISCopy(name, group or name.split("_")[0], "chr", start, end, strand)


def genes(**spans):
    """gene_id -> placements; a span is (start, end) or a list of them."""
    out = {}
    for gene_id, span in spans.items():
        spans_ = span if isinstance(span, list) else [span]
        out[gene_id] = [Placement("chr", s, e, "+", 1.0) for s, e in spans_]
    return out


def key_set(expected):
    return {(e.group, e.side, g): e.distance for e in expected for g in e.genes}


def relation_of(expected, group, side, gene):
    return next(e for e in expected if e.group == group and e.side == side and gene in e.genes)


# Answer key ---------------------------------------------------------------------------------------------------------

def test_the_nearest_gene_on_each_side_is_read_along_the_copy_s_strand():
    g = genes(a=(500, 900), b=(100, 400), c=(2100, 2500))
    plus = expected_relations([copy("IS26_1", 1000, 2000, "+")], g, LENGTHS)
    minus = expected_relations([copy("IS26_1", 1000, 2000, "-")], g, LENGTHS)
    assert key_set(plus) == {("IS26", "upstream", "a"): 100, ("IS26", "downstream", "c"): 100}
    assert key_set(minus) == {("IS26", "downstream", "a"): 100, ("IS26", "upstream", "c"): 100}


def test_a_gene_crossing_an_end_is_nearest_with_a_negative_distance():
    g = genes(x=(900, 1100), a=(500, 990), c=(2100, 2500))
    assert key_set(expected_relations([copy("IS26_1", 1000, 2000)], g, LENGTHS))[
               ("IS26", "upstream", "x")] == -100


def test_genes_at_the_same_distance_form_one_relation_that_any_of_them_finds():
    g = genes(a=(500, 900), b=(500, 900), c=(2100, 2500))
    expected = expected_relations([copy("IS26_1", 1000, 2000)], g, LENGTHS)
    assert [e.genes for e in expected if e.side == "upstream"] == [{"a", "b"}]
    result = assign(expected, [copy("IS26_1", 1000, 2000)], [flank("L1", "IS26", "upstream", "b")], g)
    upstream = [r for r in result.rows if r["kind"] == "relation" and r["side"] == "upstream"]
    assert [(r["status"], r["gene"]) for r in upstream] == [("TP", "a,b")]


def test_a_gene_tied_on_two_copies_joins_their_relations():
    # Identical transposases t1, t2 each place on both copies' left ends, so both copies expect {t1, t2}
    g = genes(t1=[(500, 900), (4500, 4900)], t2=[(500, 900), (4500, 4900)], c=(2100, 2500), d=(6100, 6500))
    expected = expected_relations([copy("IS26_1", 1000, 2000), copy("IS26_2", 5000, 6000)], g, LENGTHS)
    upstream = [e for e in expected if e.side == "upstream"]
    assert len(upstream) == 1 and upstream[0].genes == {"t1", "t2"} and upstream[0].copies == {"IS26_1", "IS26_2"}


def test_the_search_wraps_across_the_origin_of_a_circular_replicon():
    g = genes(gw=(100, 250), h=(8000, 8500))
    assert key_set(expected_relations([copy("IS5_1", 9500, 9900)], g, LENGTHS)) == {
        ("IS5", "downstream", "gw"): 200, ("IS5", "upstream", "h"): 1000}


def test_a_gene_with_several_places_is_expected_where_one_of_them_is_nearest():
    g = genes(p=[(7000, 7500), (2100, 2300)], c=(2400, 2600), a=(500, 900))
    assert ("IS26", "downstream", "p") in key_set(expected_relations([copy("IS26_1", 1000, 2000)], g, LENGTHS))


def test_two_copies_flanked_by_the_same_gene_on_the_same_side_give_one_relation():
    # IS26_1 (+) reads m downstream on its right; IS26_2 (-) reads m downstream on its left
    g = genes(m=(2200, 2800), a=(500, 900), z=(4500, 4900))
    expected = expected_relations([copy("IS26_1", 1000, 2000, "+"), copy("IS26_2", 3000, 4000, "-")], g, LENGTHS)
    relation = relation_of(expected, "IS26", "downstream", "m")
    assert relation.copies == {"IS26_1", "IS26_2"} and relation.distance == 200


def test_a_copy_s_own_transposase_is_never_expected():
    g = genes(t=(1100, 1900), a=(500, 900), c=(2100, 2500))
    expected = expected_relations([copy("IS26_1", 1000, 2000)], g, LENGTHS)
    assert all("t" not in e.accepted for e in expected)


def test_a_neighbouring_is_s_transposase_is_accepted_beside_the_gene_beyond_it():
    copies = [copy("IS26_1", 1000, 2000, "+"), copy("ISX_1", 2000, 2800, "-")]
    g = genes(t=(2100, 2700), d=(3000, 3500), a=(500, 900))
    expected = expected_relations(copies, g, LENGTHS)
    down = relation_of(expected, "IS26", "downstream", "d")
    assert down.genes == {"d"} and down.neighbours == {"t": 100} and down.distance == 1000
    assert relation_of(expected, "ISX", "upstream", "d").neighbours == {}  # no IS between ISX and d


def test_reporting_the_neighbouring_is_s_gene_finds_the_relation_at_its_own_distance():
    copies = [copy("IS26_1", 1000, 2000, "+"), copy("ISX_1", 2000, 2800, "-")]
    g = genes(t=(2100, 2700), d=(3000, 3500), a=(500, 900))
    result = assign(expected_relations(copies, g, LENGTHS), copies,
                    [flank("L1", "IS26", "downstream", "t", distance=100)], g)
    row = next(r for r in result.rows if r["kind"] == "relation" and r["group"] == "IS26" and r["side"] == "downstream")
    assert (row["status"], row["via_neighbour"], row["expected_distance"], row["distance_error"]) == ("TP", True, 100, 0)
    first = next(r for r in result.rows if r["kind"] == "flank")
    assert (first["status"], first["reason"]) == ("TP", "")


def test_a_neighbouring_is_farther_than_the_gene_beyond_it_adds_nothing():
    copies = [copy("IS26_1", 1000, 2000, "+"), copy("ISX_1", 2500, 3000, "-")]
    g = genes(c=(2100, 2400), t=(2600, 2900), a=(500, 900))
    assert relation_of(expected_relations(copies, g, LENGTHS), "IS26", "downstream", "c").neighbours == {}


# Scoring ------------------------------------------------------------------------------------------------------------
# One IS26 copy with a upstream and c downstream; one ISX copy (-) with d upstream (right) and e downstream (left).
COPIES = [copy("IS26_1", 1000, 2000, "+"), copy("ISX_1", 6000, 7000, "-")]
GENES = genes(a=(500, 900), c=(2100, 2500), n=(2600, 2900), d=(7200, 7600), e=(5500, 5900)) | {"z": []}
EXPECTED = expected_relations(COPIES, GENES, LENGTHS)


def flank(locus, group, side, gene, hops=0, distance=10):
    return Flank(locus, f"{group}_x", group, side, side.upper(), gene, "ctg", distance, hops, "NONE")


def score(flanks, reach=None, covered=None):
    result = assign(EXPECTED, COPIES, flanks, GENES, reach, covered)
    firsts = {(r["eris_locus"], r["eris_side"]): (r["status"], r["reason"]) for r in result.rows
              if r["status"] == "TP" and r["kind"] == "flank" or r["status"] == "FP"}
    relations = {(r["group"], r["side"], r["gene"]): (r["status"], r["reason"], r["miss_cause"])
                 for r in result.rows if r["kind"] == "relation"}
    return result, firsts, relations


def test_expected_relations_of_the_scoring_case():
    assert key_set(EXPECTED) == {("IS26", "upstream", "a"): 100, ("IS26", "downstream", "c"): 100,
                                 ("ISX", "upstream", "d"): 200, ("ISX", "downstream", "e"): 100}


def test_a_flank_that_is_the_nearest_gene_of_its_group_and_side_is_a_tp():
    _, firsts, relations = score([flank("L1", "IS26", "upstream", "a")])
    assert firsts[("L1", "upstream")] == ("TP", "")
    assert relations[("IS26", "upstream", "a")] == ("TP", "", "")


def test_precision_reasons_are_checked_in_order():
    flanks = [flank("L1", "IS26", "upstream", "z"),  # no placement
              flank("L2", "IS1", "upstream", "a"),  # IS1 has no copy in the BED
              flank("L1", "IS26", "downstream", "a"),  # a is IS26's, but upstream
              flank("L3", "ISX", "upstream", "c"),  # c is IS26's
              flank("L3", "ISX", "downstream", "n")]  # placed, but e is nearer
    _, firsts, _ = score(flanks)
    assert firsts == {("L1", "upstream"): ("FP", "unplaceable"), ("L2", "upstream"): ("FP", "overcall"),
                      ("L1", "downstream"): ("FP", "wrong_side"), ("L3", "upstream"): ("FP", "wrong_IS"),
                      ("L3", "downstream"): ("FP", "not_nearest_gene")}


def test_recall_reasons_are_checked_in_order():
    flanks = [flank("L1", "IS26", "downstream", "a"),  # IS26 upstream a: only on the other side
              flank("L3", "ISX", "upstream", "c")]  # IS26 downstream c: only under ISX
    reach = flanks + [flank("L3", "ISX", "upstream", "d", hops=5)]
    _, _, relations = score(flanks, reach, covered={"IS26_1"})
    assert relations == {("IS26", "upstream", "a"): ("FN", "wrong_side", "not_reported"),
                         ("IS26", "downstream", "c"): ("FN", "wrong_IS", "not_reported"),
                         ("ISX", "upstream", "d"): ("FN", "undetected", "budget"),
                         ("ISX", "downstream", "e"): ("FN", "undetected", "not_reported")}
    _, _, relations = score(flanks, reach, covered={"IS26_1", "ISX_1"})
    assert relations[("ISX", "upstream", "d")] == ("FN", "not_found", "budget")
    assert relations[("ISX", "downstream", "e")] == ("FN", "not_found", "not_reported")


def test_without_locus_locations_nothing_is_undetected():
    _, _, relations = score([], covered=None)
    assert {r[1] for r in relations.values()} == {"not_found"}


def test_a_relation_is_found_at_any_hop_but_only_first_flanks_count_for_precision():
    flanks = [flank("L1", "IS26", "downstream", "n", distance=5), flank("L1", "IS26", "downstream", "c", hops=0,
                                                                         distance=300)]
    result, firsts, relations = score(flanks)
    assert relations[("IS26", "downstream", "c")][0] == "TP"
    assert firsts[("L1", "downstream")] == ("FP", "not_nearest_gene")


def test_a_reported_gene_missing_from_the_called_genes_stops_the_run():
    with pytest.raises(ErisOutputError, match="ghost"):
        assign(EXPECTED, COPIES, [flank("L1", "IS26", "upstream", "ghost")], GENES)


def test_headline_leaves_is_detection_errors_out_and_details_keep_them():
    flanks = [flank("L1", "IS26", "upstream", "a"), flank("L2", "IS1", "upstream", "a"),
              flank("L1", "IS26", "downstream", "n")]
    result, _, _ = score(flanks, covered={"IS26_1"})
    h = headline(result)
    both = h["both"]
    # first flanks 3, overcall 1 -> precision 1/2; expected 4, undetected 2 -> recall 1/2
    assert (both["TP"], both["FP"], both["overcall"], both["FN"], both["undetected"]) == (1, 2, 1, 3, 2)
    assert both["precision"] == pytest.approx(0.5) and both["recall"] == pytest.approx(0.5)
    assert both["precision_inclusive"] == pytest.approx(1 / 3) and both["recall_inclusive"] == pytest.approx(0.25)


# Distance -----------------------------------------------------------------------------------------------------------
# On a found relation the expected and reported gene are the same, so the distance error is only where eris puts the
# IS end. Expected: IS26 upstream a 100 (near), IS26 downstream c 100 (near), ISX upstream d 200 (far).

def test_a_found_relation_carries_both_bands_and_the_distance_error():
    flanks = [flank("L1", "IS26", "upstream", "a", distance=100),
              flank("L1", "IS26", "downstream", "c", distance=130),
              flank("L3", "ISX", "upstream", "d", distance=120)]
    result, _, _ = score(flanks)
    found = {r["gene"]: r for r in result.rows if r["kind"] == "relation" and r["status"] == "TP"}
    assert [(found[g]["expected_band"], found[g]["eris_band"], found[g]["distance_band_ok"],
             found[g]["distance_error"]) for g in "acd"] == [("near", "near", True, 0), ("near", "near", True, 30),
                                                             ("far_151-300", "near", False, 80)]


def test_an_overlap_counts_as_distance_zero_and_band_overlapping():
    g = genes(x=(900, 1100), c=(2100, 2500))
    copies = [copy("IS26_1", 1000, 2000)]
    expected = expected_relations(copies, g, LENGTHS)
    f = Flank("L1", "IS26_x", "IS26", "upstream", "OVERLAPPING_START", "x", "ctg", 0, 0, "NONE")
    row = next(r for r in assign(expected, copies, [f], g).rows if r["kind"] == "relation" and r["gene"] == "x")
    assert (row["expected_band"], row["eris_band"], row["distance_error"]) == ("overlapping", "overlapping", 0)


def test_distance_metrics_are_over_found_relations():
    flanks = [flank("L1", "IS26", "upstream", "a", distance=100),
              flank("L1", "IS26", "downstream", "c", distance=130),
              flank("L3", "ISX", "upstream", "d", distance=120)]
    result, _, _ = score(flanks)
    d = distance_summary(result)
    assert (d["n"], d["agreement"], d["median_abs_error"], d["max_abs_error"]) == (3, pytest.approx(2 / 3), 30, 80)
    assert (d["within_10bp"], d["within_50bp"]) == (pytest.approx(1 / 3), pytest.approx(2 / 3))
    near = next(r for r in distance_metrics(result) if r["class"] == "near")
    # truth near: a, c (both eris near); eris near: a, c, d -> TP 2, FN 0, FP 1
    assert (near["TP"], near["FN"], near["FP"]) == (2, 0, 1)


# Inputs -------------------------------------------------------------------------------------------------------------

def test_is_bed_rows_become_copies_with_their_isoform_group(tmp_path):
    bed = tmp_path / "is.bed"
    bed.write_text("chr\t10\t778\tIS15DI_2\t0\t-\nchr\t900\t1023\tMITEEc1_1\t0\t+\n")
    assert read_is_bed(bed, {"IS15DI": "IS26"}) == [ISCopy("IS15DI_2", "IS26", "chr", 10, 778, "-"),
                                                    ISCopy("MITEEc1_1", "MITEEc1", "chr", 900, 1023, "+")]


def test_locus_headers_give_local_coordinates_a_stitched_path_or_nothing(tmp_path):
    fasta = tmp_path / "loci.fasta"
    fasta.write_text(">L1 IS15DI_IS6_unknown,ISEc9_x HG1:100-868 strand=-\nACGT\n"
                     ">L2 IS1_IS1_unknown_stitched 123456+,123330-\nGGCC\n"
                     ">L3 path=ctgA+\nTT\n")
    l1, l2, l3 = read_loci(fasta, {"IS15DI": "IS26"})
    assert (l1.locus_id, l1.group, l1.contig, l1.start, l1.end) == ("L1", "IS26", "HG1", 100, 868)
    assert (l2.locus_id, l2.group, l2.contig, l2.sequence) == ("L2", "IS1", None, "GGCC")
    assert l3 is None


def test_a_locus_covers_the_copy_its_segment_overlaps_by_half_of_the_shorter():
    copies = [copy("IS26_1", 1000, 2000), copy("IS26_2", 5000, 6000), copy("ISX_1", 1000, 2000, group="ISX")]
    loci = [("IS26", [Placement("chr", 1400, 2100, "+", 1.0)]), ("IS26", [Placement("chr", 5800, 6300, "+", 1.0)])]
    assert covered_copies(copies, loci) == {"IS26_1"}


def test_a_segment_with_context_places_on_its_own_copy_of_a_repeat(tmp_path):
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(20_000))
    is_ = "".join(rng.choice("ACGT") for _ in range(800))
    ref = seq[:5000] + is_ + seq[5000:12000] + is_ + seq[12000:]
    path = tmp_path / "ref.fa"
    path.write_text(f">chr\n{ref}\n")
    placer = GenePlacer(path)
    # the second copy at 12800-13600, cut with 1 kb of context on each side
    query = ref[11800:14600]
    assert placer.place_projected(query, 1000, 1800) == [Placement("chr", 12800, 13600, "+", 1.0)]
    # without context both copies place equally well
    assert {p.start for p in placer.place_projected(is_, 0, 800)} == {5000, 12800}
