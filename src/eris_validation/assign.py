"""
The assignment score: did eris attach its own genes to the right side of the right IS? The answer key is built on
every run from the truth IS copies (a BED) and every gene eris called, placed on the reference; eris's flanks are then
matched to it by gene ID, so a gene-calling error appears on both sides and cannot cause a mismatch.

- Expected relations: for each IS copy and side (read along the BED strand), the nearest placed eris gene(s), on a
  circular replicon. Genes lying entirely inside any IS copy are left out, so the expected gene is the first one beyond
  a neighbouring IS. When the IS has a neighbouring IS copy nearer than that gene, the nearest gene inside the
  neighbour (its transposase) is also accepted: reporting either finds the relation. Rows are merged by (isoform
  group, side, gene ID).
- Precision, over first flanks: TP, else FP `unplaceable`, `overcall`, `wrong_side`, `wrong_IS`, `not_nearest_gene`.
- Recall, over expected relations, found at any hop: TP, else FN `undetected`, `wrong_side`, `wrong_IS`, `not_found`.
- Headline precision and recall leave the IS-detection errors (`overcall`, `undetected`) out.
- Distance, on found relations: the expected and reported gene are the same, so the error between the two distances
  is only where eris puts the IS end. Scored in bands (overlapping, near, far_151-300, far_301-500, far_over_500) and as absolute error.

See docs/design.md, "Assignment score".
"""
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from statistics import median

import pandas as pd
from Bio import SeqIO

from eris_validation.eris_output import ErisOutputError, Flank
from eris_validation.isoforms import group_of
from eris_validation.place import Placement
from eris_validation.score import BANDS, Thresholds, band, first_flanks
from eris_validation.tables import f1, ratio
from eris_validation.truth import SIDES, TruthError

LOCAL = re.compile(r'^(\S+):(\d+)-(\d+)$')  # 'contig:start-end' in a _loci.fasta header
PATH = re.compile(r'^\S+[+-](,\S+[+-])*$')  # '123456+,123330-'
Key = tuple[str, str, str]  # (isoform group, side, gene ID)


@dataclass(frozen=True)
class ISCopy:
    name: str
    group: str
    replicon: str
    start: int  # 0-based, half-open
    end: int
    strand: str


@dataclass
class Expected:
    """
    One expected relation: the gene(s) nearest one side of one or more copies of a group. Genes tied at the nearest
    place (e.g. identical transposases that place on every copy) are one relation; reporting any of them finds it.
    """
    group: str
    side: str
    genes: set[str]
    copies: set[str]
    distance: int  # smallest gap from any of its copies; negative when a gene crosses that end
    # Genes inside a neighbouring IS copy that lies nearer than `genes`, with their distance: also accepted
    neighbours: dict[str, int] = field(default_factory=dict)

    @property
    def accepted(self) -> set[str]:
        return self.genes | self.neighbours.keys()

    def distance_of(self, gene_id: str) -> int:
        return self.neighbours.get(gene_id, self.distance)


@dataclass(frozen=True)
class LocusSegment:
    """Where an eris locus lies on the assembly, from its _loci.fasta header; contig is None for a stitched locus."""
    locus_id: str
    group: str
    contig: str | None
    start: int | None
    end: int | None
    sequence: str


@dataclass
class AssignResult:
    rows: list[dict] = field(default_factory=list)  # relations.tsv: expected relations and first flanks
    undetected_known: bool = True  # False when eris gave no locus locations, so 'undetected' is not computed


def other(side: str) -> str:
    return 'downstream' if side == 'upstream' else 'upstream'


# Inputs ---------------------------------------------------------------------------------------------------------------

def read_is_bed(path: Path, groups: dict[str, str], reference_ids: set[str] | None = None) -> list[ISCopy]:
    """Every row of a BED6 of IS copies (replicon, start, end, name, score, strand), MITEs and fragments included."""
    copies = []
    with open(path) as handle:
        for line_no, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 6 or fields[5] not in ('+', '-'):
                raise TruthError(f"{path} line {line_no}: not BED6 with a + or - strand")
            replicon, start, end, name = fields[0], int(fields[1]), int(fields[2]), fields[3]
            if reference_ids is not None and replicon not in reference_ids:
                raise TruthError(f"{path} line {line_no}: replicon {replicon!r} is not in the reference")
            copies.append(ISCopy(name, group_of(name, groups), replicon, start, end, fields[5]))
    return copies


def read_loci(path: Path, groups: dict[str, str]) -> list[LocusSegment | None]:
    """
    Each locus of eris's _loci.fasta with its location: `>id targets contig:start-end strand=±` for a local locus,
    `>id targets 123456+,123330-` for a stitched one. None for a header without a location (older eris).
    """
    loci = []
    for record in SeqIO.parse(path, 'fasta'):
        fields = record.description.split()
        if len(fields) < 3 or fields[2].startswith('path='):
            loci.append(None)
            continue
        group = group_of(fields[1].split(',')[0], groups)
        if m := LOCAL.match(fields[2]):
            loci.append(LocusSegment(record.id, group, m[1], int(m[2]), int(m[3]), str(record.seq)))
        elif PATH.match(fields[2]):
            loci.append(LocusSegment(record.id, group, None, None, None, str(record.seq)))
        else:
            raise ErisOutputError(f"{path}: cannot read the location in header {record.description!r}")
    return loci


# Answer key -----------------------------------------------------------------------------------------------------------

def expected_relations(copies: list[ISCopy], genes: dict[str, list[Placement]],
                       lengths: dict[str, int]) -> list[Expected]:
    """
    The nearest placed gene(s) on each side of each copy, skipping genes inside any IS copy. A gene crossing an end has
    a negative distance; all genes crossing or touching an end tie at distance 0, as eris reports an overlap as 0.
    When a neighbouring IS copy lies at least as near, the nearest gene(s) inside it are kept as `neighbours`, also
    accepted. Relations of one group and side that share a gene are merged, uniting their genes, neighbours and copies.
    """
    by_replicon = defaultdict(list)
    for c in copies:
        by_replicon[c.replicon].append(c)

    def inside(p: Placement, c: ISCopy) -> bool:
        return p.replicon == c.replicon and p.start >= c.start and p.end <= c.end

    placed = [(gene_id, p) for gene_id, ps in genes.items() for p in ps]
    in_any = {(gene_id, p): any(inside(p, c) for c in by_replicon[p.replicon]) for gene_id, p in placed}

    expected: list[Expected] = []
    for c in copies:
        length = lengths[c.replicon]
        # gene ID -> distance, for genes outside every copy and for genes inside a neighbouring copy
        outside, neighbour = {'left': {}, 'right': {}}, {'left': {}, 'right': {}}
        for gene_id, p in placed:
            if p.replicon != c.replicon or inside(p, c):
                continue
            nearest = neighbour if in_any[gene_id, p] else outside
            left = c.start - p.end if p.start < c.start else c.start + length - p.end
            right = p.start - c.end if p.end > c.end else length - c.end + p.start
            for end, d in (('left', left), ('right', right)):
                nearest[end][gene_id] = min(d, nearest[end].get(gene_id, d))
        for end, distances in outside.items():
            if not distances:
                continue
            best = min(max(d, 0) for d in distances.values())
            side = ('upstream' if end == 'left' else 'downstream') if c.strand == '+' else \
                ('downstream' if end == 'left' else 'upstream')
            tied = {gene_id: d for gene_id, d in distances.items() if max(d, 0) == best}
            near_nb = {g: d for g, d in neighbour[end].items() if g not in tied}
            nb_best = min((max(d, 0) for d in near_nb.values()), default=None)
            neighbours = {g: d for g, d in near_nb.items() if max(d, 0) == nb_best} \
                if nb_best is not None and nb_best <= best else {}
            new = Expected(c.group, side, set(tied), {c.name}, min(tied.values()), neighbours)
            for e in [e for e in expected if e.group == c.group and e.side == side and e.genes & new.genes]:
                expected.remove(e)
                new.genes |= e.genes
                new.copies |= e.copies
                new.distance = min(new.distance, e.distance)
                for g, d in e.neighbours.items():
                    new.neighbours[g] = min(d, new.neighbours.get(g, d))
            new.neighbours = {g: d for g, d in new.neighbours.items() if g not in new.genes}
            expected.append(new)
    return expected


def covered_copies(copies: list[ISCopy], loci: list[tuple[str, list[Placement]]]) -> set[str]:
    """
    Names of the copies some locus of the same group covers: one of its segment's placements overlaps the copy by
    at least half of the shorter of the two.
    """
    covered = set()
    for c in copies:
        for group, placements in loci:
            if group == c.group and any(
                    p.replicon == c.replicon and
                    min(p.end, c.end) - max(p.start, c.start) >= 0.5 * min(p.end - p.start, c.end - c.start)
                    for p in placements):
                covered.add(c.name)
                break
    return covered


# Scoring --------------------------------------------------------------------------------------------------------------

def assign(expected: list[Expected], copies: list[ISCopy], flanks: list[Flank],
           genes: dict[str, list[Placement]], reach_flanks: list[Flank] | None = None,
           covered: set[str] | None = None, near: int = Thresholds.near) -> AssignResult:
    """
    Scores eris's flanks against the expected relations. `genes` holds every called gene by its report gene ID, with
    its placements (empty when it has none). `covered` holds the copies some locus of their group covers; None when
    eris gave no locus locations, so no relation is `undetected`.
    """
    missing = sorted({f.gene_id for f in flanks} - genes.keys())
    if missing:
        raise ErisOutputError(f"reported gene(s) not among the called genes: {', '.join(missing[:5])}")
    bed_groups = {c.group for c in copies}
    by_key: dict[Key, Expected] = {(e.group, e.side, g): e for e in expected for g in e.accepted}
    groups_of_gene = defaultdict(set)
    for g, _, gene_id in by_key:
        groups_of_gene[gene_id].add(g)
    reach = {(f.group, f.side, f.gene_id) for f in reach_flanks or []}
    result = AssignResult(undetected_known=covered is not None)

    def nearest(fs):
        return min(fs, key=lambda f: (f.hops, f.distance_bp), default=None)

    for e in expected:
        reported = [f for f in flanks if f.gene_id in e.accepted]
        on_side = [f for f in reported if f.group == e.group and f.side == e.side]
        if on_side:
            f = nearest(on_side)
            row = _relation_row('TP', '', e, f, '')
            d = e.distance_of(f.gene_id)  # a neighbour's own distance when eris reports the neighbouring IS's gene
            row.update(expected_distance=d, via_neighbour=f.gene_id not in e.genes,
                       expected_band=band(d, near=near), eris_band=band(f.distance_bp, f.overlapping, near),
                       distance_error=abs(f.distance_bp - max(0, d)))  # eris reports an overlap as 0
            row['distance_band_ok'] = row['expected_band'] == row['eris_band']
            result.rows.append(row)
            continue
        cause = 'budget' if any((e.group, e.side, g) in reach for g in e.accepted) else 'not_reported'
        other_side = [f for f in reported if f.group == e.group]
        other_is = [f for f in reported if f.group != e.group]
        if covered is not None and not e.copies & covered:
            reason, f = 'undetected', None
        elif other_side:
            reason, f = 'wrong_side', nearest(other_side)
        elif other_is:
            reason, f = 'wrong_IS', nearest(other_is)
        else:
            reason, f = 'not_found', None
        result.rows.append(_relation_row('FN', reason, e, f, cause))

    for f in first_flanks(flanks):
        if (f.group, f.side, f.gene_id) in by_key:
            status, reason = 'TP', ''
        elif not genes[f.gene_id]:
            status, reason = 'FP', 'unplaceable'
        elif f.group not in bed_groups:
            status, reason = 'FP', 'overcall'
        elif (f.group, other(f.side), f.gene_id) in by_key:
            status, reason = 'FP', 'wrong_side'
        elif groups_of_gene[f.gene_id] - {f.group}:
            status, reason = 'FP', 'wrong_IS'
        else:
            status, reason = 'FP', 'not_nearest_gene'
        e = by_key.get((f.group, f.side, f.gene_id))
        result.rows.append(_flank_row(status, reason, f, e, genes[f.gene_id]))
    return result


def _relation_row(status: str, reason: str, e: Expected, f: Flank | None, cause: str) -> dict:
    return {'kind': 'relation', 'status': status, 'reason': reason, 'group': e.group, 'side': e.side,
            'gene': ','.join(sorted(e.genes)), 'neighbour_genes': ','.join(sorted(e.neighbours)),
            'copies': ','.join(sorted(e.copies)), 'expected_distance': e.distance, 'via_neighbour': None, **_eris(f), 'eris_placement': '', 'miss_cause': cause, 'expected_band': '', 'eris_band': '',
            'distance_band_ok': None, 'distance_error': None}


def _flank_row(status: str, reason: str, f: Flank, e: Expected | None, placements: list[Placement]) -> dict:
    p = placements[0] if placements else None
    return {'kind': 'flank', 'status': status, 'reason': reason, 'group': f.group, 'side': f.side,
            'gene': f.gene_id, 'copies': ','.join(sorted(e.copies)) if e else '',
            'expected_distance': e.distance_of(f.gene_id) if e else None, **_eris(f),
            'eris_placement': f"{p.replicon}:{p.start}-{p.end}({p.strand})" if p else '', 'miss_cause': ''}


def _eris(f: Flank | None) -> dict:
    return {'eris_locus': f.locus_id if f else '', 'eris_target': f.target if f else '',
            'eris_side': f.side if f else '', 'eris_context': f.context if f else '',
            'eris_hops': f.hops if f else None, 'eris_distance': f.distance_bp if f else None}


# Tables ---------------------------------------------------------------------------------------------------------------

def headline(result: AssignResult) -> dict[str, dict]:
    """
    Per side and both: counts, headline precision and recall (IS-detection errors left out), and the inclusive ones.
    """
    out = {}
    for side in (*SIDES, 'both'):
        rel = [r for r in result.rows if r['kind'] == 'relation' and side in ('both', r['side'])]
        fl = [r for r in result.rows if r['kind'] == 'flank' and side in ('both', r['side'])]
        tp, tp_calls = sum(r['status'] == 'TP' for r in rel), sum(r['status'] == 'TP' for r in fl)
        overcall = sum(r['reason'] == 'overcall' for r in fl)
        undetected = sum(r['reason'] == 'undetected' for r in rel)
        p, r = ratio(tp_calls, len(fl) - overcall), ratio(tp, len(rel) - undetected)
        out[side] = {'TP': tp, 'FN': len(rel) - tp, 'TP_calls': tp_calls, 'FP': len(fl) - tp_calls,
                     'overcall': overcall, 'undetected': undetected if result.undetected_known else None,
                     'precision': p, 'recall': r, 'f1': f1(p, r),
                     'precision_inclusive': ratio(tp_calls, len(fl)), 'recall_inclusive': ratio(tp, len(rel))}
    return out



def _found(result: AssignResult) -> list[dict]:
    return [r for r in result.rows if r['kind'] == 'relation' and r['status'] == 'TP']


def distance_confusion(result: AssignResult) -> pd.DataFrame:
    """Expected band (rows) × eris band (columns), over the found relations."""
    table = pd.DataFrame(0, index=pd.Index(BANDS, name='expected'), columns=pd.Index(BANDS, name='eris'))
    for r in _found(result):
        table.loc[r['expected_band'], r['eris_band']] += 1
    return table


def distance_metrics(result: AssignResult) -> list[dict]:
    """Per band: TP, FN and FP from the band confusion, with precision, recall and F1."""
    table, rows = distance_confusion(result), []
    for b in BANDS:
        tp = int(table.loc[b, b])
        fn, fp = int(table.loc[b].sum()) - tp, int(table[b].sum()) - tp
        p, r = ratio(tp, tp + fp), ratio(tp, tp + fn)
        rows.append({'class': b, 'TP': tp, 'FN': fn, 'TP_calls': tp, 'FP': fp, 'precision': p, 'recall': r,
                     'f1': f1(p, r)})
    return rows


def distance_summary(result: AssignResult) -> dict:
    """Band agreement and absolute distance error over the found relations."""
    found = _found(result)
    errors = sorted(r['distance_error'] for r in found)
    return {'n': len(found), 'agreement': ratio(sum(r['distance_band_ok'] for r in found), len(found)),
            'median_abs_error': median(errors) if errors else None, 'max_abs_error': max(errors, default=None),
            'within_10bp': ratio(sum(e <= 10 for e in errors), len(errors)),
            'within_50bp': ratio(sum(e <= 50 for e in errors), len(errors))}


def confusion(result: AssignResult) -> pd.DataFrame:
    """Expected side (rows, plus no_expected for false flanks) × the side eris reports it on (columns)."""
    pairs = []
    for r in result.rows:
        if r['kind'] == 'relation':
            eris = r['eris_side'] if r['reason'] in ('', 'wrong_side') else 'not_reported'
            pairs.append((r['side'], eris))
        elif r['status'] == 'FP' and r['reason'] != 'wrong_side':
            pairs.append(('no_expected', r['side']))
    table = pd.DataFrame(0, index=pd.Index([*SIDES, 'no_expected'], name='expected'),
                         columns=pd.Index([*SIDES, 'not_reported'], name='eris'))
    for expected_side, eris in pairs:
        table.loc[expected_side, eris] += 1
    return table


def details(result: AssignResult) -> list[dict]:
    rows = []
    for kind, status in (('relation', 'FN'), ('flank', 'FP')):
        reasons = sorted({r['reason'] for r in result.rows if r['kind'] == kind and r['status'] == status})
        for reason in reasons:
            rows.append({'metric': f"{status}_{reason}",
                         'value': sum(r['kind'] == kind and r['reason'] == reason for r in result.rows)})
    for cause in ('budget', 'not_reported'):
        rows.append({'metric': f"miss_{cause}", 'value': sum(r['miss_cause'] == cause for r in result.rows)})
    rows.append({'metric': 'found_via_neighbour', 'value': sum(bool(r.get('via_neighbour')) for r in _found(result))})
    both = headline(result)['both']
    for metric in ('overcall', 'undetected', 'precision_inclusive', 'recall_inclusive'):
        rows.append({'metric': metric, 'value': both[metric]})
    for metric, value in distance_summary(result).items():
        rows.append({'metric': f"distance_{metric}", 'value': value})
    return rows


def write_tables(result: AssignResult, outdir: Path, labels: dict[str, str] | None = None):
    outdir.mkdir(parents=True, exist_ok=True)
    confusion(result).to_csv(outdir / "side_confusion.tsv", sep='\t')
    distance_confusion(result).to_csv(outdir / "distance_confusion.tsv", sep='\t')
    metric_rows = ([{'dimension': 'side', 'class': side, **values} for side, values in headline(result).items()] +
                   [{'dimension': 'distance', **row} for row in distance_metrics(result)])
    for name, rows in (('metrics', metric_rows), ('details', details(result))):
        table = pd.DataFrame(rows).round(3)
        for i, (key, value) in enumerate((labels or {}).items()):
            table.insert(i, key, value)
        table.to_csv(outdir / f"{name}.tsv", sep='\t', index=False)
    pd.DataFrame(result.rows).to_csv(outdir / "relations.tsv", sep='\t', index=False)
