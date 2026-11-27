"""Snap a molecule's fusion breakpoint to the placement the other molecules agree on.

A fusion whose breakpoint lies inside an exon comes from one rearrangement:
every molecule of it carries the same RNA junction. Their placements still
scatter by a few bases, because a nanopore read gains or loses a base or two in
the homopolymer a junction often sits in, and the aligner puts the junction
where the read's own bases fit best. Assembly corrects the same error for
ordinary junctions by snapping a junction to a stronger local mode of read
support (`fin/pipeline/junction_snap.py`); this applies that rule to fusion
breakpoints, within one fusion edge (same chromosomes, strands and genes):

* placements that give the same RNA (microhomology: the local transcript
  sequence across the junction is identical) form one class: their support is
  pooled, and nobody is moved within a class -- which spelling is right cannot
  be known, and the chain layer reports such a set as
  `unresolved_microhomology_same_sequence`. Classes come from one fixed window
  per fusion edge, so they do not depend on the order placements are visited;
* the decision is taken per class, not per spelling: another class is in
  reach only if EVERY spelling of this class has one of its spellings within
  `correction_tolerance` on both sides, so whether an RNA is moved does not
  depend on how a read's alignment spelled it. The class's target is the most
  supported class in reach, when it has at least `cohort_snap_min_support`
  molecules and more than `cohort_snap_min_ratio` times the molecules of the
  class, the rule assembly uses. It is one step from the support as observed,
  as in assembly, not iterated to a fixed point. A path at spelling p is moved
  to every spelling of the target that lies within the tolerance of p; the
  path-limit cap and the validation below still apply path by path.

Support counts distinct sequence-supported molecules. Every moved path is
validated on its own as a whole transcript against its read -- spellings of one
RNA can anchor differently -- and may cost the read's validation score at most
what an indel on each moved side can cost: 4 + 4k for a side moved by k bases
(the gap, 4 + 2k, and up to k matches of 2 each). That is a bounded-loss
heuristic, not proof that nothing but the junction changed. The read's own
bases always prefer the read's own placement -- a base gained in a homopolymer
is exactly what moved it -- so the moved path is not required to stay
competitive with that placement. A spelling that fails is dropped; a molecule
none of whose spellings passes keeps its placement and the audit says why. No
molecule is removed, no placement is invented, and the signal is not used.
Signal audits of a path the snap moved are marked superseded.
"""

from __future__ import annotations

import math
from dataclasses import replace

from fin.fusion.analysis import EvaluatedPath, _geometry, finalize_chains
from fin.fusion.chains import coordinate_key
from fin.fusion.correction import junction_locus_key, path_junctions
from fin.fusion.validation import revalidate


def _move(path, arm_index, positions):
    from fin.fusion.signal import _move_path

    junction = next(j for j in path_junctions(path) if j[0] == "fusion" and j[1] == arm_index)
    return _move_path(path, junction, positions)


def _edges(path):
    """(arm_index, locus key, placement) of every fusion edge of a path."""
    for kind, arm_index, _, left, right in path_junctions(path):
        if kind == "fusion":
            yield arm_index, junction_locus_key(kind, left, right), (left.exit_position, right.entry_position)


def _local_rna(genome, left, right, placement, window):
    """Transcript-oriented sequence across the junction between fixed anchors.

    `window` = (lowest donor, highest donor, lowest acceptor, highest acceptor)
    of the edge's placements, widened by `FLANK`: two placements give the same
    RNA exactly when these strings are equal, whatever order they are compared in.
    """
    from fin.fusion.junctions import _base_slice, _reverse_complement_iupac

    donor, acceptor = placement
    low_donor, high_donor, low_acceptor, high_acceptor = window
    if left.chrom not in genome or right.chrom not in genome:
        return None
    # the common anchors stop at the contig ends; they are the same for every
    # placement of the cluster, so the comparison stays exact
    left_end, right_end = len(genome[left.chrom]), len(genome[right.chrom])
    if left.strand == "+":
        five = _base_slice(genome, left.chrom, max(0, low_donor - FLANK), donor)
    else:
        five = _reverse_complement_iupac(_base_slice(genome, left.chrom, donor, min(left_end, high_donor + FLANK)))
    if right.strand == "+":
        three = _base_slice(genome, right.chrom, acceptor, min(right_end, high_acceptor + FLANK))
    else:
        three = _reverse_complement_iupac(_base_slice(genome, right.chrom, max(0, low_acceptor - FLANK), acceptor))
    return five + three if five and three else None


FLANK = 20
CLUSTER_LINK = 25


def _within(a, b, tolerance):
    return max(abs(x - y) for x, y in zip(a, b)) <= tolerance


def snap_targets(reads, genome, settings):
    """{(locus, placement): (target spellings, target support, own support)}.

    `reads` are sequence-supported read audits. A placement's support is the
    number of distinct molecules with a selected path placed there.
    """
    tolerance = settings.correction_tolerance
    support, arms = {}, {}
    for read in reads:
        for path in read.selected:
            for kind, arm_index, _, left, right in path_junctions(path):
                if kind != "fusion":
                    continue
                locus = junction_locus_key(kind, left, right)
                placement = (left.exit_position, right.entry_position)
                support.setdefault(locus, {}).setdefault(placement, set()).add(read.read_id)
                arms.setdefault(locus, (left, right))
    targets = {}
    for locus, placements in support.items():
        left, right = arms[locus]
        # placements linked by steps of at most CLUSTER_LINK bases; each cluster
        # gets its own window (an unannotated locus key spans whole chromosomes).
        # The link is wider than the tolerance so that spellings of one RNA a
        # few bases apart pool even with no molecule between them; where a
        # molecule may move to is still bounded by the tolerance.
        parent = {p: p for p in placements}

        def root(p):
            while parent[p] != p:
                parent[p] = parent[parent[p]]
                p = parent[p]
            return p

        ordered = sorted(placements)
        for i, p in enumerate(ordered):
            for q in ordered[i + 1:]:
                if q[0] - p[0] > CLUSTER_LINK:
                    break
                if _within(p, q, CLUSTER_LINK):
                    parent[root(q)] = root(p)
        clusters = {}
        for p in placements:
            clusters.setdefault(root(p), []).append(p)
        classes = {}
        for cluster in clusters.values():
            window = (min(p[0] for p in cluster), max(p[0] for p in cluster),
                      min(p[1] for p in cluster), max(p[1] for p in cluster))
            keys = {placement: _local_rna(genome, left, right, placement, window) for placement in cluster}
            if any(rna is None for rna in keys.values()):
                # which placements are the same RNA cannot be told: nobody in this cluster moves
                continue
            for placement, rna in keys.items():
                classes.setdefault((root(placement), rna), []).append(placement)
        pooled = {key: set().union(*(placements[p] for p in members)) for key, members in classes.items()}
        # the decision belongs to the RNA, not to how one read's alignment spelled
        # it: another class is within reach only if every spelling of this one
        # has one of its spellings within the tolerance, and one target is
        # chosen for the whole class
        for key, own_members in classes.items():
            own = len(pooled[key])
            nearby = []
            for other, members in classes.items():
                if other == key:
                    continue
                reach = {p: tuple(sorted(m for m in members if _within(m, p, tolerance))) for p in own_members}
                if all(reach.values()):
                    distance = min(sum(abs(a - b) for a, b in zip(m, p)) for p in own_members for m in reach[p])
                    nearby.append((len(pooled[other]), distance, tuple(sorted(members)), reach))
            if not nearby:
                continue
            nearby.sort(key=lambda item: (-item[0], item[1], item[2]))
            count, _, _, reach = nearby[0]
            if count >= max(settings.cohort_snap_min_support,
                            math.floor(own * settings.cohort_snap_min_ratio) + 1):
                for placement in own_members:
                    targets[(locus, placement)] = (reach[placement], count, own)
    return targets


def snap_fusion_breakpoints(analysis, evidence, genome):
    """Apply `snap_targets` to every supported molecule; rebuild the chains."""
    settings = analysis.settings
    supported = [read for read in analysis.reads if read.status == "supported_path"]
    targets = snap_targets(supported, genome, settings)
    if not targets:
        return analysis
    molecules = {molecule.read_id: molecule.sequence for molecule in evidence.molecules}
    reads = []
    for read in analysis.reads:
        if read.status != "supported_path" or not any(
                (locus, placement) in targets for path in read.selected for _, locus, placement in _edges(path)):
            reads.append(read)
            continue
        query = molecules[read.read_id]
        audits, selected, derived = [], [], []
        moved_sources = set()
        for index, source in enumerate(read.selected):
            paths = [(source, None)]
            for arm_index, locus, placement in list(_edges(source)):
                if (locus, placement) not in targets:
                    continue
                spellings, target_support, own = targets[(locus, placement)]
                audit = dict(alternative_index=index, kind="fusion", arm_index=arm_index, placement=placement,
                             target=list(spellings), reason="dominant_placement",
                             target_support=target_support, placement_support=own)
                if len(paths) * len(spellings) > settings.max_paths:
                    # spellings multiply across the edges of one molecule: stay inside the path limit
                    audits.append(dict(audit, status="kept", reason="path_limit", refusals=["path_limit"]))
                    continue
                accepted, refusals = [], []
                for path, _ in paths:
                    before = revalidate(path, query, genome, settings, read.coverage_domain)
                    for target in spellings:
                        try:
                            candidate = _move(path, arm_index, target)
                        except ValueError:
                            refusals.append("overlaps_exon")
                            continue
                        # spellings of one RNA can anchor differently: each is validated on its own
                        check = revalidate(candidate, query, genome, settings, read.coverage_domain)
                        if check.status != "validated":
                            refusals.append("moved_path_not_validated")
                            continue
                        allowance = sum(4 + 4 * abs(a - b) for a, b in zip(target, placement) if a != b)
                        if before.score is None or check.score is None or before.score - check.score > allowance:
                            refusals.append("moved_path_costs_more_than_the_shift")
                            continue
                        accepted.append((candidate, check))
                if not accepted:
                    audits.append(dict(audit, status="kept", reason=sorted(set(refusals))[0] if refusals
                                       else "no_spelling", refusals=sorted(set(refusals))))
                    continue
                paths = accepted
                audits.append(dict(audit, status="snapped", refusals=sorted(set(refusals))))
            # what each snapped edge ended with, after the later edges of the same path
            for audit in audits:
                if audit["alternative_index"] == index and audit["status"] == "snapped":
                    arm = audit["arm_index"]
                    audit["spellings_kept"] = sorted({(p.arms[arm].exit_position, p.arms[arm + 1].entry_position)
                                                      for p, _ in paths})
            selected.extend(path for path, _ in paths)
            if paths[0][1] is not None:
                moved_sources.add(coordinate_key(source))
                quality = min((item.min_mapping_quality for item in read.evaluated
                               if _geometry(item.proposed) == _geometry(source)), default=0)
                derived.extend(EvaluatedPath(source, path, None, check, quality, origin="cohort_snap")
                               for path, check in paths)
        unique = {}
        for path in selected:
            unique.setdefault(_geometry(path), path)
        selected = tuple(unique.values())
        moved = any(audit["status"] == "snapped" for audit in audits)
        if len({coordinate_key(path) for path in selected}) > 1:
            reason = "coordinate_ambiguity"
        elif moved:
            reason = "cohort_snapped"
        else:
            reason = read.reason
        # signal audits describe the paths before the snap: keep them, but not as
        # evidence about the paths the snap put in their place
        # (matched by coordinates: the signal stage's alternative_index numbers
        # the paths before it, and it may have moved or added paths since)
        # every coordinate one source path took during the signal stage: its own,
        # and those of the paths the signal stage made from it
        took = {}
        for audit in read.signal:
            key = (audit.get("alternative_index"), tuple(audit.get("path_coordinates") or ()))
            took.setdefault(key, {key[1]})
            if audit.get("result_path_coordinates"):
                took[key].add(tuple(audit["result_path_coordinates"]))

        def superseded(audit):
            key = (audit.get("alternative_index"), tuple(audit.get("path_coordinates") or ()))
            return bool(took.get(key, set()) & moved_sources)

        signal = tuple(dict(audit, retained_alternative=False, superseded_by="cohort_snap")
                       if superseded(audit) else audit for audit in read.signal)
        reads.append(replace(read, selected=selected, reason=reason, evaluated=read.evaluated + tuple(derived),
                             cohort_snap=tuple(audits), signal=signal))
    by_read = {read.read_id: read for read in reads}
    chains = finalize_chains([read.selected[0] for read in reads if read.status == "supported_path"],
                             by_read, settings)
    return replace(analysis, reads=tuple(reads), chains=chains)
