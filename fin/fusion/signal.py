"""Fusion-local eventalign validation using assembly's summed Gaussian NLL.

An artificial coordinate axis allows the existing exon/event projection and
differing-junction windows to represent arbitrary chromosome/strand arms.
These transient candidates never enter assembly discovery, scoring or EM.

Which coordinates the signal may compare is the junction rule. Under the
default, `splice_site`, a junction is spliced RNA, so its candidates are the
positions an intron can have: annotated splice sites and canonical motifs,
the same restriction assembly applies to its candidates. The signal chooses
among those positions or moves a junction onto an annotated one; it never
removes a molecule's vote, and it never puts a junction at a position that is
neither. Where no candidate is a splice site (a breakpoint inside an exon),
the sequence placement stands. `veto` is the earlier rule, kept for
comparison: any position within the correction tolerance competes, and a
signal win for any other position discards the molecule's path.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import math

from fin.candidates.canonical import MOTIFS_EXTENDED
from fin.candidates.dataclasses import IntronChain, TranscriptCandidate
from fin.fusion.analysis import finalize_chains
from fin.fusion.chains import coordinate_key
from fin.fusion.correction import annotated_splice_sites, path_junctions
from fin.fusion.junctions import evaluate_junction, fusion_motif, move_junction
from fin.fusion.validation import stitched_template, validate_stitched_path


@dataclass(frozen=True)
class FusionSignalSettings:
    pore: str = "rna002"
    use_gpu: bool = False
    flank: int = 8
    min_margin: float = 1.0
    min_events: int = 3
    max_hypotheses: int = 128
    junction_rule: str = "splice_site"

    def validate(self):
        if (not self.pore or min(self.flank, self.min_events, self.max_hypotheses) < 1
                or not math.isfinite(self.min_margin) or self.min_margin <= 0
                or self.junction_rule not in JUNCTION_RULES):
            raise ValueError("invalid fusion signal settings")


JUNCTION_RULES = ("splice_site", "veto")


class SpliceSites:
    """Is a junction placement a splice site: annotated, or a canonical motif."""

    def __init__(self, genome, transcripts=()):
        self.genome = genome
        self.donors, self.acceptors, self.introns = annotated_splice_sites(transcripts)

    def annotated(self, kind, left, right, positions):
        positions = tuple(positions)
        if kind == "intron":
            return any(positions in self.introns.get((left.chrom, left.strand, gene), ())
                       for gene in set(left.gene_ids) & set(right.gene_ids))
        return (any(positions[0] in self.donors.get((left.chrom, left.strand, gene), ()) for gene in left.gene_ids)
                and any(positions[1] in self.acceptors.get((right.chrom, right.strand, gene), ())
                        for gene in right.gene_ids))

    def canonical(self, left, right, positions):
        return fusion_motif(self.genome, left, right, tuple(positions)) in MOTIFS_EXTENDED


def splice_site_plan(ordered, kind, left, right, sites):
    """What the signal may do at one junction under the splice-site rule.

    `ordered` holds the sequence placement first, then its alternatives.
    Returns (action, reason, positions, annotated):
      abstain  no_splice_site_nearby    no candidate is a splice site: the
                                         sequence placement stands
      abstain  only_splice_site         the placement is the only one
      abstain  placement_not_splice_site the placement is not a splice site and
                                         none nearby is annotated: a motif
                                         alone does not move a junction
      correct  annotated_site           the placement is not a splice site and
                                         exactly one annotated site is nearby
      score    -                         the signal compares `positions`
                                         (splice sites, placement first when it
                                         is one; annotated sites only when it
                                         is not)
    """
    baseline = tuple(ordered[0])
    annotated = {tuple(p) for p in ordered if sites.annotated(kind, left, right, p)}
    valid = [tuple(p) for p in ordered if tuple(p) in annotated or sites.canonical(left, right, p)]
    if not valid:
        return "abstain", "no_splice_site_nearby", (), annotated
    if baseline in valid:
        if len(valid) == 1:
            return "abstain", "only_splice_site", (), annotated
        return "score", None, tuple(valid), annotated
    pool = tuple(p for p in valid if p in annotated)
    if not pool:
        return "abstain", "placement_not_splice_site", (), annotated
    if len(pool) == 1:
        return "correct", "annotated_site", pool, annotated
    return "score", None, pool, annotated


def splice_site_outcome(baseline, positions, annotated, result):
    """Turn a signal contrast over splice sites into (status, reason, move_to).

    A signal win never removes a path. Against an annotated placement an
    unannotated winner is only recorded; a placement that is not annotated
    moves to an annotated winner; two annotated, or two unannotated, sites
    both stay, as coordinate alternatives of one molecule.
    """
    if result["status"] == "abstain":
        return "abstain", result["reason"], None
    winner = tuple(positions[int(result["winner"].split("_")[1])])
    if winner == tuple(baseline):
        return "supported", "summed_llr_contrast", None
    baseline_annotated, winner_annotated = tuple(baseline) in annotated, winner in annotated
    if tuple(baseline) not in positions or (winner_annotated and not baseline_annotated):
        return "corrected", "signal_chose_annotated_site", winner
    if baseline_annotated and not winner_annotated:
        return "abstain", "annotated_site_kept", None
    return "alternative", "alternative_splice_site", winner


def _apply_moves(path, moves):
    """Move junctions of `path`; a move that would overlap an exon is skipped."""
    applied = []
    for kind, arm_index, block_index, position in moves:
        junction = next(j for j in path_junctions(path) if j[:3] == (kind, arm_index, block_index))
        try:
            path = _move_path(path, junction, position)
        except ValueError:
            applied.append(False)
            continue
        applied.append(True)
    return path, applied


def virtual_candidates(paths, genome):
    """Map each ordered arm to a fixed, disjoint forward-coordinate interval."""
    if not paths or not paths[0].arms:
        raise ValueError("signal contrast needs nonempty paths")
    shape = tuple((arm.chrom, arm.strand, len(arm.blocks)) for arm in paths[0].arms)
    if any(tuple((arm.chrom, arm.strand, len(arm.blocks)) for arm in path.arms) != shape for path in paths):
        raise ValueError("signal contrast requires identical arm topology")
    axes = []
    offset = 0
    for arm_index in range(len(shape)):
        blocks = [block for path in paths for block in path.arms[arm_index].blocks]
        low = min(block.reference_start for block in blocks)
        high = max(block.reference_end for block in blocks)
        axes.append((low, high, offset))
        offset += high - low + 128
    candidates = []
    for index, path in enumerate(paths):
        exons = []
        for arm, (low, high, offset) in zip(path.arms, axes):
            for block in arm.blocks:
                exons.append((offset + block.reference_start - low, offset + block.reference_end - low)
                             if arm.strand == "+" else
                             (offset + high - block.reference_end, offset + high - block.reference_start))
        if any(previous[1] >= following[0] for previous, following in zip(exons, exons[1:])):
            raise ValueError("invalid virtual exon order")
        sequence, _ = stitched_template(path, genome)
        if not sequence or len(sequence) != sum(end - start for start, end in exons):
            raise ValueError("invalid signal transcript sequence")
        candidates.append(TranscriptCandidate(
            f"hypothesis_{index}", IntronChain(tuple((previous[1], following[0])
                                                     for previous, following in zip(exons, exons[1:]))),
            exons[-1][1], sequence, "fusion_signal", {path.read_id}, "fusion_virtual", "+",
            exons[0][0], exons[-1][1],
        ))
    return tuple(candidates)


class KrillFusionBackend:
    """Own backend state and per-label offsets, with no assembly cache writes."""

    def __init__(self, signal_path, settings):
        self.signal_path = str(signal_path)
        self.settings = settings
        self._session = None
        self._read_id = None
        self._records = {}

    def __call__(self, read_id, query, candidates):
        import krill
        import mappy
        from fin.scoring.krill_aligner import KrillSession, krill_thread_count
        from fin.scoring.mappy_score import score_hit

        if self._read_id != read_id:
            self._read_id, self._records = read_id, {}
        if all(candidate.sequence in self._records for candidate in candidates):
            return [dict(self._records[candidate.sequence], variant_label=candidate.candidate_id)
                    for candidate in candidates]
        if self._session is None or self._session.aligner is None:
            # the session repeats a call on the CPU when the GPU fails under it
            self._session = KrillSession(
                krill, self.settings.pore, self.settings.use_gpu,
                hmm_confidence=False, num_thread=krill_thread_count(),
            )
        if self._session.aligner is None:
            raise RuntimeError("krill aligner unavailable")
        variants, starts = {}, {}
        for candidate in candidates:
            aligner = mappy.Aligner(seq=candidate.sequence, preset="map-ont", best_n=32)
            if aligner is None:
                raise RuntimeError("signal template index unavailable")
            hits = []
            for hit in aligner.map(query):
                hits.append(hit)
                if len(hits) >= 32:
                    raise RuntimeError("signal template mapping limit")
            scored = [(score_hit(hit), hit) for hit in hits if hit.strand == 1 and hit.cigar
                      and (hit.q_en - hit.q_st) >= 0.9 * len(query)]
            scored = [(score, hit) for score, hit in scored if score is not None]
            if not scored:
                raise RuntimeError("signal template lacks complete query alignment")
            best = max(score for score, _ in scored)
            offsets = {(hit.r_st, hit.r_en) for score, hit in scored if score == best}
            if len(offsets) != 1:
                raise RuntimeError("ambiguous signal template alignment")
            start, end = offsets.pop()
            variants[candidate.candidate_id] = candidate.sequence[start:end]
            starts[candidate.candidate_id] = start
        output = self._session.align_reads_variants(
            self.signal_path, {read_id: variants},
            num_thread=krill_thread_count(), start={read_id: starts},
        )
        records = output.get(read_id, ())
        by_label = {record.get("variant_label"): record for record in records}
        if len(by_label) == len(records) and set(by_label) == set(variants):
            for candidate in candidates:
                self._records[candidate.sequence] = by_label[candidate.candidate_id]
        return records


def score_signal_contrast(candidates, records, settings):
    """All hypotheses must cover every differing junction with finite events."""
    import numpy as np
    from fin.scoring.m2_junction_nll import (
        _mean_nll_in_window, _zrecords, diff_junction_windows, tx2genome_array,
    )

    windows = diff_junction_windows(list(candidates), flank=settings.flank)
    audit = dict(status="abstain", reason="no_differing_junction", scores=[], windows=windows,
                 metric="summed_llr", window_coordinate_system="virtual_forward_arm_axis")
    if not windows:
        return audit
    labels = [record.get("variant_label") for record in records]
    if len(labels) != len(set(labels)) or set(labels) != {candidate.candidate_id for candidate in candidates}:
        return dict(audit, reason="incomplete_or_duplicate_signal_hypotheses")
    by_label = dict(zip(labels, records))
    variable = [index for index in range(len(candidates[0].intron_chain.introns))
                if len({candidate.intron_chain.introns[index] for candidate in candidates}) > 1]
    for candidate in candidates:
        record = by_label[candidate.candidate_id]
        if record.get("status", -1) != 0:
            return dict(audit, reason="eventalign_failed_hypothesis")
        zscores, deviations = _zrecords(record)
        positions = tx2genome_array(candidate, np.asarray(record["position"], dtype=np.int64))
        finite = np.isfinite(zscores) & np.isfinite(deviations) & (positions >= 0)
        covered = positions[finite]
        for index in variable:
            donors, acceptors = zip(*(other.intron_chain.introns[index] for other in candidates))
            left = (min(donors) - settings.flank, min(donors))
            right = (max(acceptors), max(acceptors) + settings.flank)
            if not np.any(covered <= left[0]) or not np.any(covered >= right[1]):
                return dict(audit, reason="insufficient_shared_flank_events")
            for start, end in (left, right):
                if np.count_nonzero((covered >= start) & (covered < end)) < settings.min_events:
                    return dict(audit, reason="insufficient_shared_flank_events")
        score, count = _mean_nll_in_window(record, candidate, windows, reduce="sum")
        if count < settings.min_events or not math.isfinite(score):
            return dict(audit, reason="insufficient_finite_events")
        audit["scores"].append(dict(label=candidate.candidate_id, summed_nll=score, events=count))
    ranked = sorted(audit["scores"], key=lambda item: (item["summed_nll"], item["label"]))
    margin = ranked[1]["summed_nll"] - ranked[0]["summed_nll"]
    winner = ranked[0]["label"]
    if margin < settings.min_margin:
        return dict(audit, reason="signal_tie", margin=margin)
    status = "supported" if winner == candidates[0].candidate_id else "conflict"
    return dict(audit, status=status, reason="summed_llr_contrast", winner=winner, margin=margin)


def _splice_site_selection(read, audits, query, genome, settings):
    """Apply the splice-site rule's moves to a read's paths; no path is removed.

    A `corrected` audit moves the junction of its own source path; an
    `alternative` audit adds a copy of that (corrected) path with the junction
    at the other splice site. Every moved path is validated again as a whole
    transcript against the read and must stay competitive with the read's best
    sequence-validated path (within `settings.min_score_margin`, as for the
    sequence selection); a move that fails either is withdrawn and the audit
    says why. Returns (selected, reason, evaluated derivations of moved paths).
    Audits are updated in place.
    """
    from fin.fusion.analysis import EvaluatedPath, _geometry

    for audit in audits:
        audit["retained_alternative"] = True
    moves = {}
    for audit in audits:
        if audit["status"] in ("corrected", "alternative"):
            move = (audit["kind"], audit["arm_index"], audit["block_index"], tuple(audit["move_to"]))
            moves.setdefault(audit["alternative_index"], []).append((audit, move))
    if not moves:
        return read.selected, read.reason, ()

    def validate(path):
        return validate_stitched_path(path, query, genome, min_anchor=settings.junction_anchor,
                                      min_identity=settings.min_identity, min_coverage=settings.min_read_coverage,
                                      max_hits=settings.max_hits, domain=read.coverage_domain)

    def mapping_quality(path):
        wanted = _geometry(path)
        values = [item.min_mapping_quality for item in read.evaluated if _geometry(item.proposed) == wanted]
        return min(values) if values else 0

    sources = [validate(path) for path in read.selected]
    scores = [v.score for v in sources if v.status == "validated" and v.score is not None]
    scores += [item.validation.score for item in read.evaluated
               if item.validation.status == "validated" and item.validation.score is not None]
    best = max(scores) if scores else None

    def acceptable(path):
        validation = validate(path)
        if validation.status != "validated" or validation.score is None:
            return validation, "moved_path_not_validated"
        # competitive exactly as in the sequence selection: equal to the best,
        # or less than the margin behind it
        if best is None or (validation.score != best and best - validation.score >= settings.min_score_margin):
            return validation, "moved_path_not_competitive"
        return validation, None

    selected, derived = [], []
    for index, source in enumerate(read.selected):
        path, validation = source, None
        applied = []
        for audit, move in moves.get(index, ()):
            if audit["status"] != "corrected":
                continue
            moved, (done,) = _apply_moves(path, [move])
            if not done:
                audit.update(status="abstain", reason="correction_overlaps_exon")
                continue
            check, failure = acceptable(moved)
            if failure:
                audit.update(status="abstain", reason=failure, moved_validation_reason=check.reason,
                             moved_validation_score=check.score)
                continue
            path, validation = moved, check
            applied.append(audit)
        for audit in applied:
            audit["result_path_coordinates"] = coordinate_key(path)
        selected.append(path)
        if applied:
            derived.append(EvaluatedPath(source, path, None, validation, mapping_quality(source),
                                         origin="signal_stage_move"))
        for audit, move in moves.get(index, ()):
            if audit["status"] != "alternative":
                continue
            moved, (done,) = _apply_moves(path, [move])
            if not done:
                audit.update(status="abstain", reason="alternative_overlaps_exon")
                continue
            check, failure = acceptable(moved)
            if failure:
                audit.update(status="abstain", reason=failure, moved_validation_reason=check.reason,
                             moved_validation_score=check.score)
                continue
            audit["result_path_coordinates"] = coordinate_key(moved)
            selected.append(moved)
            derived.append(EvaluatedPath(source, moved, None, check, mapping_quality(source),
                                         origin="signal_stage_move"))
    unique = {}
    for path in selected:
        unique.setdefault(_geometry(path), path)          # paths differing only in their ends both stay
    selected = tuple(unique.values())
    corrected = [audit for audit in audits if audit["status"] == "corrected"]
    if len({coordinate_key(path) for path in selected}) > 1:
        reason = "coordinate_ambiguity"
    elif corrected:
        # moved onto an annotated site: by the annotation alone, or because the signal chose it
        reason = ("splice_site_corrected" if all(audit["reason"] == "annotated_site" for audit in corrected)
                  else "signal_resolved_coordinates")
    else:
        reason = read.reason
    return selected, reason, tuple(derived)


def _move_path(path, junction, positions):
    kind, arm_index, _, left, right = junction
    left, right = move_junction(left, right, positions)
    arms = list(path.arms)
    if kind == "intron":
        arms[arm_index] = replace(arms[arm_index], blocks=left.blocks + right.blocks)
    else:
        arms[arm_index], arms[arm_index + 1] = left, right
    return replace(path, arms=tuple(arms))


def validate_fusion_signal(analysis, evidence, genome, signal_path, settings=None, *, backend=None,
                           annotation_transcripts=()):
    """Check the junction coordinates of sequence-selected paths with the signal.

    Unlike assembly's AS-tie gate, this tests junction coordinate alternatives
    around a sequence-supported fusion. It reuses the scorer, not that gate.
    Signal never promotes an unvalidated sequence path or breaks identical-
    transcript microhomology ties. What a signal win does depends on
    `settings.junction_rule` (module docstring): under `splice_site` it
    chooses among splice sites and never removes a vote; under `veto` it
    removes the path. `annotation_transcripts` supplies the annotated sites.
    """
    settings = settings or FusionSignalSettings()
    settings.validate()
    sites = SpliceSites(genome, annotation_transcripts)
    splice_rule = settings.junction_rule == "splice_site"
    backend = backend if backend is not None else KrillFusionBackend(signal_path, settings)
    molecules = {molecule.read_id: molecule for molecule in evidence.molecules}
    reads = []
    for read in analysis.reads:
        audits = []
        used = 0
        if read.status != "supported_path":
            reads.append(read)
            continue
        for alternative_index, path in enumerate(read.selected):
            for junction in path_junctions(path):
                kind, arm_index, block_index, left, right = junction
                audit = dict(alternative_index=alternative_index, kind=kind, arm_index=arm_index,
                             block_index=block_index, path_coordinates=coordinate_key(path),
                             status="abstain", reason="no_alternative")
                positions = {(left.exit_position, right.entry_position)}
                for correction in read.corrections:
                    if tuple((arm.chrom, arm.strand, len(arm.blocks)) for arm in correction.observed.arms) != tuple(
                            (arm.chrom, arm.strand, len(arm.blocks)) for arm in path.arms):
                        continue
                    for item in correction.junctions:
                        if (item.kind, item.arm_index, item.block_index) == (kind, arm_index, block_index):
                            positions.update(contrast.positions for contrast in item.decision.contrasts
                                             if contrast.alignment.status == "scored")
                decision = evaluate_junction(
                    molecules[read.read_id].sequence, left, right, genome,
                    tolerance=analysis.settings.correction_tolerance, flank=analysis.settings.junction_flank,
                    min_anchor=analysis.settings.junction_anchor, min_identity=analysis.settings.min_identity,
                    internal_intron=kind == "intron", max_candidates=analysis.settings.max_junction_candidates,
                )
                if decision.reason in {"candidate_limit", "incomparable_hypotheses", "invalid_query_window",
                                       "invalid_observed_template", "no_anchored_hypothesis", "baseline_not_anchored"}:
                    audits.append(dict(audit, reason="sequence_nomination_" + decision.reason))
                    continue
                positions.update(contrast.positions for contrast in decision.contrasts
                                 if contrast.alignment.status == "scored")
                baseline = left.exit_position, right.entry_position
                ordered = [baseline] + sorted(positions - {baseline})
                audit["positions"] = ordered
                hypotheses = ordered
                if splice_rule:
                    action, why, compared, annotated = splice_site_plan(ordered, kind, left, right, sites)
                    audit["annotated_positions"] = sorted(annotated)
                    if action == "abstain":
                        audits.append(dict(audit, reason=why))
                        continue
                    if action == "correct":
                        audits.append(dict(audit, status="corrected", reason=why, move_to=compared[0]))
                        continue
                    hypotheses = list(compared)
                    audit["compared_positions"] = hypotheses
                used += len(hypotheses)
                if used > settings.max_hypotheses:
                    audits.append(dict(audit, reason="signal_hypothesis_limit"))
                    continue
                if len(hypotheses) < 2:
                    audits.append(audit)
                    continue
                try:
                    candidates = virtual_candidates([_move_path(path, junction, position) for position in hypotheses],
                                                    genome)
                    if len({candidate.sequence for candidate in candidates}) != len(candidates):
                        audits.append(dict(audit, reason="identical_transcript_alternatives"))
                        continue
                    records = backend(read.read_id, molecules[read.read_id].sequence, candidates)
                    result = score_signal_contrast(candidates, records, settings)
                    audit.update(result)
                    audit["effective_gpu"] = getattr(backend, "gpu", None)
                    if splice_rule:
                        status, why, move = splice_site_outcome(baseline, hypotheses, annotated, result)
                        audit.update(contrast_status=result["status"], status=status, reason=why)
                        if move is not None:
                            audit["move_to"] = move
                except Exception as error:
                    audit.update(reason="signal_backend_or_record_error", error=f"{type(error).__name__}: {error}")
                audits.append(audit)
        if used > settings.max_hypotheses:
            audits = [dict(audit, status="abstain", reason="signal_hypothesis_limit") for audit in audits]
        if splice_rule:
            selected, reason, derived = _splice_site_selection(
                read, audits, molecules[read.read_id].sequence, genome, analysis.settings)
            # the assembly annotations describe the SOURCE paths, by their own coordinates
            reads.append(replace(read, signal=tuple(audits), selected=selected, reason=reason,
                                 evaluated=read.evaluated + derived,
                                 assembly_junctions=tuple(dict(audit, retained_alternative=True,
                                                               describes="source_path")
                                                          for audit in read.assembly_junctions)))
            continue
        rejected = {audit["alternative_index"] for audit in audits if audit["status"] == "conflict"}
        selected = tuple(path for index, path in enumerate(read.selected) if index not in rejected)
        audits = [dict(audit, retained_alternative=audit["alternative_index"] not in rejected) for audit in audits]
        reason = read.reason
        if not selected:
            reason = "signal_junction_conflict"
        elif rejected:
            reason = "signal_resolved_coordinates" if len({coordinate_key(path) for path in selected}) == 1 else "coordinate_ambiguity"
        reads.append(replace(read, signal=tuple(audits), selected=selected,
                             status=read.status if selected else "unresolved", reason=reason,
                             assembly_junctions=tuple(dict(audit, retained_alternative=audit["alternative_index"] not in rejected)
                                                      for audit in read.assembly_junctions)))
    by_read = {read.read_id: read for read in reads}
    chains = finalize_chains([read.selected[0] for read in reads if read.status == "supported_path"],
                             by_read, analysis.settings)
    # under the splice-site rule a junction counts as scored only if the signal
    # was compared; a move onto the one annotated site asked nothing of it
    statuses = [("abstain" if splice_rule and audit.get("contrast_status") not in ("supported", "conflict")
                 else audit["status"]) for read in reads for audit in read.signal]
    status = ("no_applicable_reads" if not statuses else "abstained" if set(statuses) == {"abstain"}
              else "scored" if "abstain" not in statuses else "partially_scored")
    return replace(analysis, reads=tuple(reads), chains=chains, signal_status=status)
