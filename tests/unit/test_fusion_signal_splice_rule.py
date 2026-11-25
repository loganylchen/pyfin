"""The splice-site rule: the signal chooses among splice sites and never discards a molecule.

Found on the whole K562 library: under the earlier veto rule the signal took
the BCR-ABL1 positive control away. Four of its five molecules lost their vote
because a position 2-3 bases off the annotated BCR exon 14 / ABL1 exon 2
boundary scored lower. Three of those positions are not splice sites at all
(the BCR side would need GT where the genome has CA); the fourth is the second
AG of an annotated CAG|AAG tandem acceptor, a real alternative that should
stay beside the first rather than replace or discard it. A fusion junction in
RNA is spliced, so its candidates are the positions an intron can have, as in
assembly; the tests below place motifs and annotation deliberately.
"""

from dataclasses import replace
import random
from types import SimpleNamespace

import pytest

from fin.fusion.alignment import JunctionAlignment
from fin.fusion.analysis import FusionAnalysis, FusionReadAudit, FusionSettings, finalize_chains
from fin.fusion.annotation import AnnotatedReadPath, FusionArm
from fin.fusion.correction import PathCorrection, PathJunction, path_junctions
from fin.fusion.junctions import JunctionContrast, JunctionDecision
from fin.fusion.records import AlignmentBlock
from fin.fusion import signal as fusion_signal
from fin.fusion.signal import (
    FusionSignalSettings, SpliceSites, _apply_moves, _move_path, splice_site_plan, validate_fusion_signal,
)
from fin.fusion.validation import TranscriptValidation, stitched_template, validate_stitched_path

BASE = (500, 200)          # the sequence placement of the A>B fusion junction


@pytest.fixture(autouse=True)
def moves_validate(monkeypatch):
    """The decision-table tests below test the rule, not the read: every moved
    path validates with the same score as the source. The tests that exercise
    the whole-transcript validation of a move restore the real validator."""
    monkeypatch.setattr(fusion_signal, "validate_stitched_path",
                        lambda *args, **kwargs: TranscriptValidation("validated", "whole_transcript_anchored", 100.0))


def _genome(donors=(), acceptors=()):
    """Random A/B/C with no canonical motif at A[499..506] / B[194..203] unless placed."""
    generator = random.Random(11)
    genome = {chrom: list(generator.choices("ACGT", k=1200)) for chrom in "ABC"}
    for index in range(496, 510):
        genome["A"][index] = "C"
    for index in range(190, 206):
        genome["B"][index] = "C"
    for position, bases in donors:          # donor bases follow the exon end
        genome["A"][position:position + 2] = bases
    for position, bases in acceptors:       # acceptor bases precede the exon start
        genome["B"][position - 2:position] = bases
    return {chrom: "".join(bases) for chrom, bases in genome.items()}


def _path():
    arms = []
    query = 0
    for chrom, intervals in (("A", [(200, 500)]), ("B", [(200, 350), (500, 650)]), ("C", [(200, 500)])):
        blocks = []
        for start, end in intervals:
            blocks.append(AlignmentBlock(start, end, query, query + end - start, end - start))
            query += end - start
        arms.append(FusionArm(chrom, "+", tuple(blocks), (chrom,)))
    return AnnotatedReadPath("read", tuple(arms), "interchromosomal_candidate", "resolved")


def _transcript(gene, *exons):
    return SimpleNamespace(transcript_id=f"{gene}{exons}", gene_id=gene, chrom=gene, strand="+", exons=exons)


ANNOTATION = (_transcript("A", (200, 500)), _transcript("B", (200, 350), (500, 650)), _transcript("C", (200, 500)))


def _analysis(genome, alternatives, *, intron_alternatives=()):
    """One supported molecule whose A>B junction has `alternatives` beside BASE."""
    path = _path()
    junctions = []
    for kind, arm, block, others in (("fusion", 0, 0, alternatives), ("intron", 1, 0, intron_alternatives)):
        if not others:
            continue
        junction = next(j for j in path_junctions(path) if j[:3] == (kind, arm, block))
        selected = junction[3].exit_position, junction[4].entry_position
        contrasts = tuple(JunctionContrast(positions, JunctionAlignment("scored", 0.0, "test"), "", ())
                          for positions in (selected,) + tuple(others))
        junctions.append(PathJunction(kind, arm, block, JunctionDecision(
            selected, selected, "retained", "test", 0, 0, contrasts, 10)))
    correction = PathCorrection(path, path, "retained", "test", tuple(junctions))
    read = FusionReadAudit("read", "supported_path", "whole_chain_validated", selected=(path,), corrections=(correction,))
    settings = FusionSettings(min_support=1, correction_tolerance=0)
    analysis = FusionAnalysis(finalize_chains([path], {"read": read}, settings), (read,), {}, settings, "provided")
    evidence = SimpleNamespace(molecules=(SimpleNamespace(read_id="read", sequence=stitched_template(path, genome)[0]),))
    return analysis, evidence


def _record(candidate, deviation):
    size = len(candidate.sequence)
    return dict(variant_label=candidate.candidate_id, status=0, position=list(range(size)),
                reference_kmer=["AAAAA"] * size, model_kmer=["AAAAA"] * size,
                event_level_mean=[deviation] * size, model_mean=[0.0] * size, model_stdv=[1.0] * size)


def _prefers(genome, positions, kind="fusion", arm=0, block=0):
    """A backend under which the template with the junction at `positions` fits best."""
    path = _path()
    junction = next(j for j in path_junctions(path) if j[:3] == (kind, arm, block))
    want = stitched_template(_move_path(path, junction, positions), genome)[0]
    calls = []

    def backend(read, query, candidates):
        calls.append(tuple(candidate.sequence == want for candidate in candidates))
        return [_record(candidate, 0 if candidate.sequence == want else 2) for candidate in candidates]

    return backend, calls


def _never(*args):
    pytest.fail("the signal must not be asked")


def _fusion_audit(result):
    return next(audit for audit in result.reads[0].signal if audit["kind"] == "fusion")


def _audit(result, kind, arm):
    return next(audit for audit in result.reads[0].signal if (audit["kind"], audit["arm_index"]) == (kind, arm))


def _exit(read, alternative=0):
    return read.selected[alternative].arms[0].exit_position


# ------------------------------------------------------------------ what may compete
def test_a_signal_win_for_a_position_that_is_no_splice_site_does_not_remove_the_molecule():
    # BCR-ABL1 in miniature: the placement is GT...AG, the alternative is neither
    genome = _genome(donors=[(500, "GT")], acceptors=[(200, "AG")])
    analysis, evidence = _analysis(genome, [(503, 200)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never)
    audit = _fusion_audit(result)
    assert (audit["status"], audit["reason"]) == ("abstain", "only_splice_site")
    assert result.reads[0].status == "supported_path" and _exit(result.reads[0]) == 500
    assert result.chains[0].full_support_read_ids == ("read",)


def test_the_veto_rule_would_have_discarded_that_molecule():
    genome = _genome(donors=[(500, "GT")], acceptors=[(200, "AG")])
    analysis, evidence = _analysis(genome, [(503, 200)])
    backend, _ = _prefers(genome, (503, 200))
    result = validate_fusion_signal(analysis, evidence, genome, "unused",
                                    FusionSignalSettings(junction_rule="veto"), backend=backend)
    assert result.reads[0].reason == "signal_junction_conflict" and not result.chains


def test_with_no_splice_site_nearby_the_sequence_placement_stands():
    # a breakpoint inside an exon: nothing is a splice site, the signal is not asked
    genome = _genome()
    analysis, evidence = _analysis(genome, [(503, 200)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never)
    assert _fusion_audit(result)["reason"] == "no_splice_site_nearby"
    assert _exit(result.reads[0]) == 500 and result.chains == analysis.chains


# ------------------------------------------------------------------ what a signal win does
def test_two_annotated_sites_both_stay_as_coordinate_alternatives():
    # a tandem site (NAGNAG-like): both are real splice choices, neither is discarded
    genome = _genome(donors=[(500, "GT"), (503, "GT")], acceptors=[(200, "AG")])
    annotation = ANNOTATION + (_transcript("A", (200, 503)),)
    analysis, evidence = _analysis(genome, [(503, 200)])
    backend, calls = _prefers(genome, (503, 200))
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=backend,
                                    annotation_transcripts=annotation)
    audit = _fusion_audit(result)
    assert (audit["status"], audit["reason"], tuple(audit["move_to"])) == ("alternative", "alternative_splice_site",
                                                                          (503, 200))
    assert calls == [(False, True)]
    read = result.reads[0]
    assert read.status == "supported_path" and read.reason == "coordinate_ambiguity"
    assert [_exit(read, index) for index in range(len(read.selected))] == [500, 503]
    assert result.chains[0].coordinate_status == "unresolved_sequence_alternatives"
    assert result.chains[0].full_support_read_ids == ("read",)


def test_an_unannotated_winner_never_replaces_an_annotated_placement():
    genome = _genome(donors=[(500, "GT"), (503, "GT")], acceptors=[(200, "AG")])
    analysis, evidence = _analysis(genome, [(503, 200)])
    backend, calls = _prefers(genome, (503, 200))
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=backend,
                                    annotation_transcripts=ANNOTATION)
    audit = _fusion_audit(result)
    assert (audit["status"], audit["reason"], audit["contrast_status"]) == ("abstain", "annotated_site_kept", "conflict")
    assert calls and _exit(result.reads[0]) == 500 and len(result.reads[0].selected) == 1
    assert result.reads[0].reason == "whole_chain_validated"


def test_a_placement_moves_onto_an_annotated_site_the_signal_prefers():
    genome = _genome(donors=[(500, "GT"), (503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])
    backend, _ = _prefers(genome, (503, 200))
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=backend,
                                    annotation_transcripts=annotation)
    audit = _fusion_audit(result)
    assert (audit["status"], audit["reason"]) == ("corrected", "signal_chose_annotated_site")
    read = result.reads[0]
    assert read.status == "supported_path" and _exit(read) == 503 and len(read.selected) == 1
    assert read.reason == "signal_resolved_coordinates"
    assert result.chains[0].coordinate_status == "signal_resolved"
    assert analysis.reads[0].selected[0].arms[0].exit_position == 500       # the input is not mutated


def test_the_placement_is_supported_when_the_signal_prefers_it():
    genome = _genome(donors=[(500, "GT"), (503, "GT")], acceptors=[(200, "AG")])
    analysis, evidence = _analysis(genome, [(503, 200)])
    backend, _ = _prefers(genome, BASE)
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=backend)
    assert (_fusion_audit(result)["status"], _exit(result.reads[0])) == ("supported", 500)


def test_a_placement_that_is_no_splice_site_moves_onto_the_one_annotated_site_without_the_signal():
    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never,
                                    annotation_transcripts=annotation)
    audit = _fusion_audit(result)
    assert (audit["status"], audit["reason"]) == ("corrected", "annotated_site")
    assert _exit(result.reads[0]) == 503
    assert result.reads[0].reason == "splice_site_corrected"
    assert result.chains[0].coordinate_status == "splice_site_resolved"


def test_a_motif_alone_does_not_move_a_placement():
    # the placement is no splice site and the alternative is only a motif: a
    # breakpoint inside an exon can sit next to GT..AG by chance
    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    analysis, evidence = _analysis(genome, [(503, 200)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never)
    assert _fusion_audit(result)["reason"] == "placement_not_splice_site"
    assert _exit(result.reads[0]) == 500


def test_among_several_annotated_sites_for_a_placement_that_is_none_the_signal_chooses():
    genome = _genome(donors=[(502, "GT"), (497, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 502)), _transcript("A", (200, 497))) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(497, 200), (502, 200)])
    backend, calls = _prefers(genome, (502, 200))
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=backend,
                                    annotation_transcripts=annotation)
    audit = _fusion_audit(result)
    assert audit["compared_positions"] == [(497, 200), (502, 200)]           # the placement is not a candidate
    assert (audit["status"], audit["reason"]) == ("corrected", "signal_chose_annotated_site")
    assert calls == [(False, True)] and _exit(result.reads[0]) == 502


def test_an_internal_intron_follows_the_same_rule():
    # B's intron is annotated at (350, 500); the placement (352, 500) is no splice site
    genome = _genome(donors=[(500, "GT")], acceptors=[(200, "AG")])
    genome = dict(genome, B=genome["B"][:350] + "CCCC" + genome["B"][354:498] + "CC" + genome["B"][500:])
    path = _path()
    arm = path.arms[1]
    moved = replace(arm, blocks=(replace(arm.blocks[0], reference_end=352),) + arm.blocks[1:])
    sites = SpliceSites(genome, ANNOTATION)
    junction = next(j for j in path_junctions(replace(path, arms=(path.arms[0], moved, path.arms[2])))
                    if j[0] == "intron")
    plan = splice_site_plan([(352, 500), (350, 500)], "intron", junction[3], junction[4], sites)
    assert plan[:3] == ("correct", "annotated_site", ((350, 500),))


def test_identical_templates_at_two_annotated_sites_never_resolve():
    genome = _genome(donors=[(500, "GT"), (501, "GT")], acceptors=[(200, "AG"), (201, "AG")])
    genome = dict(genome, A=genome["A"][:500] + genome["B"][200] + genome["A"][501:])
    annotation = (_transcript("A", (200, 500)), _transcript("A", (200, 501)),
                  _transcript("B", (200, 350), (500, 650)), _transcript("B", (201, 350), (500, 650)), ANNOTATION[2])
    analysis, evidence = _analysis(genome, [(501, 201)])
    sites = SpliceSites(genome, annotation)
    junction = next(path_junctions(_path()))
    assert sites.annotated("fusion", junction[3], junction[4], (501, 201))
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never,
                                    annotation_transcripts=annotation)
    assert _fusion_audit(result)["reason"] == "identical_transcript_alternatives"
    assert _exit(result.reads[0]) == 500 and len(result.reads[0].selected) == 1


def test_the_hypothesis_limit_withdraws_every_move():
    genome = _genome(donors=[(500, "GT"), (503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", FusionSignalSettings(max_hypotheses=1),
                                    backend=_never, annotation_transcripts=annotation)
    assert all(audit["reason"] == "signal_hypothesis_limit" for audit in result.reads[0].signal)
    assert _exit(result.reads[0]) == 500 and result.reads[0].reason == "whole_chain_validated"


def test_a_backend_failure_keeps_the_sequence_placement():
    genome = _genome(donors=[(500, "GT"), (503, "GT")], acceptors=[(200, "AG")])

    def fail(*args):
        raise ImportError("krill unavailable")

    analysis, evidence = _analysis(genome, [(503, 200)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=fail)
    assert _fusion_audit(result)["reason"] == "signal_backend_or_record_error"
    assert result.chains == analysis.chains


def test_a_move_that_would_overlap_an_exon_is_withdrawn_and_said_so(monkeypatch):
    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])

    def overlapping(*args):
        raise ValueError("junction edit overlaps another exon")

    monkeypatch.setattr(fusion_signal, "_move_path", overlapping)
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never,
                                    annotation_transcripts=annotation)
    audit = _fusion_audit(result)
    assert (audit["status"], audit["reason"]) == ("abstain", "correction_overlaps_exon")
    assert _exit(result.reads[0]) == 500 and result.reads[0].reason == "whole_chain_validated"


def test_moves_on_two_junctions_of_one_path_both_apply():
    path = _path()
    moved, applied = _apply_moves(path, [("fusion", 0, 0, (503, 200)), ("intron", 1, 0, (352, 500))])
    assert applied == [True, True]
    assert moved.arms[0].exit_position == 503 and moved.arms[1].blocks[0].reference_end == 352
    assert moved.arms[1].entry_position == 200 and path.arms[0].exit_position == 500


def test_the_default_rule_is_splice_site_and_an_unknown_rule_is_refused():
    assert FusionSignalSettings().junction_rule == "splice_site"
    with pytest.raises(ValueError):
        FusionSignalSettings(junction_rule="nearest").validate()


def test_the_fusion_table_says_when_the_signal_moved_a_junction(tmp_path):
    import csv

    from fin.fusion.output import write_fusion_outputs

    genome = _genome(donors=[(500, "GT"), (503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])
    backend, _ = _prefers(genome, (503, 200))
    moved = validate_fusion_signal(analysis, evidence, genome, "unused", backend=backend,
                                   annotation_transcripts=annotation)
    snapped = validate_fusion_signal(analysis, evidence, _genome(donors=[(503, "GT")], acceptors=[(200, "AG")]),
                                     "unused", backend=_never, annotation_transcripts=annotation)
    statuses = []
    for name, result in (("moved", moved), ("snapped", snapped)):
        write_fusion_outputs(result, genome, tmp_path / name)
        with (tmp_path / name / "fusions.tsv").open() as handle:
            statuses.append(next(csv.DictReader(handle, delimiter="\t"))["signal_status"])
    # the snap onto the only annotated site asked no signal: it is not reported as a signal result
    assert statuses == ["signal_moved_coordinates", "sequence_only_signal_abstained"]


# ------------------------------------------------------------------ a move must still fit the read
def _real_validator(monkeypatch):
    monkeypatch.setattr(fusion_signal, "validate_stitched_path", validate_stitched_path)


def test_a_move_the_read_sequence_contradicts_is_withdrawn(monkeypatch):
    # the read carries the placement's sequence; the annotated site 3 bases on
    # costs a 3-base indel (score -10), more than the selection margin of 6
    _real_validator(monkeypatch)
    genome = _genome(donors=[(500, "GT"), (503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])
    backend, _ = _prefers(genome, (503, 200))
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=backend,
                                    annotation_transcripts=annotation)
    audit = _fusion_audit(result)
    assert (audit["status"], audit["reason"]) == ("abstain", "moved_path_not_competitive")
    assert _exit(result.reads[0]) == 500 and result.reads[0].reason == "whole_chain_validated"
    assert result.reads[0].evaluated == analysis.reads[0].evaluated


def test_a_move_the_read_sequence_allows_is_kept_with_its_own_validation(monkeypatch):
    _real_validator(monkeypatch)
    genome = _genome(donors=[(500, "GT"), (503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, _ = _analysis(genome, [(503, 200)])
    target = _move_path(_path(), next(path_junctions(_path())), (503, 200))
    evidence = SimpleNamespace(molecules=(SimpleNamespace(read_id="read",
                                                          sequence=stitched_template(target, genome)[0]),))
    backend, _ = _prefers(genome, (503, 200))
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=backend,
                                    annotation_transcripts=annotation)
    read = result.reads[0]
    assert _fusion_audit(result)["status"] == "corrected" and _exit(read) == 503
    derivation = read.evaluated[-1]
    assert derivation.origin == "signal_stage_move" and derivation.proposed == read.selected[0]
    assert derivation.observed == analysis.reads[0].selected[0]
    assert derivation.validation.status == "validated"
    from fin.fusion.chains import coordinate_key
    assert _fusion_audit(result)["result_path_coordinates"] == coordinate_key(read.selected[0])


def test_combined_moves_are_validated_one_at_a_time(monkeypatch):
    # each move alone fits the read, the two together do not: the second is withdrawn
    def validator(path, *args, **kwargs):
        both = path.arms[0].exit_position == 503 and path.arms[1].blocks[0].reference_end == 352
        return TranscriptValidation("rejected" if both else "validated",
                                    "missing_junction_anchor" if both else "whole_transcript_anchored", 100.0)

    monkeypatch.setattr(fusion_signal, "validate_stitched_path", validator)
    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)), _transcript("B", (200, 352), (500, 650)), ANNOTATION[2])
    analysis, evidence = _analysis(genome, [(503, 200)], intron_alternatives=[(352, 500)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never,
                                    annotation_transcripts=annotation)
    fusion, intron = _audit(result, "fusion", 0), _audit(result, "intron", 1)
    assert (fusion["status"], intron["status"], intron["reason"]) == ("corrected", "abstain",
                                                                      "moved_path_not_validated")
    path = result.reads[0].selected[0]
    assert path.arms[0].exit_position == 503 and path.arms[1].blocks[0].reference_end == 350


def test_a_correction_and_an_alternative_on_one_path_both_apply():
    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    genome = dict(genome, B=genome["B"][:353] + "GT" + genome["B"][355:])
    annotation = (_transcript("A", (200, 503)), ANNOTATION[1], _transcript("B", (200, 353), (500, 650)), ANNOTATION[2])
    analysis, evidence = _analysis(genome, [(503, 200)], intron_alternatives=[(353, 500)])
    backend, _ = _prefers(genome, (353, 500), kind="intron", arm=1)
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=backend,
                                    annotation_transcripts=annotation)
    fusion, intron = _audit(result, "fusion", 0), _audit(result, "intron", 1)
    assert (fusion["status"], intron["status"]) == ("corrected", "alternative")
    paths = result.reads[0].selected
    assert [p.arms[0].exit_position for p in paths] == [503, 503]
    assert [p.arms[1].blocks[0].reference_end for p in paths] == [350, 353]
    assert result.reads[0].reason == "coordinate_ambiguity"


def test_paths_differing_only_in_their_ends_both_stay():
    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])
    path = analysis.reads[0].selected[0]
    shorter = replace(path, arms=(replace(path.arms[0], blocks=(replace(path.arms[0].blocks[0], reference_start=210,
                                                                       query_start=10),)),) + path.arms[1:])
    analysis = replace(analysis, reads=(replace(analysis.reads[0], selected=(path, shorter)),))
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never,
                                    annotation_transcripts=annotation)
    paths = result.reads[0].selected
    assert len(paths) == 2 and {p.arms[0].blocks[0].reference_start for p in paths} == {200, 210}
    assert all(p.arms[0].exit_position == 503 for p in paths)
    # and a read whose every audit abstains keeps both untouched
    unchanged = validate_fusion_signal(analysis, evidence, _genome(), "unused", backend=_never)
    assert unchanged.reads[0].selected == (path, shorter)


def test_a_move_onto_the_one_annotated_site_is_not_reported_as_signal_scoring():
    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never,
                                    annotation_transcripts=annotation)
    assert _fusion_audit(result)["status"] == "corrected" and result.signal_status == "abstained"


def test_the_hypothesis_limit_withdraws_a_move_staged_before_it():
    # the fusion edge is snapped without the signal; the intron then needs two
    # hypotheses, which overflows a limit of one: the whole read abstains
    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    genome = dict(genome, B=genome["B"][:353] + "GT" + genome["B"][355:498] + "AG" + genome["B"][500:])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)], intron_alternatives=[(353, 500)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", FusionSignalSettings(max_hypotheses=1),
                                    backend=_never, annotation_transcripts=annotation)
    assert all(a["reason"] == "signal_hypothesis_limit" for a in result.reads[0].signal)
    assert _audit(result, "fusion", 0)["status"] == "abstain"
    assert _exit(result.reads[0]) == 500 and result.reads[0].selected == analysis.reads[0].selected


def test_a_moved_path_reaches_the_models_and_the_junction_evidence_with_its_lineage(tmp_path):
    import json

    from fin.fusion.junction_evidence import write_junction_evidence
    from fin.fusion.transcript_models import TranscriptIndex, build_fused_transcript_models

    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never,
                                    annotation_transcripts=annotation)
    models, _ = build_fused_transcript_models(result, TranscriptIndex.from_transcripts(annotation), genome)
    assert len(models) == 1 and models[0].arms[0].exons[-1][1] == 503
    write_junction_evidence(result, models, tmp_path, breakpoint_tolerance=6)
    rows = [json.loads(line) for line in (tmp_path / "fusion_junction_evidence.jsonl").read_text().splitlines()]
    witnesses = [row for row in rows if row.get("record") == "edge_witness"]
    assert witnesses and all(row["lineage_status"] == "established" for row in witnesses)
    assert {p["correction_status"] for row in witnesses for p in row["correction_provenance"]} == {"signal_stage_move"}


def test_a_move_tied_with_the_best_path_stays_even_with_no_margin():
    # min_score_margin=0 keeps equal-best paths in the sequence selection; a move must too
    genome = _genome(donors=[(503, "GT")], acceptors=[(200, "AG")])
    annotation = (_transcript("A", (200, 503)),) + ANNOTATION[1:]
    analysis, evidence = _analysis(genome, [(503, 200)])
    analysis = replace(analysis, settings=replace(analysis.settings, min_score_margin=0.0))
    result = validate_fusion_signal(analysis, evidence, genome, "unused", backend=_never,
                                    annotation_transcripts=annotation)
    assert _fusion_audit(result)["status"] == "corrected" and _exit(result.reads[0]) == 503
