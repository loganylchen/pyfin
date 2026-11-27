"""Cohort snap: a fusion breakpoint moves to the placement the other molecules agree on.

Found on MCF7: RPS6KB1>VMP1 is one rearrangement, yet its 166 molecules sat on
32 placements, 85 of them within 3 bases of the commonest with a DIFFERENT
sequence -- the junction lies beside a run of five A and a run of G, and a read
that gains or loses one base there is aligned with the junction moved. Assembly
corrects that error for ordinary junctions by snapping to a stronger local mode
of read support; these tests hold the fusion version to the same rule.
"""

from dataclasses import replace
import json
import random
from types import SimpleNamespace

import pytest

from fin.fusion import cohort_snap
from fin.fusion.analysis import FusionAnalysis, FusionReadAudit, FusionSettings, finalize_chains
from fin.fusion.annotation import AnnotatedReadPath, FusionArm
from fin.fusion.records import AlignmentBlock
from fin.fusion.validation import TranscriptValidation, stitched_template, validate_stitched_path


def _genome(**edits):
    generator = random.Random(5)
    genome = {chrom: "".join(generator.choices("ACGT", k=1200)) for chrom in "ABC"}
    for chrom, (position, base) in edits.items():
        genome[chrom] = genome[chrom][:position] + base + genome[chrom][position + 1:]
    return genome


def _path(read_id, placement, partner="B"):
    donor, acceptor = placement
    a = FusionArm("A", "+", (AlignmentBlock(200, donor, 0, donor - 200, donor - 200),), ("A",))
    b = FusionArm(partner, "+", (AlignmentBlock(acceptor, 450, donor - 200, donor - 200 + 450 - acceptor,
                                                450 - acceptor),), (partner,))
    return AnnotatedReadPath(read_id, (a, b), "interchromosomal_candidate", "resolved")


def _analysis(genome, placements, partner="B", min_support=1, **settings):
    """One supported molecule per (read id, placement); each read's sequence is its own template."""
    reads, molecules = [], []
    for read_id, placement in placements:
        path = _path(read_id, placement, partner if not isinstance(placement, tuple) or len(placement) == 2 else partner)
        reads.append(FusionReadAudit(read_id, "supported_path", "whole_chain_validated", selected=(path,)))
        molecules.append(SimpleNamespace(read_id=read_id, sequence=stitched_template(path, genome)[0]))
    fusion = FusionSettings(min_support=min_support, **settings)
    by_read = {read.read_id: read for read in reads}
    analysis = FusionAnalysis(finalize_chains([r.selected[0] for r in reads], by_read, fusion),
                              tuple(reads), {}, fusion, "provided")
    return analysis, SimpleNamespace(molecules=tuple(molecules))


@pytest.fixture
def equal_scores(monkeypatch):
    """Every path validates with one score: the rule, not the read, is under test."""
    monkeypatch.setattr(cohort_snap, "revalidate",
                        lambda *args, **kwargs: TranscriptValidation("validated", "whole_transcript_anchored", 100.0))


def _read(result, read_id):
    return next(read for read in result.reads if read.read_id == read_id)


def _donors(read):
    return sorted(path.arms[0].exit_position for path in read.selected)


# ------------------------------------------------------------------ the support rule
def test_a_minority_placement_moves_to_the_dominant_one(equal_scores):
    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200)),
                                            ("x", (502, 200))])
    result = cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome)
    moved = _read(result, "x")
    assert _donors(moved) == [500] and moved.reason == "cohort_snapped"
    (audit,) = moved.cohort_snap
    assert (audit["status"], audit["target"], audit["target_support"], audit["placement_support"]) == (
        "snapped", [(500, 200)], 3, 1)
    assert audit["spellings_kept"] == [(500, 200)]
    assert all(not _read(result, r).cohort_snap for r in ("m1", "m2", "m3"))
    (chain,) = result.chains
    assert sorted(chain.full_support_read_ids) == ["m1", "m2", "m3", "x"]
    assert chain.coordinate_status == "cohort_resolved"
    assert analysis.reads[3].selected[0].arms[0].exit_position == 502          # the input is not mutated


@pytest.mark.parametrize("dominant,moves", [(2, False), (3, True)])
def test_the_target_needs_more_than_twice_the_molecules_as_in_assembly(equal_scores, dominant, moves):
    genome = _genome()
    reads = [(f"m{i}", (500, 200)) for i in range(dominant)] + [("x", (502, 200))]
    analysis, evidence = _analysis(genome, reads)
    result = cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome)
    assert _donors(_read(result, "x")) == ([500] if moves else [502])


def test_two_against_two_nothing_moves(equal_scores):
    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)),
                                            ("x1", (502, 200)), ("x2", (502, 200))])
    assert cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome) is analysis


def test_beyond_the_tolerance_nothing_moves(equal_scores):
    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200)),
                                            ("x", (504, 200))])
    assert cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome) is analysis


def test_another_fusion_edge_is_not_a_cohort(equal_scores):
    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200))])
    other, other_evidence = _analysis(genome, [("x", (502, 200))], partner="C")
    analysis = replace(analysis, reads=analysis.reads + other.reads)
    evidence = SimpleNamespace(molecules=evidence.molecules + other_evidence.molecules)
    assert cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome) is analysis


# ------------------------------------------------------------------ one RNA, several spellings
def test_identical_spellings_pool_their_molecules_and_nobody_moves_between_them(equal_scores):
    # A[500] == B[200]: (500, 200) and (501, 201) are the same RNA
    base = _genome()
    genome = _genome(A=(500, base["B"][200]))
    analysis, evidence = _analysis(genome, [("s1", (500, 200)), ("s2", (500, 200)), ("t1", (501, 201)),
                                            ("t2", (501, 201)), ("x", (503, 200))])
    assert stitched_template(_path("p", (500, 200)), genome) [0] == stitched_template(_path("p", (501, 201)), genome)[0]
    result = cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome)
    moved = _read(result, "x")
    # four pooled molecules beat one; the moved molecule takes both spellings, like the others' RNA
    assert _donors(moved) == [500, 501] and moved.reason == "coordinate_ambiguity"
    assert moved.cohort_snap[0]["target"] == [(500, 200), (501, 201)]
    assert moved.cohort_snap[0]["target_support"] == 4
    for read_id in ("s1", "s2", "t1", "t2"):
        assert not _read(result, read_id).cohort_snap


# ------------------------------------------------------------------ the read must still fit
def test_a_move_that_no_longer_validates_is_withdrawn(monkeypatch):
    def validator(path, *args, **kwargs):
        moved = path.arms[0].exit_position == 500 and path.arms[0].blocks[0].query_end == 302
        return TranscriptValidation("rejected" if moved else "validated", "missing_junction_anchor", 100.0)

    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200)),
                                            ("x", (502, 200))])
    monkeypatch.setattr(cohort_snap, "revalidate", validator)
    result = cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome)
    moved = _read(result, "x")
    assert _donors(moved) == [502] and moved.reason == "whole_chain_validated"
    assert (moved.cohort_snap[0]["status"], moved.cohort_snap[0]["reason"]) == ("kept", "moved_path_not_validated")


@pytest.mark.parametrize("moved_score,snaps", [(88.0, True), (87.0, False)])
def test_a_move_may_cost_the_read_what_the_shift_costs_and_no_more(monkeypatch, moved_score, snaps):
    # a 2-base shift costs at most 4 + 4*2 = 12 in the validation score
    def validator(path, *args, **kwargs):
        moved = path.arms[0].exit_position == 500 and path.arms[0].blocks[0].query_end == 302
        return TranscriptValidation("validated", "whole_transcript_anchored", moved_score if moved else 100.0)

    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200)),
                                            ("x", (502, 200))])
    monkeypatch.setattr(cohort_snap, "revalidate", validator)
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    assert _donors(moved) == ([500] if snaps else [502])
    if not snaps:
        assert moved.cohort_snap[0]["reason"] == "moved_path_costs_more_than_the_shift"


def test_with_the_real_validator_a_read_with_two_extra_bases_is_snapped():
    # the read is its own template, two bases longer at the junction than the
    # cohort's: moving it costs exactly that 2-base indel and nothing else
    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200)),
                                            ("x", (502, 200))])
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    audit = moved.cohort_snap[0]
    assert audit["status"] == "snapped", audit
    before = validate_stitched_path(analysis.reads[3].selected[0], evidence.molecules[3].sequence, genome)
    after = validate_stitched_path(moved.selected[0], evidence.molecules[3].sequence, genome)
    # the read keeps two bases the template no longer has: a 2-base insertion
    # (4 + 2*2) and two matches fewer (2*2) -- the allowance for a 2-base move
    assert after.status == "validated" and before.score - after.score == 12
    assert moved.evaluated[0].validation == after


# ------------------------------------------------------------------ lineage and outputs
def test_a_snapped_path_carries_its_derivation_into_the_outputs(equal_scores, tmp_path):
    from fin.fusion.output import write_fusion_outputs

    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200)),
                                            ("x", (502, 200))])
    result = cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome)
    moved = _read(result, "x")
    (derivation,) = moved.evaluated
    assert derivation.origin == "cohort_snap" and derivation.proposed == moved.selected[0]
    assert derivation.observed == analysis.reads[3].selected[0]
    write_fusion_outputs(result, genome, tmp_path)
    rows = {r["read_id"]: r for r in map(json.loads, (tmp_path / "fusion_reads.jsonl").read_text().splitlines())}
    assert rows["x"]["cohort_snap"][0]["status"] == "snapped" and rows["x"]["evaluated"][0]["origin"] == "cohort_snap"
    assert "cohort_snap" not in rows["m1"]                     # unchanged molecules keep the earlier record


@pytest.mark.parametrize("settings", [dict(cohort_snap_min_support=0), dict(cohort_snap_min_ratio=-1.0)])
def test_invalid_cohort_snap_settings_are_refused(settings):
    with pytest.raises(ValueError):
        FusionSettings(**settings).validate()


def test_a_run_of_equivalent_spellings_is_one_class_whatever_the_order(equal_scores):
    # Codex's case: (500,200) .. (507,207) all give one RNA; tolerance 3 links
    # them through their neighbours. A greedy partition made two classes and
    # moved (503,203) between them; nobody may move.
    base = _genome()
    a = list(base["A"])
    for offset in range(1, 8):          # A[500 .. 506] == B[200 .. 206]: shifting both sides changes nothing
        a[499 + offset] = base["B"][199 + offset]
    genome = dict(base, A="".join(a))
    reads = ([(f"a{i}", (500, 200)) for i in range(4)] + [("x", (503, 203))]
             + [(f"p{d}{i}", (d, d - 300)) for d in (504, 505, 506, 507) for i in range(3)])
    analysis, evidence = _analysis(genome, reads)
    templates = {stitched_template(_path("p", (d, d - 300)), genome)[0] for d in range(500, 508)}
    assert len(templates) == 1
    assert cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome) is analysis


@pytest.mark.parametrize("first, moves", [(496, False), (497, True)])
def test_whether_an_rna_moves_does_not_depend_on_how_it_was_spelled(equal_scores, first, moves):
    # MCF7 RPS6KB1>VMP1: one RNA spelled (699,765) and (700,766), the dominant
    # placement (703,767). Only (700,766) is within the tolerance; a per-spelling
    # rule moved the molecules written there and left the others, so one RNA
    # ended on two models. Here the RNA is spelled (first, first-300) and the
    # next placement; the dominant one is (500,200). It moves as a whole or not at all.
    base = _genome()
    genome = _genome(A=(first, base["B"][first - 300]))
    own = [("x", (first, first - 300)), ("y", (first + 1, first - 299))]
    assert len({stitched_template(_path(r, p), genome)[0] for r, p in own}) == 1
    analysis, evidence = _analysis(genome, own + [(f"t{i}", (500, 200)) for i in range(6)])
    result = cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome)
    for read_id, placement in own:
        assert _donors(_read(result, read_id)) == ([500] if moves else [placement[0]])


def test_every_spelling_is_validated_on_its_own(monkeypatch):
    # Codex's case: two spellings of the target RNA, one of which no longer anchors
    def validator(path, *args, **kwargs):
        bad = path.arms[0].exit_position == 501 and path.arms[0].blocks[0].query_end == 303
        return TranscriptValidation("rejected" if bad else "validated", "missing_junction_anchor", 100.0)

    base = _genome()
    genome = _genome(A=(500, base["B"][200]))
    analysis, evidence = _analysis(genome, [("s1", (500, 200)), ("s2", (500, 200)), ("t1", (501, 201)),
                                            ("t2", (501, 201)), ("x", (503, 200))])
    monkeypatch.setattr(cohort_snap, "revalidate", validator)
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    assert _donors(moved) == [500] and moved.reason == "cohort_snapped"
    audit = moved.cohort_snap[0]
    assert audit["spellings_kept"] == [(500, 200)] and audit["refusals"] == ["moved_path_not_validated"]
    assert [d.proposed.arms[0].exit_position for d in moved.evaluated] == [500]


def test_only_spellings_within_the_tolerance_are_emitted(equal_scores):
    # the target RNA is spelled (500,200) and (504,204); x at (501,200) may reach only the first
    base = _genome()
    a = list(base["A"])
    for offset in range(1, 5):
        a[499 + offset] = base["B"][199 + offset]
    genome = dict(base, A="".join(a))
    analysis, evidence = _analysis(genome, [("s1", (500, 200)), ("s2", (500, 200)), ("t1", (504, 204)),
                                            ("t2", (504, 204)), ("x", (501, 200))])
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    assert moved.cohort_snap[0]["target"] == [(500, 200)] and _donors(moved) == [500]


def test_signal_audits_of_a_snapped_path_are_marked_superseded(equal_scores):
    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200)),
                                            ("x", (502, 200))])
    from fin.fusion.chains import coordinate_key

    x = analysis.reads[3]
    audit = dict(alternative_index=0, kind="fusion", arm_index=0, block_index=0, status="supported",
                 path_coordinates=coordinate_key(x.selected[0]), retained_alternative=True)
    other = dict(audit, path_coordinates=(1, 2))
    analysis = replace(analysis, reads=analysis.reads[:3] + (replace(x, signal=(audit, other)),))
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    first, second = moved.signal
    assert (first["retained_alternative"], first["superseded_by"]) == (False, "cohort_snap")
    assert second == other


def test_both_edges_of_a_three_arm_path_snap(equal_scores):
    genome = _genome()

    def three(read_id, first, second):
        d1, a1 = first
        d2, a2 = second
        a = FusionArm("A", "+", (AlignmentBlock(200, d1, 0, d1 - 200, d1 - 200),), ("A",))
        q = d1 - 200
        b = FusionArm("B", "+", (AlignmentBlock(a1, d2, q, q + d2 - a1, d2 - a1),), ("B",))
        q += d2 - a1
        c = FusionArm("C", "+", (AlignmentBlock(a2, 450, q, q + 450 - a2, 450 - a2),), ("C",))
        return AnnotatedReadPath(read_id, (a, b, c), "interchromosomal_candidate", "resolved")

    paths = [three(f"m{i}", (500, 200), (400, 300)) for i in range(3)] + [three("x", (502, 200), (400, 302))]
    reads = tuple(FusionReadAudit(p.read_id, "supported_path", "whole_chain_validated", selected=(p,)) for p in paths)
    fusion = FusionSettings(min_support=1)
    analysis = FusionAnalysis(finalize_chains([r.selected[0] for r in reads], {r.read_id: r for r in reads}, fusion),
                              reads, {}, fusion, "provided")
    evidence = SimpleNamespace(molecules=tuple(SimpleNamespace(read_id=p.read_id, sequence=stitched_template(p, genome)[0])
                                               for p in paths))
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    path = moved.selected[0]
    assert (path.arms[0].exit_position, path.arms[2].entry_position) == (500, 300)
    assert [a["status"] for a in moved.cohort_snap] == ["snapped", "snapped"]
    assert len(moved.evaluated) == 1 and moved.evaluated[0].proposed == path


def test_a_read_with_two_alternatives_ends_at_the_cohort_placement(equal_scores):
    # x already offered the cohort's placement beside its own: after the snap one path remains
    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200)),
                                            ("x", (502, 200))])
    x = analysis.reads[3]
    analysis = replace(analysis, reads=analysis.reads[:3] + (
        replace(x, selected=(x.selected[0], _path("x", (500, 200))), reason="coordinate_ambiguity"),))
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    # the moved path keeps the read's own query coordinates, so it is a second
    # geometry at the one placement; nothing is left at 502
    assert _donors(moved) == [500, 500] and moved.reason == "cohort_snapped"


def test_spellings_of_one_rna_pool_even_with_no_molecule_between_them(equal_scores):
    # (500,200) and (505,205) are one RNA, two molecules each, and nothing within
    # 3 bases links them; x at (500,203) is another RNA. Pooled, 4 > 2 x 1 moves x;
    # counted apart, 2 would not.
    base = _genome()
    a = list(base["A"])
    for offset in range(1, 6):
        a[499 + offset] = base["B"][199 + offset]
    genome = dict(base, A="".join(a))
    analysis, evidence = _analysis(genome, [("s1", (500, 200)), ("s2", (500, 200)), ("t1", (505, 205)),
                                            ("t2", (505, 205)), ("x", (500, 203))])
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    audit = moved.cohort_snap[0]
    assert (audit["status"], audit["target_support"], audit["target"]) == ("snapped", 4, [(500, 200)])


def test_spellings_that_would_exceed_the_path_limit_are_not_expanded(equal_scores):
    base = _genome()
    genome = _genome(A=(500, base["B"][200]))
    analysis, evidence = _analysis(genome, [("s1", (500, 200)), ("s2", (500, 200)), ("t1", (501, 201)),
                                            ("t2", (501, 201)), ("x", (503, 200))], max_paths=1)
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    assert (moved.cohort_snap[0]["status"], moved.cohort_snap[0]["reason"]) == ("kept", "path_limit")
    assert _donors(moved) == [503]


def test_at_a_contig_end_two_spellings_of_one_rna_are_still_one_class(equal_scores):
    # Codex's case: the donor arm starts at coordinate 0, so the fixed anchor
    # used to run off the contig and every placement became its own class
    base = _genome()
    genome = dict(base, A=base["A"][:15] + base["B"][200] + base["A"][16:])

    def short(read_id, placement):
        donor, acceptor = placement
        a = FusionArm("A", "+", (AlignmentBlock(0, donor, 0, donor, donor),), ("A",))
        b = FusionArm("B", "+", (AlignmentBlock(acceptor, 450, donor, donor + 450 - acceptor, 450 - acceptor),), ("B",))
        return AnnotatedReadPath(read_id, (a, b), "interchromosomal_candidate", "resolved")

    # y at (18, 200) is another RNA: pooled, the two spellings (4 molecules) move it;
    # nobody moves between the two spellings themselves
    paths = [short(f"t{i}", (16, 201)) for i in range(3)] + [short("x", (15, 200)), short("y", (18, 200))]
    assert stitched_template(paths[0], genome)[0] == stitched_template(paths[3], genome)[0]
    reads = tuple(FusionReadAudit(p.read_id, "supported_path", "whole_chain_validated", selected=(p,)) for p in paths)
    fusion = FusionSettings(min_support=1)
    analysis = FusionAnalysis(finalize_chains([r.selected[0] for r in reads], {r.read_id: r for r in reads}, fusion),
                              reads, {}, fusion, "provided")
    evidence = SimpleNamespace(molecules=tuple(SimpleNamespace(read_id=p.read_id, sequence=stitched_template(p, genome)[0])
                                               for p in paths))
    result = cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome)
    assert not _read(result, "x").cohort_snap
    assert _read(result, "y").cohort_snap[0]["status"] == "snapped"
    assert _read(result, "y").cohort_snap[0]["target_support"] == 4


def test_a_cluster_with_a_placement_whose_sequence_cannot_be_read_does_not_move(equal_scores, monkeypatch):
    genome = _genome()
    analysis, evidence = _analysis(genome, [("m1", (500, 200)), ("m2", (500, 200)), ("m3", (500, 200)),
                                            ("x", (502, 200))])
    real = cohort_snap._local_rna
    monkeypatch.setattr(cohort_snap, "_local_rna",
                        lambda genome, left, right, placement, window:
                        None if placement == (502, 200) else real(genome, left, right, placement, window))
    assert cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome) is analysis


def test_spellings_kept_is_what_the_path_ended_with(monkeypatch):
    # edge 1 accepts both spellings of its target; edge 2 then rejects the branch
    # built on the second one: edge 1's audit reports only the surviving spelling
    base = _genome()
    genome = _genome(A=(500, base["B"][200]))

    def three(read_id, first, second):
        d1, a1 = first
        d2, a2 = second
        a = FusionArm("A", "+", (AlignmentBlock(200, d1, 0, d1 - 200, d1 - 200),), ("A",))
        q = d1 - 200
        b = FusionArm("B", "+", (AlignmentBlock(a1, d2, q, q + d2 - a1, d2 - a1),), ("B",))
        q += d2 - a1
        c = FusionArm("C", "+", (AlignmentBlock(a2, 450, q, q + 450 - a2, 450 - a2),), ("C",))
        return AnnotatedReadPath(read_id, (a, b, c), "interchromosomal_candidate", "resolved")

    paths = ([three(f"s{i}", (500, 200), (400, 300)) for i in range(2)]
             + [three(f"t{i}", (501, 201), (400, 300)) for i in range(2)]
             + [three("x", (503, 200), (400, 302))])

    def validator(path, *args, **kwargs):
        bad = path.arms[0].exit_position == 501 and path.arms[2].entry_position == 300 and path.read_id == "x"
        return TranscriptValidation("rejected" if bad else "validated", "missing_junction_anchor", 100.0)

    monkeypatch.setattr(cohort_snap, "revalidate", validator)
    reads = tuple(FusionReadAudit(p.read_id, "supported_path", "whole_chain_validated", selected=(p,)) for p in paths)
    fusion = FusionSettings(min_support=1)
    analysis = FusionAnalysis(finalize_chains([r.selected[0] for r in reads], {r.read_id: r for r in reads}, fusion),
                              reads, {}, fusion, "provided")
    evidence = SimpleNamespace(molecules=tuple(SimpleNamespace(read_id=p.read_id, sequence=stitched_template(p, genome)[0])
                                               for p in paths))
    moved = _read(cohort_snap.snap_fusion_breakpoints(analysis, evidence, genome), "x")
    first, second = moved.cohort_snap
    assert first["status"] == second["status"] == "snapped"
    assert first["spellings_kept"] == [(500, 200)] and [p.arms[0].exit_position for p in moved.selected] == [500]
