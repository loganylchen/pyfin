"""Model-layer invariants on hand-built analyses (no aligner).

The integration fixture covers what real mappy paths produce. These pin the
cases Codex reproduced in memory that an aligner will not conveniently emit:
one molecule holding two selected paths under one splice key, same-gene
structures with different internal exons that spell the same sequence,
collapse followed by a microhomology merge, and same-sequence distinct loci.
"""
import json

import pytest

from fin.fusion.analysis import FusionAnalysis, FusionReadAudit, FusionSettings
from fin.fusion.annotation import AnnotatedReadPath, FusionArm
from fin.fusion.chains import FusionChain
from fin.fusion.records import AlignmentBlock
from fin.fusion.transcript_models import (
    TranscriptIndex, TranscriptModel, build_fused_transcript_models, model_sequence,
)


def _arm(chrom, strand, exons, gene, query_start=0):
    """FusionArm with blocks in TRANSCRIPT order (descending on minus)."""
    ordered = list(exons) if strand == "+" else list(reversed(exons))
    blocks = []
    q = query_start
    for s, e in ordered:
        blocks.append(AlignmentBlock(s, e, q, q + (e - s), e - s))
        q += e - s
    return FusionArm(chrom, strand, tuple(blocks), (gene,) if gene else ()), q


def _path(read_id, arms):
    built = []
    q = 0
    for chrom, strand, exons, gene in arms:
        arm, q = _arm(chrom, strand, exons, gene, q)
        built.append(arm)
    return AnnotatedReadPath(read_id, tuple(built), "intergenic_fusion_candidate", "resolved")


def _analysis(molecules, supported_ids, *, min_support=2):
    """molecules: {read_id: [path, ...]}; chains built one per splice topology
    by hand: every read id listed in `supported_ids` goes into a supported
    chain, the rest into insufficient-support chains, one chain per read."""
    reads = tuple(FusionReadAudit(rid, "supported_path", "", path_count=len(paths), selected=tuple(paths))
                  for rid, paths in molecules.items())
    chains = []
    if supported_ids:
        chains.append(FusionChain("fusion_chain_supported", molecules[supported_ids[0]][0], tuple(supported_ids), (),
                                  tuple(tuple(supported_ids) for _ in range(len(molecules[supported_ids[0]][0].arms) - 1)),
                                  (), "supported_rna_fusion", "sequence_resolved",
                                  "sufficient_full_chain_support"))
    for rid in molecules:
        if rid not in supported_ids:
            chains.append(FusionChain(f"fusion_chain_{rid}", molecules[rid][0], (rid,), (),
                                      tuple((rid,) for _ in range(len(molecules[rid][0].arms) - 1)),
                                      (), "insufficient_full_chain_support", "sequence_resolved",
                                      "insufficient_full_chain_support"))
    return FusionAnalysis(tuple(chains), reads, {}, FusionSettings(min_support=min_support), "provided")


GENOME = {"A": "ACGT" * 250, "B": "TTGCA" * 200, "D": "ACGT" * 250}
INDEX = TranscriptIndex([
    TranscriptModel("A1", "A", "gA", "A", "+", ((100, 200), (300, 400))),
    TranscriptModel("B1", "B", "gB", "B", "+", ((500, 600),)),
])


def test_one_molecule_with_two_paths_under_one_splice_key_is_judged_per_path():
    # long structure supported by two molecules; S1 holds TWO selected paths
    # with the same splice key: [(250,400)] (aligned across A1's intron, so it
    # cannot fit the long model) and [(350,400)] (fits). S2 = [(350,400)].
    long_a = _path("L1", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    long_b = _path("L2", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    s1_misfit = _path("S1", [("A", "+", [(250, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    s1_fit = _path("S1", [("A", "+", [(350, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    s2 = _path("S2", [("A", "+", [(350, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    analysis = _analysis({"L1": [long_a], "L2": [long_b], "S1": [s1_misfit, s1_fit], "S2": [s2]},
                         ["L1", "L2", "S1", "S2"])
    models, collapsed = build_fused_transcript_models(analysis, INDEX, GENOME)
    # the misfit observation keeps the short structure alive as a model
    assert len(models) == 2
    by_len = {len(model_sequence(m.arms, GENOME)[0]): m for m in models}
    assert set(by_len) == {300, 250}
    assert by_len[300].unique_read_ids == ("L1", "L2")
    # S1 fits the long model through one path and the short through the other:
    # compatible with both, unique to neither. S2 likewise.
    assert "S1" not in by_len[300].unique_read_ids + by_len[250].unique_read_ids
    assert "S1" in by_len[300].compatible_read_ids and "S1" in by_len[250].compatible_read_ids
    assert collapsed == ()


def test_same_gene_structures_with_different_internal_exons_are_not_merged_on_sequence():
    # chrA is a 4-mer repeat, so exons [(20,30)] and [(60,70)] spell the same
    # sequence; X and Y differ only there. Same breakpoint, same genes.
    x1 = _path("X1", [("A", "+", [(0, 10), (20, 30), (90, 100)], "A"), ("B", "+", [(500, 600)], "B")])
    x2 = _path("X2", [("A", "+", [(0, 10), (20, 30), (90, 100)], "A"), ("B", "+", [(500, 600)], "B")])
    y1 = _path("Y1", [("A", "+", [(0, 10), (60, 70), (90, 100)], "A"), ("B", "+", [(500, 600)], "B")])
    y2 = _path("Y2", [("A", "+", [(0, 10), (60, 70), (90, 100)], "A"), ("B", "+", [(500, 600)], "B")])
    analysis = _analysis({"X1": [x1], "X2": [x2], "Y1": [y1], "Y2": [y2]}, ["X1", "X2", "Y1", "Y2"])
    models, _ = build_fused_transcript_models(analysis, INDEX, GENOME)
    assert len(models) == 2
    sequences = {model_sequence(m.arms, GENOME)[0] for m in models}
    assert len(sequences) == 1               # same sequence...
    assert {m.arms[0].exons for m in models} == {((0, 10), (20, 30), (90, 100)), ((0, 10), (60, 70), (90, 100))}
    assert all(m.coordinate_status != "unresolved_microhomology_same_sequence" for m in models)
    assert sorted(m.unique_read_ids for m in models) == [("X1", "X2"), ("Y1", "Y2")]


def test_distinct_loci_with_identical_sequence_stay_distinct_models():
    a = [_path(f"A{i}", [("A", "+", [(100, 200)], "A"), ("B", "+", [(500, 600)], "B")]) for i in range(2)]
    d = [_path(f"D{i}", [("D", "+", [(100, 200)], "D"), ("B", "+", [(500, 600)], "B")]) for i in range(2)]
    analysis = _analysis({p.read_id: [p] for p in a + d}, [p.read_id for p in a + d])
    models, _ = build_fused_transcript_models(analysis, INDEX, GENOME)
    assert len(models) == 2
    assert {m.arms[0].chrom for m in models} == {"A", "D"}
    assert all(not m.coordinate_alternatives for m in models)


def test_collapsed_audit_targets_survive_a_microhomology_merge():
    # two same-sequence placements of one junction (breakpoint 400 vs 404 on a
    # 4-mer repeat genome) are merged; a degraded molecule compatible with the
    # placement that is NOT kept as the record must point at the SURVIVING id
    p1 = [_path(f"P{i}", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")]) for i in range(2)]
    p2 = [_path(f"Q{i}", [("A", "+", [(100, 200), (300, 404)], "A"), ("B", "+", [(504, 600)], "B")]) for i in range(2)]
    deg = _path("DEG", [("A", "+", [(350, 404)], "A"), ("B", "+", [(504, 600)], "B")])
    analysis = _analysis({p.read_id: [p] for p in p1 + p2 + [deg]}, [p.read_id for p in p1 + p2])
    # a genuine microhomology: the 4 bases either side of the junction are the
    # same on both chromosomes, so both placements spell one sequence
    genome = {"A": "ACGT" * 250, "B": "ACGT" * 250}
    models, collapsed = build_fused_transcript_models(analysis, INDEX, genome)
    assert len(models) == 1
    model = models[0]
    assert model.coordinate_status == "unresolved_microhomology_same_sequence"
    assert len(model.coordinate_alternatives) == 1
    assert model.breakpoints == (("A", 400, "+", "B", 500, "+"),)     # annotation-agreeing placement is the record
    assert len(collapsed) == 1
    assert collapsed[0].read_ids == ("DEG",)
    assert collapsed[0].compatible_model_ids == (model.model_id,)
    assert "DEG" in model.unique_read_ids                               # fits the group and nothing else


def test_crossing_tss_envelope_is_resolved_after_widening():
    # observations [130,200) and [90,200): the envelope starts at 90, BEFORE
    # A1's annotated start (100); A1 must then be incompatible (the observed
    # exon is not inside the retained slice) -> no completion, never a
    # negative extension; the model still reports.
    a = _path("R1", [("A", "+", [(130, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    b = _path("R2", [("A", "+", [(90, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    for order in (["R1", "R2"], ["R2", "R1"]):
        analysis = _analysis({rid: [a if rid == "R1" else b] for rid in order}, order)
        models, _ = build_fused_transcript_models(analysis, INDEX, GENOME)
        assert len(models) == 1
        assert models[0].arms[0].exons == ((90, 200), (300, 400))
        assert models[0].arms[0].resolution.completion_exons == ()
        assert models[0].five_prime_status == "observed_boundary_5p_completeness_unknown"
        assert models[0].unique_read_ids == ("R1", "R2")


def test_minus_strand_arm_conversion_and_sequence():
    # a minus arm given in transcript order (descending) must come out with
    # ascending exons and a sequence = revcomp(exon 2) + revcomp(exon 1)
    genome = {"M": "A" * 100 + "C" * 10 + "A" * 90 + "G" * 10 + "A" * 790, "B": "T" * 1000}
    index = TranscriptIndex([TranscriptModel("M1", "M", "gM", "M", "-", ((100, 110), (200, 210))),
                             TranscriptModel("B1", "B", "gB", "B", "+", ((500, 600),))])
    paths = [_path(f"m{i}", [("M", "-", [(100, 110), (200, 210)], "M"), ("B", "+", [(500, 600)], "B")]) for i in range(2)]
    analysis = _analysis({p.read_id: [p] for p in paths}, [p.read_id for p in paths])
    models, _ = build_fused_transcript_models(analysis, index, genome)
    assert models[0].arms[0].exons == ((100, 110), (200, 210))
    seq, rows = model_sequence(models[0].arms, genome)
    assert seq[:20] == "C" * 10 + "G" * 10          # revcomp(G*10) then revcomp(C*10)
    assert [(r[4], r[5]) for r in rows[:2]] == [(200, 210), (100, 110)]
    assert models[0].arms[0].resolution.match_class == "arm_fsm"
    assert models[0].arms[0].resolution.breakpoint_exon_ranks == (("M1", 2),)
    assert models[0].breakpoints == (("M", 100, "-", "B", 500, "+"),)


def test_unavailable_annotated_completion_sequence_fails_the_writer(tmp_path):
    # the completion extends the first arm to A1's start [100,200); a genome
    # that stops short of it makes the OBSERVED sequence available but the
    # annotated completion unavailable -- that must raise, not vanish
    from fin.fusion.transcript_output import write_transcript_outputs

    paths = [_path(f"r{i}", [("A", "+", [(150, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")]) for i in range(2)]
    analysis = _analysis({p.read_id: [p] for p in paths}, [p.read_id for p in paths])
    models, collapsed = build_fused_transcript_models(analysis, INDEX, GENOME)
    assert models[0].five_prime_status == "annotated_extension_available"

    class Genome(dict):
        pass

    # observed slices resolve, the completion's [100,150) does not
    genome = Genome({"A": GENOME["A"], "B": GENOME["B"]})
    original_slice = __import__("fin.fusion.transcript_models", fromlist=["_slice"])._slice

    def failing(genome_, chrom, start, end):
        if chrom == "A" and start < 150:
            return ""
        return original_slice(genome_, chrom, start, end)

    import fin.fusion.transcript_models as module
    module_slice = module._slice
    module._slice = failing
    try:
        with pytest.raises(ValueError, match="annotated completion sequence is unavailable"):
            write_transcript_outputs(models, collapsed, genome, tmp_path)
    finally:
        module._slice = module_slice


# ---------------------------------------------------------------------------
# the second review's five reproduced defects
# ---------------------------------------------------------------------------


def test_two_decisive_placements_on_different_molecules_are_not_pooled():
    # each molecule settled on ONE placement, 3 bp apart; proximity is not
    # evidence, so neither becomes support for the other and nothing reports
    a = _path("A", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    b = _path("B", [("A", "+", [(100, 200), (303, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    analysis = _analysis({"A": [a], "B": [b]}, ["A", "B"])
    models, _ = build_fused_transcript_models(analysis, INDEX, GENOME)
    assert models == ()


def test_placements_held_by_one_molecule_as_alternatives_do_merge_within_diameter():
    # both molecules carry BOTH placements (the corrector could not settle):
    # one model, both unique, the other placement listed
    a1 = _path("A", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    a2 = _path("A", [("A", "+", [(100, 200), (303, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    b1 = _path("B", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    b2 = _path("B", [("A", "+", [(100, 200), (303, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    analysis = _analysis({"A": [a1, a2], "B": [b1, b2]}, ["A", "B"])
    models, _ = build_fused_transcript_models(analysis, INDEX, GENOME)
    assert len(models) == 1
    assert models[0].unique_read_ids == ("A", "B")
    assert models[0].coordinate_status == "unresolved_nearby_placements"
    assert models[0].arms[0].exons == ((100, 200), (300, 400))       # annotation-agreeing record


def test_no_single_linkage_chaining_across_the_tolerance():
    # offsets 0, 6 and 12 with tolerance 6: a bridge molecule holding 0 and
    # 6, another holding 6 and 12. 0 and 12 are 12 apart: never one group.
    p0 = lambda r: _path(r, [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    p6 = lambda r: _path(r, [("A", "+", [(100, 200), (306, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    p12 = lambda r: _path(r, [("A", "+", [(100, 200), (312, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    analysis = _analysis({"X": [p0("X"), p6("X")], "Y": [p6("Y"), p12("Y")], "Z": [p0("Z")], "W": [p12("W")]},
                         ["X", "Y", "Z", "W"])
    models, _ = build_fused_transcript_models(analysis, INDEX, GENOME)
    assert len(models) >= 2                          # 0/6 and 6/12 are distinct populations
    for m in models:
        record = m.arms[0].exons[1][0]
        assert record in (300, 306, 312)
        # every listed alternative is within the tolerance of the record at
        # the INTERNAL acceptor -- the fusion breakpoint is identical across
        # all three, so checking it would be vacuous
        for alt in m.coordinate_alternatives:
            placement = json.loads(alt)
            assert abs(placement[0][2][1][0] - record) <= 6
    assert not any(len(m.unique_read_ids) == 4 for m in models)


def test_alias_chains_resolve_across_both_merge_passes():
    """A genuine two-stage retirement: Q -> P (same sequence) -> new id.

    P and Q are identical-sequence placements of one junction (400/500 vs
    404/504 on a 4-mer repeat genome), so the first pass retires Q behind P.
    R shares P's junction but shifts the internal acceptor 3 bp and reaches
    50 bp further at the 3' end; M holds both P and R, so the second pass
    merges them -- and because the aggregate envelope takes R's longer 3'
    extent, the surviving model gets a NEW id and P itself is retired. Q's
    alias must follow through both hops.
    """
    genome = {"A": "ACGT" * 250, "B": "ACGT" * 250}
    P = [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")]
    Q = [("A", "+", [(100, 200), (300, 404)], "A"), ("B", "+", [(504, 600)], "B")]
    R = [("A", "+", [(100, 200), (297, 400)], "A"), ("B", "+", [(500, 650)], "B")]
    molecules = {"P0": [_path("P0", P)], "P1": [_path("P1", P)],
                 "Q0": [_path("Q0", Q)], "Q1": [_path("Q1", Q)],
                 "M": [_path("M", P), _path("M", R)], "N": [_path("N", R)]}
    analysis = _analysis(molecules, list(molecules))
    models, collapsed = build_fused_transcript_models(analysis, INDEX, genome)   # must not raise
    assert len(models) == 1
    model = models[0]
    emitted = {m.model_id for m in models}
    for item in collapsed:
        assert set(item.compatible_model_ids) <= emitted
    # both retirements happened: the id is neither P's nor Q's own structure
    assert model.model_id not in {_model_id_of(P), _model_id_of(Q)}
    # the aggregate envelope kept R's 3' extent and P's internal placement
    assert model.arms[0].exons == ((100, 200), (300, 400))
    assert model.arms[-1].exons == ((500, 650),)
    # every retired placement is still listed, including the one inherited
    # from the first pass
    placements = {tuple(tuple(a[2][i]) for i in range(len(a[2]))) for alt in model.coordinate_alternatives
                  for a in json.loads(alt)}
    assert ((100, 200), (300, 404)) in placements          # Q, via the alias chain
    assert ((100, 200), (297, 400)) in placements          # R
    assert set(model.unique_read_ids) == set(molecules)
    # the extended 3' end is at 650; the annotated B exon ends at 600, so the
    # regenerated envelope must NOT inherit the members' "annotated boundary
    # observed" -- its own resolution does not support that claim
    assert model.arms[-1].exons == ((500, 650),)
    assert model.arms[-1].resolution.completion_exons == ()
    assert model.three_prime_status == "observed_end_completeness_unknown"


def _model_id_of(arms_spec):
    from fin.fusion.transcript_models import ModelArm, _model_id
    return _model_id(tuple(ModelArm(c, s, tuple(e), None) for c, s, e, _ in arms_spec))


def test_endpoint_reach_is_recomputed_against_the_final_envelope():
    # observation R1 starts at 100 (exact fit), R2 starts at 103 and holds
    # both placements of the acceptor; after the merge only R1 reaches the
    # surviving envelope's 5' extent
    r1 = _path("R1", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    r2a = _path("R2", [("A", "+", [(103, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    r2b = _path("R2", [("A", "+", [(103, 200), (303, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    r3 = _path("R3", [("A", "+", [(103, 200), (303, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    r3b = _path("R3", [("A", "+", [(103, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    analysis = _analysis({"R1": [r1], "R2": [r2a, r2b], "R3": [r3, r3b]}, ["R1", "R2", "R3"])
    models, _ = build_fused_transcript_models(analysis, INDEX, GENOME)
    assert len(models) == 1
    assert models[0].arms[0].exons[0] == (100, 200)
    assert models[0].five_prime_observed_read_ids == ("R1",)


def test_mixed_sequence_group_does_not_keep_the_same_sequence_claim():
    genome = {"A": "ACGT" * 250, "B": "ACGT" * 250}
    p = [_path(f"P{i}", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")]) for i in range(2)]
    q = [_path(f"Q{i}", [("A", "+", [(100, 200), (300, 404)], "A"), ("B", "+", [(504, 600)], "B")]) for i in range(2)]
    # a molecule holding the same-sequence survivor AND a 3-bp-shorter placement
    s1 = _path("S", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    s2 = _path("S", [("A", "+", [(100, 200), (300, 397)], "A"), ("B", "+", [(500, 600)], "B")])
    t = _path("T", [("A", "+", [(100, 200), (300, 397)], "A"), ("B", "+", [(500, 600)], "B")])
    molecules = {x.read_id: [x] for x in p + q}
    molecules["S"] = [s1, s2]
    molecules["T"] = [t]
    analysis = _analysis(molecules, list(molecules))
    models, _ = build_fused_transcript_models(analysis, INDEX, genome)
    assert len(models) == 1
    assert models[0].coordinate_status == "unresolved_nearby_placements"


def test_nearby_decisive_molecule_is_reported_not_counted():
    a = [_path(f"A{i}", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")]) for i in range(2)]
    n = _path("N", [("A", "+", [(100, 200), (302, 400)], "A"), ("B", "+", [(500, 600)], "B")])
    analysis = _analysis({**{x.read_id: [x] for x in a}, "N": [n]}, ["A0", "A1", "N"])
    models, _ = build_fused_transcript_models(analysis, INDEX, GENOME)
    assert len(models) == 1
    assert models[0].unique_read_ids == ("A0", "A1")
    assert models[0].nearby_read_ids == ("N",)
    assert models[0].coordinate_status != "unresolved_nearby_placements"


def test_a_regenerated_envelope_is_not_called_same_sequence_on_its_members():
    # an all-A reference: P and Q spell the same 250 bases, but the aggregate
    # record combines P's 5' extent with Q's 3' extent and is 297 -- a
    # sequence neither member has, so the stronger claim must not survive
    genome = {"A": "A" * 1000, "B": "A" * 1000}
    index = TranscriptIndex([TranscriptModel("A1", "A", "gA", "A", "+", ((100, 200), (300, 400))),
                             TranscriptModel("B1", "B", "gB", "B", "+", ((500, 600),))])
    P = [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(500, 550)], "B")]
    Q = [("A", "+", [(150, 200), (297, 400)], "A"), ("B", "+", [(500, 597)], "B")]
    molecules = {"M": [_path("M", P), _path("M", Q)], "N": [_path("N", P), _path("N", Q)]}
    analysis = _analysis(molecules, list(molecules))
    models, _ = build_fused_transcript_models(analysis, index, genome)
    assert len(models) == 1
    model = models[0]
    assert len(model_sequence(model.arms, genome)[0]) == 297
    assert model.coordinate_status == "unresolved_nearby_placements"


def test_the_writer_appends_the_event_family_columns_without_moving_any_other(tmp_path):
    """Junction-geometry family columns are APPENDED: every pre-existing column
    keeps its position and its value, so a consumer reading by index is unharmed
    and one reading by name sees three new fields.
    """
    import csv

    from fin.fusion.transcript_output import write_transcript_outputs

    paths = [_path(f"r{i}", [("A", "+", [(150, 200), (300, 400)], "A"), ("B", "+", [(500, 600)], "B")])
             for i in range(2)]
    analysis = _analysis({p.read_id: [p] for p in paths}, [p.read_id for p in paths])
    models, collapsed = build_fused_transcript_models(analysis, INDEX, GENOME)
    write_transcript_outputs(models, collapsed, GENOME, tmp_path)
    rows = list(csv.DictReader((tmp_path / "fusion_models.tsv").open(), delimiter="\t"))
    header = (tmp_path / "fusion_models.tsv").open().readline().rstrip("\n").split("\t")

    # the appended block, in the order the columns were added, still sitting
    # immediately after the last pre-existing column
    assert header[header.index("completion_transcript_ids") + 1:] == [
        "event_family_id", "event_family_model_count", "event_family_support",
        "junction_dinucleotides"]
    assert header.index("model_id") == 0
    assert len(rows) == 1
    assert rows[0]["event_family_id"].startswith("EFAM_")
    assert rows[0]["event_family_model_count"] == "1"
    # the family's support is this model's two molecules, unique + compatible
    assert rows[0]["event_family_support"] == "2"
    assert rows[0]["support_unique"] == "2"

    evidence = [json.loads(line) for line in (tmp_path / "fusion_model_evidence.jsonl").open()]
    assert evidence[0]["event_family_id"] == rows[0]["event_family_id"]
    assert evidence[0]["event_family_model_ids"] == [rows[0]["model_id"]]
    assert evidence[0]["event_family_support_read_ids"] == ["r0", "r1"]


def test_an_unresolved_group_is_recorded_at_the_placement_most_molecules_hold():
    # Found on MCF7 RPS6KB1>VMP1: the record of a group of nearby placements was
    # the LONGEST member, a minority spelling held by molecules that reached
    # furthest 5'; the published FASTA lost a base at the junction. Annotation
    # agrees with both placements equally here (neither B entry is annotated).
    many = [_path(f"M{i}", [("A", "+", [(150, 200), (300, 400)], "A"), ("B", "+", [(510, 600)], "B")])
            for i in range(3)]
    longer = [_path(f"L{i}", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(512, 600)], "B")])
              for i in range(2)]
    bridge = [_path("S", [("A", "+", [(150, 200), (300, 400)], "A"), ("B", "+", [(510, 600)], "B")]),
              _path("S", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(512, 600)], "B")])]
    molecules = {**{x.read_id: [x] for x in many + longer}, "S": bridge}
    analysis = _analysis(molecules, list(molecules))
    models, _ = build_fused_transcript_models(analysis, INDEX, GENOME)
    assert len(models) == 1
    model = models[0]
    assert model.coordinate_status == "unresolved_nearby_placements"
    assert model.arms[-1].exons[0][0] == 510                      # the placement four molecules hold
    assert model.arms[0].exons[0][0] == 100                       # the 5' extent still comes from every member


def test_extending_the_record_keeps_its_own_internal_splice_coordinates():
    # Codex's case: the majority wins the record, but the free-end extension
    # used to copy the longer member's whole exon list, acceptor 312 included
    many = [_path(f"M{i}", [("A", "+", [(150, 210), (310, 400)], "A"), ("B", "+", [(500, 600)], "B")])
            for i in range(3)]
    longer = [_path(f"L{i}", [("A", "+", [(100, 210), (312, 400)], "A"), ("B", "+", [(500, 600)], "B")])
              for i in range(2)]
    bridge = [_path("S", [("A", "+", [(150, 210), (310, 400)], "A"), ("B", "+", [(500, 600)], "B")]),
              _path("S", [("A", "+", [(100, 210), (312, 400)], "A"), ("B", "+", [(500, 600)], "B")])]
    molecules = {**{x.read_id: [x] for x in many + longer}, "S": bridge}
    models, _ = build_fused_transcript_models(_analysis(molecules, list(molecules)), INDEX, GENOME)
    assert len(models) == 1
    assert models[0].arms[0].exons == ((100, 210), (310, 400))


def test_support_outranks_whole_arm_annotation_agreement_for_the_record():
    # the MCF7 case: the many molecules' A arm is a novel 5' combination
    # (annotation agrees with one arm), the few molecules one base off read A to
    # its annotated start (annotation agrees with both); the record is the many's
    many = [_path(f"M{i}", [("A", "+", [(50, 80), (100, 200), (300, 400)], "A"), ("B", "+", [(510, 600)], "B")])
            for i in range(3)]
    few = [_path(f"F{i}", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(512, 600)], "B")])
           for i in range(2)]
    bridge = [_path("S", [("A", "+", [(50, 80), (100, 200), (300, 400)], "A"), ("B", "+", [(510, 600)], "B")]),
              _path("S", [("A", "+", [(100, 200), (300, 400)], "A"), ("B", "+", [(512, 600)], "B")])]
    molecules = {**{x.read_id: [x] for x in many + few}, "S": bridge}
    models, _ = build_fused_transcript_models(_analysis(molecules, list(molecules)), INDEX, GENOME)
    assert [m.arms[-1].exons[0][0] for m in models] == [510]


def test_spellings_of_one_rna_count_together_and_the_canonical_one_is_the_record():
    # MCF7 ARFGEF2>SULF2: (exit 200, entry 500) and (201, 501) spell one RNA
    # because A[200] == B[500]; most molecules hold the first, whose bases read
    # GG/CA, the second reads GT/AG. Their molecules are one population, and the
    # record -- and its reported dinucleotides -- should be the canonical spelling.
    import random

    rng = random.Random(3)
    a = list(rng.choices("ACGT", k=1000))
    b = list(rng.choices("ACGT", k=1000))
    a[200], a[201], a[202] = "G", "G", "T"          # 200: shared base; donor of exit 201 = GT
    b[498], b[499], b[500] = "C", "A", "G"          # acceptor of entry 501 = AG; of entry 500 = CA
    genome = {"A": "".join(a), "B": "".join(b)}
    index = TranscriptIndex([TranscriptModel("A1", "A", "gA", "A", "+", ((40, 120), (150, 201))),
                             TranscriptModel("B1", "B", "gB", "B", "+", ((501, 600),))])
    majority = [_path(f"M{i}", [("A", "+", [(100, 120), (150, 200)], "A"), ("B", "+", [(500, 600)], "B")])
                for i in range(3)]
    canonical = [_path(f"C{i}", [("A", "+", [(40, 120), (150, 201)], "A"), ("B", "+", [(501, 600)], "B")])
                 for i in range(2)]
    bridge = [_path("S", [("A", "+", [(100, 120), (150, 200)], "A"), ("B", "+", [(500, 600)], "B")]),
              _path("S", [("A", "+", [(40, 120), (150, 201)], "A"), ("B", "+", [(501, 600)], "B")])]
    molecules = {**{x.read_id: [x] for x in majority + canonical}, "S": bridge}
    models, _ = build_fused_transcript_models(_analysis(molecules, list(molecules)), index, genome)
    assert len(models) == 1
    (breakpoint,) = models[0].breakpoints
    assert (breakpoint[1], breakpoint[4]) == (201, 501)
    assert models[0].arms[0].exons[0][0] == 40


def _member(model_id, arms):
    from types import SimpleNamespace

    from fin.fusion.transcript_models import ModelArm, _breakpoints_of

    model_arms = tuple(ModelArm(c, s, tuple(e), None) for c, s, e in arms)
    return SimpleNamespace(model_id=model_id, arms=model_arms, breakpoints=_breakpoints_of(model_arms))


@pytest.mark.parametrize("strand,middle,moved", [("+", [(100, 105)], (106, 111)), ("-", [(106, 111)], (100, 105))])
def test_a_single_exon_middle_arm_has_both_ends_moved_before_it_is_checked(strand, middle, moved):
    from fin.fusion.transcript_models import _at_breakpoints

    a = _member("a", [("A", "+", [(10, 50)]), ("B", strand, middle), ("C", "+", [(200, 260)])])
    exit_, entry = (moved[1], moved[0]) if strand == "+" else (moved[0], moved[1])
    target = ((a.breakpoints[0][0], 50, "+", "B", entry, strand), ("B", exit_, strand, "C", 200, "+"))
    shifted = _at_breakpoints(a.arms, target)
    assert shifted is not None and shifted[1].exons == (moved,)


def test_members_with_different_internal_splicing_are_not_one_rna():
    from fin.fusion.transcript_models import _same_rna

    genome = {"A": "A" * 1000, "B": "A" * 1000}          # every placement spells the same bases
    a = _member("a", [("A", "+", [(100, 200), (300, 400)]), ("B", "+", [(500, 600)])])
    b = _member("b", [("A", "+", [(100, 203), (303, 401)]), ("B", "+", [(501, 600)])])
    same_breakpoints = _member("c", [("A", "+", [(100, 205), (305, 400)]), ("B", "+", [(500, 600)])])
    truncated = _member("d", [("A", "+", [(320, 401)]), ("B", "+", [(501, 600)])])
    assert not _same_rna(a, b, genome, {})                 # another intron, though b's breakpoints keep a's bases
    assert not _same_rna(a, same_breakpoints, genome, {})  # equal breakpoints, another intron
    assert _same_rna(a, truncated, genome, {})             # a 5'-truncated read of the same structure


def test_the_record_keeps_its_structure_and_takes_the_canonical_spelling_of_its_sequence():
    # MCF7 ARFGEF2>SULF2 as it is: the majority and the GT-AG spelling sit on
    # different downstream structures (B's second exon starts at 700 vs 702),
    # so their molecules are not pooled and the majority is the record; its
    # sequence is unchanged by the GT-AG spelling another member holds, which
    # is how the record is written
    import random
    from dataclasses import replace

    from fin.fusion.transcript_models import model_sequence

    rng = random.Random(3)
    a = list(rng.choices("ACGT", k=1000))
    b = list(rng.choices("ACGT", k=1000))
    a[200], a[201], a[202] = "G", "G", "T"
    b[498], b[499], b[500] = "C", "A", "G"
    genome = {"A": "".join(a), "B": "".join(b)}
    index = TranscriptIndex([TranscriptModel("A1", "A", "gA", "A", "+", ((40, 120), (150, 201))),
                             TranscriptModel("B1", "B", "gB", "B", "+", ((501, 600), (702, 800)))])
    major = [("A", "+", [(100, 120), (150, 200)], "A"), ("B", "+", [(500, 600), (700, 800)], "B")]
    minor = [("A", "+", [(100, 120), (150, 201)], "A"), ("B", "+", [(501, 600), (702, 800)], "B")]
    molecules = {**{f"M{i}": [_path(f"M{i}", major)] for i in range(3)},
                 **{f"C{i}": [_path(f"C{i}", minor)] for i in range(2)},
                 "S": [_path("S", major), _path("S", minor)]}
    models, _ = build_fused_transcript_models(_analysis(molecules, list(molecules)), index, genome)
    assert len(models) == 1
    model = models[0]
    (breakpoint,) = model.breakpoints
    assert (breakpoint[1], breakpoint[4]) == (201, 501)              # written at GT-AG
    assert model.arms[-1].exons[1] == (700, 800)                     # the majority's structure
    majority_arms = tuple(replace(arm, exons=tuple(e)) for arm, e in zip(model.arms, ([(100, 120), (150, 200)],
                                                                                       [(500, 600), (700, 800)])))
    assert model_sequence(model.arms, genome)[0] == model_sequence(majority_arms, genome)[0]


def test_a_respelled_record_is_annotated_at_the_placement_it_reports():
    # the annotation (exon ranks, completion) is resolved for the GT-AG spelling
    # the record is written at, not for the majority's one-base-over alignment;
    # otherwise the annotated completion restores the old junction boundary
    import random

    from fin.fusion.transcript_models import _resolved, completion_exons

    rng = random.Random(3)
    a = list(rng.choices("ACGT", k=1000))
    b = list(rng.choices("ACGT", k=1000))
    a[200], a[201], a[202] = "G", "G", "T"
    b[498], b[499], b[500] = "C", "A", "G"
    genome = {"A": "".join(a), "B": "".join(b)}
    index = TranscriptIndex([TranscriptModel("A1", "A", "gA", "A", "+", ((40, 120), (150, 201))),
                             TranscriptModel("B1", "B", "gB", "B", "+", ((501, 600), (702, 800)))])
    major = [("A", "+", [(100, 120), (150, 200)], "A"), ("B", "+", [(500, 600), (700, 800)], "B")]
    minor = [("A", "+", [(100, 120), (150, 201)], "A"), ("B", "+", [(501, 600), (702, 800)], "B")]
    molecules = {**{f"M{i}": [_path(f"M{i}", major)] for i in range(3)},
                 **{f"C{i}": [_path(f"C{i}", minor)] for i in range(2)},
                 "S": [_path("S", major), _path("S", minor)]}
    (model,), _ = build_fused_transcript_models(_analysis(molecules, list(molecules)), index, genome)
    assert model.arms[0].exons[-1] == (150, 201)
    gene_ids = tuple(arm.resolution.gene_ids for arm in model.arms)
    assert tuple(arm.resolution for arm in model.arms) == tuple(
        arm.resolution for arm in _resolved(model.arms, index, gene_ids))
    assert model.arms[0].resolution.breakpoint_exon_ranks == (("A1", 2),)
    completion = completion_exons(model)
    assert completion is None or completion[0][-1] == (150, 201)


def test_a_respelled_record_does_not_take_the_id_of_a_model_folded_earlier():
    # two molecules hold the majority's structure at the canonical spelling: the
    # same-sequence pass folds that model into the majority's before the group
    # is built, so a record named after its re-spelled arms would carry the id
    # of a model that no longer exists (the run failed its own consistency check)
    import random

    rng = random.Random(3)
    a = list(rng.choices("ACGT", k=1000))
    b = list(rng.choices("ACGT", k=1000))
    a[200], a[201], a[202] = "G", "G", "T"
    b[498], b[499], b[500] = "C", "A", "G"
    genome = {"A": "".join(a), "B": "".join(b)}
    index = TranscriptIndex([TranscriptModel("A1", "A", "gA", "A", "+", ((40, 120), (150, 201))),
                             TranscriptModel("B1", "B", "gB", "B", "+", ((501, 600), (702, 800)))])
    major = [("A", "+", [(100, 120), (150, 200)], "A"), ("B", "+", [(500, 600), (700, 800)], "B")]
    respelled = [("A", "+", [(100, 120), (150, 201)], "A"), ("B", "+", [(501, 600), (700, 800)], "B")]
    minor = [("A", "+", [(100, 120), (150, 201)], "A"), ("B", "+", [(501, 600), (702, 800)], "B")]
    molecules = {**{f"M{i}": [_path(f"M{i}", major)] for i in range(3)},
                 **{f"R{i}": [_path(f"R{i}", respelled)] for i in range(2)},
                 **{f"C{i}": [_path(f"C{i}", minor)] for i in range(2)},
                 "S": [_path("S", major), _path("S", minor)]}
    models, collapsed = build_fused_transcript_models(_analysis(molecules, list(molecules)), index, genome)
    ids = {m.model_id for m in models}
    assert all(set(c.compatible_model_ids) <= ids for c in collapsed)
    record = max(models, key=lambda m: len(m.unique_read_ids))
    assert (record.breakpoints[0][1], record.breakpoints[0][4]) == (201, 501)


def test_an_arm_no_isoform_fits_is_still_named_after_its_gene():
    """MCF7 ARFGEF2>SULF2: the SULF2 arm skips an annotated exon, so no SULF2 isoform is
    compatible and the model read `ARFGEF2:e1>ENSG00000196562.16:?`. The gene is known; its
    symbol is a label of the gene and is reported whether or not an isoform fits."""
    from fin.fusion.transcript_models import ARM_LAST, resolve_arm

    index = TranscriptIndex([
        TranscriptModel("S1", "S.16", "SULF2", "B", "+", ((500, 600), (700, 800), (900, 1000))),
        TranscriptModel("S2", "S.16", "", "B", "+", ((500, 600), (900, 1000))),
        TranscriptModel("N1", "N.1", "", "B", "+", ((5000, 5100), (5300, 5400))),
    ])
    assert index.gene_names == {"S.16": "SULF2"}
    skipped = resolve_arm("B", "+", ((550, 600), (900, 960), (2000, 2100)), ARM_LAST, index, ("S.16",))
    assert skipped.compatible_transcript_ids == () and skipped.match_class == "novel_junction"
    assert skipped.gene_ids == ("S.16",) and skipped.gene_names == ("SULF2",)
    nameless = resolve_arm("B", "+", ((5050, 5100), (5200, 5250)), ARM_LAST, index, ("N.1",))
    assert nameless.gene_ids == ("N.1",) and nameless.gene_names == ()
    unannotated = resolve_arm("B", "+", ((100000, 100100),), ARM_LAST, index, ())
    assert unannotated.gene_names == () and unannotated.match_class == "unannotated_locus"


def test_the_junction_name_carries_the_symbol_when_the_partner_isoform_is_unresolved(tmp_path):
    from fin.fusion.transcript_output import _junction_names

    index = TranscriptIndex([
        TranscriptModel("A1", "A.1", "GENEA", "A", "+", ((100, 200), (300, 400))),
        TranscriptModel("B1", "B.1", "GENEB", "B", "+", ((500, 600), (700, 800), (900, 1000))),
    ])
    # the B arm skips B's middle exon: no B isoform is compatible
    molecules = {f"m{i}": [_path(f"m{i}", [("A", "+", [(150, 200), (300, 400)], "A.1"),
                                          ("B", "+", [(500, 600), (900, 950)], "B.1")])] for i in range(3)}
    models, _ = build_fused_transcript_models(_analysis(molecules, list(molecules)), index, None)
    (model,) = models
    assert [list(arm.resolution.gene_names) for arm in model.arms] == [["GENEA"], ["GENEB"]]
    assert _junction_names(model) == ["GENEA:e2>GENEB:?"]


def test_a_label_does_not_hide_an_unnamed_gene_of_the_arm():
    from types import SimpleNamespace

    from fin.fusion.transcript_output import _gene_label

    def arm(ids, names):
        return SimpleNamespace(chrom="B", exons=((500, 600),),
                               resolution=SimpleNamespace(gene_ids=tuple(ids), gene_names=tuple(names)))

    assert _gene_label(arm(["A.1", "B.1"], ["GENEA", "GENEB"])) == "GENEA|GENEB"
    assert _gene_label(arm(["A.1", "B.1"], ["GENEA"])) == "A.1|B.1"       # B has no symbol
    assert _gene_label(arm(["A.1", "B.1"], ["SAME"])) == "A.1|B.1"        # one symbol, two genes
    assert _gene_label(arm(["A.1"], [])) == "A.1"
    assert _gene_label(arm([], [])) == "B:500-600"


def test_one_symbol_per_gene_so_a_compatible_unnamed_gene_is_not_hidden():
    """Two transcripts of A carry different symbols and B has none: two symbols, two genes,
    but B is unnamed. The arm must be labelled by its gene ids."""
    from fin.fusion.transcript_models import ARM_LAST, resolve_arm
    from fin.fusion.transcript_output import _gene_label

    index = TranscriptIndex([
        TranscriptModel("A1", "A.1", "ALPHA", "C", "+", ((500, 600), (700, 800))),
        TranscriptModel("A2", "A.1", "ALPHA-AS", "C", "+", ((500, 600), (700, 900))),
        TranscriptModel("B1", "B.1", "", "C", "+", ((500, 600), (700, 850))),
    ])
    resolution = resolve_arm("C", "+", ((550, 600), (700, 760)), ARM_LAST, index, ("A.1", "B.1"))
    assert resolution.gene_ids == ("A.1", "B.1") and resolution.gene_names == ("ALPHA",)
    from types import SimpleNamespace
    assert _gene_label(SimpleNamespace(chrom="C", exons=((550, 760),), resolution=resolution)) == "A.1|B.1"
