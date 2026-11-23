"""Regression tests for per-read M2 eventalign input validation."""
from __future__ import annotations

import sys
import types

import numpy as np

import fin.pipeline.assignment as assignment
import fin.scoring.krill_aligner as krill_aligner
import fin.scoring.m2_junction_nll as m2
import fin.scoring.mappy_score as mappy_score
from fin.candidates.dataclasses import IntronChain, TranscriptCandidate
from fin.pipeline.config import PipelineConfig


def _candidate(cid: str, donor: int, sequence: str) -> TranscriptCandidate:
    return TranscriptCandidate(
        candidate_id=cid,
        intron_chain=IntronChain(
            introns=((200, 300), (donor, 500)),
        ),
        three_prime_pos=600,
        sequence=sequence,
        source="novel",
        supporting_read_ids=set(),
        chrom="chrT",
        strand="+",
        start=100,
        end=600,
    )


class _Hit:
    def __init__(self, start: int, end: int):
        self.r_st = start
        self.r_en = end


class _Aligner:
    def __init__(self, invalid_slice_for_c_read: bool = False):
        self.invalid_slice_for_c_read = invalid_slice_for_c_read

    def map(self, read_sequence: str):
        if self.invalid_slice_for_c_read and read_sequence.startswith("C"):
            return [_Hit(90, 111)]
        return [_Hit(0, 50)]


def test_invalid_candidate_slice_abstains_without_poisoning_batch(monkeypatch):
    payloads = []
    fake_krill = types.ModuleType("krill")

    def align_reads_variants(_signal, reads_variants, **_kwargs):
        payloads.append(reads_variants)
        assert set(reads_variants) == {"valid"}
        assert all(
            set(sequence) <= set("ACGTUacgtu")
            for variants in reads_variants.values()
            for sequence in variants.values()
        )
        return {
            rid: [
                {"variant_label": label, "status": 0}
                for label in variants
            ]
            for rid, variants in reads_variants.items()
        }

    fake_krill.align_reads_variants = align_reads_variants
    monkeypatch.setitem(sys.modules, "krill", fake_krill)
    monkeypatch.setattr(
        krill_aligner,
        "make_krill_aligner",
        lambda *_args, **_kwargs: (object(), False),
    )
    monkeypatch.setattr(krill_aligner, "krill_thread_count", lambda: 1)
    monkeypatch.setattr(mappy_score, "score_hit", lambda _hit: 10.0)
    monkeypatch.setattr(
        m2,
        "_mean_nll_in_window",
        lambda result, _candidate, _windows, reduce="mean": (
            (1.0 if result["variant_label"] == "a" else 2.0),
            5,
        ),
    )

    seq_a = "A" * 300
    seq_b = "A" * 100 + "N" + "A" * 199
    candidates = [
        _candidate("a", 400, seq_a),
        _candidate("b", 410, seq_b),
    ]
    config = PipelineConfig(
        bam_path="/tmp/input.bam",
        signal_path="/tmp/input.blow5",
        m2_metric="summed_llr",
        m2_summed_llr_flank=4,
        m2_diff_cover_gate=False,
        use_gpu=False,
    )

    nlls, ties, n_ties, n_refined, coverage = assignment.tie_nll(
        config,
        ["valid", "invalid"],
        {"valid": "AAAA", "invalid": "CCCC"},
        candidates,
        [_Aligner(), _Aligner(invalid_slice_for_c_read=True)],
        np.array([[10.0, 10.0], [10.0, 10.0]]),
    )

    assert len(payloads) == 1
    assert ties == {0: [0, 1], 1: [0, 1]}
    assert nlls == {0: {0: 1.0, 1: 2.0}}
    assert n_ties == 2
    assert n_refined == 1
    assert coverage == {}


class _FixedHit:
    def __init__(self, end: int):
        self.end = end

    def map(self, read_sequence: str):
        return [_Hit(0, self.end if read_sequence.startswith("C") else 50)]


def _short_slice_run(monkeypatch, pore: str, slice_len: int):
    """Read "short" maps to the first ``slice_len`` bases of each candidate; "valid" to 50."""
    payloads = []
    fake_krill = types.ModuleType("krill")

    def align_reads_variants(_signal, reads_variants, **_kwargs):
        payloads.append({rid: dict(v) for rid, v in reads_variants.items()})
        return {rid: [{"variant_label": label, "status": 0} for label in variants]
                for rid, variants in reads_variants.items()}

    fake_krill.align_reads_variants = align_reads_variants
    monkeypatch.setitem(sys.modules, "krill", fake_krill)
    monkeypatch.setattr(krill_aligner, "make_krill_aligner", lambda *_a, **_k: (object(), False))
    monkeypatch.setattr(krill_aligner, "krill_thread_count", lambda: 1)
    monkeypatch.setattr(mappy_score, "score_hit", lambda _hit: 10.0)
    monkeypatch.setattr(
        m2, "_mean_nll_in_window",
        lambda result, _candidate, _windows, reduce="mean": (
            (1.0 if result["variant_label"] == "a" else 2.0), 5),
    )
    config = PipelineConfig(
        bam_path="/tmp/input.bam", signal_path="/tmp/input.blow5", m2_metric="summed_llr",
        m2_summed_llr_flank=4, m2_diff_cover_gate=False, use_gpu=False, krill_pore=pore,
    )
    out = assignment.tie_nll(
        config, ["valid", "short"], {"valid": "AAAA", "short": "CCCC"},
        [_candidate("a", 400, "A" * 300), _candidate("b", 410, "A" * 300)],
        [_FixedHit(slice_len), _FixedHit(slice_len)],
        np.array([[10.0, 10.0], [10.0, 10.0]]),
    )
    return out, payloads


def test_a_slice_shorter_than_the_pores_kmer_abstains_without_poisoning_the_batch(monkeypatch):
    # krill rejects a whole call for one sequence shorter than its k-mer: 5 on RNA002, 9 on RNA004
    (nlls, _ties, n_ties, n_refined, _cov), payloads = _short_slice_run(monkeypatch, "rna002", 4)
    assert [sorted(p) for p in payloads] == [["valid"]] and (n_ties, n_refined) == (2, 1)
    assert nlls == {0: {0: 1.0, 1: 2.0}}

    (nlls, _ties, _n, n_refined, _cov), payloads = _short_slice_run(monkeypatch, "rna004", 8)
    assert [sorted(p) for p in payloads] == [["valid"]] and n_refined == 1

    # eight bases are one RNA002 k-mer and more: that read is scored
    (nlls, _ties, _n, n_refined, _cov), payloads = _short_slice_run(monkeypatch, "rna002", 8)
    assert [sorted(p) for p in payloads] == [["short", "valid"]] and n_refined == 2
