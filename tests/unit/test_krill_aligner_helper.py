"""Unit tests for the shared ``make_krill_aligner`` helper.

A fake krill module stub lets us exercise the GPU->CPU fallback and the HONEST
backend detection without a real krill install or a GPU. ``FakeKrill`` records
the ``use_gpu`` it was asked for, exposes the real krill backend-introspection
API (``built_with_cuda`` bool ATTRIBUTE + ``gpu_device_count()`` CALL) so the
helper only claims GPU when the build actually supports it, and can be configured
to raise on a GPU build (mimicking a GPU-less host).
"""
from fin import scoring  # noqa: F401 - ensure package import path
import fin.scoring.krill_aligner as ka
from fin.scoring.krill_aligner import make_krill_aligner


class _Aligner:
    def __init__(self, pore, use_gpu, **kwargs):
        self.pore = pore
        self.use_gpu = use_gpu
        self.kwargs = kwargs


class FakeKrill:
    def __init__(self, fail_gpu=False, fail_cpu=False, gpu_capable=True):
        self.fail_gpu = fail_gpu
        self.fail_cpu = fail_cpu
        self.calls = []  # list of use_gpu flags requested
        # Honest-backend introspection the helper now trusts instead of the
        # request: a CPU-only krill build reports built_with_cuda=False and
        # gpu_device_count()=-1 (mirrors the real krill API).
        self.built_with_cuda = gpu_capable
        self._ndev = 1 if gpu_capable else -1

    def gpu_device_count(self):
        return self._ndev

    def Aligner(self, pore, use_gpu, **kwargs):  # noqa: N802 - mimic krill API
        self.calls.append(use_gpu)
        if use_gpu and self.fail_gpu:
            raise RuntimeError("no GPU")
        if not use_gpu and self.fail_cpu:
            raise RuntimeError("CPU build failed")
        return _Aligner(pore, use_gpu, **kwargs)


def test_cpu_request_stays_cpu():
    krill = FakeKrill()
    aligner, eff = make_krill_aligner(krill, "rna002", use_gpu=False)
    assert aligner is not None
    assert eff is False
    assert aligner.use_gpu is False
    assert krill.calls == [False]  # no GPU attempt when CPU requested


def test_gpu_request_succeeds():
    krill = FakeKrill()
    aligner, eff = make_krill_aligner(krill, "rna002", use_gpu=True)
    assert aligner is not None
    assert eff is True
    assert aligner.use_gpu is True
    assert krill.calls == [True]


def test_gpu_init_falls_back_to_cpu():
    krill = FakeKrill(fail_gpu=True)
    aligner, eff = make_krill_aligner(krill, "rna002", use_gpu=True)
    assert aligner is not None
    assert eff is False  # effective device is CPU after fallback
    assert aligner.use_gpu is False
    assert krill.calls == [True, False]  # tried GPU, then CPU


def test_both_fail_returns_none():
    krill = FakeKrill(fail_gpu=True, fail_cpu=True)
    aligner, eff = make_krill_aligner(krill, "rna002", use_gpu=True)
    assert aligner is None
    assert eff is False


def test_cpu_only_build_never_attempts_gpu():
    # The bug this fixes: a CPU-only krill build (built_with_cuda=False) accepts
    # use_gpu=True but silently scores on the CPU. The helper must report the
    # HONEST effective device (False), NOT the request, and must not even ask the
    # aligner for GPU (so callers don't mislabel the eventalign as GPU).
    ka._WARNED_KRILL_CPU_ONLY = False  # deterministic: allow the one-time warning
    krill = FakeKrill(gpu_capable=False)
    aligner, eff = make_krill_aligner(krill, "rna002", use_gpu=True)
    assert aligner is not None
    assert eff is False               # honest: CPU-only build -> not GPU
    assert aligner.use_gpu is False
    assert krill.calls == [False]     # never attempted a GPU build


def test_gpu_available_helper():
    from fin.scoring.krill_aligner import krill_gpu_available
    assert krill_gpu_available(FakeKrill(gpu_capable=True)) is True
    assert krill_gpu_available(FakeKrill(gpu_capable=False)) is False
    assert krill_gpu_available(object()) is False  # unknown build -> CPU (fail-safe)


def test_kwargs_forwarded():
    krill = FakeKrill()
    aligner, _ = make_krill_aligner(
        krill, "rna002", use_gpu=False, hmm_confidence=True, polya=True
    )
    assert aligner.kwargs == {"hmm_confidence": True, "polya": True}


# --------------------------------------------------------------------------
# what krill accepts, and what it reports for an event it could not model
# --------------------------------------------------------------------------
def test_eventalignable_is_krills_own_rule():
    assert ka.eventalignable("ACGUacgu", 5) and ka.eventalignable("ACGTA", 5)
    assert not ka.eventalignable("ACGT", 5)              # shorter than the k-mer
    assert not ka.eventalignable("ACGTNACGT", 5)         # a base krill rejects
    assert not ka.eventalignable("ACGT-ACGT", 5) and not ka.eventalignable("", 5)
    assert not ka.eventalignable("ACGTACGT", 9) and ka.eventalignable("ACGTACGTA", 9)


def test_the_kmer_size_comes_from_the_aligner_and_otherwise_from_the_pore():
    class _A:
        kmer_center = 4

    assert ka.pore_kmer_size("rna002", _A()) == 9         # the aligner knows best
    assert (ka.pore_kmer_size("rna002"), ka.pore_kmer_size("RNA004"), ka.pore_kmer_size("r9")) == (5, 9, 5)
    assert ka.pore_kmer_size("rna002", object()) == 5     # an aligner that does not say
    assert ka.pore_kmer_size("something-new") == 9        # unknown: the stricter size


def test_an_unmodelled_kmer_is_recognised_at_either_pore_length():
    assert ka.unmodelled_kmer("NNNNN") and ka.unmodelled_kmer("NNNNNNNNN")
    assert not ka.unmodelled_kmer("ACGTN") and not ka.unmodelled_kmer("NNNNA") and not ka.unmodelled_kmer("")


# --------------------------------------------------------------------------
# KrillSession: a GPU that fails under a call
# --------------------------------------------------------------------------
class _GpuKrill:
    """krill >= 0.1.7: a GPU fault raises, and that aligner refuses every later call."""

    built_with_cuda = True

    def __init__(self, die_on_call=None, cpu_unbuildable=False):
        self.die_on_call, self.cpu_unbuildable = die_on_call, cpu_unbuildable
        self.built, self.calls = [], []

    def gpu_device_count(self):
        return 1

    def Aligner(self, pore, use_gpu, **kwargs):  # noqa: N802 - mimic krill API
        if not use_gpu and self.cpu_unbuildable:
            raise RuntimeError("out of memory")
        aligner = _Aligner(pore, use_gpu, **kwargs)
        aligner.dead = False
        self.built.append(aligner)
        return aligner

    def _run(self, kind, payload, *, pore, use_gpu, aligner, **kwargs):
        assert use_gpu == aligner.use_gpu and pore == aligner.pore
        index = len(self.calls)
        self.calls.append((kind, payload, aligner.use_gpu, kwargs))
        if aligner.dead:
            raise RuntimeError("GPU runtime failure during an earlier align()")
        if aligner.use_gpu and index == self.die_on_call:
            aligner.dead = True
            raise RuntimeError("GPU runtime failure during align(); no results")
        return f"{kind}:{payload}:{'gpu' if aligner.use_gpu else 'cpu'}"

    # krill's own signatures (0.1.5 to 0.1.7): a keyword PyFIN misspells is a TypeError here
    def align_reads_variants(self, blow5_path, reads_variants, pore="rna004", use_gpu=None,
                             num_thread=0, cuda_dev_id=0, aligner=None, start=None, batch_size=0):
        extra = {k: v for k, v in (("num_thread", num_thread), ("start", start)) if v}
        return self._run("many", reads_variants, pore=pore, use_gpu=use_gpu, aligner=aligner, **extra)

    def align_read_variants(self, blow5_path, read_id, sequences, pore="rna004", use_gpu=None,
                            num_thread=0, cuda_dev_id=0, aligner=None, start=None):
        extra = {k: v for k, v in (("num_thread", num_thread), ("start", start)) if v}
        return self._run("one", (read_id, sequences), pore=pore, use_gpu=use_gpu, aligner=aligner, **extra)


def test_a_session_repeats_the_failed_call_on_the_cpu_and_stays_there(caplog):
    import pytest

    krill = _GpuKrill(die_on_call=1)
    session = ka.KrillSession(krill, "rna004", True, hmm_confidence=False, num_thread=3)
    assert session.use_gpu and session.kmer_size == 9
    assert session.align_reads_variants("s", "A", start=1) == "many:A:gpu"
    with caplog.at_level("WARNING"):
        assert session.align_reads_variants("s", "B", start=2) == "many:B:cpu"      # repeated, not lost
    assert "continuing this work on the CPU" in caplog.text
    assert session.align_read_variants("s", "r", "C") == "one:('r', 'C'):cpu"
    assert not session.use_gpu
    # the CPU aligner was built once, with the very options of the GPU one
    assert [(a.use_gpu, a.kwargs) for a in krill.built] == [
        (True, dict(hmm_confidence=False, num_thread=3)), (False, dict(hmm_confidence=False, num_thread=3))]
    # the failed call was repeated with the same payload and keywords
    assert [(c[1], c[2], c[3]) for c in krill.calls[1:3]] == [("B", True, {"start": 2}), ("B", False, {"start": 2})]


def test_a_session_leaves_every_other_error_alone():
    import pytest

    class _Broken(_GpuKrill):
        def align_reads_variants(self, blow5_path, reads_variants, **kwargs):
            raise RuntimeError("Unable to cast Python instance")

    krill = _Broken()
    session = ka.KrillSession(krill, "rna002", True)
    with pytest.raises(RuntimeError, match="Unable to cast"):
        session.align_reads_variants("s", "A")
    assert session.use_gpu and len(krill.built) == 1          # no rebuild, no retry
    with pytest.raises(ValueError):
        ka.KrillSession(_ValueErrors(), "rna002", False).align_reads_variants("s", "A")


class _ValueErrors(_GpuKrill):
    def align_reads_variants(self, blow5_path, reads_variants, **kwargs):
        raise ValueError("read 0: sequence contains unsupported base")


def test_a_session_that_cannot_build_a_cpu_aligner_reports_the_gpu_failure():
    import pytest

    krill = _GpuKrill(die_on_call=0, cpu_unbuildable=True)
    session = ka.KrillSession(krill, "rna002", True)
    with pytest.raises(RuntimeError, match="GPU runtime failure"):
        session.align_reads_variants("s", "A")
    # the dead GPU aligner is not kept, and nothing more is handed to krill
    assert session.aligner is None and session.use_gpu is False
    with pytest.raises(RuntimeError, match="aligner unavailable"):
        session.align_reads_variants("s", "B")
    with pytest.raises(RuntimeError, match="aligner unavailable"):
        session.align_read_variants("s", "r", "C")
    assert len(krill.calls) == 1


def test_a_session_without_any_aligner_says_so():
    session = ka.KrillSession(FakeKrill(fail_gpu=True, fail_cpu=True), "rna002", True)
    assert session.aligner is None and session.use_gpu is False
