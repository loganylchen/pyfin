"""Unit tests for the shared ``make_krill_aligner`` helper.

A fake krill module stub lets us exercise the GPU->CPU fallback and the HONEST
backend detection without a real krill install or a GPU. ``FakeKrill`` records
the ``use_gpu`` it was asked for, exposes the real krill backend-introspection
API (``built_with_cuda`` bool ATTRIBUTE + ``gpu_device_count()`` CALL) so the
helper only claims GPU when the build actually supports it, and can be configured
to raise on a GPU build (mimicking a GPU-less host).
"""
import pytest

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

    def __init__(self, die_on_calls=(), cpu_unbuildable=False, gpu_rebuild_fails=False,
                 cyclic=False, chain=None):
        self.cyclic, self.chain = cyclic, chain
        self.die_on_calls = set(die_on_calls)
        self.cpu_unbuildable, self.gpu_rebuild_fails = cpu_unbuildable, gpu_rebuild_fails
        # records, not the aligners themselves: the fake must not keep one alive
        self.built, self.calls, self.failed_alive_at_build = [], [], []

    def gpu_device_count(self):
        return 1

    def Aligner(self, pore, use_gpu, **kwargs):  # noqa: N802 - mimic krill API
        if not use_gpu and self.cpu_unbuildable:
            raise RuntimeError("out of memory")
        if use_gpu and self.gpu_rebuild_fails and any(a.use_gpu for a in self.built):
            raise RuntimeError("GPU initialisation error; see stderr")
        import types
        import weakref

        # is an aligner that failed still alive (holding its GPU memory) while this one is built?
        # (no gc here: releasing it in time is the job of the code under test)
        self.failed_alive_at_build.append(
            any(r.failed and r.ref() is not None for r in self.built))
        aligner = _Aligner(pore, use_gpu, **kwargs)
        aligner.dead = False
        aligner.serial = len(self.built)
        if self.cyclic:
            aligner.loop = aligner           # only a garbage collection frees it
        self.built.append(types.SimpleNamespace(
            use_gpu=use_gpu, kwargs=kwargs, ref=weakref.ref(aligner), failed=False))
        return aligner

    def _run(self, kind, payload, *, pore, use_gpu, aligner, **kwargs):
        assert use_gpu == aligner.use_gpu and pore == aligner.pore
        index = len(self.calls)
        self.calls.append((kind, payload, aligner.use_gpu, kwargs, aligner.serial))
        if aligner.dead:
            raise RuntimeError("GPU runtime failure during an earlier align()")
        if aligner.use_gpu and index in self.die_on_calls:
            aligner.dead = True
            self.built[aligner.serial].failed = True
            if self.chain == "cause":           # a wrapper re-raising with an explicit cause
                try:
                    raise OSError("CUDA error")
                except OSError as inner:
                    raise RuntimeError("GPU runtime failure during align(); no results") from inner
            if self.chain == "both":            # a cause, and a context the cause does not lead to
                cause = KeyError("device state")
                try:
                    raise OSError("CUDA error")
                except OSError:
                    raise RuntimeError("GPU runtime failure during align(); no results") from cause
            if self.chain == "context":         # raised while another exception was being handled
                try:
                    raise OSError("CUDA error")
                except OSError:
                    raise RuntimeError("GPU runtime failure during align(); no results")
            raise RuntimeError("GPU runtime failure during align(); no results")
        return f"{kind}:{payload}:{'gpu' if aligner.use_gpu else 'cpu'}"

    # krill's own signatures (0.1.5 to 0.1.8): a keyword PyFIN misspells is a TypeError here
    def align_reads_variants(self, blow5_path, reads_variants, pore="rna004", use_gpu=None,
                             num_thread=0, cuda_dev_id=0, aligner=None, start=None, batch_size=0):
        extra = {k: v for k, v in (("num_thread", num_thread), ("start", start)) if v}
        return self._run("many", reads_variants, pore=pore, use_gpu=use_gpu, aligner=aligner, **extra)

    def align_read_variants(self, blow5_path, read_id, sequences, pore="rna004", use_gpu=None,
                            num_thread=0, cuda_dev_id=0, aligner=None, start=None):
        extra = {k: v for k, v in (("num_thread", num_thread), ("start", start)) if v}
        return self._run("one", (read_id, sequences), pore=pore, use_gpu=use_gpu, aligner=aligner, **extra)


def _devices(krill):
    return ["gpu" if c[2] else "cpu" for c in krill.calls]


def test_only_the_failed_batch_goes_to_the_cpu_and_the_next_one_is_back_on_the_gpu(caplog):
    krill = _GpuKrill(die_on_calls={1})
    session = ka.KrillSession(krill, "rna004", True, hmm_confidence=False, num_thread=3)
    assert session.use_gpu and session.kmer_size == 9
    assert session.align_reads_variants("s", "A", start=1) == "many:A:gpu"
    with caplog.at_level("WARNING"):
        assert session.align_reads_variants("s", "B", start=2) == "many:B:cpu"      # repeated, not lost
    assert "repeating this batch on the CPU" in caplog.text
    assert session.use_gpu and session.gpu_failures == 1
    assert session.align_reads_variants("s", "C", start=3) == "many:C:gpu"
    assert session.align_read_variants("s", "r", "D") == "one:('r', 'D'):gpu"
    # A on the GPU; B fails there and is repeated on the CPU; C and D on the GPU again
    assert _devices(krill) == ["gpu", "gpu", "cpu", "gpu", "gpu"]
    # the failed call was repeated with the same payload and keywords
    assert [(c[1], c[3]) for c in krill.calls[1:3]] == [("B", {"start": 2}), ("B", {"start": 2})]
    # the failed GPU aligner is never called again: C and D run on a NEW one
    gpu_serials = [c[4] for c in krill.calls if c[2]]
    assert gpu_serials[0] == gpu_serials[1] != gpu_serials[2] == gpu_serials[3]
    # every aligner was built with the same options
    assert [(a.use_gpu, a.kwargs) for a in krill.built] == [
        (True, dict(hmm_confidence=False, num_thread=3)),
        (False, dict(hmm_confidence=False, num_thread=3)),
        (True, dict(hmm_confidence=False, num_thread=3))]


@pytest.mark.parametrize(
    "kwargs", [{}, {"chain": "cause"}, {"chain": "context"}, {"chain": "both"}, {"cyclic": True}],
    ids=["plain", "explicit-cause", "implicit-context", "cause-and-other-context", "reference-cycle"])
def test_the_failed_aligner_is_released_before_its_replacement_is_built(kwargs):
    # A failed aligner still holds its share of the device memory, and destroying it after its
    # replacement exists can break the replacement. A traceback anywhere in the exception chain
    # keeps it alive; so does a reference cycle until a collection runs.
    krill = _GpuKrill(die_on_calls={0, 2}, **kwargs)
    session = ka.KrillSession(krill, "rna002", True)
    session.align_reads_variants("s", "A")
    session.align_read_variants("s", "r", "B")
    assert [r.use_gpu for r in krill.built] == [True, False, True, True]
    gpu_builds = [alive for r, alive in zip(krill.built, krill.failed_alive_at_build) if r.use_gpu]
    assert gpu_builds == [False, False, False]         # no failed aligner alive when a GPU one is built
    assert krill.built[0].ref() is None and krill.built[2].ref() is None


def test_three_failures_give_the_device_up_for_the_whole_process(caplog):
    krill = _GpuKrill(die_on_calls={0, 2, 4})          # every GPU attempt fails
    session = ka.KrillSession(krill, "rna002", True)
    assert ka.MAX_GPU_FAILURES == 3
    with caplog.at_level("WARNING"):
        out = [session.align_reads_variants("s", name) for name in "ABCDE"]
    assert out == [f"many:{name}:cpu" for name in "ABCDE"]          # nothing lost
    # A, B, C: tried on the GPU, repeated on the CPU. D, E: straight to the CPU.
    assert _devices(krill) == ["gpu", "cpu", "gpu", "cpu", "gpu", "cpu", "cpu", "cpu"]
    assert session.gpu_failures == 3 and not session.use_gpu and ka.gpu_given_up()
    assert "failed 3 times in this process" in caplog.text
    assert [r.use_gpu for r in krill.built] == [True, False, True, True]   # ONE CPU aligner, three GPU ones
    assert len({c[4] for c in krill.calls if not c[2]}) == 1
    # a later session of the same process does not touch the GPU at all
    later = ka.KrillSession(krill, "rna002", True)
    assert not later.use_gpu and later.align_reads_variants("s", "F") == "many:F:cpu"
    assert [r.use_gpu for r in krill.built] == [True, False, True, True, False]


def test_the_budget_is_per_process_not_per_session():
    # one-batch intervals: each session sees a single failure, and the device is still given up
    krill = _GpuKrill(die_on_calls={0, 2, 4})
    for name in "ABC":
        session = ka.KrillSession(krill, "rna002", True)
        assert session.use_gpu
        assert session.align_reads_variants("s", name) == f"many:{name}:cpu"
    assert ka.gpu_given_up()
    assert not ka.KrillSession(krill, "rna002", True).use_gpu
    # another device has its own count
    assert not ka.gpu_given_up(1)


def test_one_fault_does_not_give_the_device_up():
    krill = _GpuKrill(die_on_calls={0})
    ka.KrillSession(krill, "rna002", True).align_reads_variants("s", "A")
    assert not ka.gpu_given_up() and ka.KrillSession(krill, "rna002", True).use_gpu


def test_a_gpu_that_cannot_be_rebuilt_leaves_the_work_on_the_cpu(caplog):
    krill = _GpuKrill(die_on_calls={0}, gpu_rebuild_fails=True)
    session = ka.KrillSession(krill, "rna002", True)
    with caplog.at_level("WARNING"):
        assert session.align_reads_variants("s", "A") == "many:A:cpu"
    assert not session.use_gpu and session.aligner is not None
    assert session.align_reads_variants("s", "B") == "many:B:cpu"
    assert _devices(krill) == ["gpu", "cpu", "cpu"]
    assert "no aligner could be rebuilt on GPU 0" in caplog.text
    assert [r.use_gpu for r in krill.built] == [True, False]      # no second CPU aligner was built
    # the device is given up for the process: a later session does not try it again
    krill.gpu_rebuild_fails = False                               # even though it would now succeed
    assert ka.gpu_given_up()
    later = ka.KrillSession(krill, "rna002", True)
    assert not later.use_gpu and [r.use_gpu for r in krill.built] == [True, False, False]


def test_a_repeat_that_fails_on_the_cpu_still_leaves_a_usable_session():
    import pytest

    class _CpuRejects(_GpuKrill):
        def _run(self, kind, payload, *, pore, use_gpu, aligner, **kwargs):
            if not aligner.use_gpu:
                self.calls.append((kind, payload, False, kwargs, aligner.serial))
                raise ValueError("read 0: sequence contains unsupported base")
            return super()._run(kind, payload, pore=pore, use_gpu=use_gpu, aligner=aligner, **kwargs)

    krill = _CpuRejects(die_on_calls={0})
    session = ka.KrillSession(krill, "rna002", True)
    with pytest.raises(ValueError, match="unsupported base"):
        session.align_reads_variants("s", "A")
    assert session.use_gpu and session.aligner.serial == 2                # a new GPU aligner is in place
    assert session.align_reads_variants("s", "B") == "many:B:gpu"


def test_a_cpu_session_never_builds_a_gpu_aligner():
    krill = _GpuKrill()
    session = ka.KrillSession(krill, "rna002", False)
    assert session.align_reads_variants("s", "A") == "many:A:cpu"
    assert [a.use_gpu for a in krill.built] == [False] and session.gpu_failures == 0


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

    krill = _GpuKrill(die_on_calls={0}, cpu_unbuildable=True)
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


# --------------------------------------------------------------------------
# one aligner per process, and several GPU processes on one device
# --------------------------------------------------------------------------
def test_a_process_builds_one_aligner_for_one_set_of_options():
    krill = _GpuKrill()
    first = ka.shared_session(krill, "rna002", True, hmm_confidence=False, num_thread=1)
    again = ka.shared_session(krill, "rna002", True, num_thread=1, hmm_confidence=False)
    assert again is first and len(krill.built) == 1
    # other options are another aligner: results must never depend on who asked first
    assert ka.shared_session(krill, "rna002", True, hmm_confidence=True, num_thread=1) is not first
    assert ka.shared_session(krill, "rna004", True, hmm_confidence=False, num_thread=1) is not first
    assert ka.shared_session(krill, "rna002", False, hmm_confidence=False, num_thread=1) is not first
    assert [(r.use_gpu, r.kwargs["hmm_confidence"]) for r in krill.built] == [
        (True, False), (True, True), (True, False), (False, False)]


def test_the_shared_session_keeps_its_recovery_state_between_calls():
    krill = _GpuKrill(die_on_calls={0})
    session = ka.shared_session(krill, "rna002", True)
    assert session.align_reads_variants("s", "A") == "many:A:cpu"          # fault, repeated on the CPU
    again = ka.shared_session(krill, "rna002", True)
    assert again is session and again.use_gpu and again.gpu_failures == 1
    assert again.align_reads_variants("s", "B") == "many:B:gpu"            # the next interval is on the GPU
    assert [r.use_gpu for r in krill.built] == [True, False, True]         # and nothing was built for it


def test_a_shared_session_without_an_aligner_is_replaced():
    krill = FakeKrill(fail_gpu=True, fail_cpu=True, gpu_capable=False)
    dead = ka.shared_session(krill, "rna002", False)
    assert dead.aligner is None
    krill.fail_cpu = False
    alive = ka.shared_session(krill, "rna002", False)
    assert alive is not dead and alive.aligner is not None
    assert ka.shared_session(krill, "rna002", False) is alive


def test_releasing_the_shared_sessions_frees_their_aligners():
    krill = _GpuKrill()
    session = ka.shared_session(krill, "rna002", True)
    assert krill.built[0].ref() is not None
    del session
    ka.release_shared_sessions()
    assert krill.built[0].ref() is None            # the device memory it held is given back
    ka.shared_session(krill, "rna002", True)
    assert len(krill.built) == 2


class _WithMemFrac(_GpuKrill):
    class Aligner:                                  # only looked at, never built, by gpu_memory_share
        cuda_mem_frac = 0.0


def test_several_gpu_processes_are_each_given_a_share_of_the_device():
    krill = _WithMemFrac()
    assert ka.gpu_memory_share(krill, 0) == {} and ka.gpu_memory_share(krill, 1) == {}
    assert ka.gpu_memory_share(krill, 2) == {"cuda_mem_frac": 0.45}
    assert ka.gpu_memory_share(krill, 4) == {"cuda_mem_frac": 0.225}
    # the shares of processes that build one after the other never add up to the whole device
    for n in (2, 3, 4, 8, 16):
        f, free, taken = ka.gpu_memory_share(krill, n)["cuda_mem_frac"], 1.0, 0.0
        for _ in range(n):
            taken += f * free
            free -= f * free
        assert 0.5 < taken < 0.91 and 0 < f < 1


def test_no_share_is_requested_from_a_backend_that_cannot_take_one():
    assert ka.gpu_memory_share(_GpuKrill(), 4) == {}                       # krill before 0.1.7: no such option
    cpu_only = _WithMemFrac()
    cpu_only.built_with_cuda = False
    assert ka.gpu_memory_share(cpu_only, 4) == {}                          # nothing to share


# --------------------------------------------------------------------------
# a read krill rejects must not take the rest of its batch with it
# --------------------------------------------------------------------------
class _RejectsSomeReads(_GpuKrill):
    """krill validates a whole call: one read with an empty signal fails all of it."""

    built_with_cuda = False

    def __init__(self, bad=(), message="signal is empty"):
        super().__init__()
        self.bad, self.message, self.batches, self.kwargs = set(bad), message, [], []

    def gpu_device_count(self):
        return -1

    def align_reads_variants(self, blow5_path, reads_variants, pore="rna004", use_gpu=None,
                             num_thread=0, cuda_dev_id=0, aligner=None, start=None, batch_size=0):
        self.kwargs.append({"num_thread": num_thread})
        self.batches.append((list(reads_variants), dict(start) if start else None))
        position = 0                 # krill numbers the flattened (read, candidate) entries
        for rid, variants in reads_variants.items():
            for label in variants:
                if rid in self.bad or (rid, label) in self.bad:
                    raise ValueError(f"read {position}: {self.message}")
                position += 1
        return {rid: [{"variant_label": label, "status": 0} for label in v]
                for rid, v in reads_variants.items()}


def test_a_rejected_read_is_split_out_and_the_rest_keep_their_batch_results(caplog):
    krill = _RejectsSomeReads(bad={"r2", "r5"})
    session = ka.KrillSession(krill, "rna002", False)
    reads = {f"r{k}": {"a": "ACGTACGT"} for k in range(8)}
    out, rejected = session.align_reads_variants_keeping_the_rest(
        "s", reads, start={rid: {"a": k} for k, rid in enumerate(reads)})
    assert sorted(rejected) == ["r2", "r5"]
    assert list(out) == [f"r{k}" for k in range(8) if k not in (2, 5)]     # input order kept
    # every call carried exactly the start offsets of its own reads
    assert all(start == {rid: {"a": int(rid[1:])} for rid in rids} for rids, start in krill.batches)
    # every read that came back was aligned in a call with no rejected read in it
    clean_calls = [set(rids) for rids, _ in krill.batches if not set(rids) & {"r2", "r5"}]
    assert set().union(*clean_calls) == set(out)


def test_the_batch_is_halved_not_retried_read_by_read():
    krill = _RejectsSomeReads(bad={"r17", "r40"})
    reads = {f"r{k}": {"a": "ACGTACGT"} for k in range(64)}
    out, rejected = ka.KrillSession(krill, "rna002", False).align_reads_variants_keeping_the_rest("s", reads)
    assert sorted(rejected) == ["r17", "r40"] and len(out) == 62
    # halving finds two bad reads among 64 in about 2 * 2 * log2(64) calls; read by read takes 65
    assert len(krill.batches) <= 30


def test_a_batch_without_rejected_reads_is_one_call():
    krill = _RejectsSomeReads()
    session = ka.KrillSession(krill, "rna002", False)
    out, rejected = session.align_reads_variants_keeping_the_rest("s", {"a": {"x": "ACGTA"}, "b": {"x": "ACGTA"}})
    assert rejected == [] and list(out) == ["a", "b"] and len(krill.batches) == 1
    assert session.align_reads_variants_keeping_the_rest("s", {}) == ({}, [])


def test_every_read_rejected_is_reported_not_raised():
    krill = _RejectsSomeReads(bad={"a", "b", "c"})
    out, rejected = ka.KrillSession(krill, "rna002", False).align_reads_variants_keeping_the_rest(
        "s", {rid: {"x": "ACGTA"} for rid in "abc"})
    assert out == {} and sorted(rejected) == ["a", "b", "c"]


def test_an_error_that_names_no_read_is_not_split_but_raised():
    import pytest

    krill = _RejectsSomeReads(bad={"r1"})
    krill.align_reads_variants_orig = krill.align_reads_variants

    def broken(*a, **k):
        krill.batches.append(None)
        raise ValueError("cuda_mem_frac must be in (0, 1)")

    krill.align_reads_variants = broken
    with pytest.raises(ValueError, match="cuda_mem_frac"):
        ka.KrillSession(krill, "rna002", False).align_reads_variants_keeping_the_rest(
            "s", {f"r{k}": {"x": "ACGTA"} for k in range(4)})
    assert len(krill.batches) == 1                    # no bisection on a call-level error


def test_krills_wording_of_a_per_read_rejection_is_recognised():
    assert ka.is_per_read_rejection(ValueError("read 3: signal is empty"))
    assert ka.is_per_read_rejection(ValueError("read 0: sequence contains unsupported base 'N'"))
    assert not ka.is_per_read_rejection(ValueError("signal is empty"))
    assert not ka.is_per_read_rejection(RuntimeError("read 3: signal is empty"))
    assert not ka.is_per_read_rejection(ValueError("thread 3: x"))


def test_the_reported_position_is_not_taken_for_a_read_index():
    # krill counts (read, candidate) entries; with unequal candidate counts the number in
    # its message is not the index of the read, so the read is found by splitting instead
    # r2's third candidate is entry 5 of the flattened call: taken as a read index, it is r5
    krill = _RejectsSomeReads(bad={("r2", "c2")})
    reads = {f"r{k}": {f"c{j}": "ACGTACGT" for j in range(k % 3 + 1)} for k in range(6)}
    out, rejected = ka.KrillSession(krill, "rna002", False).align_reads_variants_keeping_the_rest(
        "s", reads, start={"r1": {"c0": 4}}, num_thread=2)
    assert rejected == ["r2"] and list(out) == ["r0", "r1", "r3", "r4", "r5"]
    # a partial start mapping stays partial; the other keywords are passed on unchanged
    assert all(start in (None, {}) or start == {"r1": {"c0": 4}} for _, start in krill.batches)
    assert all(kwargs.get("num_thread") == 2 for kwargs in krill.kwargs)


def test_a_gpu_fault_inside_a_half_is_recovered_and_the_split_goes_on():
    class _Both(_RejectsSomeReads):
        built_with_cuda = True

        def gpu_device_count(self):
            return 1

    krill = _Both(bad={"r1"})
    calls = []
    real = krill.align_reads_variants

    def fault_on_second(*args, aligner=None, use_gpu=None, **kwargs):
        calls.append(use_gpu)
        if len(calls) == 2 and use_gpu:
            raise RuntimeError("GPU runtime failure during align(); no results")
        return real(*args, aligner=aligner, use_gpu=use_gpu, **kwargs)

    krill.align_reads_variants = fault_on_second
    session = ka.KrillSession(krill, "rna002", True)
    out, rejected = session.align_reads_variants_keeping_the_rest("s", {f"r{k}": {"a": "ACGTA"} for k in range(4)})
    assert rejected == ["r1"] and list(out) == ["r0", "r2", "r3"]
    assert calls[1:3] == [True, False]           # the half that hit the fault, repeated on the CPU
    assert session.use_gpu                       # and the split goes on with a new GPU aligner
