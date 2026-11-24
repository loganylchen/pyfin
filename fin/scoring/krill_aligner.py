"""Shared krill aligner builder honoring ``use_gpu`` with a CPU fallback.

Every production krill eventalign step requests GPU when the pipeline is run with
``use_gpu=True`` (CLI ``--gpu``), but a GPU-less host (or a GPU build error) must
NOT abort the run -- it falls back to CPU. krill takes ``use_gpu`` on BOTH
``krill.Aligner(...)`` and the matching ``align_read_variants(...)`` call, so the
two must agree on the device: if the aligner GPU-init falls back to CPU, the
eventalign call has to use CPU too. This helper centralizes that logic and
returns the *effective* device so callers can keep the two in sync.
"""
from __future__ import annotations

import gc
import logging
import os
import re
from typing import Dict, Optional, Tuple

logger = logging.getLogger(__name__)

# krill validates a whole call at once: ONE sequence with a base outside this
# alphabet, or shorter than the pore's k-mer, makes align() raise for every
# read of the batch. Callers check each sequence with ``eventalignable`` first.
_NOT_EVENTALIGNABLE = re.compile(r"[^ACGTUacgtu]")
_KMER_SIZE = {"rna002": 5, "r9": 5, "rna004": 9}
# How krill (0.1.7 and later) words a CUDA error or GPU allocation failure
# during align(). Earlier versions exited the process instead.
GPU_RUNTIME_FAILURE = "GPU runtime failure"


def pore_kmer_size(pore: str, aligner=None) -> int:
    """k-mer length of the pore model: 5 for RNA002, 9 for RNA004.

    Asked of the aligner when it says (``kmer_center``), otherwise taken from
    the pore name; an unknown name gets the larger size, which only makes the
    check stricter.
    """
    center = getattr(aligner, "kmer_center", None)
    if isinstance(center, int) and center > 0:
        return 2 * center + 1
    return _KMER_SIZE.get(str(pore).lower(), 9)


def eventalignable(sequence: str, kmer_size: int) -> bool:
    """True when krill will accept ``sequence``: A/C/G/T/U only, at least one k-mer."""
    return len(sequence) >= kmer_size and _NOT_EVENTALIGNABLE.search(sequence) is None


def unmodelled_kmer(kmer: str) -> bool:
    """True for the all-N k-mer krill reports on an event its HMM rejected.

    Its length is the pore's k-mer length (NNNNN on RNA002, nine Ns on
    RNA004), so it is recognised by content, never by a literal.
    """
    return bool(kmer) and not kmer.strip("N")


def is_gpu_runtime_failure(exc: BaseException) -> bool:
    return isinstance(exc, RuntimeError) and GPU_RUNTIME_FAILURE in str(exc)


# How krill words a value it rejects in one read of a call ("read 3: signal is
# empty"). The whole call fails with it, every other read included.
_PER_READ_REJECTION = re.compile(r"^read \d+: ")


def is_per_read_rejection(exc: BaseException) -> bool:
    return isinstance(exc, ValueError) and _PER_READ_REJECTION.match(str(exc)) is not None


# GPU runtime failures seen by this process, per CUDA device. One fault costs
# one batch a detour through the CPU; a device that keeps failing is given up
# for the rest of the process, so that thousands of intervals do not each
# build a GPU aligner (0.9 of the free device memory) only to see it fail.
MAX_GPU_FAILURES = 3
_gpu_failures: Dict[int, int] = {}


def gpu_given_up(device: int = 0) -> bool:
    return _gpu_failures.get(device, 0) >= MAX_GPU_FAILURES


def _drop_tracebacks(exc: BaseException) -> None:
    """Clear the traceback of ``exc`` and of every exception it chains to.

    A traceback keeps its frames alive, and with them the aligner that failed.
    """
    seen, todo = set(), [exc]
    while todo:
        exc = todo.pop()
        if exc is None or id(exc) in seen:
            continue
        seen.add(id(exc))
        exc.__traceback__ = None
        todo += [exc.__cause__, exc.__context__]      # the two can be different exceptions


def krill_thread_count() -> int:
    """krill ``num_thread`` from the ``KRILL_THREADS`` env var (default 0 = auto).

    A malformed value must not change scoring behavior, so anything that does not
    parse as a non-negative int falls back to ``0`` with a warning rather than
    raising (which would silently disable a signal leg).
    """
    raw = os.environ.get("KRILL_THREADS", "0")
    try:
        n = int(raw)
    except (TypeError, ValueError):
        logger.warning("KRILL_THREADS=%r is not an int; using 0 (auto)", raw)
        return 0
    if n < 0:
        logger.warning("KRILL_THREADS=%r is negative; using 0 (auto)", raw)
        return 0
    return n


_WARNED_KRILL_CPU_ONLY = False


def _safe_gpu_count(krill):
    """``krill.gpu_device_count()`` guarded (returns the raw value or 'err')."""
    try:
        return krill.gpu_device_count()
    except Exception:  # noqa: BLE001
        return "err"


def krill_gpu_available(krill) -> bool:
    """True iff this krill BUILD can actually score on a GPU right now.

    A CPU-only krill build accepts ``use_gpu=True`` but silently scores on the CPU
    (only a ``UserWarning``), so the requested ``use_gpu`` reflects intent, NOT
    reality. The real backend is ``krill.built_with_cuda`` (a bool ATTRIBUTE, not a
    call -- calling it raises ``TypeError``) AND a live device
    (``gpu_device_count() > 0``; a CPU-only build returns ``-1``). Any error ->
    treat as CPU (fail-safe).
    """
    try:
        return bool(getattr(krill, "built_with_cuda", False)) and int(krill.gpu_device_count()) > 0
    except Exception:  # noqa: BLE001 - defensive; unknown krill build
        return False


def make_krill_aligner(
    krill,
    pore: str,
    use_gpu: bool,
    *,
    gpu_only: bool = False,
    **kwargs,
) -> Tuple[Optional[object], bool]:
    """Build a krill aligner honoring ``use_gpu``, GPU->CPU fallback on init error.

    Args:
        krill: imported krill module.
        pore: krill pore model.
        use_gpu: request GPU; on init failure retry once on CPU.
        gpu_only: with ``use_gpu``, return ``(None, False)`` instead of a CPU
            aligner when no GPU aligner can be had (the caller has a CPU one).
        **kwargs: forwarded verbatim to ``krill.Aligner`` (e.g.
            ``hmm_confidence``, ``polya``, ``num_thread``).

    Returns:
        ``(aligner, effective_gpu)``. ``effective_gpu`` reflects the device the
        returned aligner actually built on, so the matching
        ``align_read_variants`` call can pass the same flag. ``(None, False)``
        when even the CPU build fails -- the caller should treat that as
        "krill unavailable" and degrade gracefully -- and, with ``gpu_only``,
        when no GPU aligner can be had (no CPU build is attempted then).
    """
    # HONEST backend: a CPU-only krill build would score on the CPU even when we
    # pass use_gpu=True (silent, only a UserWarning), and returning use_gpu=True
    # would make the caller mislabel the eventalign as GPU. Trust the build, not
    # the request: only claim GPU when krill can actually use one.
    want_gpu = bool(use_gpu)
    given_up = want_gpu and gpu_given_up(int(kwargs.get("cuda_dev_id", 0) or 0))
    effective = want_gpu and not given_up and krill_gpu_available(krill)
    if gpu_only and want_gpu and not effective:
        return None, False
    if want_gpu and not effective and not given_up:
        global _WARNED_KRILL_CPU_ONLY
        if not _WARNED_KRILL_CPU_ONLY:
            logger.warning(
                "krill --gpu requested but this krill build scores on CPU "
                "(built_with_cuda=%s, gpu_device_count=%s); signal eventalign runs "
                "on CPU. For GPU eventalign install krill==<ver>+cu122 from the "
                "cu122 index. (This warning is emitted once per process.)",
                getattr(krill, "built_with_cuda", False),
                _safe_gpu_count(krill),
            )
            _WARNED_KRILL_CPU_ONLY = True
    try:
        return krill.Aligner(pore=pore, use_gpu=effective, **kwargs), effective
    except Exception as exc:  # noqa: BLE001 - krill raises broad errors
        if effective and gpu_only:
            logger.warning("krill GPU aligner init failed (%s)", exc)
            return None, False
        if effective:
            logger.warning(
                "krill GPU aligner init failed (%s); retrying on CPU", exc
            )
            try:
                return krill.Aligner(pore=pore, use_gpu=False, **kwargs), False
            except Exception as exc2:  # noqa: BLE001
                logger.warning("krill CPU aligner init failed (%s); skipping", exc2)
                return None, False
        logger.warning("krill aligner init failed (%s); skipping", exc)
        return None, False


class KrillSession:
    """The krill aligner for a stretch of work, with recovery from a GPU fault.

    After a GPU runtime failure krill returns no results for that call and the
    aligner refuses every later call. Left alone, each remaining batch would
    fail in turn and its reads would quietly lose their signal evidence.

    The session treats the fault as that batch's problem: the failed call is
    repeated on a CPU aligner (built once, with the same options), and a fresh
    GPU aligner is built for the calls that follow. Only when the device has
    failed ``MAX_GPU_FAILURES`` times in this process, or no GPU aligner can
    be rebuilt, does the work stay on the CPU -- from then on in every session
    of the process. CPU and GPU eventalign differ slightly on a few percent of
    reads, so every repeat is logged.

    ``aligner`` is ``None`` when no aligner could be built at all, or when the
    GPU failed and no CPU aligner could be built for the repeat; callers check
    it as they checked ``make_krill_aligner``'s result. A session without an
    aligner refuses calls: handing ``aligner=None`` to krill would make it
    build one of its own for every call.
    """

    def __init__(self, krill, pore: str, use_gpu: bool, **aligner_kwargs):
        self.krill = krill
        self.pore = pore
        self.aligner_kwargs = aligner_kwargs
        self.device = int(aligner_kwargs.get("cuda_dev_id", 0) or 0)
        self.aligner, self.use_gpu = make_krill_aligner(krill, pore, use_gpu, **aligner_kwargs)
        self.gpu_failures = 0
        self._cpu_aligner = None

    @property
    def kmer_size(self) -> int:
        return pore_kmer_size(self.pore, self.aligner)

    def run(self, call):
        """``call(aligner, use_gpu)`` on the session's aligner.

        After a GPU runtime failure the call is made once more, on a CPU
        aligner. Any other exception is the caller's.
        """
        if self.aligner is None:
            raise RuntimeError("krill aligner unavailable")
        try:
            return call(self.aligner, self.use_gpu)
        except RuntimeError as exc:
            if not is_gpu_runtime_failure(exc):
                raise
            failure = exc
        # Outside the handler on purpose, and without tracebacks: their frames
        # hold the failed aligner. With krill 0.1.7 it has to be gone before a
        # new GPU aligner is built -- it still holds its share of the device
        # memory, and destroying it after its replacement exists can break the
        # replacement. krill 0.1.8 releases that memory at the moment of the
        # failure; releasing the object early costs nothing there.
        _drop_tracebacks(failure)
        return self._repeat_on_cpu(call, failure)

    def _repeat_on_cpu(self, call, failure: BaseException):
        self.gpu_failures += 1
        _gpu_failures[self.device] = _gpu_failures.get(self.device, 0) + 1
        self.aligner, self.use_gpu = None, False       # the failed aligner is never used again
        if self._cpu_aligner is None:
            self._cpu_aligner, _ = make_krill_aligner(
                self.krill, self.pore, False, **self.aligner_kwargs)
        if self._cpu_aligner is None:
            raise failure
        logger.warning(
            "krill GPU failure (%s); repeating this batch on the CPU. CPU and GPU "
            "eventalign differ slightly on a few percent of reads.", failure,
        )
        try:
            return call(self._cpu_aligner, False)
        finally:
            self._choose_next_aligner()

    def _choose_next_aligner(self) -> None:
        """After a GPU failure: a new GPU aligner, unless the device is given up."""
        self.aligner, self.use_gpu = self._cpu_aligner, False
        if gpu_given_up(self.device):
            logger.warning(
                "krill: GPU %d failed %d times in this process; its signal work "
                "runs on the CPU from here on", self.device, _gpu_failures[self.device],
            )
            return
        gc.collect()        # the failed aligner must be gone before a new one is built
        aligner, on_gpu = make_krill_aligner(
            self.krill, self.pore, True, gpu_only=True, **self.aligner_kwargs)
        if aligner is None or not on_gpu:
            # a device that will not take a new aligner is given up like one that keeps failing
            _gpu_failures[self.device] = max(_gpu_failures.get(self.device, 0), MAX_GPU_FAILURES)
            logger.warning(
                "krill: no aligner could be rebuilt on GPU %d; this process does its "
                "signal work on the CPU from here on", self.device)
            return
        self.aligner, self.use_gpu = aligner, True

    def align_reads_variants(self, signal_path, reads_variants, **call_kwargs):
        return self.run(lambda aligner, use_gpu: self.krill.align_reads_variants(
            signal_path, reads_variants, pore=self.pore, use_gpu=use_gpu, aligner=aligner, **call_kwargs))

    def align_reads_variants_keeping_the_rest(self, signal_path, reads_variants, **call_kwargs):
        """``align_reads_variants`` that leaves out the reads krill rejects.

        krill fails a whole call when one read in it has a value it cannot take
        -- an empty signal, a non-positive range or sampling rate, a sequence
        shorter than the k-mer -- and names that read's position in the error.
        The batch is then split in halves and each half aligned again, down to
        the single read that is rejected; every other read keeps its result
        from a batch call. A sample with no such read pays nothing.

        Returns ``(results, rejected_read_ids)``. Any other exception is the
        caller's, as with ``align_reads_variants``.
        """
        rejected: list = []
        start = call_kwargs.pop("start", None)

        def align(items):
            kwargs = dict(call_kwargs)
            if start is not None:
                kwargs["start"] = {rid: start[rid] for rid, _ in items if rid in start}
            try:
                return self.align_reads_variants(signal_path, dict(items), **kwargs)
            except ValueError as exc:
                if not is_per_read_rejection(exc):
                    raise
                if len(items) == 1:
                    rejected.append(items[0][0])
                    return {}
                half = len(items) // 2
                out = dict(align(items[:half]))
                out.update(align(items[half:]))
                return out

        items = list(reads_variants.items())
        return (align(items) if items else {}), rejected

    def align_read_variants(self, signal_path, read_id, sequences, **call_kwargs):
        return self.run(lambda aligner, use_gpu: self.krill.align_read_variants(
            signal_path, read_id, sequences, pore=self.pore, use_gpu=use_gpu, aligner=aligner, **call_kwargs))


# One session per process and set of aligner options, for work that comes in
# many small pieces (the junction scoring is called once per interval). A GPU
# aligner reserves its share of the device memory when it is built, so
# building one per interval pays that allocation thousands of times; krill's
# rule is one aligner, reused. Each interval worker is a process and gets its
# own.
_shared_sessions: Dict[tuple, KrillSession] = {}


def shared_session(krill, pore: str, use_gpu: bool, **aligner_kwargs) -> KrillSession:
    """This process's session for these aligner options, built at first use.

    A session left without an aligner (nothing could be built) is replaced, so
    a later call tries again, as building a session per call did.
    """
    key = (krill, pore, bool(use_gpu), tuple(sorted(aligner_kwargs.items())))
    session = _shared_sessions.get(key)
    if session is None or session.aligner is None:
        session = _shared_sessions[key] = KrillSession(krill, pore, use_gpu, **aligner_kwargs)
    return session


def release_shared_sessions() -> None:
    """Drop the shared sessions, and with them the device memory their aligners hold.

    Called when the interval work of a process is over: what follows in the
    same process (the sample-level poly(A) passes, the fusion analysis) builds
    its own GPU aligner and needs the memory.
    """
    _shared_sessions.clear()
    gc.collect()


def gpu_memory_share(krill, gpu_processes: int) -> Dict[str, float]:
    """Aligner options with which ``gpu_processes`` processes share one device.

    A GPU aligner takes 0.9 of the device's FREE memory when it is built and
    keeps it. With several GPU workers the first would leave the second a
    tenth of the device and the third a hundredth. Each is told to take
    ``0.9 / gpu_processes`` of what is free instead (krill 0.1.7 and later;
    older versions have no such option and get none). The shares are not
    equal -- each is a fraction of what the earlier ones left -- but none
    starves. Reads that do not fit a worker's share are aligned on the CPU by
    krill itself.
    """
    if gpu_processes <= 1 or not krill_gpu_available(krill):
        return {}
    if not hasattr(getattr(krill, "Aligner", None), "cuda_mem_frac"):
        return {}
    return {"cuda_mem_frac": round(0.9 / gpu_processes, 4)}
