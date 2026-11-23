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

import logging
import os
import re
from typing import Optional, Tuple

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
    **kwargs,
) -> Tuple[Optional[object], bool]:
    """Build a krill aligner honoring ``use_gpu``, GPU->CPU fallback on init error.

    Args:
        krill: imported krill module.
        pore: krill pore model.
        use_gpu: request GPU; on init failure retry once on CPU.
        **kwargs: forwarded verbatim to ``krill.Aligner`` (e.g.
            ``hmm_confidence``, ``polya``, ``num_thread``).

    Returns:
        ``(aligner, effective_gpu)``. ``effective_gpu`` reflects the device the
        returned aligner actually built on, so the matching
        ``align_read_variants`` call can pass the same flag. ``(None, False)``
        only when even the CPU build fails -- caller should treat that as
        "krill unavailable" and degrade gracefully.
    """
    # HONEST backend: a CPU-only krill build would score on the CPU even when we
    # pass use_gpu=True (silent, only a UserWarning), and returning use_gpu=True
    # would make the caller mislabel the eventalign as GPU. Trust the build, not
    # the request: only claim GPU when krill can actually use one.
    want_gpu = bool(use_gpu)
    effective = want_gpu and krill_gpu_available(krill)
    if want_gpu and not effective:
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
    """One krill aligner for a stretch of work, replaced by a CPU one if the GPU fails.

    After a GPU runtime failure krill returns no results for that call and the
    aligner refuses every later call. Left alone, each remaining batch of the
    interval would fail in turn and its reads would quietly lose their signal
    evidence. The session rebuilds the aligner on the CPU with the same
    options, repeats the failed call there, and stays on the CPU. CPU and GPU
    eventalign differ slightly on a few percent of reads, so the switch is
    logged.

    ``aligner`` is ``None`` when no aligner could be built at all, or when the
    GPU failed and no CPU aligner could replace it; callers check it as they
    checked ``make_krill_aligner``'s result. A session without an aligner
    refuses calls: handing ``aligner=None`` to krill would make it build one
    of its own for every call.
    """

    def __init__(self, krill, pore: str, use_gpu: bool, **aligner_kwargs):
        self.krill = krill
        self.pore = pore
        self.aligner_kwargs = aligner_kwargs
        self.aligner, self.use_gpu = make_krill_aligner(krill, pore, use_gpu, **aligner_kwargs)

    @property
    def kmer_size(self) -> int:
        return pore_kmer_size(self.pore, self.aligner)

    def to_cpu(self, exc: BaseException) -> None:
        """Replace the aligner by a CPU one; raise ``exc`` if that is impossible."""
        logger.warning(
            "krill GPU failure (%s); continuing this work on the CPU. CPU and GPU "
            "eventalign differ slightly on a few percent of reads.", exc,
        )
        # the GPU aligner is unusable whatever happens next: never keep it
        self.aligner, self.use_gpu = None, False
        aligner, _ = make_krill_aligner(self.krill, self.pore, False, **self.aligner_kwargs)
        if aligner is None:
            raise exc
        self.aligner = aligner

    def _call(self, name: str, signal_path, payload, **call_kwargs):
        if self.aligner is None:
            raise RuntimeError("krill aligner unavailable")

        def run():
            return getattr(self.krill, name)(
                signal_path, *payload, pore=self.pore, use_gpu=self.use_gpu,
                aligner=self.aligner, **call_kwargs,
            )
        try:
            return run()
        except RuntimeError as exc:
            if not is_gpu_runtime_failure(exc):
                raise
            self.to_cpu(exc)
            return run()

    def align_reads_variants(self, signal_path, reads_variants, **call_kwargs):
        return self._call("align_reads_variants", signal_path, (reads_variants,), **call_kwargs)

    def align_read_variants(self, signal_path, read_id, sequences, **call_kwargs):
        return self._call("align_read_variants", signal_path, (read_id, sequences), **call_kwargs)
