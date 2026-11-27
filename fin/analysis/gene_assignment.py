"""Which gene a novel transcript model belongs to.

A novel model used to be written as a gene of its own (``gene_id`` equal to
its ``transcript_id``): a new isoform of a known gene was not counted with that
gene, and ten de novo isoforms of one locus were ten genes. Nothing about the
models changes here -- only how they are grouped.

Rules, per chromosome and strand:

1. **A known gene.** A novel model that shares an exact splice junction with an
   annotated transcript belongs to that transcript's gene. With several genes,
   the one sharing the most junctions; then the one with the largest exonic
   overlap; then the smaller gene id. A model sharing no junction (a
   single-exon model, or one whose junctions are all new) belongs to the gene
   whose annotated exons it overlaps most, by at least one base.
   Every annotated transcript counts, expressed or not: membership in a gene is
   a statement about the locus, not about what else was reported. A gene id
   the annotation places on more than one chromosome is not offered: the
   output writes one record per gene, and that record cannot span two
   chromosomes.
2. **A novel locus.** The remaining models are grouped by same-strand exonic
   overlap, transitively: the usual definition of a locus. A model inside an
   intron of another, sharing no exonic base with it, is a locus of its own;
   so is a model antisense to a gene.

A novel locus is named ``novel_gene_<16 hex>`` from its chromosome, strand and
member ids, so the name does not depend on the order models are visited.

Rule 1 is applied to each model on its own: a model that only overlaps another
*novel* model of a known gene does not inherit that gene. That keeps one
read-through model from pulling a neighbouring locus into a gene.
"""
from __future__ import annotations

import hashlib
import logging
from collections import defaultdict
from typing import Dict, Iterable, List, Optional, Tuple

logger = logging.getLogger(__name__)

_BIN_SHIFT = 14          # 16 kb bins for the annotated-exon lookup

Exon = Tuple[int, int]   # 0-based, half-open


def _introns(exons: Iterable[Exon]) -> List[Tuple[int, int]]:
    ordered = sorted(exons)
    return [(ordered[i][1], ordered[i + 1][0]) for i in range(len(ordered) - 1)]


def _is_groupable(qr) -> bool:
    """A novel model with a place on the genome (fusion and annotated models keep their gene)."""
    chrom = getattr(qr, "chrom", "") or ""
    return (getattr(qr, "source", None) == "novel" and bool(getattr(qr, "exons", ()))
            and bool(chrom) and "::" not in chrom)


class _AnnotationIndex:
    """Annotated junctions and exons of the (chromosome, strand) pairs that hold novel models."""

    def __init__(self, transcripts, wanted):
        self.junction_genes: Dict[tuple, Dict[Tuple[int, int], set]] = defaultdict(lambda: defaultdict(set))
        self.exon_bins: Dict[tuple, Dict[int, set]] = defaultdict(lambda: defaultdict(set))
        transcripts = list(transcripts)
        chroms: Dict[str, set] = defaultdict(set)
        for transcript in transcripts:
            if getattr(transcript, "exons", None) and transcript.gene_id:
                chroms[transcript.gene_id].add(transcript.chrom)
        self.split_genes = {gene for gene, names in chroms.items() if len(names) > 1}
        for transcript in transcripts:
            key = (transcript.chrom, transcript.strand)
            exons = getattr(transcript, "exons", None)
            if (key not in wanted or not exons or not transcript.gene_id
                    or transcript.gene_id in self.split_genes):
                continue                        # a `gene` line parses to a transcript without exons
            for intron in _introns(exons):
                self.junction_genes[key][intron].add(transcript.gene_id)
            bins = self.exon_bins[key]
            for start, end in exons:
                if end <= start:
                    continue
                for b in range(start >> _BIN_SHIFT, ((end - 1) >> _BIN_SHIFT) + 1):
                    bins[b].add((start, end, transcript.gene_id))

    def shared_junctions(self, key, exons) -> Dict[str, int]:
        table = self.junction_genes.get(key)
        counts: Dict[str, int] = defaultdict(int)
        if table:
            for intron in _introns(exons):
                for gene in table.get(intron, ()):
                    counts[gene] += 1
        return counts

    def exonic_overlap(self, key, exons) -> Dict[str, int]:
        """Bases of the model's exons covered by each gene's annotated exons (each base once per gene)."""
        bins = self.exon_bins.get(key)
        covered: Dict[str, List[Exon]] = defaultdict(list)
        if bins:
            for start, end in exons:
                if end <= start:
                    continue                    # an empty exon overlaps nothing
                seen = set()
                for b in range(start >> _BIN_SHIFT, ((end - 1) >> _BIN_SHIFT) + 1):
                    for a_start, a_end, gene in bins.get(b, ()):
                        if a_start < end and a_end > start and (a_start, a_end, gene) not in seen:
                            seen.add((a_start, a_end, gene))
                            covered[gene].append((max(a_start, start), min(a_end, end)))
        lengths = {gene: _union_length(pieces) for gene, pieces in covered.items()}
        return {gene: n for gene, n in lengths.items() if n > 0}


def _union_length(pieces: List[Exon]) -> int:
    total, reach = 0, None
    for start, end in sorted(pieces):
        if reach is None or start > reach:
            total += end - start
            reach = end
        elif end > reach:
            total += end - reach
            reach = end
    return total


def _known_gene(index: _AnnotationIndex, key, exons) -> Tuple[Optional[str], str]:
    shared = index.shared_junctions(key, exons)
    overlap = None
    if shared:
        best = max(shared.values())
        genes = sorted(g for g, n in shared.items() if n == best)
        if len(genes) > 1:
            overlap = index.exonic_overlap(key, exons)
            genes.sort(key=lambda g: (-overlap.get(g, 0), g))
        return genes[0], "shared_junction"
    overlap = index.exonic_overlap(key, exons)
    if overlap:
        return min(overlap, key=lambda g: (-overlap[g], g)), "exon_overlap"
    return None, ""


def _novel_loci(models: List) -> List[List]:
    """Groups of models connected by same-strand exonic overlap (``models`` share chromosome and strand)."""
    parent = list(range(len(models)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    exons = sorted((start, end, i) for i, qr in enumerate(models) for start, end in qr.exons if end > start)
    reach, anchor = None, None
    for start, end, i in exons:
        if reach is not None and start < reach:
            # overlaps the exon that reaches furthest so far, which is in the anchor's group
            parent[root(i)] = root(anchor)
            if end > reach:
                reach = end
        else:
            reach, anchor = end, i
    groups: Dict[int, List] = defaultdict(list)
    for i, qr in enumerate(models):
        groups[root(i)].append(qr)
    return list(groups.values())


def novel_gene_id(chrom: str, strand: str, member_ids: Iterable[str]) -> str:
    text = "|".join([chrom, strand, *sorted(member_ids)])
    return "novel_gene_" + hashlib.sha1(text.encode()).hexdigest()[:16]


def assign_novel_genes(aggregated: Dict[str, "object"], gtf_reader=None) -> Dict[str, int]:
    """Set ``gene_id`` on every novel model of ``aggregated``; return what was done.

    Annotated and fusion models are not touched. Returns counts:
    ``shared_junction``, ``exon_overlap`` (models placed in a known gene),
    ``novel_locus_models`` and ``novel_loci``.
    """
    novel = [qr for _cid, qr in sorted(aggregated.items()) if _is_groupable(qr)]
    stats = {"shared_junction": 0, "exon_overlap": 0, "novel_locus_models": 0, "novel_loci": 0}
    if not novel:
        return stats
    by_key: Dict[tuple, List] = defaultdict(list)
    for qr in novel:
        by_key[(qr.chrom, qr.strand)].append(qr)
    transcripts = getattr(gtf_reader, "transcripts", None) if gtf_reader is not None else None
    index = _AnnotationIndex(transcripts.values(), set(by_key)) if transcripts else None
    for key in sorted(by_key):
        remaining = []
        for qr in by_key[key]:
            gene, how = _known_gene(index, key, qr.exons) if index is not None else (None, "")
            if gene is None:
                remaining.append(qr)
            else:
                qr.gene_id = gene
                stats[how] += 1
        for locus in _novel_loci(remaining):
            gene = novel_gene_id(key[0], key[1], (qr.candidate_id for qr in locus))
            for qr in locus:
                qr.gene_id = gene
            stats["novel_loci"] += 1
            stats["novel_locus_models"] += len(locus)
    logger.info(
        "Gene assignment of %d novel models: %d to a known gene by a shared junction, %d by exon "
        "overlap; %d in %d novel loci",
        len(novel), stats["shared_junction"], stats["exon_overlap"],
        stats["novel_locus_models"], stats["novel_loci"])
    return stats


__all__ = ["assign_novel_genes", "novel_gene_id"]
