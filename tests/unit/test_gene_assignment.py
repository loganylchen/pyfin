"""A novel model is grouped with the gene it belongs to, not written as a gene of its own."""
from types import SimpleNamespace

import pytest

from fin.analysis.gene_assignment import assign_novel_genes, novel_gene_id
from fin.analysis.quantification import QuantResult
from fin.io.io_gtf import write_gtf


def _model(cid, exons, source="novel", chrom="chr1", strand="+", gene_id="", abundance=5.0, extent_of=None):
    exons = tuple(sorted(exons))
    return QuantResult(candidate_id=cid, abundance=abundance, confidence=1.0, num_assigned_reads=5,
                       source=source, chrom=chrom, strand=strand, start=exons[0][0], end=exons[-1][1],
                       exons=exons, gene_id=gene_id, extent_of=extent_of)


def _annotation(*transcripts):
    """(transcript_id, gene_id, chrom, strand, exons) -> the reader's `transcripts` mapping."""
    table = {tid: SimpleNamespace(transcript_id=tid, gene_id=gene, chrom=chrom, strand=strand, exons=list(exons))
             for tid, gene, chrom, strand, exons in transcripts}
    return SimpleNamespace(transcripts=table)


GENE_A = ("A1", "geneA", "chr1", "+", [(100, 200), (300, 400), (500, 600)])
GENE_B = ("B1", "geneB", "chr1", "+", [(580, 700), (800, 900), (1000, 1100)])


def _assign(models, annotation=None):
    aggregated = {m.candidate_id: m for m in models}
    stats = assign_novel_genes(aggregated, annotation)
    return {cid: m.gene_id for cid, m in aggregated.items()}, stats


# ------------------------------------------------------------------ a known gene


def test_a_new_isoform_sharing_a_junction_belongs_to_that_gene():
    # n1: an alternative donor, still sharing the junction (200,300) with gene A.
    # n2: skips the middle exon -- its one junction (200,500) is new, its exons are gene A's.
    genes, stats = _assign([_model("n1", [(100, 200), (300, 380), (500, 600)]),
                            _model("n2", [(150, 200), (500, 600)])],
                           _annotation(GENE_A))
    assert genes == {"n1": "geneA", "n2": "geneA"}
    assert (stats["shared_junction"], stats["exon_overlap"], stats["novel_loci"]) == (1, 1, 0)


def test_the_gene_sharing_more_junctions_wins_over_a_read_through_partner():
    # a read-through model: two junctions of gene B, one of gene A
    # (400,500) is gene A's; (700,800) and (900,1000) are gene B's
    model = _model("n", [(300, 400), (500, 600), (650, 700), (800, 900), (1000, 1100)])
    genes, _ = _assign([model], _annotation(GENE_A, GENE_B))
    assert genes["n"] == "geneB"


def test_equal_shared_junctions_are_decided_by_exonic_overlap_then_by_id():
    one_each = _model("n", [(300, 400), (500, 600), (650, 700), (800, 900)])     # (400,500) of A, (700,800) of B
    genes, _ = _assign([one_each], _annotation(GENE_A, GENE_B))
    # A covers 300-400 and 500-600 (200 bases); B covers 580-600, 650-700 and 800-900 (170)
    assert genes["n"] == "geneA"
    twin_a = ("X1", "geneX", "chr1", "+", [(100, 200), (300, 400)])
    twin_b = ("Y1", "geneY", "chr1", "+", [(100, 200), (300, 400)])
    genes, _ = _assign([_model("n", [(100, 200), (300, 400), (450, 480)])], _annotation(twin_b, twin_a))
    assert genes["n"] == "geneX"


def test_a_single_exon_model_goes_to_the_gene_whose_exons_it_overlaps_most():
    genes, _ = _assign([_model("m", [(560, 640)])], _annotation(GENE_A, GENE_B))
    # 40 bases of gene A's last exon (560-600), 60 of gene B's first (580-640)
    assert genes["m"] == "geneB"


def test_inside_an_intron_or_on_the_other_strand_is_not_that_gene():
    genes, stats = _assign([_model("intronic", [(210, 290)]),
                            _model("antisense", [(100, 200), (300, 400)], strand="-"),
                            _model("elsewhere", [(100, 200), (300, 400)], chrom="chr2")],
                           _annotation(GENE_A))
    assert all(g.startswith("novel_gene_") for g in genes.values())
    assert len(set(genes.values())) == 3 and stats["novel_loci"] == 3


def test_an_unexpressed_annotated_transcript_still_defines_its_gene():
    # nothing annotated is among the reported models; the gene is known all the same
    genes, _ = _assign([_model("n", [(100, 200), (300, 400)])], _annotation(GENE_A))
    assert genes["n"] == "geneA"


def test_a_gene_line_parsed_as_an_exonless_transcript_is_ignored():
    phantom = ("geneA", "geneA", "chr1", "+", [])
    genes, _ = _assign([_model("n", [(100, 200), (300, 400)])], _annotation(phantom, GENE_A))
    assert genes["n"] == "geneA"


def test_a_gene_with_transcripts_on_both_strands_is_matched_per_strand():
    plus = ("S1", "SIRV1", "chr1", "+", [(100, 200), (300, 400)])
    minus = ("S2", "SIRV1", "chr1", "-", [(1000, 1100), (1300, 1400)])
    genes, _ = _assign([_model("p", [(100, 200), (300, 400), (450, 470)]),
                        _model("m", [(1000, 1100), (1300, 1400), (1500, 1520)], strand="-"),
                        _model("x", [(1000, 1100), (1300, 1400)], strand="+")],
                       _annotation(plus, minus))
    assert genes["p"] == genes["m"] == "SIRV1"
    assert genes["x"].startswith("novel_gene_")


# ------------------------------------------------------------------ a novel locus


def test_overlapping_novel_models_are_one_locus_transitively():
    a = _model("a", [(100, 200), (300, 400)])
    b = _model("b", [(350, 400), (500, 600)])
    c = _model("c", [(550, 650)])                      # overlaps b only
    d = _model("d", [(5000, 5100), (5300, 5400)])
    genes, stats = _assign([a, b, c, d])
    assert genes["a"] == genes["b"] == genes["c"] != genes["d"]
    assert genes["a"] == novel_gene_id("chr1", "+", ["a", "b", "c"])
    assert (stats["novel_loci"], stats["novel_locus_models"]) == (2, 4)


def test_a_model_nested_in_an_intron_is_its_own_locus():
    host = _model("host", [(100, 200), (900, 1000)])
    nested = _model("nested", [(400, 450), (500, 560)])
    genes, _ = _assign([host, nested])
    assert genes["host"] != genes["nested"]


def test_touching_exons_do_not_overlap():
    genes, _ = _assign([_model("a", [(100, 200)]), _model("b", [(200, 300)])])
    assert genes["a"] != genes["b"]


def test_strands_and_chromosomes_are_never_one_locus():
    same = [(100, 200), (300, 400)]
    genes, _ = _assign([_model("p", same), _model("m", same, strand="-"), _model("o", same, chrom="chr2")])
    assert len(set(genes.values())) == 3


def test_a_novel_model_does_not_inherit_a_gene_through_another_novel_model():
    # `link` extends gene A downstream with a new exon; `beyond` overlaps only that new exon
    link = _model("link", [(500, 600), (2000, 2100)])
    beyond = _model("beyond", [(2050, 2150), (2400, 2500)])
    genes, _ = _assign([link, beyond], _annotation(GENE_A))
    assert genes["link"] == "geneA"                       # overlaps gene A's last exon
    assert genes["beyond"] == novel_gene_id("chr1", "+", ["beyond"])


def test_the_locus_name_does_not_depend_on_the_order_models_arrive_in():
    models = [_model(c, e) for c, e in (("a", [(100, 200), (300, 400)]), ("b", [(350, 400), (500, 600)]),
                                         ("c", [(5000, 5100)]))]
    first, _ = _assign([_model(m.candidate_id, m.exons) for m in models])
    second, _ = _assign([_model(m.candidate_id, m.exons) for m in reversed(models)])
    assert first == second


# ------------------------------------------------------------------ what is left alone


def test_annotated_and_fusion_models_keep_their_gene():
    annotated = _model("A1", GENE_A[4], source="gtf", gene_id="geneA")
    sibling = _model("A1.ext", [(80, 200), (300, 400), (500, 640)], source="gtf", gene_id="geneA", extent_of="A1")
    fusion = _model("f", [(100, 200), (300, 400)], source="fusion", gene_id="f", chrom="chr1::chr2")
    genes, stats = _assign([annotated, sibling, fusion], _annotation(GENE_A))
    assert genes == {"A1": "geneA", "A1.ext": "geneA", "f": "f"}
    assert sum(stats.values()) == 0


def test_a_gene_id_left_by_an_earlier_pass_is_replaced():
    # the pre-filter diagnostic sets gene_id = candidate_id on the same objects
    genes, _ = _assign([_model("n", [(100, 200), (300, 400)], gene_id="n")], _annotation(GENE_A))
    assert genes["n"] == "geneA"


def test_nothing_but_the_gene_id_changes():
    model = _model("n", [(100, 200), (300, 400)], abundance=7.25)
    before = {k: v for k, v in vars(model).items() if k != "gene_id"}
    _assign([model], _annotation(GENE_A))
    assert {k: v for k, v in vars(model).items() if k != "gene_id"} == before


def test_the_written_gene_line_spans_its_members(tmp_path):
    annotated = _model("A1", GENE_A[4], source="gtf", gene_id="geneA")
    novel = _model("n", [(40, 200), (300, 400), (500, 700)])
    lone = _model("z", [(9000, 9100), (9300, 9400)])
    aggregated = {m.candidate_id: m for m in (annotated, novel, lone)}
    assign_novel_genes(aggregated, _annotation(GENE_A))
    path = tmp_path / "out.gtf"
    write_gtf(aggregated, str(path))
    genes = [line.split("\t") for line in path.read_text().splitlines() if "\tgene\t" in line]
    spans = {f[8].split('"')[1]: (int(f[3]), int(f[4])) for f in genes}
    assert spans == {"geneA": (41, 700), novel_gene_id("chr1", "+", ["z"]): (9001, 9400)}
    transcript_genes = {line.split('transcript_id "')[1].split('"')[0]: line.split('gene_id "')[1].split('"')[0]
                        for line in path.read_text().splitlines() if "\ttranscript\t" in line}
    assert transcript_genes == {"A1": "geneA", "n": "geneA", "z": novel_gene_id("chr1", "+", ["z"])}


@pytest.mark.parametrize("reader", [None, SimpleNamespace(transcripts={})])
def test_without_an_annotation_every_model_is_in_a_novel_locus(reader):
    genes, stats = _assign([_model("a", [(100, 200), (300, 400)]), _model("b", [(150, 200), (300, 420)])], reader)
    assert genes["a"] == genes["b"] == novel_gene_id("chr1", "+", ["a", "b"])
    assert stats == {"shared_junction": 0, "exon_overlap": 0, "novel_locus_models": 2, "novel_loci": 1}


def test_an_empty_exon_overlaps_nothing():
    # (150, 150) lies inside gene A's first exon but holds no base
    genes, stats = _assign([_model("e", [(150, 150), (5000, 5100)])], _annotation(GENE_A))
    assert genes["e"].startswith("novel_gene_") and stats["exon_overlap"] == 0


def test_a_gene_id_the_annotation_puts_on_two_chromosomes_is_not_offered():
    # a gene written once cannot span two chromosomes; a model that would join it is a locus of its own
    here = ("P1", "geneP", "chr1", "+", [(100, 200), (300, 400)])
    there = ("P2", "geneP", "chr2", "+", [(100, 200), (300, 400)])
    genes, _ = _assign([_model("n1", [(100, 200), (300, 400), (500, 520)]),
                        _model("n2", [(100, 200), (300, 400), (500, 520)], chrom="chr2")],
                       _annotation(here, there, GENE_B))
    assert genes["n1"].startswith("novel_gene_") and genes["n2"].startswith("novel_gene_")
    assert genes["n1"] != genes["n2"]


def test_a_model_without_a_chromosome_is_left_alone():
    model = _model("x", [(100, 200)], chrom="", gene_id="x")
    genes, stats = _assign([model], _annotation(GENE_A))
    assert genes["x"] == "x" and sum(stats.values()) == 0


def test_the_gene_record_is_placed_where_it_says_it_is(tmp_path):
    # the first transcript inserted is the later one by start: the record must still
    # be sorted, and say chromosome and strand, by the first transcript by start
    late = _model("late", [(9000, 9100), (9300, 9400)], source="gtf", gene_id="G", chrom="chr2", strand="-")
    early = _model("early", [(100, 200), (300, 400)], source="gtf", gene_id="G", chrom="chr2", strand="+")
    other = _model("o", [(5000, 5100), (5300, 5400)], source="gtf", gene_id="H", chrom="chr2")
    path = tmp_path / "out.gtf"
    write_gtf({"late": late, "o": other, "early": early}, str(path))
    gene_lines = [line.split("\t") for line in path.read_text().splitlines() if "\tgene\t" in line]
    assert [(f[0], f[3], f[4], f[6], f[8]) for f in gene_lines] == [
        ("chr2", "101", "9400", "+", 'gene_id "G";'), ("chr2", "5001", "5400", "+", 'gene_id "H";')]
    strands = {line.split('transcript_id "')[1].split('"')[0]: line.split("\t")[6]
               for line in path.read_text().splitlines() if "\ttranscript\t" in line}
    assert strands == {"early": "+", "late": "-", "o": "+"}


def test_the_gene_order_follows_the_transcript_the_record_is_written_from(tmp_path):
    # G's first transcript in insertion order is on chr9; sorted by start, its first is on chr1.
    # The old writer placed G by the chr9 transcript but wrote it as chr1 -- after H on chr5.
    g_late = _model("g_late", [(100, 200), (300, 400)], source="gtf", gene_id="G", chrom="chr9")
    g_early = _model("g_early", [(50, 150), (250, 350)], source="gtf", gene_id="G", chrom="chr1")
    h = _model("h", [(10, 60), (90, 120)], source="gtf", gene_id="H", chrom="chr5")
    path = tmp_path / "out.gtf"
    write_gtf({"g_late": g_late, "h": h, "g_early": g_early}, str(path))
    gene_lines = [line.split("\t") for line in path.read_text().splitlines() if "\tgene\t" in line]
    assert [(f[0], f[8]) for f in gene_lines] == [("chr1", 'gene_id "G";'), ("chr5", 'gene_id "H";')]
