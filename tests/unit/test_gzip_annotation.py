"""A gzipped annotation is read like the plain file.

GENCODE and Ensembl distribute the GTF as ``.gtf.gz``. The input checks accepted
it and the pipeline then opened it as text and died with a UnicodeDecodeError.
"""
import gzip

import pytest

from fin.io.io_gtf import GTFReader
from fin.pipeline.config import gtf_has_usable_guide
from fin.utils.textio import is_gzip, open_text

GTF = (
    'chr1\tsrc\tgene\t11\t400\t.\t+\t.\tgene_id "g"; gene_name "G";\n'
    'chr1\tsrc\ttranscript\t11\t400\t.\t+\t.\tgene_id "g"; transcript_id "t1"; gene_name "G";\n'
    'chr1\tsrc\texon\t11\t100\t.\t+\t.\tgene_id "g"; transcript_id "t1"; gene_name "G";\n'
    'chr1\tsrc\texon\t301\t400\t.\t+\t.\tgene_id "g"; transcript_id "t1"; gene_name "G";\n'
    'chr1\tsrc\ttranscript\t11\t170\t.\t+\t.\tgene_id "g"; transcript_id "t2"; gene_name "G";\n'
    'chr1\tsrc\texon\t11\t170\t.\t+\t.\tgene_id "g"; transcript_id "t2"; gene_name "G";\n'
)


def _files(tmp_path):
    plain = tmp_path / "anno.gtf"
    plain.write_text(GTF)
    gz = tmp_path / "anno.gtf.gz"
    with gzip.open(gz, "wt") as handle:
        handle.write(GTF)
    # two gzip members, as bgzip writes
    blocks = tmp_path / "anno.bgz.gtf.gz"
    half = GTF.index("chr1", len(GTF) // 2)
    blocks.write_bytes(gzip.compress(GTF[:half].encode()) + gzip.compress(GTF[half:].encode()))
    # compressed bytes under a name that does not say so
    misnamed = tmp_path / "renamed.gtf"
    misnamed.write_bytes(gz.read_bytes())
    return plain, gz, blocks, misnamed


def _parsed(path):
    with GTFReader(str(path)) as reader:
        reader.parse()
        return {tid: (t.gene_id, t.chrom, t.strand, tuple(t.exons)) for tid, t in reader.transcripts.items()}


def test_gzip_is_recognised_by_content_not_by_name(tmp_path):
    plain, gz, blocks, misnamed = _files(tmp_path)
    assert not is_gzip(plain)
    assert is_gzip(gz) and is_gzip(blocks) and is_gzip(misnamed)
    for path in (gz, blocks, misnamed):
        with open_text(path) as handle:
            assert handle.read() == GTF


def test_the_reader_parses_a_gzipped_annotation_like_the_plain_one(tmp_path):
    plain, gz, blocks, misnamed = _files(tmp_path)
    expected = _parsed(plain)
    assert {"t1", "t2"} <= set(expected) and len(expected["t1"][3]) == 2
    for path in (gz, blocks, misnamed):
        assert _parsed(path) == expected


def test_a_gzipped_annotation_still_counts_as_a_guide(tmp_path):
    # read as text, the compressed bytes held no "\ttranscript\t" line: the
    # profile's `auto` route then treated a guided run as unguided
    plain, gz, blocks, misnamed = _files(tmp_path)
    for path in (plain, gz, blocks, misnamed):
        assert gtf_has_usable_guide(str(path))


def test_the_input_check_reads_compressed_bytes_whatever_the_name(tmp_path):
    from fin import preflight

    _plain, gz, _blocks, misnamed = _files(tmp_path)
    for path in (gz, misnamed):
        report = preflight.PreflightReport(signal_format="blow5")
        preflight.check_annotation(str(path), {"chr1": 1000}, report)
        assert report.warnings == []
    with pytest.raises(preflight.PreflightError):
        preflight.check_annotation(str(misnamed), {"1": 1000}, preflight.PreflightReport(signal_format="blow5"))


def test_short_and_plain_files_are_read_as_text_whatever_their_name(tmp_path):
    empty = tmp_path / "empty.gtf.gz"
    empty.write_bytes(b"")
    one = tmp_path / "one.gtf"
    one.write_bytes(b"\x1f")
    named_gz = tmp_path / "plain.gtf.gz"      # plain text under a .gz name
    named_gz.write_text(GTF)
    assert not is_gzip(empty) and not is_gzip(one) and not is_gzip(named_gz)
    with open_text(empty) as handle:
        assert handle.read() == ""
    assert _parsed(named_gz) == _parsed(_files(tmp_path)[0])
    assert not gtf_has_usable_guide(str(empty))


def test_a_truncated_gzip_fails_the_parse_instead_of_giving_half_an_annotation(tmp_path):
    whole = gzip.compress(GTF.encode() * 200)
    cut = tmp_path / "cut.gtf.gz"
    cut.write_bytes(whole[: len(whole) // 2])
    with pytest.raises(EOFError):
        _parsed(cut)
