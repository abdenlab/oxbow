"""Whole files against pysam and pybigtools, field by field.

Each test reads every record of a fixture with oxbow and with the reference
library, and compares every column of the oxbow table. The set of compared
columns comes from the table's schema, so a new or renamed column fails the
test until the test maps it. Records are compared as whole lists, so a
missing or extra record fails too.

Where oxbow and the reference differ on purpose, the test says so beside
the code that allows for it: a small named function, or a commented branch,
that maps the one value concerned, with the rule that makes the difference.
A difference that is not listed fails the test. Some mappings are not
differences but representation only (pysam's -1 for an absent position, an
``array.array`` for a ``B`` tag); their comments say so.
"""

from __future__ import annotations

import random
import re
import struct
from collections.abc import Callable, Iterable, Sequence
from typing import Any

import pyarrow as pa
import pysam
import pytest
from _alignments import merged_cigar
from _arrow import struct_type

import oxbow as ox

pybigtools = pytest.importorskip("pybigtools")

Record = dict[str, Any]


def assert_same_records(
    ours: Sequence[Record], theirs: Sequence[Record], columns: Iterable[str]
) -> None:
    """Assert that two lists of records have the same length and, column by
    column, the same values. The message names the first column that
    differs and its first differing record."""
    assert len(ours) == len(theirs), f"{len(ours)} records against {len(theirs)}"
    for c in columns:
        a, b = [r[c] for r in ours], [r[c] for r in theirs]
        if a != b:
            i = next(i for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y)
            raise AssertionError(
                f"{c!r} differs first at record {i}: {a[i]!r} != {b[i]!r}"
            )


# --- Alignments --------------------------------------------------------------

ALIGNMENT_COLUMNS = [
    "name",
    "sequence",
    "quality_scores",
    "chrom",
    "start",
    "end",
    "strand",
    "mapping_quality",
    "cigar",
    "flags",
    "mate_chrom",
    "mate_start",
    "template_length",
    "tags",
]
CIGAR_OPS = "MIDNSHP=XB"
FLAG_UNMAPPED = 0x4


def mapq_255_is_null(mapq: int) -> int | None:
    # A MAPQ of 255 means absent, so it is null.
    # pysam gives 255.
    return None if mapq == 255 else mapq


def unplaced_strand_is_null(strand: str, start: int | None) -> str | None:
    # Strand is null when start is null. pysam's is_reverse
    # gives "+" for an unplaced record. A placed unmapped read keeps the
    # strand of its flag 0x10, as pysam gives it.
    return None if start is None else strand


def placed_unmapped_end(end: int | None, start: int | None, flags: int) -> int | None:
    # A placed unmapped read spans no reference bases, so
    # its end is its start (the empty interval). pysam's reference_end is
    # None.
    if flags & FLAG_UNMAPPED and start is not None:
        assert end is None
        return start
    return end


def pysam_tag(value: Any, kind: str) -> Any:
    # An H tag is Binary, the hex text decoded to
    # bytes; pysam gives the hex string.
    if kind == "H":
        return bytes.fromhex(value)
    # Representation only: pysam gives a B array as an array.array.
    if hasattr(value, "typecode"):
        return list(value)
    return value


def pysam_alignments(path, mode: str, **kw: Any) -> list[Record]:
    """Every record of the file through pysam, as dicts with the alignment
    columns, after the intended differences."""
    out: list[Record] = []
    with pysam.AlignmentFile(str(path), mode, **kw) as f:
        for r in f.fetch(until_eof=True):
            # Representation only: pysam gives an absent position as -1.
            start = None if r.reference_start < 0 else r.reference_start
            mate_start = None if r.next_reference_start < 0 else r.next_reference_start
            cigar = r.cigartuples
            out.append(
                {
                    "name": r.query_name,
                    "sequence": r.query_sequence,
                    "quality_scores": None
                    if r.query_qualities is None
                    else list(r.query_qualities),
                    "chrom": r.reference_name,
                    "start": start,
                    "end": placed_unmapped_end(r.reference_end, start, r.flag),
                    "strand": unplaced_strand_is_null(
                        "-" if r.is_reverse else "+", start
                    ),
                    "mapping_quality": mapq_255_is_null(r.mapping_quality),
                    "cigar": [{"op": CIGAR_OPS[o], "len": n} for o, n in cigar]
                    if cigar
                    else None,
                    "flags": r.flag,
                    "mate_chrom": r.next_reference_name,
                    "mate_start": mate_start,
                    "template_length": r.template_length,
                    "tags": {
                        k: pysam_tag(v, t)
                        for k, v, t in r.get_tags(with_value_type=True)
                    },
                }
            )
    return out


def oxbow_alignments(reader: ox.BamFile | ox.SamFile | ox.CramFile) -> list[Record]:
    """Every record of ``reader``, opened with ``tags=True``, as dicts."""
    t = reader.read()
    assert t.schema.names == ALIGNMENT_COLUMNS
    rows = t.to_pylist()
    for r in rows:
        # The keyed tags struct has a field for every declared tag, null
        # where the record lacks it; pysam leaves such a tag out.
        r["tags"] = {k: v for k, v in r["tags"].items() if v is not None}
    return rows


@pytest.mark.parametrize(
    "name",
    [
        "sample.bam",
        # One record with 66,000 CIGAR operations, more than BAM's 16-bit
        # count, so the file keeps them in the CG tag. pysam and oxbow both
        # give the real CIGAR: the comparison of cigar is the point here.
        "long-cigar.bam",
        "partition/multi.bam",
        "cram/reads.bam",
    ],
)
def test_bam_matches_pysam(fixtures, name):
    ours = oxbow_alignments(ox.BamFile(fixtures / name, tags=True))
    theirs = pysam_alignments(fixtures / name, "rb")
    assert ours
    assert_same_records(ours, theirs, ALIGNMENT_COLUMNS)


def test_sam_matches_pysam(fixtures):
    ours = oxbow_alignments(ox.SamFile(fixtures / "sample.sam.gz", tags=True))
    theirs = pysam_alignments(fixtures / "sample.sam.gz", "r")
    assert ours
    assert_same_records(ours, theirs, ALIGNMENT_COLUMNS)


CRAMS = [
    "reads.cram",
    "reads-3.1.cram",
    "reads-embed.cram",
    "reads-noref.cram",
    "reads-lossy.cram",
    "reads-multislice.cram",
    # No index: pysam prints "[E::cram_index_load]" and reads it.
    "reads-unsorted.cram",
]


def htslib_recomputes_md_nm(ours: Record, bam: Record) -> None:
    # The CRAM decoder returns MD and NM as stored (decoding["md_nm"] is
    # "as stored"), and the encoder dropped most of them; the BAM the CRAM
    # was written from has them all. So an MD or NM that oxbow lacks is
    # left out of the BAM's tags, and one that oxbow returns must equal the
    # BAM's. That oxbow lacks only the tags that the CRAM does not store is
    # checked against pysam with decode_md=0, without this allowance.
    for key in ("MD", "NM"):
        if key not in ours["tags"]:
            bam["tags"].pop(key, None)


def is_htslib_generated_name(name: str, file: str) -> bool:
    # A CRAM written without read names: htslib names a record
    # "<file>:<n>", and noodles names it by a counter (the decoder's
    # "names": "generated").
    return re.fullmatch(re.escape(file) + r":\d+", name) is not None


def through_sam_text(tags: Record) -> None:
    # Not a difference of oxbow's: scripts/make-cram-fixtures.py writes
    # reads-unsorted.cram from the SAM text of the BAM's records, and SAM
    # text gives a float tag to 6 significant digits ("%g"), stored again
    # as float32.
    for k, v in tags.items():
        if isinstance(v, float):
            tags[k] = struct.unpack("f", struct.pack("f", float(f"{v:g}")))[0]


# The number of records whose CRAM stores NM; none stores MD.
STORED_NM = {"reads-noref.cram": 1060}


@pytest.mark.parametrize("name", CRAMS)
def test_cram_matches_pysam(fixtures, name):
    cram_dir = fixtures / "cram"
    ref = cram_dir / "ref.fa"
    cram = ox.CramFile(cram_dir / name, reference=ref, tags=True)
    assert cram.decoding["md_nm"] == "as stored"
    ours = oxbow_alignments(cram)
    # decode_md=0 stops htslib from recomputing MD and NM from the
    # reference where the CRAM does not store them, so pysam gives the
    # stored tags too, and the tags are compared exactly.
    theirs = pysam_alignments(
        cram_dir / name,
        "rc",
        reference_filename=str(ref),
        format_options=[b"decode_md=0"],
    )
    assert ours and len(ours) == len(theirs)
    assert sum("MD" in o["tags"] for o in ours) == 0
    assert sum("NM" in o["tags"] for o in ours) == STORED_NM.get(name, 21)
    generated = [is_htslib_generated_name(t["name"], name) for t in theirs]
    assert any(generated) == (name == "reads-lossy.cram")
    for o, t, gen in zip(ours, theirs, generated, strict=True):
        if gen:
            assert re.fullmatch(r"\d+", o["name"]), o["name"]
            t["name"] = o["name"]
    # Tag order is not compared: CRAM stores the read group as its own
    # field. The tags are compared as dicts, which ignore order.
    assert_same_records(ours, theirs, ALIGNMENT_COLUMNS)

    # The BAM the CRAM was written from, through pysam, so that a
    # difference between pysam's readings of the two files is not taken
    # for oxbow's.
    bam = pysam_alignments(cram_dir / "reads.bam", "rb")
    for b in bam:
        b["cigar"] = merged_cigar(b["cigar"])
        if name == "reads-unsorted.cram":
            through_sam_text(b["tags"])
    if name == "reads-unsorted.cram":
        # The records are shuffled; a record's name and flags are unique in
        # the fixture.
        ours = sorted(ours, key=lambda r: (r["name"], r["flags"]))
        bam = sorted(bam, key=lambda r: (r["name"], r["flags"]))
    assert len(ours) == len(bam)
    for o, b, gen in zip(ours, bam, generated, strict=True):
        htslib_recomputes_md_nm(o, b)
        if gen:
            b["name"] = o["name"]
    assert_same_records(ours, bam, ALIGNMENT_COLUMNS)


# --- Variants ----------------------------------------------------------------

VARIANT_COLUMNS = [
    "chrom",
    "start",
    "end",
    "ref",
    "alt",
    "id",
    "qual",
    "filter",
    "info",
    "info_other",
    "samples",
]
# INFO END, taken out of info or info_other on both sides and compared on
# its own (see info_end).
COMPARED_VARIANT_COLUMNS = [*VARIANT_COLUMNS, "END"]


def pass_is_empty(keys: list[Any]) -> list[str] | None:
    # PASS is the empty list, and "." (no filters
    # applied) is null. pysam gives ["PASS"] and [].
    if keys == ["PASS"]:
        return []
    return keys or None


def missing_is_null(value: Any) -> Any:
    # A value of "." or an empty value is null. pysam
    # gives a string list "." as ("."), an empty one as (), and a numeric
    # "." as a tuple of None.
    if isinstance(value, tuple):
        if value in ((), (".",)) or all(x is None for x in value):
            return None
        return list(value)
    return value


def as_text(value: Any) -> str | None:
    # A key that the header does not declare is in a catch-all map, as its
    # text (contract section 2). pysam types it as String: a list of
    # strings when it has a comma, None when it has no value.
    if value is None:
        return None
    if isinstance(value, tuple):
        return ",".join(str(x) for x in value)
    return str(value)


def pysam_genotype(gt: tuple[Any, ...] | None, phased: bool) -> Record | None:
    # A GT of "." is null; pysam gives (None,).
    if gt is None or gt == (None,):
        return None
    # oxbow gives a phasing flag per allele, and pysam one
    # flag for the sample. With no leading separator, the first allele's
    # flag is false if any separator is "/", else true; for a diploid call
    # that is pysam's flag, so pysam's flag is repeated for every allele.
    # A haploid call or a leading separator would need its own rule; the
    # fixtures have neither, and this assertion fails if one appears.
    assert len(gt) == 2, gt
    return {"allele": list(gt), "phased": [phased] * len(gt)}


def info_end(record: Any, declared: bool) -> int | str | None:
    """INFO END as the file writes it, from the record's text.

    pysam takes END out of ``info``, declared or not, and gives a declared
    END as ``stop``; for an undeclared END, ``stop`` is the end of REF. So
    the value comes from the INFO text of the record. A declared END is an
    Integer, and it must equal ``stop``; an undeclared one is text, as in
    oxbow's ``info_other``.
    """
    fields = str(record).rstrip("\n").split("\t")[7].split(";")
    values = [f[4:] for f in fields if f.startswith("END=")]
    if not values:
        return None
    (value,) = values
    if not declared:
        return value
    assert int(value) == record.stop, (value, record.stop)
    return int(value)


def info_keys(reader: ox.VcfFile | ox.BcfFile) -> dict[str, bool]:
    """The declared INFO keys of ``reader``, each with whether it is a
    Flag."""
    t = struct_type(reader.schema, "info")
    return {f.name: str(f.type) == "bool" for f in t}


def format_keys(reader: ox.VcfFile | ox.BcfFile) -> list[str]:
    """The declared FORMAT keys of ``reader`` other than GT."""
    samples = reader.schema.field("samples").type
    assert isinstance(samples, pa.ListType)
    t = samples.value_type
    assert isinstance(t, pa.StructType)
    return [f.name for f in t if f.name not in ("sample_id", "GT", "other")]


def pysam_variants(path, reader: ox.VcfFile | ox.BcfFile) -> list[Record]:
    """Every record of the file through pysam, as dicts with the variant
    columns, after the intended differences. ``reader`` gives the declared
    keys, so that pysam's undeclared keys go to the catch-all maps."""
    declared = info_keys(reader)
    formats = format_keys(reader)
    out: list[Record] = []
    with pysam.VariantFile(str(path)) as f:
        samples = list(f.header.samples)
        for r in f:
            info: Record = {}
            other: Record = {}
            for k, v in r.info.items():
                if k in declared:
                    info[k] = missing_is_null(v)
                else:
                    other[k] = as_text(v)
            # An absent Flag is False in oxbow; pysam leaves the key out.
            # Any other declared key that the record lacks is null.
            info = {k: False if flag else None for k, flag in declared.items()} | info
            # pysam takes END out of info, declared or not (see info_end);
            # oxbow keeps the INFO value. end is compared with stop, info
            # and info_other without END on both sides, and END on its own.
            info.pop("END", None)
            genotypes = []
            for s in samples:
                call = r.samples[s]
                values: Record = {k: None for k in formats}
                gother: Record = {}
                for k, v in call.items():
                    if k == "GT":
                        continue
                    if k in values:
                        values[k] = missing_is_null(v)
                    else:
                        gother[k] = as_text(v)
                gt = call.get("GT") if "GT" in call else None
                genotypes.append(
                    {"sample_id": s, "GT": pysam_genotype(gt, call.phased)}
                    | values
                    | {"other": gother}
                )
            out.append(
                {
                    "chrom": r.chrom,
                    "start": r.start,
                    "end": r.stop,
                    "ref": r.ref,
                    # Representation only: "." in ALT and ID is the empty
                    # list; pysam gives None.
                    "alt": list(r.alts or []),
                    "id": r.id.split(";") if r.id else [],
                    "qual": r.qual,
                    "filter": pass_is_empty(list(r.filter.keys())),
                    "info": info,
                    "info_other": other,
                    "samples": genotypes,
                    "END": info_end(r, "END" in declared),
                }
            )
    return out


def oxbow_variants(reader: ox.VcfFile | ox.BcfFile) -> list[Record]:
    t = reader.read()
    assert t.schema.names == VARIANT_COLUMNS
    rows = t.to_pylist()
    for r in rows:
        # pysam takes END out of info, declared or not (see info_end). The
        # value is compared under "END": an Integer when the header
        # declares it, else the text in info_other.
        r["info_other"] = dict(r["info_other"])
        if "END" in r["info"]:
            r["END"] = r["info"].pop("END")
            assert "END" not in r["info_other"]
        else:
            r["END"] = r["info_other"].pop("END", None)
        for s in r["samples"]:
            s["other"] = dict(s["other"])
    return rows


def open_variants(cls, path):
    return (
        cls(path, info_fields=True, genotype_layout="sample")
        .with_info_fields(True, undeclared=True)
        .with_samples("*", genotype_layout="sample", undeclared=True)
    )


def sv_end_from_pysam(ours: list[Record], theirs: list[Record]) -> None:
    # sv-42.vcf.gz is VCF 4.2 and declares neither SVLEN nor END. oxbow's
    # end does not depend on the version the file declares: it is POS + |SVLEN| for a symbolic deletion, and INFO
    # END when present. htslib takes neither, since the header does not
    # type them, and gives the end of REF. Two records differ.
    # The expected end comes from pysam's side (the INFO text of the
    # record), not from oxbow's END.
    changed = 0
    for o, t in zip(ours, theirs, strict=True):
        svlen = t["info_other"].get("SVLEN")
        if t["END"] is not None:
            want = int(t["END"])
        elif "<DEL>" in t["alt"] and svlen is not None:
            want = t["start"] + 1 + abs(int(svlen))
        else:
            continue
        assert o["end"] == want, o
        t["end"] = want
        changed += 1
    assert changed == 2


@pytest.mark.parametrize(
    "name",
    [
        "sample.vcf.gz",
        "other.vcf.gz",
        "sv-42.vcf.gz",
        "sv-43.vcf.gz",
        "sv-45.vcf.gz",
        "partition/multi.vcf.gz",
    ],
)
def test_vcf_matches_pysam(fixtures, name):
    reader = open_variants(ox.VcfFile, fixtures / name)
    ours = oxbow_variants(reader)
    theirs = pysam_variants(fixtures / name, reader)
    assert ours
    if name == "sv-42.vcf.gz":
        sv_end_from_pysam(ours, theirs)
    assert_same_records(ours, theirs, COMPARED_VARIANT_COLUMNS)


@pytest.mark.parametrize("name", ["sample.bcf", "partition/multi.bcf"])
def test_bcf_matches_pysam(fixtures, name):
    reader = open_variants(ox.BcfFile, fixtures / name)
    ours = oxbow_variants(reader)
    theirs = pysam_variants(fixtures / name, reader)
    assert ours
    assert_same_records(ours, theirs, COMPARED_VARIANT_COLUMNS)


# --- Signal ------------------------------------------------------------------


def by_chrom(rows: list[Record]) -> dict[str, list[Record]]:
    out: dict[str, list[Record]] = {}
    for r in rows:
        out.setdefault(r["chrom"], []).append(r)
    return out


@pytest.mark.parametrize("name", ["sample.bw", "partition/multi.bw"])
def test_bigwig_records_match_pybigtools(fixtures, name):
    bw = ox.BigWigFile(fixtures / name)
    ref = pybigtools.open(str(fixtures / name))
    t = bw.read()
    columns = ["chrom", "start", "end", "value"]
    assert t.schema.names == columns
    rows = by_chrom(t.to_pylist())
    total = 0
    for chrom in ref.chroms():
        want = [
            {"chrom": chrom, "start": s, "end": e, "value": v}
            for s, e, v in ref.records(chrom)
        ]
        total += len(want)
        assert_same_records(rows.get(chrom, []), want, columns)
    # Rows on a contig that pybigtools does not list fail here.
    assert t.num_rows == total > 0


def bigbed_text(row: Record, columns: list[str]) -> list[str]:
    """The fields of a bigBed row after chromEnd, as the text of the
    file."""
    out: list[str] = []
    for c in columns:
        v = row[c]
        if c == "rest":
            out.extend(v.split("\t") if v else [])
            continue
        if c == "block_sizes":
            # blockCount has no column; it is the
            # length of block_sizes.
            out.append(str(len(v)))
        if c == "item_rgb":
            # Item_rgb is three bytes. The file's text is
            # "r,g,b", or 0 for black (mapped on pybigtools' side).
            out.append(",".join(str(x) for x in v))
        elif isinstance(v, list):
            # Lists are written as "a,b,c,", with a trailing comma.
            out.append("".join(f"{x}," for x in v))
        else:
            out.append(str(v))
    return out


def black_is_zero(fields: list[str], rgb_index: int | None) -> list[str]:
    # The text 0 is the color [0, 0, 0].
    out = list(fields)
    if rgb_index is not None and out[rgb_index] == "0":
        out[rgb_index] = "0,0,0"
    return out


@pytest.mark.parametrize(
    "name", ["sample.bb", "partition/multi.bb", "bigPsl.bb", "bigChain.bb"]
)
def test_bigbed_records_match_pybigtools(fixtures, name):
    bb = ox.BigBedFile(fixtures / name)
    ref = pybigtools.open(str(fixtures / name))
    t = bb.read()
    names = t.schema.names
    assert names[:3] == ["chrom", "start", "end"]
    fields = names[3:]
    # The position of itemRgb in the file's text: blockCount is not a
    # column, but it comes after itemRgb.
    rgb = fields.index("item_rgb") if "item_rgb" in fields else None
    rows = by_chrom(t.to_pylist())
    total = 0
    for chrom in ref.chroms():
        want = [
            {"chrom": chrom, "start": s, "end": e, "fields": black_is_zero(rest, rgb)}
            for s, e, *rest in ref.records(chrom)
        ]
        got = [
            {
                "chrom": r["chrom"],
                "start": r["start"],
                "end": r["end"],
                "fields": bigbed_text(r, fields),
            }
            for r in rows.get(chrom, [])
        ]
        total += len(want)
        assert_same_records(got, want, ["chrom", "start", "end", "fields"])
    assert t.num_rows == total > 0


ZOOM_COLUMNS = [
    "chrom",
    "start",
    "end",
    "bases_covered",
    "nan_count",
    "min",
    "max",
    "sum",
    "sum_squares",
]


def pybigtools_zoom(chrom: str, start: int, end: int, s: Record) -> Record:
    return {
        "chrom": chrom,
        "start": start,
        "end": end,
        "bases_covered": s["bases_covered"],
        # A bbi version 4 zoom record has no NaN count, so it is null; pybigtools has no such field.
        "nan_count": None,
        # pybigtools' min_val and max_val are min and max. Its total_items
        # has no oxbow column.
        "min": s["min_val"],
        "max": s["max_val"],
        "sum": s["sum"],
        "sum_squares": s["sum_squares"],
    }


def assert_zoom_matches(f: ox.BigWigFile | ox.BigBedFile, ref: Any, level: int):
    t = f.zoom(level).read()
    assert t.schema.names == ZOOM_COLUMNS
    reduction = ref.zooms()[level]
    rows = by_chrom(t.to_pylist())
    total = 0
    for chrom in ref.chroms():
        want = [
            pybigtools_zoom(chrom, s, e, d)
            for s, e, d in ref.zoom_records(reduction, chrom)
        ]
        total += len(want)
        assert_same_records(rows.get(chrom, []), want, ZOOM_COLUMNS)
    assert t.num_rows == total > 0


@pytest.mark.parametrize(
    "name",
    ["sample.bw", "partition/multi.bw", "sample.bb", "partition/multi.bb"],
)
def test_zoom_records_match_pybigtools(fixtures, name):
    cls = ox.BigWigFile if name.endswith(".bw") else ox.BigBedFile
    f = cls(fixtures / name)
    ref = pybigtools.open(str(fixtures / name))
    assert f.zoom_levels == ref.zooms() and f.zoom_levels
    for level in range(len(f.zoom_levels)):
        assert_zoom_matches(f, ref, level)


@pytest.mark.parametrize("name", ["bigPsl.bb", "bigChain.bb"])
def test_ucsc_examples_have_no_zoom_levels(fixtures, name):
    # The bbi fixtures left out of the zoom comparison.
    assert ox.BigBedFile(fixtures / name).zoom_levels == []
    assert pybigtools.open(str(fixtures / name)).zooms() == []


# --- Sequences ---------------------------------------------------------------

FASTAS = [
    "slices.fa",
    "partition/multi.fa",
    "partition/multi.fa.gz",
    "sample-ref.fa",
    "cram/ref.fa",
    "cram/ref.fa.gz",
]


@pytest.mark.parametrize("name", FASTAS)
def test_fasta_matches_pysam(fixtures, name):
    t = ox.FastaFile(fixtures / name).read()
    columns = ["name", "description", "sequence"]
    assert t.schema.names == columns
    with pysam.FastaFile(str(fixtures / name)) as fa:
        sequences = [(n, fa.fetch(n)) for n in fa.references]
    with pysam.FastxFile(str(fixtures / name)) as fx:
        # Representation only: pysam gives no description as "".
        descriptions = [(r.name, r.comment or None) for r in fx]
    assert [n for n, _ in sequences] == [n for n, _ in descriptions]
    want = [
        {"name": n, "description": d, "sequence": s}
        for (n, s), (_, d) in zip(sequences, descriptions, strict=True)
    ]
    assert_same_records(t.to_pylist(), want, columns)


@pytest.mark.parametrize("name", ["partition/multi.fa", "cram/ref.fa.gz"])
def test_fasta_slices_match_pysam(fixtures, name):
    fa = ox.FastaFile(fixtures / name)
    rng = random.Random(0)
    windows = []
    for _ in range(50):
        chrom, length = rng.choice(fa.contigs)
        assert length is not None
        start = rng.randrange(length)
        windows.append((chrom, start, rng.randint(start, length)))
    with pysam.FastaFile(str(fixtures / name)) as ref:
        want = [ref.fetch(c, s, e) for c, s, e in windows]
    assert [fa.sequence(w) for w in windows] == want
    zones = {
        "chrom": [c for c, _, _ in windows],
        "start": [s for _, s, _ in windows],
        "end": [e for _, _, e in windows],
    }
    t = fa.slices(zones).read_all()
    assert t.column("sequence").to_pylist() == want


@pytest.mark.parametrize("name", ["sample.fastq", "sample.fastq.gz"])
def test_fastq_matches_pysam(fixtures, name):
    t = ox.FastqFile(fixtures / name).read()
    columns = ["name", "description", "sequence", "quality_scores"]
    assert t.schema.names == columns
    with pysam.FastxFile(str(fixtures / name)) as fx:
        want = [
            {
                "name": r.name,
                # Representation only: pysam gives no description as "".
                "description": r.comment or None,
                "sequence": r.sequence,
                "quality_scores": r.quality,
            }
            for r in fx
        ]
    got = t.to_pylist()
    for r in got:
        # quality_scores are the Phred scores; the file's text adds 33.
        r["quality_scores"] = "".join(chr(q + 33) for q in r["quality_scores"])
    assert len(got) == 37
    assert_same_records(got, want, columns)


# --- Features ----------------------------------------------------------------


def dot_is_null(text: str, convert: Callable[[str], Any] = str) -> Any:
    # A "." in a fixed GFF or GTF column means absent, and is null.
    return None if text == "." else convert(text)


def gff_ids(attributes: str) -> tuple[str | None, list[str]]:
    # id and parent_ids come from the ID and Parent attributes.
    pairs = dict(a.split("=", 1) for a in attributes.strip(";").split(";") if a)
    parents = pairs.get("Parent")
    return pairs.get("ID"), parents.split(",") if parents else []


def gtf_ids(feature_type: str, attributes: str) -> tuple[str | None, list[str]]:
    # id and parent_ids come from gene_id and transcript_id by the
    # feature's type (GtfFile's docstring): a gene's id is its gene_id; a
    # transcript's id is its transcript_id, and its parent its gene_id;
    # another feature has no id, and its parent is its transcript_id.
    pairs = dict(re.findall(r'(\w+) "([^"]*)"', attributes))
    gene, transcript = pairs.get("gene_id"), pairs.get("transcript_id")
    if feature_type == "gene":
        return gene, []
    if feature_type == "transcript":
        return transcript, [gene] if gene else []
    return None, [transcript] if transcript else []


def float32(text: str) -> float:
    # Representation only: the schema types score as float32, so the text
    # is read as the nearest float32.
    return struct.unpack("f", struct.pack("f", float(text)))[0]


def tabix_feature(fields: Sequence[str], kind: str) -> Record:
    if kind == "bed":
        # BED is 0-based: chromStart is start.
        return {
            "chrom": fields[0],
            "start": int(fields[1]),
            "end": int(fields[2]),
            "rest": "\t".join(fields[3:]),
        }
    chrom, source, ftype, start, end, score, strand, phase, attrs = fields
    ids = gff_ids(attrs) if kind == "gff" else gtf_ids(ftype, attrs)
    return {
        "chrom": chrom,
        # GFF and GTF are 1-based and closed: start is column 4 minus 1.
        "start": int(start) - 1,
        "end": int(end),
        "strand": dot_is_null(strand),
        "type": ftype,
        "id": ids[0],
        "parent_ids": ids[1],
        "phase": dot_is_null(phase, int),
        "source": dot_is_null(source),
        "score": dot_is_null(score, float32),
    }


def assert_features_match(path, cls, kind: str) -> None:
    # Attributes are not compared here: pysam's asGTF converts numbers and
    # folds repeated keys, and test_gxf.py checks them.
    t = cls(path).read()
    columns = t.schema.names
    expected = (
        ["chrom", "start", "end", "rest"]
        if kind == "bed"
        else [
            "chrom",
            "start",
            "end",
            "strand",
            "type",
            "id",
            "parent_ids",
            "phase",
            "source",
            "score",
        ]
    )
    assert columns == expected
    rows = by_chrom(t.to_pylist())
    total = 0
    with pysam.TabixFile(str(path)) as tbx:
        for chrom in tbx.contigs:
            want = [
                tabix_feature(list(f), kind)
                for f in tbx.fetch(chrom, parser=pysam.asTuple())
            ]
            total += len(want)
            assert_same_records(rows.get(chrom, []), want, columns)
    assert t.num_rows == total > 0


@pytest.mark.parametrize(
    "name, cls, kind",
    [
        ("sample.bed.gz", ox.BedFile, "bed"),
        ("sample.sorted.gff.gz", ox.GffFile, "gff"),
        ("sample.sorted.gtf.gz", ox.GtfFile, "gtf"),
    ],
)
def test_features_match_pysam_tabix(fixtures, name, cls, kind):
    assert_features_match(fixtures / name, cls, kind)


# The GFF and GTF fixtures have no score, so these files give scores of
# several forms: an integer, exact and inexact fractions, a negative value,
# an exponent, and "." for none.
SCORES = ["5", "0.25", "0.1", "-3.5", "1e-05", "."]
SCORED = {
    "gff": [
        "chr1\tsrc\tgene\t100\t200\t{}\t+\t.\tID=g1",
        "chr1\tsrc\tmRNA\t100\t200\t{}\t+\t.\tID=t1;Parent=g1",
        "chr1\tsrc\texon\t100\t150\t{}\t+\t.\tParent=t1",
        "chr1\tsrc\tCDS\t120\t150\t{}\t+\t0\tParent=t1",
        "chr1\tsrc\texon\t170\t200\t{}\t+\t.\tParent=t1",
        "chr2\tsrc\tgene\t10\t20\t{}\t-\t.\tID=g2",
    ],
    "gtf": [
        'chr1\tsrc\tgene\t100\t200\t{}\t+\t.\tgene_id "g1";',
        'chr1\tsrc\ttranscript\t100\t200\t{}\t+\t.\tgene_id "g1"; transcript_id "t1";',
        'chr1\tsrc\texon\t100\t150\t{}\t+\t.\tgene_id "g1"; transcript_id "t1";',
        'chr1\tsrc\tCDS\t120\t150\t{}\t+\t0\tgene_id "g1"; transcript_id "t1";',
        'chr1\tsrc\texon\t170\t200\t{}\t+\t.\tgene_id "g1"; transcript_id "t1";',
        'chr2\tsrc\tgene\t10\t20\t{}\t-\t.\tgene_id "g2";',
    ],
}


@pytest.mark.parametrize("cls, kind", [(ox.GffFile, "gff"), (ox.GtfFile, "gtf")])
def test_feature_scores_match_pysam_tabix(tmp_path, cls, kind):
    plain = tmp_path / f"scored.{kind}"
    lines = [
        line.format(score) for line, score in zip(SCORED[kind], SCORES, strict=True)
    ]
    header = "##gff-version 3\n" if kind == "gff" else ""
    plain.write_text(header + "\n".join(lines) + "\n")
    # tabix_index bgzips to scored.<kind>.gz, removes the plain file and
    # writes the .tbi.
    path = pysam.tabix_index(str(plain), preset="gff", force=True)
    scores = cls(path).read().column("score").to_pylist()
    assert sum(x is not None for x in scores) == len(SCORES) - 1
    assert_features_match(path, cls, kind)
