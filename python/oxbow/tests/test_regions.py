"""Declared regions (the union of the intervals given, in any form),
declared partitions, and pickling data sources and partitions for other
processes."""

import io
import multiprocessing
import pickle
import warnings
from concurrent.futures import ProcessPoolExecutor

import pyarrow as pa
import pyarrow.compute as pc
import pytest
from _arrow import assert_same_rows
from _catalog import ids, select

import oxbow as ox

INTERVALS = [
    ("c2", 1_000, 5_000),
    ("c1", 10_000, 10_050),
    ("c1", 10_100, 10_150),
    ("c1", 50_000, 80_000),
    ("c1", 70_000, 90_000),
    ("c3", 0, 20_000),
]


@pytest.fixture(scope="module")
def bam(fixtures):
    return ox.BamFile(fixtures / "partition" / "multi.bam")


def intersecting(table: pa.Table, intervals) -> pa.Table:
    """The rows of `table` that intersect any interval, in their order."""
    keep = None
    for chrom, start, end in intervals:
        m = pc.and_(
            pc.equal(table["chrom"], chrom),
            pc.and_(pc.less(table["start"], end), pc.greater(table["end"], start)),
        )
        keep = m if keep is None else pc.or_(keep, m)
    assert keep is not None, "at least one interval"
    return table.filter(pc.fill_null(keep, False))


def names(t: pa.Table) -> list:
    return list(
        zip(t["name"].to_pylist(), t["chrom"].to_pylist(), t["start"].to_pylist())
    )


def test_a_union_reads_each_record_once_in_file_order(bam):
    want = intersecting(bam.read(), INTERVALS)
    got = bam.with_regions(ox.union(INTERVALS)).read()
    assert got.num_rows > 100
    assert names(got) == names(want)
    # Overlapping and adjacent intervals merge.
    assert ox.union(INTERVALS) == ox.union(("c1", 50_000, 90_000), INTERVALS)


def test_an_open_end_reads_to_the_end_of_a_contig_of_unknown_length(fixtures):
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz")
    assert dict(vcf.contigs)["1"] is None
    every = vcf.read()
    # pyarrow-stubs type the operand of pc.equal as an array; pyarrow
    # takes a Python scalar there.
    want = every.filter(pc.equal(every["chrom"], "1"))  # pyright: ignore[reportCallIssue, reportArgumentType]
    assert want.num_rows > 0
    # Read by index, the chrom dictionary holds only the contigs read, so
    # the rows are compared, not the dictionaries.
    assert_same_rows(vcf.with_regions("1").read(), want)
    assert_same_rows(vcf.with_regions(("1", 0, None)).read(), want)


# Every indexed case that reads regions. On VCF, BCF, BED, GFF, GTF and
# IntervalFile the contigs have no known length, so an open end stays open
# until the index query clamps it.
INDEXED = select(regions=True, indexed=True)


def _other_contig(src, chrom):
    """A contig other than ``chrom`` that holds records, or None."""
    every = src.read(columns=["chrom"])["chrom"].to_pylist()
    return next((c for c in every if c != chrom), None)


def _in_file_order(src, tables):
    """``tables``, each on one contig, concatenated in the order of the
    file's contigs."""
    order = [c for c, _ in src.contigs]
    return pa.concat_tables(
        sorted(tables, key=lambda t: order.index(t["chrom"][0].as_py()))
    )


@pytest.mark.parametrize("shape", ["same-contig", "other-contig", "from-start"])
@pytest.mark.parametrize("case", INDEXED, ids=ids(INDEXED))
def test_an_open_end_after_a_bounded_interval_reads(fixtures, case, shape):
    src = case.make(fixtures)
    chrom, start, end = case.region
    if shape == "same-contig":
        later = chrom
    elif shape == "other-contig":
        later = _other_contig(src, chrom)
        if later is None:
            pytest.skip("the fixture has records on one contig only")
    else:
        later = (chrom, start, None)
    items = [(chrom, start, end), later]
    one = [src.with_regions(e).read() for e in items]
    assert all(t.num_rows > 0 for t in one)
    # The list is a union. On the same contig, the open end holds the
    # bounded interval; on another contig, the two are read in file order.
    want = one[1] if shape != "other-contig" else _in_file_order(src, one)
    assert_same_rows(src.with_regions(items).read(), want)
    # The order of the items does not change the result.
    assert_same_rows(src.with_regions(items[::-1]).read(), want)


def test_the_open_end_cases_include_contigs_of_unknown_length(fixtures):
    """The test above covers the files whose contigs have no length."""
    unknown = {
        c.id
        for c in INDEXED
        if dict(c.make(fixtures).contigs).get(c.region[0], 0) is None
    }
    assert {"vcf", "bcf", "bed", "gff", "gtf", "interval"} <= unknown


@pytest.mark.parametrize("end", [2**29, 2**29 + 1, 10**10])
@pytest.mark.parametrize(
    ("path", "cls", "bounded"),
    [
        ("sample.bam", ox.BamFile, ("chr1", 10_000, 11_000)),
        ("sample.vcf.gz", ox.VcfFile, ("1", 65_000, 70_000)),
    ],
    ids=["bam", "vcf"],
)
def test_an_end_past_the_index_limit_reads_to_the_end_of_the_contig(
    fixtures, path, cls, bounded, end
):
    """BAI and tabix address positions below 2**29; an end at or past it
    reads as an open end, alone and in a union with a bounded interval
    inside it."""
    src = cls(fixtures / path)
    chrom = bounded[0]
    open_end = src.with_regions((chrom, 0, None)).read()
    assert open_end.num_rows > 0
    assert_same_rows(src.with_regions((chrom, 0, end)).read(), open_end)
    assert_same_rows(src.with_regions([bounded, (chrom, 0, end)]).read(), open_end)


def test_an_open_end_on_a_contig_of_unknown_length_reads_by_index(fixtures):
    """A lone open-ended region on an indexed VCF is planned from
    the index, in locus parts, rather than as one read of the whole file."""
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz")
    assert dict(vcf.contigs)["1"] is None
    src = vcf.with_regions("1").with_partitions(4)
    parts = [
        p for i in range(src.num_partitions) for p in src.partition(i)._partition.parts
    ]
    assert parts
    assert all(p != "all" for p in parts), parts
    # the part ends at the index's limit, 2**29, the end of the last
    # position the index addresses, not one short of it.
    assert max(p["locus"]["end"] for p in parts) == 2**29


def test_union_accepts_strings_tuples_regions_and_tables(bam):
    from_strings = ox.union("c1:10,001-10,050", "c1:10101-10150", "c2:1,001-5,000")
    from_tuples = ox.union(
        [("c1", 10_000, 10_050), ("c1", 10_100, 10_150), ("c2", 1_000, 5_000)]
    )
    table = pa.table(
        {
            "chrom": ["c1", "c1", "c2"],
            "start": [10_000, 10_100, 1_000],
            "end": [10_050, 10_150, 5_000],
        }
    )
    assert from_strings == from_tuples == ox.union(table) == ox.union(ox.union(table))
    assert (
        repr(from_strings)
        == "Region(c1:10,001-10,050, c1:10,101-10,150, c2:1,001-5,000)"
    )
    assert from_strings.to_arrow().equals(table)
    # A contig alone, or a start alone, runs to the contig's end.
    assert bam.with_regions(ox.union("c3")).read().equals(bam.with_regions("c3").read())
    assert (
        bam.with_regions(ox.union("c2:100,001"))
        .read()
        .equals(bam.with_regions("c2:100,001").read())
    )
    assert pickle.loads(pickle.dumps(from_strings)) == from_strings


def test_a_list_is_the_union_of_its_items(bam):
    gene = ox.union("c1:10,001-10,050", "c1:10,101-10,150")
    items = [("c2", 1_000, 5_000), gene, "c1:10,001-10,100", ("c1", 10_050, 10_200)]
    one = [bam.with_regions(e).read() for e in items]
    # Some items share reads, and the list reads each of them once.
    assert set(names(one[2])) & set(names(one[3]))
    got = bam.with_regions(items).read()
    assert len(set(names(got))) == got.num_rows
    assert set(names(got)) == {n for t in one for n in names(t)}
    want = intersecting(
        bam.read(),
        [("c2", 1_000, 5_000), ("c1", 10_000, 10_100), ("c1", 10_050, 10_200)],
    )
    assert names(got) == names(want)
    assert bam.with_regions(items).regions == ox.union(items)
    assert got.equals(bam.with_regions(ox.union(*items)).read())
    # A repeated item, and the items in another order, read the same rows.
    assert got.equals(bam.with_regions(items[::-1] + items).read())
    assert_same_rows(bam.with_regions(items).scan().read_all(), got)
    assert bam.with_regions([]).read().num_rows == 0


@pytest.mark.parametrize("indexed", [True, False], ids=["indexed", "noindex"])
def test_a_list_a_table_and_a_union_are_the_same_declaration(fixtures, indexed):
    path = fixtures / "partition" / "multi.bam"
    src = ox.BamFile(path) if indexed else ox.BamFile(path, index=False)
    items = [("c1", 10_050, 10_200), ("c2", 1_000, 5_000), ("c1", 10_000, 10_100)]
    table = pa.table(
        {
            "chrom": [c for c, _, _ in items],
            "start": [s for _, s, _ in items],
            "end": [e for _, _, e in items],
        }
    )
    forms = [items, table, ox.union(items)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        declared = [src.with_regions(f) for f in forms]
        reads = [d.read() for d in declared]
    assert declared[0].regions == declared[1].regions == declared[2].regions
    assert reads[0].num_rows > 0
    assert len(set(names(reads[0]))) == reads[0].num_rows
    assert reads[0].equals(reads[1]) and reads[0].equals(reads[2])
    assert names(reads[0]) == names(intersecting(src.read(), items))


def test_a_limit_is_a_total(bam):
    elements = ["c1:10,001-10,100", "c1:10,051-10,200", "c2"]
    src = bam.with_regions(elements)
    whole = src.read()
    assert_same_rows(src.read(limit=5), whole.slice(0, 5))
    first = bam.with_regions(elements[0]).read().num_rows
    assert_same_rows(src.read(limit=first + 3), whole.slice(0, first + 3))


def test_read_and_scan_take_no_region(bam):
    with pytest.raises(TypeError, match=r"with_regions\('c1'\)"):
        bam.read("c1")
    with pytest.raises(TypeError, match="takes no region"):
        bam.scan("c1", 0, 100)


def test_a_second_declaration_of_regions_replaces_the_first(bam):
    src = bam.with_regions("c1")
    want = bam.with_regions("c2").read()
    assert src.with_regions("c2").read().equals(want)
    assert src.with_regions(None).with_regions("c2").read().equals(want)
    assert src.with_regions(None).regions is None


def test_partitions_cover_the_declaration_once(bam):
    whole = bam.read()
    for n in [1, 3, 8]:
        src = bam.with_partitions(n)
        assert 1 <= src.num_partitions <= n + 1  # the unplaced reads may add one
        got = pa.concat_tables(
            [src.partition(i).read() for i in range(src.num_partitions)]
        )
        assert sorted(names(got)) == sorted(names(whole))
    region = ox.union(INTERVALS)
    # The two declarations are independent of their order.
    src = bam.with_partitions(4).with_regions(region)
    assert src.num_partitions <= 4
    assert [src.partition(i)._partition for i in range(src.num_partitions)] == [
        p._partition
        for p in (
            bam.with_regions(region).with_partitions(4).partition(i)
            for i in range(src.num_partitions)
        )
    ]
    got = pa.concat_tables([src.partition(i).read() for i in range(src.num_partitions)])
    assert names(got) == names(bam.with_regions(region).read())
    # Without a declared n, one partition.
    assert bam.with_regions(region).num_partitions == 1
    assert src.partition(-1).read().equals(src.partition(src.num_partitions - 1).read())
    with pytest.raises(IndexError):
        src.partition(src.num_partitions)


def test_partitions_of_a_union_hold_each_record_once(bam):
    items = ["c1:10,001-10,100", "c1:10,051-10,200", "c2"]
    whole = bam.with_regions(items).read()
    for n in [2, 3]:
        src = bam.with_regions(items).with_partitions(n)
        assert 1 <= src.num_partitions <= n
        got = pa.concat_tables(
            [src.partition(i).read() for i in range(src.num_partitions)]
        )
        assert_same_rows(got, whole)


def test_the_unplaced_records_are_one_partition(bam):
    src = bam.with_regions(ox.unplaced()).with_partitions(4)
    assert src.num_partitions == 1
    whole = src.read()
    assert whole.num_rows > 0
    assert_same_rows(src.partition(0).read(), whole)


def test_a_partition_is_fixed_and_read_only_by_its_file(bam, fixtures):
    part = bam.with_partitions(2).partition(0)
    with pytest.raises(ValueError, match="fixed"):
        part.with_regions("c1")
    with pytest.raises(ValueError, match="fixed"):
        part.with_partitions(4)
    assert part.num_partitions == 1 and part.partition(0) is part
    p = part._partition
    stale = ox.Partition(p._json(), p.file_size + 1)
    with pytest.raises(ValueError, match="plan the partitions from this data source"):
        bam._at(stale).read()


def test_with_partitions_checks_its_values(bam):
    with pytest.raises(ValueError):
        bam.with_partitions(0)
    with pytest.raises(ValueError):
        bam.with_partitions(min_bytes=-1)
    assert bam.with_partitions(4, min_bytes=1 << 20).partitioning == {
        "n": 4,
        "min_bytes": 1 << 20,
    }
    assert bam.with_partitions(4).with_partitions().partitioning is None


def test_a_file_without_an_index_reads_declared_regions_with_a_warning(fixtures):
    path = fixtures / "partition" / "multi.bam"
    indexed = ox.BamFile(path)
    bare = ox.BamFile(path, index=False)
    region = ox.union("c1:1-20,000", "c2:1-5,000")
    items = ["c1:10,001-10,100", "c1:10,051-10,200"]
    with pytest.warns(UserWarning, match="no index"):
        one = bare.with_regions(region)
    assert one.read().to_pylist() == indexed.with_regions(region).read().to_pylist()
    with pytest.warns(UserWarning, match="no index"):
        many = bare.with_regions(items)
    assert many.read().to_pylist() == indexed.with_regions(items).read().to_pylist()
    # The row check builds the columns it needs, and a limit counts rows kept.
    got = one.read(columns=["name"], limit=7)
    assert got.column_names == ["name"]
    assert got.to_pylist() == (
        indexed.with_regions(region).read(columns=["name"], limit=7).to_pylist()
    )
    # Partitioned, the declaration is one partition, read the same way.
    src = many.with_partitions(4)
    assert src.num_partitions == 1
    assert_same_rows(src.partition(0).read(), many.read())
    with pytest.raises(ValueError, match="unknown contig"):
        indexed.with_regions(ox.union("chrZ:1-100"))


def _read(source):
    return source.read().num_rows


def test_sources_and_partitions_pickle_for_other_processes(bam, fixtures):
    src = bam.with_partitions(3)
    parts = [src.partition(i) for i in range(src.num_partitions)]
    copy = pickle.loads(pickle.dumps(parts[0]))
    assert copy.read().equals(parts[0].read())
    assert copy._facts()["companions"] == bam._facts()["companions"]
    assert copy.has_index
    declared = bam.with_regions(["c2", "c3"])
    assert pickle.loads(pickle.dumps(declared)).read().equals(declared.read())
    with ProcessPoolExecutor(
        2, mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        counts = list(pool.map(_read, parts))
    assert sum(counts) == bam.read().num_rows
    # Other formats reopen the same way.
    for f in [
        ox.VcfFile(fixtures / "sample.vcf.gz"),
        ox.BigWigFile(fixtures / "sample.bw"),
        ox.GffFile(fixtures / "sample.sorted.gff.gz"),
    ]:
        chrom = f.contigs[0][0]
        g = f.with_regions(chrom)
        assert pickle.loads(pickle.dumps(g)).read().equals(g.read())


def test_a_file_object_does_not_pickle(fixtures):
    with open(fixtures / "sample.bam", "rb") as f:
        bam = ox.BamFile(f, index=fixtures / "sample.bam.bai")
        with pytest.raises(TypeError, match="path or URL"):
            pickle.dumps(bam)
    in_memory = ox.BamFile(
        io.BytesIO((fixtures / "sample.bam").read_bytes()),
        index=fixtures / "sample.bam.bai",
    )
    assert pickle.loads(pickle.dumps(in_memory)).read().equals(in_memory.read())


@pytest.mark.parametrize(
    "items",
    [["c1:1-100", "c1:201-300", "c1:51-150"], ["c1:1-100", "c2:1-300"]],
    ids=["one-contig", "two-contigs"],
)
def test_cram_reads_a_union_as_bam_does(fixtures, items):
    cram = ox.CramFile(
        fixtures / "cram" / "reads.cram", reference=fixtures / "cram" / "ref.fa"
    )
    bam = ox.BamFile(fixtures / "cram" / "reads.bam")
    columns = ["name", "chrom", "start"]
    want = bam.with_regions(items).read(columns=columns)
    assert want.num_rows > 0
    got = cram.with_regions(items).read(columns=columns)
    assert got.to_pylist() == want.to_pylist()


def test_cram_makes_no_partitions(fixtures):
    cram = ox.CramFile(
        fixtures / "cram" / "reads.cram", reference=fixtures / "cram" / "ref.fa"
    )
    with pytest.raises(NotImplementedError):
        cram.with_partitions(2)


def test_engines_refuse_what_they_do_not_read(bam):
    with pytest.raises(NotImplementedError, match="one partition"):
        bam.with_partitions(2).partition(0).to_datafusion()
    with pytest.raises(NotImplementedError, match="unplaced"):
        bam.with_regions(ox.unplaced()).to_datafusion()


def test_a_table_is_a_union(bam):
    table = pa.table(
        {"chrom": ["c1", "c1"], "start": [10_000, 10_050], "end": [10_100, 10_200]}
    )
    rows = [
        bam.with_regions(("c1", s, e)).read()
        for s, e in [(10_000, 10_100), (10_050, 10_200)]
    ]
    # The rows overlap, and share reads, which are read once.
    assert set(names(rows[0])) & set(names(rows[1]))
    got = bam.with_regions(table).read()
    assert got.equals(bam.with_regions(ox.union(table)).read())
    assert len(set(names(got))) == got.num_rows
    assert set(names(got)) == {n for t in rows for n in names(t)}
    assert bam.with_regions(table).regions == ox.union(("c1", 10_000, 10_200))


def test_the_unplaced_records_are_declared_by_name(bam, fixtures):
    with pytest.raises(ValueError, match=r"ox\.unplaced\(\)"):
        bam.with_regions("*")
    assert bam.with_regions(ox.unplaced()).regions == ox.unplaced()
    assert pickle.loads(pickle.dumps(ox.unplaced())) == ox.unplaced()
    with pytest.raises(ValueError, match="no unplaced records"):
        ox.VcfFile(fixtures / "sample.vcf.gz").with_regions(ox.unplaced())
