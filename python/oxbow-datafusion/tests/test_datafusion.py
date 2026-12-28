"""oxbow tables in datafusion-python: every format the provider reads,
checked against oxbow's own reads of the same file, through SQL."""

import http.server
import json
import re
import threading
import time
import urllib.parse
from pathlib import Path

import datafusion
import pyarrow as pa
import pyarrow.compute as pc
import pytest

import oxbow as ox
import oxbow_datafusion as odf

FIXTURES = Path(__file__).resolve().parents[3] / "fixtures"


def count(ctx, sql: str) -> int:
    return ctx.sql(sql).to_arrow_table().column(0)[0].as_py()


def registered(f, **kw):
    ctx = datafusion.SessionContext()
    f.to_datafusion(ctx, "t", **kw)
    return ctx


FILES = [
    lambda: ox.BamFile(FIXTURES / "sample.bam"),
    lambda: ox.SamFile(FIXTURES / "sample.sam.gz"),
    lambda: ox.CramFile(FIXTURES / "cram" / "reads-embed.cram"),
    lambda: ox.BamFile(FIXTURES / "partition/multi.bam"),
    lambda: ox.VcfFile(FIXTURES / "sample.vcf.gz"),
    lambda: ox.BcfFile(FIXTURES / "sample.bcf"),
    lambda: ox.BedFile(FIXTURES / "sample.bed.gz"),
    lambda: ox.GffFile(FIXTURES / "sample.sorted.gff.gz"),
    lambda: ox.GtfFile(FIXTURES / "sample.sorted.gtf.gz"),
    lambda: ox.FastqFile(FIXTURES / "sample.fastq.gz"),
]


@pytest.mark.parametrize("make", FILES)
def test_every_record(make):
    f = make()
    ctx = registered(f)
    assert count(ctx, "SELECT count(*) FROM t") == f.read().num_rows


def test_bigwig_bigbed_and_zoom_levels():
    # A bbi file has no whole scan: compare with every contig read whole.
    for f in [ox.BigWigFile(FIXTURES / "partition/multi.bw"), ox.BigBedFile(FIXTURES / "partition/multi.bb")]:
        want = sum(f.with_regions((name, 0, length)).read().num_rows for name, length in f.contigs)
        assert count(registered(f), "SELECT count(*) FROM t") == want
        z = f.zoom(0)
        want = sum(z.with_regions((name, 0, length)).read().num_rows for name, length in f.contigs)
        ctx = registered(z)
        assert count(ctx, "SELECT count(*) FROM t") == want
        assert "sum_squares" in ctx.table("t").schema().names


def test_fasta_records():
    for name in ["partition/multi.fa", "partition/multi.fa.gz"]:
        f = ox.FastaFile(FIXTURES / name)
        ctx = registered(f.with_partitions(min_bytes=0))
        got = ctx.sql("SELECT name, length(sequence) AS n FROM t ORDER BY name").to_arrow_table()
        want = {name: length for name, length in f.contigs}
        assert dict(zip(got.column("name").to_pylist(), got.column("n").to_pylist())) == want


def test_a_region_query_matches_a_region_read():
    f = ox.BamFile(FIXTURES / "partition/multi.bam")
    ctx = registered(f)
    sql = """SELECT count(*) FROM t WHERE chrom = 'c1' AND start < 150000 AND "end" > 50000"""
    assert count(ctx, sql) == f.with_regions(("c1", 50_000, 150_000)).read().num_rows


def test_the_options_carry_over():
    # The declaration carries over; DataFusion selects the columns.
    f = ox.BamFile(FIXTURES / "sample.bam", coords="11")
    ctx = registered(f)
    schema = ctx.table("t").schema()
    assert schema.names == f.columns
    assert ctx.sql("SELECT chrom, start, \"end\" FROM t").schema().names == ["chrom", "start", "end"]
    assert schema.field("start").metadata[b"composeq:base"] == b"1"
    got = ctx.sql("SELECT min(start) FROM t").to_arrow_table().column(0)[0].as_py()
    assert got == pc.min(f.read().column("start")).as_py()


def test_partitions_run_in_parallel():
    f = ox.BamFile(FIXTURES / "partition/multi.bam")
    ctx = datafusion.SessionContext(datafusion.SessionConfig().with_target_partitions(8))
    f.with_partitions(min_bytes=0).to_datafusion(ctx, "t")
    plan = ctx.sql("SELECT chrom, start FROM t").execution_plan()
    assert plan.partition_count > 4, plan.display_indent()


def test_open_table_without_oxbow_classes():
    table = odf.open_table("bam", str(FIXTURES / "sample.bam"), index=str(FIXTURES / "sample.bam.bai"))
    assert "chrom" in table.columns
    ctx = datafusion.SessionContext()
    ctx.register_table("t", table)
    assert count(ctx, "SELECT count(*) FROM t") == ox.BamFile(FIXTURES / "sample.bam").read().num_rows


def test_sources_without_a_url_and_formats_without_a_table():
    data = (FIXTURES / "sample.fastq").read_bytes()
    with pytest.raises(ValueError, match="no path or URL"):
        ox.FastqFile(ox.io.Bytes(data)).to_datafusion()
    # A CRAM with an external reference reads through the engines only once
    # they can be given it; one that embeds its reference reads already.
    cram = FIXTURES / "cram"
    with pytest.raises(NotImplementedError):
        ox.CramFile(cram / "reads.cram", reference=cram / "ref.fa").to_datafusion()


def test_storage_options_and_credentials_are_checked():
    bam = str(FIXTURES / "sample.bam")
    # The keys are checked before any request is made.
    with pytest.raises(ValueError, match="s3:// takes no storage option skip_signiture"):
        odf.open_table("bam", "s3://bucket/x.bam", storage_options={"skip_signiture": "true", "region": "us-east-1"})
    with pytest.raises(ValueError, match="file:// takes no storage options"):
        odf.open_table("bam", bam, storage_options={"region": "us-east-1"})
    with pytest.raises(ValueError, match="https:// takes no storage option region"):
        odf.open_table("bam", "https://example.org/x.bam", storage_options={"region": "us-east-1"})
    with pytest.raises(ValueError, match="file:// takes no credentials"):
        odf.open_table("bam", bam, credentials="chain")
    with pytest.raises(ValueError, match='credentials must be None, "chain" or a function'):
        odf.open_table("bam", bam, credentials="default")


class Ranges(http.server.BaseHTTPRequestHandler):
    """Serves the fixtures with byte ranges, to requests that `allowed`
    accepts. HEAD is refused, as a presigned URL refuses it."""

    def allowed(self, url) -> bool:
        raise NotImplementedError

    def file(self, url) -> Path:
        return FIXTURES / url.path.lstrip("/")

    def do_HEAD(self):
        self.send_error(403, "GET only")

    def do_GET(self):
        url = urllib.parse.urlsplit(self.path)
        if not self.allowed(url):
            self.send_error(403, "bad signature")
            return
        data = self.file(url).read_bytes()
        m = re.fullmatch(r"bytes=(\d+)-(\d*)", self.headers.get("Range", ""))
        if m is None:
            self.send_response(200)
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
            return
        start = int(m[1])
        end = min(int(m[2]) if m[2] else len(data) - 1, len(data) - 1)
        if start >= len(data):
            self.send_error(416)
            return
        self.send_response(206)
        self.send_header("Content-Range", f"bytes {start}-{end}/{len(data)}")
        self.send_header("Content-Length", str(end - start + 1))
        self.end_headers()
        self.wfile.write(data[start : end + 1])

    def log_message(self, *args):
        pass


class Presigned(Ranges):
    """A presigned URL: only GET, and only with the right query string."""

    TOKEN = "X-Amz-Signature=abc123"

    def allowed(self, url):
        return url.query == self.TOKEN


class FakeS3(Ranges):
    """An S3 endpoint, path style (`/bucket/key`), that serves only requests
    signed with one access key and session token. The signature itself is
    not checked."""

    KEY = "AKIDTEST"
    TOKEN = "session-token"

    def allowed(self, url):
        auth = self.headers.get("Authorization", "")
        return f"Credential={self.KEY}/" in auth and self.headers.get("x-amz-security-token") == self.TOKEN

    def file(self, url):
        bucket, key = url.path.lstrip("/").split("/", 1)
        assert bucket == "fixtures"
        return FIXTURES / key


def serve(handler):
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server


@pytest.fixture
def presigned():
    server = serve(Presigned)
    yield lambda name: f"http://127.0.0.1:{server.server_port}/{name}?{Presigned.TOKEN}"
    server.shutdown()


@pytest.fixture
def fake_s3():
    server = serve(FakeS3)
    yield {"endpoint": f"http://127.0.0.1:{server.server_port}", "allow_http": "true", "region": "us-east-1"}
    server.shutdown()


def test_a_presigned_url(presigned):
    name = "partition/multi.bam"
    table = odf.open_table("bam", presigned(name), index=presigned(name + ".bai"), min_partition_bytes=0)
    ctx = datafusion.SessionContext(datafusion.SessionConfig().with_target_partitions(4))
    ctx.register_table("t", table)
    f = ox.BamFile(FIXTURES / name)
    assert count(ctx, "SELECT count(*) FROM t") == f.read().num_rows
    sql = """SELECT count(*) FROM t WHERE chrom = 'c1' AND start < 150000 AND "end" > 50000"""
    assert count(ctx, sql) == f.with_regions(("c1", 50_000, 150_000)).read().num_rows
    # Without the signature, the server refuses.
    with pytest.raises(Exception, match="403"):
        odf.open_table("bam", presigned(name).split("?")[0])


class Keys:
    """A credentials function, in the shape of Polars' providers, that
    counts its calls."""

    def __init__(self, lifetime: int | None = 3600, **extra):
        self.calls = 0
        self.lifetime = lifetime
        self.extra = extra

    def __call__(self):
        self.calls += 1
        keys = {"aws_access_key_id": FakeS3.KEY, "aws_secret_access_key": "secret", "aws_session_token": FakeS3.TOKEN, **self.extra}
        return keys, None if self.lifetime is None else int(time.time()) + self.lifetime


def test_a_credentials_function_signs_the_requests(fake_s3):
    name = "partition/multi.bam"
    f = ox.BamFile(FIXTURES / name)
    keys = Keys()
    url = f"s3://fixtures/{name}"
    table = odf.open_table("bam", url, index=url + ".bai", storage_options=fake_s3, credentials=keys, min_partition_bytes=0)
    ctx = datafusion.SessionContext(datafusion.SessionConfig().with_target_partitions(4))
    ctx.register_table("t", table)
    assert count(ctx, "SELECT count(*) FROM t") == f.read().num_rows
    # Many requests, one call: the credentials are kept until they expire.
    assert keys.calls == 1
    # Unsigned, the same requests are refused.
    with pytest.raises(Exception, match="403"):
        odf.open_table("bam", url, storage_options=fake_s3)


def test_expiring_credentials_are_fetched_again(fake_s3):
    # Credentials that expire within the margin (a minute) are fetched for
    # every request.
    keys = Keys(lifetime=30)
    url = "s3://fixtures/partition/multi.bam"
    table = odf.open_table("bam", url, index=url + ".bai", storage_options=fake_s3, credentials=keys)
    ctx = datafusion.SessionContext()
    ctx.register_table("t", table)
    count(ctx, "SELECT count(*) FROM t")
    assert keys.calls > 2


def test_credentials_functions_are_checked(fake_s3):
    url = "s3://fixtures/partition/multi.bam"
    with pytest.raises(Exception, match='unknown key "aws_profile"'):
        odf.open_table("bam", url, storage_options=fake_s3, credentials=Keys(aws_profile="x"))

    def broken():
        raise RuntimeError("no profile named x")

    with pytest.raises(Exception, match="no profile named x"):
        odf.open_table("bam", url, storage_options=fake_s3, credentials=broken)
    with pytest.raises(ValueError, match="not both"):
        odf.open_table("bam", url, storage_options={**fake_s3, "access_key_id": "a"}, credentials=Keys())
    with pytest.raises(ValueError, match="takes no credentials"):
        odf.open_table("bam", str(FIXTURES / "sample.bam"), credentials=Keys())
    with pytest.raises(ValueError, match="or a function, not int"):
        odf.open_table("bam", url, storage_options=fake_s3, credentials=42)


ONE_THOUSAND_GENOMES = "s3://1000genomes/phase3/data/HG00096/alignment/HG00096.mapped.ILLUMINA.bwa.GBR.low_coverage.20120522.bam"
REGION_SQL = """SELECT count(*) FROM reads WHERE chrom = '20' AND start < 1010000 AND "end" > 1000000"""


def network():
    import os

    if not os.environ.get("OXBOW_NETWORK"):
        pytest.skip("needs OXBOW_NETWORK=1")


@pytest.mark.network
def test_a_public_bam_on_s3_needs_no_settings(monkeypatch):
    network()
    # Unsigned, with the region looked up, and the environment not read.
    monkeypatch.setenv("AWS_ACCESS_KEY_ID", "not-a-key")
    url = ONE_THOUSAND_GENOMES
    ctx = datafusion.SessionContext()
    ctx.register_table("reads", odf.open_table("bam", url, index=url + ".bai"))
    assert count(ctx, REGION_SQL) > 0


@pytest.mark.network
def test_the_credential_chain_reads_the_environment(monkeypatch):
    network()
    monkeypatch.setenv("AWS_SKIP_SIGNATURE", "true")
    monkeypatch.setenv("AWS_REGION", "us-east-1")
    url = ONE_THOUSAND_GENOMES
    ctx = datafusion.SessionContext()
    ctx.register_table("reads", odf.open_table("bam", url, index=url + ".bai", credentials="chain"))
    assert count(ctx, REGION_SQL) > 0


class FakeS3NoList(FakeS3):
    """S3 for a caller that cannot list the bucket: a missing key is
    refused with 403, not 404. `noindex.bam` is sample.bam with no index
    beside it."""

    def do_GET(self):
        path = urllib.parse.urlsplit(self.path).path
        if path.endswith("/noindex.bam") or FakeS3.file(self, urllib.parse.urlsplit(self.path)).exists():
            return super().do_GET()
        self.send_error(403, "Access Denied")

    def file(self, url):
        if url.path.endswith("/noindex.bam"):
            return FIXTURES / "sample.bam"
        return super().file(url)


def test_derived_index_names_refused_by_s3_are_denied_not_errors():
    server = serve(FakeS3NoList)
    try:
        opts = {"endpoint": f"http://127.0.0.1:{server.server_port}", "allow_http": "true", "region": "us-east-1"}
        # Every derived name (noindex.bam.bai, .csi, noindex.bai, .csi) is
        # refused: the table opens without an index and reads whole.
        table = odf.open_table("bam", "s3://fixtures/noindex.bam", storage_options=opts, credentials=Keys())
        ctx = datafusion.SessionContext()
        ctx.register_table("t", table)
        assert count(ctx, "SELECT count(*) FROM t") == ox.BamFile(FIXTURES / "sample.bam").read().num_rows
        # A file with its index beside it finds it by the first name.
        table = odf.open_table("bam", "s3://fixtures/partition/multi.bam", storage_options=opts, credentials=Keys(), min_partition_bytes=0)
        ctx = datafusion.SessionContext(datafusion.SessionConfig().with_target_partitions(4))
        ctx.register_table("t", table)
        assert ctx.sql("SELECT chrom, start FROM t").execution_plan().partition_count > 1
    finally:
        server.shutdown()


def test_kind_checks_and_a_gzi_never_read():
    with pytest.raises(Exception, match="opened as a bigWig but is a bigBed"):
        odf.open_table("bigwig", str(FIXTURES / "sample.bb"))
    assert "chrom" in odf.open_table("bbi", str(FIXTURES / "sample.bb")).columns
    with pytest.raises(ValueError, match="gzi names a .gzi"):
        odf.open_table("fasta", str(FIXTURES / "partition/multi.fa"), gzi=str(FIXTURES / "partition/multi.fa.gz.gzi"))


def test_declared_regions_and_partitions():
    bam = ox.BamFile(FIXTURES / "partition/multi.bam")
    # A union with overlapping items that the index splits in two.
    elements = ["c1:10,001-10,100", "c1:10,051-10,200", "c2"]
    src = bam.with_regions(elements).with_partitions(2, min_bytes=0)
    assert src.num_partitions == 2
    ctx = datafusion.SessionContext(datafusion.SessionConfig().with_target_partitions(8))
    src.to_datafusion(ctx, "t")
    got = ctx.sql("SELECT name, chrom, start FROM t").to_arrow_table()
    want = src.read(columns=["name", "chrom", "start"])
    key = lambda t: sorted(zip(*(t.column(c).to_pylist() for c in ["name", "chrom", "start"])))  # noqa: E731
    # The list is a union: the overlapping items read each record once.
    assert want.num_rows > 0
    assert key(got) == key(want) and got.num_rows == len(set(key(want)))
    plan = ctx.sql("SELECT chrom, start FROM t").execution_plan()
    assert plan.partition_count == 2, plan.display_indent()
    # A filter on the locus applies to the declared rows only.
    assert count(ctx, "SELECT count(*) FROM t WHERE chrom = 'c3'") == 0
    # One region, read once.
    one = bam.with_regions(ox.union(elements))
    assert count(registered(one), "SELECT count(*) FROM t") == one.read().num_rows


def test_open_table_takes_the_forms_of_with_regions():
    # regions= takes what with_regions takes, not JSON (UR-O4).
    path = str(FIXTURES / "partition/multi.bam")
    bam = ox.BamFile(path)

    def rows(regions):
        ctx = datafusion.SessionContext()
        ctx.register_table("t", odf.open_table("bam", path, regions=regions))
        assert count(ctx, "SELECT count(DISTINCT (name, chrom, start)) FROM t") == count(ctx, "SELECT count(*) FROM t")
        return count(ctx, "SELECT count(*) FROM t")

    intervals = [("c1", 10_000, 10_100), ("c1", 10_050, 10_200), ("c2", 100_000, None)]
    want = bam.with_regions(intervals).read().num_rows
    assert want > 0
    assert rows(intervals) == want
    assert rows(["c1:10,001-10,100", ("c1", 10_050, 10_200), "c2:100,001"]) == want
    assert rows(ox.union(*intervals)) == want
    assert rows(ox.union(*intervals).to_arrow()) == want
    assert rows("c2:100,001") == bam.with_regions("c2:100,001").read().num_rows > 0
    assert rows(("c1", 10_000, 10_100)) == bam.with_regions(("c1", 10_000, 10_100)).read().num_rows > 0
    assert rows([]) == 0
    # A bad form is refused as with_regions refuses it.
    with pytest.raises(TypeError, match="a collection of regions is a list"):
        odf.open_table("bam", path, regions=("c1", "c2"))
    with pytest.raises(ValueError, match="1-based"):
        odf.open_table("bam", path, regions="c1:0-10")
    # JSON is not a form: it is read as a region string, and refused.
    with pytest.raises(ValueError, match='expected "chrom", "chrom:start" or "chrom:start-end"'):
        odf.open_table("bam", path, regions=json.dumps({"union": [["c1", 0, 10]]}))
    with pytest.raises(TypeError, match="not a region: bytes"):
        odf.open_table("bam", path, regions=b"c1")
    with pytest.raises(NotImplementedError, match="unplaced"):
        odf.open_table("bam", path, regions=ox.unplaced())
