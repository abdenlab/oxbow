"""Checks the selection values of keyed columns (tags, INFO, samples, genotype
fields, attributes and their catch-alls) and the builder rules, against
sections 2 and 3 of docs/python-api.md."""

from __future__ import annotations

import fnmatch
import inspect
import re
from collections.abc import Callable
from dataclasses import dataclass, field

import pyarrow as pa
import pytest
from _catalog import CASES

import oxbow as ox
from oxbow.typing import FieldDecl


def _declared(reader, kind: str) -> list[str]:
    """The keys the header declares, in header order: ``"infos"`` or
    ``"formats"``."""
    return list(reader.metadata()["header"][kind])


BY_ID = {c.id: c for c in CASES}


def _struct_keys(column: str) -> Callable:
    return lambda r: [f.name for f in r.schema.field(column).type]


@dataclass(frozen=True)
class Keyed:
    """One key selection of one format.

    ``keys`` is a two-key list in an order the file does not use, and
    ``names`` its key names. ``auto`` is what ``True`` stands for. ``header``
    gives the keys the header declares, or is None where it declares none.
    ``extra`` holds constructor arguments that the selection needs (samples,
    for genotype fields)."""

    id: str
    case: str
    kw: str
    column: str
    other: str | None
    keys: list
    names: list[str]
    auto: object
    keys_of: Callable
    header: Callable | None = None
    discovered: Callable | None = None
    extra: dict = field(default_factory=dict)

    def open(self, fixtures, **kwargs):
        return BY_ID[self.case].make(fixtures, **self.extra, **kwargs)

    def build(self, reader, *args, **kwargs):
        """Call the builder of this selection on ``reader``."""
        if self.kw == "genotype_fields":
            if args:
                kwargs["genotype_fields"] = args[0]
            return reader.with_samples("*", **kwargs)
        return getattr(reader, f"with_{self.kw}")(*args, **kwargs)


NM: FieldDecl = {"name": "NM", "type": "int"}
RG: FieldDecl = {"name": "RG", "type": "string"}
AS: FieldDecl = {"name": "AS", "type": "int"}


def _tags(case, keys=(NM, RG)):
    return Keyed(
        f"{case}-tags",
        case,
        "tags",
        "tags",
        "tags_other",
        list(keys),
        [k["name"] for k in keys],
        ox.discover(1024),
        _struct_keys("tags"),
        discovered=lambda r, n: r.discover_tags(n),
    )


def _info(case):
    return Keyed(
        f"{case}-info",
        case,
        "info_fields",
        "info",
        "info_other",
        ["DP", "AF"],
        ["DP", "AF"],
        "*",
        _struct_keys("info"),
        header=lambda r: _declared(r, "infos"),
        discovered=lambda r, n: r.discover_info_fields(n),
    )


def _samples(case):
    return Keyed(
        f"{case}-samples",
        case,
        "samples",
        "genotypes",
        None,
        ["NA12892", "NA12878i"],
        ["NA12892", "NA12878i"],
        "*",
        lambda r: r.samples,
        header=lambda r: r.header_samples,
    )


def _genotype_fields(case):
    return Keyed(
        f"{case}-genotype_fields",
        case,
        "genotype_fields",
        "genotypes",
        None,
        ["GT", "DP"],
        ["GT", "DP"],
        "*",
        lambda r: [d["name"] for d in r.genotype_fields],
        header=lambda r: _declared(r, "formats"),
        extra={"samples": "*"},
    )


def _attributes(case):
    return Keyed(
        f"{case}-attributes",
        case,
        "attributes",
        "attributes",
        "attributes_other",
        ["gene_name", "gene_id"],
        ["gene_name", "gene_id"],
        ox.discover(1024),
        _struct_keys("attributes"),
        discovered=lambda r, n: r.discover_attributes(n),
    )


KEYED = [
    _tags("bam"),
    _tags("sam"),
    # The first 50 CRAM records hold no NM tag, so CRAM declares RG first.
    _tags("cram", (RG, AS)),
    *(_info(c) for c in ("vcf", "bcf")),
    *(_samples(c) for c in ("vcf", "bcf")),
    *(_genotype_fields(c) for c in ("vcf", "bcf")),
    *(_attributes(c) for c in ("gff", "gtf")),
]
CATCH_ALL = [k for k in KEYED if k.other is not None]


def params(entries, xfails=None):
    """pytest params over ``entries``, marked xfail(strict) where an id
    matches a glob pattern in ``xfails``, which maps patterns to reasons."""
    xfails = xfails or {}
    out = []
    for e in entries:
        eid = e.id if hasattr(e, "id") else str(e)
        reason = next(
            (r for k, r in xfails.items() if fnmatch.fnmatchcase(eid, k)), None
        )
        out.append(xp(e, id=eid, reason=reason))
    return out


def xp(*values, id, reason=None):
    """One pytest param, marked xfail(strict) when ``reason`` is given."""
    marks = [pytest.mark.xfail(strict=True, reason=reason)] if reason else []
    return pytest.param(*values, id=id, marks=marks)


def by_kw(*kws):
    return [k for k in KEYED if k.kw in kws]


def _other_keys(table: pa.Table, column: str) -> set[str]:
    """The keys found in a catch-all column, whether a map or a list of
    key-value structs."""
    keys = set()
    for row in table.column(column).to_pylist():
        for item in row or []:
            keys.add(item["key"] if isinstance(item, dict) else item[0])
    return keys


# Defaults ------------------------------------------------------------------

KEYED_COLUMNS = {
    "tags",
    "tags_other",
    "info",
    "info_other",
    "genotypes",
    "format_other",
    "attributes",
    "attributes_other",
}


@pytest.mark.parametrize("case_id", ["bam", "sam", "cram", "vcf", "bcf", "gff", "gtf"])
def test_constructor_default_has_no_keyed_column(fixtures, case_id):
    reader = BY_ID[case_id].make(fixtures)
    assert not set(reader.columns) & KEYED_COLUMNS


KEYED_CLASSES = [
    (ox.BamFile, ["tags"]),
    (ox.SamFile, ["tags"]),
    (ox.CramFile, ["tags"]),
    (ox.VcfFile, ["info_fields", "samples", "genotype_fields"]),
    (ox.BcfFile, ["info_fields", "samples", "genotype_fields"]),
    (ox.GffFile, ["attributes"]),
    (ox.GtfFile, ["attributes"]),
]
SIGNATURE_DEFAULTS = [
    (cls, kw, default)
    for cls, kws in KEYED_CLASSES
    for kw in kws
    for default in [kw == "genotype_fields"]
]


@pytest.mark.parametrize(
    "cls, kw, default",
    [
        pytest.param(cls, kw, default, id=f"{cls.__name__}-{kw}")
        for cls, kw, default in SIGNATURE_DEFAULTS
    ],
)
def test_constructor_signature_default(cls, kw, default):
    param = inspect.signature(cls).parameters.get(kw)
    assert param is not None, f"no {kw}= parameter"
    assert param.default is default


BUILDER_DEFAULTS = [
    (ox.BamFile, "with_tags", "tags", True),
    (ox.BamFile, "with_tags", "undeclared", False),
    (ox.VcfFile, "with_info_fields", "info_fields", True),
    (ox.VcfFile, "with_info_fields", "undeclared", False),
    (ox.VcfFile, "with_samples", "samples", True),
    (ox.VcfFile, "with_samples", "genotype_fields", True),
    (ox.VcfFile, "with_samples", "undeclared", False),
    (ox.GffFile, "with_attributes", "attributes", True),
    (ox.GffFile, "with_attributes", "undeclared", False),
]


@pytest.mark.parametrize(
    "cls, method, kw, default",
    [pytest.param(cls, m, kw, d, id=f"{m}-{kw}") for cls, m, kw, d in BUILDER_DEFAULTS],
)
def test_builder_signature_default(cls, method, kw, default):
    assert inspect.signature(getattr(cls, method)).parameters[kw].default is default


@pytest.mark.parametrize(
    "keyed", params(by_kw("tags", "attributes", "info_fields", "samples"))
)
def test_builder_without_argument_is_true(fixtures, keyed):
    reader = keyed.open(fixtures)
    assert keyed.build(reader).schema == keyed.build(reader, True).schema


@pytest.mark.parametrize("case_id", ["vcf", "bcf"])
def test_genotype_fields_default_reads_every_format_key(fixtures, case_id):
    reader = BY_ID[case_id].make(fixtures, samples="*")
    assert [d["name"] for d in reader.genotype_fields] == _declared(reader, "formats")


# Selection values ----------------------------------------------------------


@pytest.mark.parametrize("keyed", params(KEYED))
def test_false_in_constructor_leaves_column_out(fixtures, keyed):
    assert keyed.column not in keyed.open(fixtures, **{keyed.kw: False}).columns


@pytest.mark.parametrize("keyed", params(KEYED))
def test_false_in_builder_leaves_column_out(fixtures, keyed):
    reader = keyed.build(keyed.open(fixtures), keyed.keys)
    assert keyed.column not in keyed.build(reader, False).columns


@pytest.mark.parametrize("keyed", params(KEYED))
def test_true_in_constructor_is_the_automatic_choice(fixtures, keyed):
    expected = keyed.keys_of(keyed.build(keyed.open(fixtures), keyed.auto))
    assert keyed.keys_of(keyed.open(fixtures, **{keyed.kw: True})) == expected


@pytest.mark.parametrize("keyed", params(KEYED))
def test_true_in_builder_is_the_automatic_choice(fixtures, keyed):
    reader = keyed.open(fixtures)
    expected = keyed.keys_of(keyed.build(reader, keyed.auto))
    assert keyed.keys_of(keyed.build(reader, True)) == expected


@pytest.mark.parametrize("keyed", params([k for k in KEYED if k.header]))
@pytest.mark.parametrize("how", ["constructor", "builder"])
def test_star_selects_header_keys(fixtures, keyed, how):
    if how == "constructor":
        reader = keyed.open(fixtures, **{keyed.kw: "*"})
    else:
        reader = keyed.build(keyed.open(fixtures), "*")
    assert keyed.keys_of(reader) == keyed.header(reader)


@pytest.mark.parametrize("keyed", params([k for k in KEYED if not k.header]))
def test_star_in_constructor_refused_without_header_keys(fixtures, keyed):
    with pytest.raises(ValueError):
        keyed.open(fixtures, **{keyed.kw: "*"})


@pytest.mark.parametrize("keyed", params([k for k in KEYED if not k.header]))
def test_star_in_builder_refused_without_header_keys(fixtures, keyed):
    with pytest.raises(ValueError):
        keyed.build(keyed.open(fixtures), "*")


@pytest.mark.parametrize("keyed", params(KEYED))
@pytest.mark.parametrize("how", ["constructor", "builder"])
def test_list_selects_exactly_those_keys_in_order(fixtures, keyed, how):
    if how == "constructor":
        reader = keyed.open(fixtures, **{keyed.kw: keyed.keys})
    else:
        reader = keyed.build(keyed.open(fixtures), keyed.keys)
    assert keyed.keys_of(reader) == keyed.names


@pytest.mark.parametrize("keyed", params([k for k in KEYED if k.header]))
@pytest.mark.parametrize("how", ["constructor", "builder"])
def test_exclude_selects_header_keys_but_those(fixtures, keyed, how):
    value = {"exclude": keyed.names[:1]}
    if how == "constructor":
        reader = keyed.open(fixtures, **{keyed.kw: value})
    else:
        reader = keyed.build(keyed.open(fixtures), value)
    expected = [k for k in keyed.header(reader) if k != keyed.names[0]]
    assert keyed.keys_of(reader) == expected


@pytest.mark.parametrize("keyed", params(by_kw("tags", "info_fields", "attributes")))
@pytest.mark.parametrize("how", ["constructor", "builder"])
def test_empty_list_gives_struct_without_fields(fixtures, keyed, how):
    if how == "constructor":
        reader = keyed.open(fixtures, **{keyed.kw: []})
    else:
        reader = keyed.build(keyed.build(keyed.open(fixtures), keyed.keys), [])
    assert keyed.column in reader.columns
    assert reader.schema.field(keyed.column).type == pa.struct([])


@pytest.mark.parametrize("keyed", params(by_kw("samples")))
def test_empty_sample_list_keeps_genotypes(fixtures, keyed):
    assert "genotypes" in keyed.open(fixtures, samples=[]).columns


@pytest.mark.parametrize("case_id", ["vcf", "bcf"])
def test_empty_list_keeps_the_genotypes_layout(fixtures, case_id):
    """``[]`` keeps ``genotypes`` in the ``field`` layout, with ``sample_id``
    first: ``samples=[]`` keeps every FORMAT key, each an
    empty list, and ``genotype_fields=[]`` keeps ``sample_id`` alone."""
    case = BY_ID[case_id]
    every = case.make(fixtures, samples="*").schema.field("genotypes").type
    none = case.make(fixtures, samples=[])
    assert none.schema.field("genotypes").type == every
    column = none.read().column("genotypes").combine_chunks()
    assert all(len(v) == 0 for v in column.field("sample_id").to_pylist())
    no_fields = case.make(fixtures, samples="*", genotype_fields=[])
    genotypes = no_fields.schema.field("genotypes").type
    assert [genotypes.field(i).name for i in range(genotypes.num_fields)] == [
        "sample_id"
    ]


def _discover_expected(keyed, fixtures, n):
    """The header's keys, if any, then the keys found in ``n`` records."""
    reader = keyed.open(fixtures)
    found = [d["name"] for d in keyed.discovered(reader, n)]
    return (keyed.header(reader) if keyed.header else []) + found


DISCOVERED = [k for k in KEYED if k.discovered]


@pytest.mark.parametrize("keyed", params(DISCOVERED))
def test_discover_in_constructor(fixtures, keyed):
    reader = keyed.open(fixtures, **{keyed.kw: ox.discover(10)})
    assert keyed.keys_of(reader) == _discover_expected(keyed, fixtures, 10)


@pytest.mark.parametrize("keyed", params(DISCOVERED))
def test_discover_in_builder(fixtures, keyed):
    reader = keyed.build(keyed.open(fixtures), ox.discover(10))
    assert keyed.keys_of(reader) == _discover_expected(keyed, fixtures, 10)


def test_sam_tag_tuple_takes_a_type_code(fixtures):
    """A tag tuple takes the SAM type code; the dict form takes the type name."""
    path = fixtures / "sample.bam"
    expected = pa.struct([("NM", pa.int64())])
    assert ox.BamFile(path, tags=[("NM", "i")]).schema.field("tags").type == expected
    by_name = ox.BamFile(path, tags=[{"name": "NM", "type": "int"}])
    assert by_name.schema.field("tags").type == expected
    with pytest.raises(ValueError):
        ox.BamFile(path, tags=[("NM", "int")])


# Values of the wrong kind ---------------------------------------------------


def _one_key_hint(name: str) -> str:
    """A pattern for the hint ``["NM"]``, in either quote style."""
    return rf"\[[\"']{re.escape(name)}[\"']\]"


@pytest.mark.parametrize("keyed", params(KEYED))
def test_none_in_constructor_is_type_error(fixtures, keyed):
    with pytest.raises(TypeError, match="False"):
        keyed.open(fixtures, **{keyed.kw: None})


@pytest.mark.parametrize("keyed", params(KEYED))
def test_none_in_builder_is_type_error(fixtures, keyed):
    with pytest.raises(TypeError, match="False"):
        keyed.build(keyed.open(fixtures), None)


@pytest.mark.parametrize("keyed", params(KEYED))
def test_bare_string_in_constructor_is_type_error(fixtures, keyed):
    name = keyed.names[0]
    with pytest.raises(TypeError, match=_one_key_hint(name)):
        keyed.open(fixtures, **{keyed.kw: name})


@pytest.mark.parametrize("keyed", params(KEYED))
def test_bare_string_in_builder_is_type_error(fixtures, keyed):
    name = keyed.names[0]
    with pytest.raises(TypeError, match=_one_key_hint(name)):
        keyed.build(keyed.open(fixtures), name)


@pytest.mark.parametrize("keyed", params([k for k in KEYED if k.kw == "attributes"]))
@pytest.mark.parametrize("how", ["constructor", "builder"])
def test_attribute_keys_from_a_pandas_series(fixtures, keyed, how):
    """The check for ``"*"`` does not compare a sequence with a string."""
    pd = pytest.importorskip("pandas")
    keys = pd.Series(keyed.keys)
    if how == "constructor":
        reader = keyed.open(fixtures, **{keyed.kw: keys})
    else:
        reader = keyed.build(keyed.open(fixtures), keys)
    assert keyed.keys_of(reader) == keyed.names


# undeclared= ---------------------------------------------------------------


def _with_other(keyed, fixtures, declared, undeclared):
    """A reader with ``declared`` keys and the catch-all ``undeclared``, set
    by the builder: no constructor takes ``undeclared=``."""
    return keyed.build(keyed.open(fixtures), declared, undeclared=undeclared)


@pytest.mark.parametrize(
    "cls", [cls for cls, _ in KEYED_CLASSES], ids=lambda c: c.__name__
)
def test_constructors_take_no_undeclared(fixtures, cls):
    assert "undeclared" not in inspect.signature(cls).parameters
    with pytest.raises(TypeError, match="undeclared"):
        cls(fixtures / "sample.bam", undeclared=True)


@pytest.mark.parametrize("keyed", params(CATCH_ALL))
def test_undeclared_false_leaves_catch_all_out(fixtures, keyed):
    reader = _with_other(keyed, fixtures, keyed.keys, False)
    assert keyed.other not in reader.columns


@pytest.mark.parametrize("keyed", params(CATCH_ALL))
@pytest.mark.parametrize("value", ["true", "star", "list", "exclude"])
def test_undeclared_gathers_undeclared_keys(fixtures, keyed, value):
    """With one key declared, the catch-all holds every other key in the
    records, or the ones that the list names or the exclusion leaves."""
    base = keyed.build(keyed.open(fixtures), [], undeclared=True)
    every = _other_keys(base.read(limit=50), keyed.other)
    declared = keyed.names[0]
    assert declared in every
    other = min(every - {declared})
    value, expected = {
        "true": (True, every - {declared}),
        "star": ("*", every - {declared}),
        "list": ([other], {other}),
        "exclude": ({"exclude": [other]}, every - {declared, other}),
    }[value]
    table = _with_other(keyed, fixtures, keyed.keys[:1], value).read(limit=50)
    assert _other_keys(table, keyed.other) == expected


@pytest.mark.parametrize("keyed", params(CATCH_ALL))
def test_builder_sets_the_catch_all_with_the_column_left_out(fixtures, keyed):
    """``False`` leaves the typed column out, and the catch-all then holds
    every key, the ones a declaration would name included."""
    reader = _with_other(keyed, fixtures, False, True)
    assert keyed.column not in reader.columns
    assert keyed.other in reader.columns
    found = _other_keys(reader.read(limit=50), keyed.other)
    assert set(keyed.names[:1]) <= found


@pytest.mark.parametrize("keyed", params(CATCH_ALL))
def test_undeclared_none_is_type_error(fixtures, keyed):
    with pytest.raises(TypeError, match="False"):
        _with_other(keyed, fixtures, keyed.keys, None)


@pytest.mark.parametrize("keyed", params(CATCH_ALL))
def test_undeclared_bare_string_is_type_error(fixtures, keyed):
    name = keyed.names[0]
    with pytest.raises(TypeError, match=_one_key_hint(name)):
        _with_other(keyed, fixtures, keyed.keys, name)


@pytest.mark.parametrize(
    "case_id, build",
    [
        pytest.param(
            "vcf",
            lambda r: r.with_info_fields(undeclared=ox.discover(10)),
            id="undeclared-info",
        ),
        pytest.param(
            "bam",
            lambda r: r.with_tags(undeclared=ox.discover(10)),
            id="undeclared-tags",
        ),
    ],
)
def test_discover_for_undeclared_is_type_error(fixtures, case_id, build):
    with pytest.raises(TypeError, match="undeclared"):
        build(BY_ID[case_id].make(fixtures))


@pytest.mark.parametrize(
    "build",
    [
        pytest.param(lambda r: r.with_samples(ox.discover(10)), id="samples"),
        pytest.param(
            lambda r: r.with_samples("*", genotype_fields=ox.discover(10)),
            id="genotype_fields",
        ),
        pytest.param(
            lambda r: type(r)(r._source, samples=ox.discover(10)),
            id="samples-constructor",
        ),
        pytest.param(
            lambda r: type(r)(r._source, samples="*", genotype_fields=ox.discover(10)),
            id="genotype_fields-constructor",
        ),
    ],
)
def test_discover_for_genotypes_is_type_error(fixtures, build):
    """Only tags, attributes and info_fields are discovered (section 2)."""
    with pytest.raises(TypeError, match="does not take ox.discover"):
        build(ox.VcfFile(fixtures / "sample.vcf.gz"))


@pytest.mark.parametrize(
    "value",
    [{"include": ["NM"]}, {"exclude": "NM"}, 3, b"NM"],
    ids=["include", "exclude-string", "int", "bytes"],
)
@pytest.mark.parametrize("arg", ["tags", "undeclared"])
def test_bad_selection_kinds(fixtures, value, arg):
    bam = ox.BamFile(fixtures / "sample.bam")
    with pytest.raises(TypeError, match=arg):
        if arg == "tags":
            bam.with_tags(value)
        else:
            bam.with_tags([NM], undeclared=value)


@pytest.mark.parametrize("entry", [("NM", "i"), None, 3], ids=["tuple", "None", "int"])
@pytest.mark.parametrize("arg", ["tags", "undeclared"])
def test_exclude_entry_that_is_not_a_string_is_type_error(fixtures, arg, entry):
    bam = ox.BamFile(fixtures / "sample.bam")
    value = {"exclude": [entry]}
    with pytest.raises(TypeError, match=f"{arg}=.*Each excluded name is a string"):
        # The exclusion is wrong on purpose: the test checks its error.
        if arg == "tags":
            bam.with_tags(value)  # pyright: ignore[reportArgumentType]
        else:
            bam.with_tags(False, undeclared=value)  # pyright: ignore[reportArgumentType]


def test_builder_turns_a_default_reader_on(fixtures):
    """From a reader made with no declarations, each builder with no
    arguments turns its keyed column on with the automatic choice."""
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz")
    info = vcf.with_info_fields()
    assert info.info_fields is not False
    assert [d["name"] for d in info.info_fields] == _declared(vcf, "infos")
    bam = ox.BamFile(fixtures / "sample.bam")
    assert bam.with_tags().schema == bam.with_tags(ox.discover(1024)).schema
    assert "tags" in bam.with_tags().columns
    gff = BY_ID["gff"].make(fixtures)
    assert gff.with_attributes().schema == gff.with_attributes(ox.discover(1024)).schema
    assert "attributes" in gff.with_attributes().columns


# Builders ------------------------------------------------------------------


@pytest.mark.parametrize("keyed", params(CATCH_ALL))
def test_builder_resets_undeclared(fixtures, keyed):
    reader = keyed.build(keyed.open(fixtures), keyed.keys, undeclared="*")
    assert keyed.other in reader.columns
    assert keyed.other not in keyed.build(reader, keyed.keys).columns


def test_builder_resets_genotype_fields(fixtures):
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz")
    every = vcf.with_samples("*").genotype_fields
    narrow = vcf.with_samples("*", genotype_fields=["GT"])
    assert narrow.genotype_fields != every
    assert narrow.with_samples("*").genotype_fields == every


@pytest.mark.parametrize(
    "case",
    params(
        [c for c in CASES if c.regions],
    ),
)
@pytest.mark.filterwarnings("ignore:.*has no index")
def test_with_regions_replaces_regions(fixtures, case):
    reader = case.make(fixtures)
    chrom = case.region[0]
    replaced = reader.with_regions(chrom).with_regions(case.region)
    assert replaced.read().equals(reader.with_regions(case.region).read())


def test_with_partitions_replaces_partitions(fixtures):
    bam = BY_ID["multi-bam"].make(fixtures)
    replaced = bam.with_partitions(1).with_partitions(4)
    assert replaced.num_partitions == bam.with_partitions(4).num_partitions > 1


PARTITION_BUILDERS = [
    ("bam", "with_tags", ([NM],)),
    ("bam", "with_regions", (("chr1", 0, 100),)),
    ("bam", "with_regions", (None,)),
    ("bam", "with_partitions", (2,)),
    ("vcf", "with_info_fields", (["DP"],)),
    ("vcf", "with_samples", ("*",)),
    ("gff", "with_attributes", (["gene_id"],)),
]


@pytest.mark.parametrize(
    "case_id, method, args",
    [
        pytest.param(c, m, a, id=f"{c}-{m}-{i}")
        for i, (c, m, a) in enumerate(PARTITION_BUILDERS)
    ],
)
def test_partition_refuses_builders(fixtures, case_id, method, args):
    part = BY_ID[case_id].make(fixtures).with_partitions(2).partition(0)
    with pytest.raises(ValueError, match="partition"):
        getattr(part, method)(*args)


@pytest.mark.parametrize(
    "case_id",
    params(
        ["bam", "vcf", "gff", "bed", "bigwig", "fasta", "fastq"],
    ),
)
def test_batch_size_cannot_be_assigned(fixtures, case_id):
    reader = BY_ID[case_id].make(fixtures)
    with pytest.raises(AttributeError):
        reader.batch_size = 2


def test_partition_keeps_batch_size(fixtures):
    bam = BY_ID["multi-bam"].make(fixtures)
    reader = type(bam)(bam._source, batch_size=7).with_partitions(2)
    part = reader.partition(0)
    assert part.batch_size == reader.batch_size == 7
    assert part.read().to_batches()[0].num_rows <= 7


def test_with_samples_resets_its_layout(fixtures):
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz")
    by_sample = vcf.with_samples("*", genotype_layout="sample")
    assert "samples" in by_sample.schema.names
    reset = by_sample.with_samples("*")
    assert "genotypes" in reset.schema.names
    assert "samples" not in reset.schema.names


# Declaration properties ----------------------------------------------------


@pytest.mark.parametrize(
    "case_id, prop",
    [
        pytest.param(c, p, id=f"{c}-{p}")
        for c, p in [("bam", "tags"), ("vcf", "info_fields"), ("gff", "attributes")]
    ],
)
def test_declaration_property_is_false_by_default(fixtures, case_id, prop):
    assert getattr(BY_ID[case_id].make(fixtures), prop) is False


@pytest.mark.parametrize("keyed", params(by_kw("tags", "info_fields", "attributes")))
def test_declaration_property_is_common_form(fixtures, keyed):
    reader = keyed.open(fixtures, **{keyed.kw: keyed.keys})
    value = getattr(reader, keyed.kw)
    assert [d["name"] for d in value] == keyed.names
    assert all(set(d) == {"name", "type", "list"} for d in value)


@pytest.mark.parametrize(
    "keyed, start",
    [
        pytest.param(k, start, id=f"{k.id}-{start}")
        for k in by_kw("tags", "info_fields", "attributes")
        for start in ("default", "declared")
    ],
)
def test_declaration_property_round_trips(fixtures, keyed, start):
    """A builder given a reader's declaration property makes the same reader."""
    reader = keyed.open(fixtures)
    if start == "declared":
        reader = keyed.build(reader, keyed.keys)
    again = keyed.build(reader, getattr(reader, keyed.kw))
    assert again.schema == reader.schema
    assert getattr(again, keyed.kw) == getattr(reader, keyed.kw)


@pytest.mark.parametrize("case_id", ["vcf", "bcf"])
@pytest.mark.parametrize("start", ["default", "narrow"])
def test_genotype_fields_round_trips_without_samples(fixtures, case_id, start):
    """With no samples selected, ``genotype_fields`` is still the declaration
    in force, and a sample selection given it back reads the same keys."""
    kwargs = {} if start == "default" else {"genotype_fields": ["GT", "DP"]}
    reader = BY_ID[case_id].make(fixtures, **kwargs)
    declared = reader.genotype_fields
    expected = BY_ID[case_id].make(fixtures, samples="*", **kwargs)
    again = reader.with_samples("*", genotype_fields=declared)
    assert again.schema == expected.schema
    assert again.genotype_fields == declared == expected.genotype_fields


@pytest.mark.parametrize("case_id", ["vcf", "bcf"])
def test_samples_is_the_declaration(fixtures, case_id):
    """``samples`` is the declaration, and round-trips through the
    builder; the header's list is ``header_samples``."""
    reader = BY_ID[case_id].make(fixtures)
    assert reader.samples is False
    assert reader.with_samples(reader.samples).samples is False
    every = reader.with_samples("*")
    assert every.samples == reader.header_samples != []
    one = reader.with_samples(every.samples[-1:])
    assert one.samples == every.samples[-1:]
    assert one.with_samples(one.samples).schema == one.schema
    assert reader.with_samples([]).samples == []


# BED layout ----------------------------------------------------------------


@pytest.mark.parametrize("case_id, layout", [("bed", "bed3+"), ("bigbed", "autosql")])
def test_bed_layout_is_named_bed_schema(fixtures, case_id, layout):
    reader = BY_ID[case_id].make(fixtures, bed_schema=layout)
    assert reader.bed_schema == layout
    assert "schema" not in inspect.signature(type(reader)).parameters
