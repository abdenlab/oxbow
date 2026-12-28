"""The kernel's expression language.

The section "Expressions" of the ``oxbow.kernel`` module docstring describes
the language. Each test here checks one rule of it, from Python, so that the
description and the code cannot drift apart. The docstring names each error
in words, and only these tests pin the start of the message.
"""

from __future__ import annotations

import doctest
import math
import re
from typing import Any

import pyarrow as pa
import pytest

import oxbow as ox
import oxbow.kernel


def test_docstring_examples() -> None:
    # pytest does not run --doctest-modules, so this test runs the examples
    # of the module and function docstrings. At least one must be found, so
    # that examples lost in an edit are noticed.
    result = doctest.testmod(oxbow.kernel, optionflags=doctest.ELLIPSIS)
    assert result.attempted > 0
    assert result.failed == 0


# Columns named as in a BAM file, plus a float, a bool, a string that can be
# empty, and a struct.
def _table() -> pa.Table:
    return pa.table(
        {
            "chrom": ["chr1", "chr1", "chr2", "chr10"],
            "flags": pa.array([0, 4, 16, 1024], pa.uint16()),
            "mapping_quality": [60, 0, None, 30],
            "x": [1.5, math.nan, 0.0, -2.0],
            "b": [True, False, None, True],
            "e": ["", "a", "b", None],
            "s": [{"a": 1}, {"a": 2}, {"a": 3}, {"a": 4}],
        }
    )


def _kept(expr: str, table: pa.Table | None = None) -> list[Any]:
    t = _table() if table is None else table
    t = t.append_column("row", pa.array(range(t.num_rows)))
    return ox.filter(t, expr).column("row").to_pylist()


def _values(expr: str, table: pa.Table | None = None) -> list[Any]:
    t = _table() if table is None else table
    return ox.with_column(t, "v", expr).column("v").to_pylist()


# (expression, rows kept). One case per rule of the module docstring.
CONDITIONS: list[tuple[str, list[int]]] = [
    # Operators and their spellings.
    ("mapping_quality >= 30 or chrom == 'chr2'", [0, 2, 3]),
    ("mapping_quality >= 30 || chrom == 'chr2'", [0, 2, 3]),
    ("mapping_quality >= 30 and chrom == 'chr1'", [0]),
    ('mapping_quality >= 30 && chrom == "chr1"', [0]),
    ("not b", [1]),
    ("!b", [1]),
    ("mapping_quality = 60", [0]),
    ("mapping_quality == 60", [0]),
    ("mapping_quality != 60", [1, 3]),
    ("mapping_quality < 30", [1]),
    ("mapping_quality <= 30", [1, 3]),
    ("mapping_quality > 30", [0]),
    ("flags | 1 == 1", [0]),
    ("mapping_quality + 1 == 61", [0]),
    ("mapping_quality - 1 == 29", [3]),
    ("mapping_quality * 2 == 120", [0]),
    ("mapping_quality / 60 == 1", [0]),
    ("mapping_quality % 7 == 4", [0]),
    ("-mapping_quality < -40", [0]),
    ("mapping_quality is null", [2]),
    ("mapping_quality is not null", [0, 1, 3]),
    ("(mapping_quality >= 30) and (chrom == 'chr1')", [0]),
    # Precedence. The bitwise operators bind tighter than comparisons, and
    # the null test binds tighter than arithmetic.
    ("flags & 4 == 0", [0, 2, 3]),
    ("(flags & 4) == 0", [0, 2, 3]),
    ("mapping_quality % 0 is null", []),
    ("(mapping_quality % 0) is null", [0, 1, 2, 3]),
    ("not mapping_quality > 30", [1, 3]),
    # Names. A dot reads a struct field, and any part can be quoted.
    ("s.a > 2", [2, 3]),
    ("_x_ is null", []),
    ("`s`.a > 2", [2, 3]),
    ("s.`a` > 2", [2, 3]),
    ("`mapping_quality` >= 30", [0, 3]),
    # Literals.
    ("true", [0, 1, 2, 3]),
    ("TRUE", [0, 1, 2, 3]),
    ("false", []),
    ("FALSE", []),
    ("null", []),
    ("NULL", []),
    ("x == 1.5", [0]),
    ("x == .5 * 3", [0]),
    ("mapping_quality == 6e1", [0]),
    ("mapping_quality == 0 - -0", [1]),
    # Strings compare with strings, byte by byte.
    ("chrom < 'chr2'", [0, 1, 3]),
    ("'chr10' < 'chr2'", [0, 1, 2, 3]),
    # A bool counts as 1 or 0 against a number.
    ("b == 1", [0, 3]),
    ("b == true", [0, 3]),
    # Nulls. and and or follow three-valued logic.
    ("true or null", [0, 1, 2, 3]),
    ("null or true", [0, 1, 2, 3]),
    ("not (null or false)", []),
    ("false and null", []),
    ("true and null", []),
    ("not (true and null)", []),
    ("not (null and false)", [0, 1, 2, 3]),
    ("not (false and null)", [0, 1, 2, 3]),
    ("not (null and true)", []),
    ("not null", []),
    ("null is null", [0, 1, 2, 3]),
    ("b or mapping_quality == 0", [0, 1, 3]),
    # NaN.
    ("x == nan", []),
    ("x == NaN", []),
    ("x != x", [1]),
    ("x is null", []),
    # Conditions on a result that is not a bool.
    ("mapping_quality", [0, 3]),
    ("x", [0, 3]),
    ("e", [1, 2]),
    ("chrom", [0, 1, 2, 3]),
    ("mapping_quality + 1", [0, 1, 3]),
    ("not e", [0]),
    ("e and true", [1, 2]),
    # not, and, or and the null tests take a string.
    ("not chrom", []),
    ("chrom and true", [0, 1, 2, 3]),
    ("chrom or false", [0, 1, 2, 3]),
    ("e is null", [3]),
    ("chrom is not null", [0, 1, 2, 3]),
]


@pytest.mark.parametrize(("expr", "kept"), CONDITIONS)
def test_condition(expr: str, kept: list[int]) -> None:
    if expr == "_x_ is null":
        table = _table().append_column("_x_", pa.array([1, 2, 3, 4]))
        assert _kept(expr, table) == kept
    else:
        assert _kept(expr) == kept


# (expression, values). The results of with_column.
VALUES: list[tuple[str, list[Any]]] = [
    # Integer arithmetic, and / as floating point.
    ("7 / 2", [3.5] * 4),
    ("7 % 2", [1.0] * 4),
    ("-7 % 2", [-1.0] * 4),
    ("7 % -2", [1.0] * 4),
    ("7.5 % 2", [1.5] * 4),
    ("2 - -1", [3.0] * 4),
    ("flags & 4", [0.0, 4.0, 0.0, 0.0]),
    ("flags | 1", [1.0, 5.0, 17.0, 1025.0]),
    ("mapping_quality % 0", [None] * 4),
    ("1 / 0", [math.inf] * 4),
    ("-1 / 0", [-math.inf] * 4),
    ("1e3", [1000.0] * 4),
    (".5", [0.5] * 4),
    # A bool is 1 or 0, and a string or a null gives null.
    ("b", [1.0, 0.0, None, 1.0]),
    ("true + 1", [2.0] * 4),
    ("chrom", [None] * 4),
    ("null", [None] * 4),
    ("mapping_quality + 1", [61.0, 1.0, None, 31.0]),
    ("mapping_quality > 30", [1.0, 0.0, None, 0.0]),
    ("mapping_quality is null", [0.0, 0.0, 1.0, 0.0]),
    ("s.a * 10", [10.0, 20.0, 30.0, 40.0]),
    ("`s`.`a` * 10", [10.0, 20.0, 30.0, 40.0]),
    # and and or follow three-valued logic.
    ("null and false", [0.0] * 4),
    ("false and null", [0.0] * 4),
    ("null and true", [None] * 4),
    ("null or false", [None] * 4),
]


@pytest.mark.parametrize(("expr", "values"), VALUES)
def test_value(expr: str, values: list[Any]) -> None:
    assert _values(expr) == values


def test_zero_by_zero_is_nan() -> None:
    assert all(math.isnan(v) for v in _values("0 / 0"))


def test_with_column_is_float64_after_the_input() -> None:
    t = ox.with_column(_table(), "v", "mapping_quality")
    assert t.column_names == [*_table().column_names, "v"]
    assert t.schema.field("v").type == pa.float64()
    assert t.column("v").to_pylist() == [60.0, 0.0, None, 30.0]


def test_with_column_keeps_the_schema_metadata() -> None:
    # As filter does, including when a column is replaced.
    t = _table().replace_schema_metadata({"composeq:schema": "alignment/0.1"})
    for name in ("v", "x"):
        out = ox.with_column(t, name, "mapping_quality")
        assert out.schema.metadata == {b"composeq:schema": b"alignment/0.1"}
    assert ox.filter(t, "x > 0").schema.metadata == t.schema.metadata


def test_a_null_struct_row_has_null_fields() -> None:
    # The child array holds 2 in the null row, and the expression
    # sees null there.
    s = pa.StructArray.from_arrays(
        [pa.array([1, 2])], names=["a"], mask=pa.array([False, True])
    )
    t = pa.table({"info": s})
    assert _kept("info.a is null", t) == [1]
    assert _kept("info.`a` == 2", t) == []
    assert _values("info.a", t) == [1.0, None]


def _reads() -> pa.Table:
    return pa.table(
        {
            "chrom": ["c", "c", "c"],
            "start": [0, 10, 20],
            "end": [5, 15, 25],
            "strand": ["+", "-", "+"],
            "w": [1.0, None, 2.0],
        }
    )


def test_events_weight_drops_null() -> None:
    members = ox.events(_reads(), position="five_prime", weight="w * 2")
    assert members.column("start").to_pylist() == [0, 20]
    assert members.column("weight").to_pylist() == [2.0, 4.0]
    assert members.schema.field("weight").type == pa.float64()


def test_events_string_weight_gives_no_members() -> None:
    assert ox.events(_reads(), position="five_prime", weight="chrom").num_rows == 0


@pytest.mark.parametrize(
    "dtype",
    [
        pa.int8(),
        pa.int16(),
        pa.int32(),
        pa.int64(),
        pa.uint8(),
        pa.uint16(),
        pa.uint32(),
        pa.uint64(),
        pa.float32(),
        pa.float64(),
    ],
)
def test_numeric_column_types(dtype: pa.DataType) -> None:
    t = pa.table({"a": pa.array([1, 2, 3], dtype)})
    assert _kept("a > 1", t) == [1, 2]


@pytest.mark.parametrize(
    "array",
    [
        pa.array(["x", "y"], pa.string()),
        pa.array(["x", "y"], pa.large_string()),
        pa.array(["x", "y"]).dictionary_encode(),
    ],
)
def test_string_column_types(array: pa.Array) -> None:
    assert _kept("a == 'y'", pa.table({"a": array})) == [1]


def test_bool_column_type() -> None:
    assert _kept("a", pa.table({"a": [True, False]})) == [0]


def test_bam_columns(fixtures) -> None:
    # A BAM file's chrom is a dictionary of strings, and its flags and
    # mapping quality are unsigned integers.
    reads = ox.BamFile(fixtures / "sample.bam").read(limit=50)
    kept = ox.filter(reads, "flags & 4 == 0")
    assert kept.num_rows > 0
    assert all(f & 4 == 0 for f in kept.column("flags").to_pylist())
    chrom = reads.column("chrom")[0].as_py()
    both = ox.filter(reads, f"mapping_quality >= 30 and chrom == '{chrom}'")
    assert both.num_rows > 0
    assert set(both.column("chrom").to_pylist()) == {chrom}


# (expression, start of the message). One case per kind of error.
ERRORS: list[tuple[str, str]] = [
    ("mapping_quality @ 1", "bad character at 16"),
    ("1 ? 2", "bad character"),
    ("mapping_quality >", 'unexpected end of expression "mapping_quality >"'),
    (")", 'unexpected `)` in expression ")"'),
    ("not > 0", 'unexpected `>` in expression "not > 0"'),
    ("'abc", "unterminated string"),
    ("s.`a > 1", "unterminated quoted name at 2"),
    ("a`", "unterminated quoted name at 1"),
    ("18446744073709551616 > 1", "integer literal at 0 is too large"),
    ("(mapping_quality > 1", 'expected `)` in expression "(mapping_quality > 1"'),
    (
        "mapping_quality is 1",
        'expected `null` after `is` in expression "mapping_quality is 1"',
    ),
    ("x is `null`", 'expected `null` after `is` in expression "x is `null`"'),
    ("mapping_quality > 1 AND b", "trailing input"),
    ("mapping_quality IS NULL", "trailing input"),
    ("1 < 2 < 3", "trailing input"),
    ("0x10", "trailing input"),
    ("a`b`", "trailing input"),
    ("nope > 1", 'no column "nope"'),
    ("`no pe` > 1", 'no column "no pe"'),
    ("s.b > 1", 'no field "b" in "s.b"'),
    ("s.`b.c` > 1", 'no field "b.c" in "s.`b.c`"'),
    ("chrom.a > 1", '"chrom.a": not a struct'),
    # An evaluation error names the kinds of values, and gives the
    # expression.
    (
        "chrom + 1",
        'cannot apply + to a string and an integer in expression "chrom + 1"',
    ),
    ("chrom == 1", "cannot apply == to a string and an integer"),
    ("chrom == b", "cannot apply == to a string and a bool"),
    ("x & 1", "& takes two integers, not a float and an integer"),
    ("b | 1", "| takes two integers, not a bool and an integer"),
    ("-b", 'cannot negate a bool in expression "-b"'),
    ("-chrom", "cannot negate a string"),
    # An unquoted name is ASCII only. A quoted one, `é`, is a name.
    ("é > 1", "bad character at 0"),
    ("`é` > 1", 'no column "é"'),
    # A position counts characters, and a character that is not printable
    # is shown as Python shows it.
    ("`é` @ 1", "bad character at 4"),
    ("\xa0x", 'bad character at 0 in expression "\\xa0x"'),
]


@pytest.mark.parametrize(("expr", "message"), ERRORS)
def test_error(expr: str, message: str) -> None:
    with pytest.raises(ValueError, match="^" + re.escape(message)):
        ox.filter(_table(), expr)
    with pytest.raises(ValueError, match="^" + re.escape(message)):
        ox.with_column(_table(), "v", expr)


def test_unsupported_column_type() -> None:
    t = _table().append_column("cigar", pa.array([[1], [2], [3], [4]]))
    with pytest.raises(
        ValueError, match='^"cigar" has type .*which expressions do not support'
    ):
        ox.filter(t, "cigar > 1")


def test_events_weight_error() -> None:
    with pytest.raises(ValueError, match='^no column "nope"'):
        ox.events(_reads(), position="five_prime", weight="nope")
    with pytest.raises(ValueError, match="^unexpected end of expression"):
        ox.events(_reads(), position="five_prime", weight="w +")


def test_names_are_checked_on_an_empty_table() -> None:
    empty = _table().slice(0, 0)
    with pytest.raises(ValueError, match='^no column "nope"'):
        ox.filter(empty, "nope > 1")
    t = _table().append_column("cigar", pa.array([[1], [2], [3], [4]]))
    with pytest.raises(ValueError, match="which expressions do not support"):
        ox.filter(t.slice(0, 0), "cigar > 1")


def test_operators_are_checked_per_row() -> None:
    # An operator is checked when a row is evaluated, so a table with no
    # rows raises nothing, and neither does a right side that and or or
    # does not need.
    assert ox.filter(_table().slice(0, 0), "chrom + 1").num_rows == 0
    assert _kept("false and chrom + 1") == []
    assert _kept("true or chrom + 1") == [0, 1, 2, 3]
    with pytest.raises(ValueError, match="^cannot apply"):
        ox.filter(_table(), "mapping_quality > 1 or chrom + 1")


def test_literal_words_shadow_columns() -> None:
    # An unquoted literal word is read as the literal, even when a column
    # has its name. Quoted, it names the column.
    assert _kept("null", pa.table({"null": [1]})) == []
    assert _kept("true", pa.table({"true": [0]})) == [0]
    assert _kept("false", pa.table({"false": [1]})) == []
    assert _kept("nan", pa.table({"nan": [1]})) == []
    assert _kept("`null`", pa.table({"null": [1, 0]})) == [0]
    assert _kept("`true`", pa.table({"true": [0, 1]})) == [1]
    assert _kept("`nan` > 0", pa.table({"nan": [1, 0]})) == [0]
    # An unquoted operator word is the operator; quoted, it is a name.
    with pytest.raises(ValueError):
        ox.filter(pa.table({"not": [1]}), "not > 0")
    assert _kept("`not` > 0", pa.table({"not": [1, 0]})) == [0]
    assert _kept("`and` and `or`", pa.table({"and": [1, 1], "or": [0, 1]})) == [1]


def test_quoted_names() -> None:
    t = pa.table({"a-b": [0, 1], "é and ü": ["x", "y"], "": [5, 0]})
    assert _kept("`a-b` > 0", t) == [1]
    assert _values("`a-b` * 2", t) == [0.0, 2.0]
    assert _kept("`é and ü` == 'y'", t) == [1]
    # An empty quoted name names the column "".
    assert _kept("`` == 5", t) == [0]


def test_quoted_info_key(fixtures) -> None:
    # An INFO key with dots is a field of the info struct.
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz").with_info_fields(["ExAC.Info.AN"])
    t = vcf.read()
    an = [info["ExAC.Info.AN"] for info in t.column("info").to_pylist()]
    expected = [v for v in an if v is not None and v > 0]
    assert expected
    kept = ox.filter(t, "info.`ExAC.Info.AN` > 0")
    assert kept.num_rows == len(expected)
    with pytest.raises(ValueError, match='^no field "ExAC"'):
        ox.filter(t, "info.ExAC.Info.AN > 0")


@pytest.mark.parametrize(
    "array",
    [
        pa.array(["x", "y"], pa.string_view()),
        pa.array(["x", "y"], pa.large_string()).dictionary_encode(),
        pa.array(["x", "y"], pa.string_view()).dictionary_encode(),
    ],
)
def test_string_types(array: pa.Array) -> None:
    # string_view, the type of a Polars string column, and dictionaries of
    # large_string and string_view are read without a cast.
    assert _kept("a == 'y'", pa.table({"a": array})) == [1]


def test_dictionary_of_integers() -> None:
    t = pa.table({"a": pa.array([10, 20, 10], pa.int64()).dictionary_encode()})
    assert _kept("a > 10", t) == [1]
    assert _values("a + 1", t) == [11.0, 21.0, 11.0]


def test_binary_view_is_not_read() -> None:
    t = pa.table({"a": pa.array([b"x"], pa.binary_view())})
    with pytest.raises(ValueError, match="which expressions do not support"):
        ox.filter(t, "a == 'x'")


def test_polars_strings() -> None:
    pl = pytest.importorskip("polars")
    df = pl.DataFrame({"c": ["a", "b", "a"]}).with_columns(
        k=pl.col("c").cast(pl.Categorical)
    )
    assert ox.filter(df, "c == 'a'").num_rows == 2
    assert ox.filter(df, "k == 'b'").num_rows == 1


def test_integer_limits() -> None:
    # An integer literal is exact, and so is a comparison of two
    # integers.
    one = pa.table({"a": [1]})
    assert _values("9007199254740992 - 9007199254740991", one) == [1.0]
    assert _values("9007199254740993 - 9007199254740992", one) == [1.0]
    near = pa.table({"a": [2**53 + 1], "b": [2**53]})
    assert _kept("a == 9007199254740993", near) == [0]
    assert _kept("a == 9007199254740992", near) == []
    assert _kept("a == b", near) == []
    # Integer arithmetic does not wrap at the largest int64.
    top = pa.table({"a": [2**63 - 1]})
    assert _values("a + 1", top) == [9.223372036854776e18]
    assert _kept("a + 1 > a", top) == [0]
    # A uint64 value above the largest int64 is read exactly.
    big = pa.table({"u": pa.array([2**63 - 1, 2**63 + 5], pa.uint64())})
    assert _kept("u > 0", big) == [0, 1]
    assert _kept("u == 9223372036854775813", big) == [1]
    full = pa.table({"u": pa.array([2**64 - 1], pa.uint64())})
    assert _values("u", full) == [float(2**64 - 1)]
    assert _kept("u == 18446744073709551615", full) == [0]
