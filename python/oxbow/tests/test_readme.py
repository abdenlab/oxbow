"""The example in the package README runs, and its comments hold."""

from __future__ import annotations

import re
import warnings
from pathlib import Path
from typing import Any

import pyarrow as pa

import oxbow as ox

README = Path(__file__).parents[1] / "README.md"


def _example() -> str:
    blocks = re.findall(r"```python\n(.*?)```", README.read_text(), re.DOTALL)
    assert len(blocks) == 1, "the README has one Python example"
    return blocks[0]


def _reference(path: Path) -> Path:
    """A FASTA file with a ``chr21`` of 30 kb, and its ``.fai``."""
    length = 30_000
    bases = ("ACGTN" * (length // 5 + 1))[:length]
    path.write_text(f">chr21\n{bases}\n")
    Path(f"{path}.fai").write_text(f"chr21\t{length}\t7\t{length}\t{length + 1}\n")
    return path


def test_readme_example(fixtures, tmp_path):
    files = {
        "sample.bam": fixtures / "sample.bam",
        "calls.vcf.gz": fixtures / "sample.vcf.gz",
        "signal.bw": fixtures / "sample.bw",
        "ref.fa": _reference(tmp_path / "ref.fa"),
    }
    code = _example()
    for name, path in files.items():
        assert f'"{name}"' in code, name
        code = code.replace(f'"{name}"', repr(str(path)))
    scope: dict[str, Any] = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exec(compile(code, str(README), "exec"), scope)  # noqa: S102 - the README is ours

    # The comments of the example, checked on its names.
    fa, bw, windows = scope["fa"], scope["bw"], scope["windows"]
    assert isinstance(fa.sequence("chr21:10,001-10,100", strand="-"), str)
    seq = fa.slices(windows).read_all()
    assert seq.column_names == ["chrom", "start", "end", "sequence"]
    assert pa.types.is_large_string(seq.schema.field("sequence").type)
    sig = ox.slice(bw, windows, signal="value")
    assert sig.column_names == ["chrom", "start", "end", "value"]
    assert pa.types.is_large_list(sig.schema.field("value").type)
    assert None in sig.column("value")[0].as_py(), "null where no data"
    means = scope["means"]
    assert means.num_rows == 2
    assert [len(m) for m in means.column("mean").to_pylist()] == [10, 10]
