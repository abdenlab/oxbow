"""Helpers for comparing alignment records, shared by the CRAM tests.

Import it from a test module as ``from _alignments import merged_cigar``.
"""

from __future__ import annotations

from typing import Any

CigarOp = dict[str, Any]


def merged_cigar(cigar: list[CigarOp] | None) -> list[CigarOp] | None:
    """A CIGAR with ``=`` and ``X`` read as ``M`` and merged with their
    neighbors, as CRAM gives them back. pysam's reading of a CRAM gives
    ``M`` as well, so this applies to the BAM the CRAM was written from."""
    if cigar is None:
        return None
    out: list[CigarOp] = []
    for op in cigar:
        kind = "M" if op["op"] in "=X" else op["op"]
        if out and out[-1]["op"] == kind:
            out[-1] = {"op": kind, "len": out[-1]["len"] + op["len"]}
        else:
            out.append({"op": kind, "len": op["len"]})
    return out
