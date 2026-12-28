"""The functions of oxbow 0.8, which warn and call the 0.8 engine.

The engine is in ``oxbow._legacy``. It is imported when one of these names is
first used, not when oxbow is.
"""

from __future__ import annotations

import importlib
import warnings
from typing import Any

# Each 0.8 function, and the class that replaces it.
REPLACED = {
    f"{verb}_{kind}": cls
    for kind, cls in {
        "bam": "BamFile",
        "bcf": "BcfFile",
        "bed": "BedFile",
        "bigbed": "BigBedFile",
        "bigwig": "BigWigFile",
        "cram": "CramFile",
        "fasta": "FastaFile",
        "fastq": "FastqFile",
        "gff": "GffFile",
        "gtf": "GtfFile",
        "sam": "SamFile",
        "vcf": "VcfFile",
    }.items()
    for verb in ("from", "read")
}


def function(name: str) -> Any:
    """Return the 0.8 function ``name``, with a warning that names its class."""
    warnings.warn(
        f"oxbow.{name} is deprecated and will be removed in oxbow 1.0: "
        f"use oxbow.{REPLACED[name]}. Column names and coordinates differ; "
        "see the migration guide.",
        FutureWarning,
        stacklevel=3,
    )
    return getattr(importlib.import_module("oxbow._legacy"), name)


def module(name: str) -> Any:
    """Return the 0.8 module ``oxbow.<name>``, with a warning."""
    warnings.warn(
        f"oxbow.{name} is deprecated and will be removed in oxbow 1.0; "
        "see the migration guide.",
        FutureWarning,
        stacklevel=3,
    )
    return importlib.import_module(f"oxbow._legacy.{name}")
