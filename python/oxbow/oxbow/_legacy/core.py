"""
Scanners and data source classes.
"""

from oxbow._legacy._core.alignment import (
    AlignmentFile,
    BamFile,
    SamFile,
    CramFile,
)
from oxbow._legacy._core.base import DataSource
from oxbow._legacy._core.bbi import (
    BbiZoom,
    BigBedFile,
    BigWigFile,
)
from oxbow._legacy._core.bed import (
    BedFile,
)
from oxbow._legacy._core.gxf import (
    GffFile,
    GtfFile,
)
from oxbow._legacy._core.sequence import (
    FastaFile,
    FastqFile,
)
from oxbow._legacy._core.variant import (
    BcfFile,
    VcfFile,
)
from oxbow._legacy._filetypes import FileType
from oxbow._legacy._ext import (
    PyBamScanner,
    PyBBIZoomScanner,
    PyBcfScanner,
    PyBedScanner,
    PyBigBedScanner,
    PyBigWigScanner,
    PyCramScanner,
    PyFastaScanner,
    PyFastqScanner,
    PyGffScanner,
    PyGtfScanner,
    PySamScanner,
    PyVcfScanner,
)

__all__ = [
    "AlignmentFile",
    "BamFile",
    "BcfFile",
    "BedFile",
    "BigBedFile",
    "BigWigFile",
    "BbiZoom",
    "DataSource",
    "CramFile",
    "FastaFile",
    "FastqFile",
    "FileType",
    "GffFile",
    "GtfFile",
    "PyBBIZoomScanner",
    "PyBamScanner",
    "PyBcfScanner",
    "PyBedScanner",
    "PyBigBedScanner",
    "PyBigWigScanner",
    "PyCramScanner",
    "PyFastaScanner",
    "PyFastqScanner",
    "PyGffScanner",
    "PyGtfScanner",
    "PySamScanner",
    "PyVcfScanner",
    "SamFile",
    "VcfFile",
]

AlignmentFile.__module__ = __name__
BamFile.__module__ = __name__
BcfFile.__module__ = __name__
BedFile.__module__ = __name__
BigBedFile.__module__ = __name__
BigWigFile.__module__ = __name__
BbiZoom.__module__ = __name__
FastaFile.__module__ = __name__
FastqFile.__module__ = __name__
FileType.__module__ = __name__
GffFile.__module__ = __name__
GtfFile.__module__ = __name__
PyBamScanner.__module__ = __name__
PyBcfScanner.__module__ = __name__
PyFastaScanner.__module__ = __name__
PyFastqScanner.__module__ = __name__
PySamScanner.__module__ = __name__
PyVcfScanner.__module__ = __name__
PyBedScanner.__module__ = __name__
PyBigBedScanner.__module__ = __name__
PyBigWigScanner.__module__ = __name__
PyCramScanner.__module__ = __name__
PyGffScanner.__module__ = __name__
PyGtfScanner.__module__ = __name__
PyBBIZoomScanner.__module__ = __name__
SamFile.__module__ = __name__
VcfFile.__module__ = __name__
