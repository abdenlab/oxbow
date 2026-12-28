"""Every data source class names a format the core knows, and takes what
the format's records allow from the core."""

import pytest

import oxbow as ox
from oxbow import _core

CLASSES = {
    ox.BamFile: (True, True),
    ox.SamFile: (True, True),
    ox.CramFile: (True, True),
    ox.VcfFile: (True, False),
    ox.BcfFile: (True, False),
    ox.BedFile: (True, False),
    ox.IntervalFile: (True, False),
    ox.GffFile: (True, False),
    ox.GtfFile: (True, False),
    ox.BigWigFile: (True, False),
    ox.BigBedFile: (True, False),
    ox.BbiZoom: (True, False),
    ox.FastaFile: (False, False),
    ox.FastqFile: (False, False),
}


def test_every_class_is_covered():
    def subclasses(c):
        return {s for d in c.__subclasses__() for s in {d} | subclasses(d)}

    public = {c for c in subclasses(ox.DataSource) if not c.__name__.startswith("_")}
    assert public == set(CLASSES)


@pytest.mark.parametrize("cls", list(CLASSES), ids=lambda c: c.__name__)
def test_the_core_knows_each_format(cls):
    regions, unplaced = CLASSES[cls]
    assert _core.capabilities(cls._format) == {"regions": regions, "unplaced": unplaced}
