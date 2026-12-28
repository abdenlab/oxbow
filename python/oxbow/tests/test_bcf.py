"""BcfFile against VcfFile on the same records, written by pysam."""

import pysam
import pysam.bcftools
import pytest

import oxbow as ox
from oxbow import io as oxio


@pytest.fixture(scope="module")
def bcf_paths(fixtures, tmp_path_factory):
    d = tmp_path_factory.mktemp("bcf")
    out = {}
    # other.vcf.gz has INFO keys its header does not declare, which BCF cannot hold
    for name in ["sample.vcf.gz"]:
        path = d / name.replace(".vcf.gz", ".bcf")
        with (
            pysam.VariantFile(str(fixtures / name)) as src,
            pysam.VariantFile(str(path), "wb", header=src.header) as dst,
        ):
            for rec in src.fetch():
                dst.write(rec)
        pysam.bcftools.index("-c", str(path))
        out[name] = path
    return out


def test_sites_and_genotypes_match_vcf(fixtures, bcf_paths):
    for name, path in bcf_paths.items():
        vcf = ox.VcfFile(fixtures / name, info_fields=True).with_samples(
            "*", undeclared=True
        )
        bcf = ox.BcfFile(
            oxio.LocalFile(path, window=1500), info_fields=True, batch_size=4
        ).with_samples("*", undeclared=True)
        assert (
            bcf.has_index
            and bcf.header_samples == vcf.header_samples
            and bcf.columns == vcf.columns
        )
        assert bcf.header.splitlines()[0].startswith("##fileformat")
        assert bcf.read().to_pylist() == vcf.read().to_pylist()


def test_regions_match_vcf(fixtures, bcf_paths):
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz", info_fields=True)
    bcf = ox.BcfFile(bcf_paths["sample.vcf.gz"], info_fields=True)
    assert (
        bcf.with_regions(("1", 60_000, 70_000)).read().to_pylist()
        == vcf.with_regions(("1", 60_000, 70_000)).read().to_pylist()
    )
    assert (
        bcf.with_regions(("1", 0, 2_000_000)).read().to_pylist()
        == vcf.with_regions(("1", 0, 2_000_000)).read().to_pylist()
    )
    assert dict(bcf.contigs)["chr10"] == 135534747
    narrow = ox.BcfFile(bcf_paths["sample.vcf.gz"], info_fields=["DP"])
    t = narrow.with_regions("1").read(columns=["start", "info"])
    assert t.column_names == ["start", "info"]
    assert (
        t.column("start").to_pylist()
        == vcf.with_regions("1").read().column("start").to_pylist()
    )


def test_without_an_index(bcf_paths, tmp_path):
    import shutil

    path = tmp_path / "noindex.bcf"
    shutil.copy(bcf_paths["sample.vcf.gz"], path)
    alone = ox.BcfFile(path)
    assert not alone.has_index
    assert (
        alone.read().num_rows
        == ox.BcfFile(bcf_paths["sample.vcf.gz"]).read().num_rows
        == 25
    )
    with pytest.warns(UserWarning, match="no index"):
        declared = alone.with_regions(("1", 0, 100_000))
    indexed = ox.BcfFile(bcf_paths["sample.vcf.gz"]).with_regions(("1", 0, 100_000))
    assert declared.read().to_pylist() == indexed.read().to_pylist()


def test_catch_alls_hold_rendered_text(fixtures, bcf_paths):
    # Nothing declared, so every value lands in a catch-all. BCF stores typed
    # values, so its catch-alls hold them rendered as VCF text: the same keys as the VCF, each value the VCF's text or the same
    # numbers written another way (`1.00` as `1`).
    def declared(f):
        return (
            f.with_info_fields([], undeclared=True)
            .with_samples("*", genotype_fields=[], undeclared=True)
            .read()
            .to_pylist()
        )

    vcf = declared(ox.VcfFile(fixtures / "sample.vcf.gz"))
    bcf = declared(ox.BcfFile(bcf_paths["sample.vcf.gz"]))

    def same(a, b):
        # BCF stores an empty string (`KEY=`) as a missing value.
        if a == b or (a == "" and b == "."):
            return True
        try:
            return [float(x) for x in a.split(",")] == [float(x) for x in b.split(",")]
        except (AttributeError, ValueError):
            return False

    rewritten = 0
    for v, b in zip(vcf, bcf, strict=True):
        pairs = [(v["info_other"], b["info_other"])] + list(
            zip(v["genotypes"]["other"], b["genotypes"]["other"], strict=True)
        )
        for x, y in pairs:
            assert [k for k, _ in x] == [k for k, _ in y]
            for (k, a), (_, c) in zip(x, y):
                assert same(a, c), (k, a, c)
                rewritten += a != c
    assert rewritten > 0, "the fixture should exercise float rendering"
    assert ("AF", "1") in bcf[1]["info_other"] and ("AF", "1.00") in vcf[1][
        "info_other"
    ]
    # GT renders with its separators; a sample whose other values are all
    # missing carries only GT, as the VCF text's `.` tokens are left out.
    assert bcf[1]["genotypes"]["other"][0] == [("GT", "./.")]
    assert bcf[1]["genotypes"]["other"][2][0] == ("GT", "1|1")


def test_vcf_and_bcf_are_siblings(fixtures):
    bcf = ox.BcfFile(fixtures / "sample.bcf")
    assert not isinstance(bcf, ox.VcfFile)
    assert type(bcf.with_samples()) is ox.BcfFile
    assert type(bcf.with_info_fields("*")) is ox.BcfFile
