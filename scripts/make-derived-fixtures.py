"""Make the fixtures derived from others, for tests that read files from disk
(the JS tests; the Python tests make their own copies):

- sample.bcf (+ .csi) from sample.vcf.gz
- sample.sam.gz (+ .tbi) from sample.bam, bgzipped and tabix-indexed
- sv-42.vcf.gz (+ .tbi), a VCF 4.2 whose header declares neither END nor
  SVLEN, so that noodles reads both as strings

    python/oxbow/.venv/bin/python scripts/make-derived-fixtures.py

The output is committed under fixtures/.
"""

import os

import pysam
import pysam.bcftools

FIX = os.path.join(os.path.dirname(__file__), "..", "fixtures")


def bcf():
    src_path, out = os.path.join(FIX, "sample.vcf.gz"), os.path.join(FIX, "sample.bcf")
    with pysam.VariantFile(src_path) as src, pysam.VariantFile(out, "wb", header=src.header) as dst:
        for rec in src.fetch():
            dst.write(rec)
    pysam.bcftools.index("-c", "-f", out)


def sam():
    plain = os.path.join(FIX, "sample.sam")
    with pysam.AlignmentFile(os.path.join(FIX, "sample.bam")) as src, pysam.AlignmentFile(plain, "w", header=src.header) as dst:
        for rec in src.fetch(until_eof=True):
            dst.write(rec)
    # tabix_index bgzips to sample.sam.gz, removes the plain file and writes the .tbi
    pysam.tabix_index(plain, preset="sam", force=True)


def sv42():
    plain = os.path.join(FIX, "sv-42.vcf")
    with open(plain, "w") as f:
        f.write(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chrA,length=1000000>\n"
            '##ALT=<ID=DEL,Description="Deletion">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chrA\t10\tdel\tT\t<DEL>\t.\t.\tSVLEN=-5\n"
            "chrA\t20\tdelold\tT\t<DEL>\t.\t.\tEND=30\n"
            "chrA\t40\tsnv\tA\tC\t.\t.\t.\n"
        )
    pysam.tabix_index(plain, preset="vcf", force=True)


if __name__ == "__main__":
    bcf()
    sam()
    sv42()
