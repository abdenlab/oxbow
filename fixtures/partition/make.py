"""Build the multi-block fixtures for the partition tests.

The other fixtures fit in one BGZF block, so every window of their index
starts at the same compressed offset and a contig cannot be cut. These span
many blocks, have reads that cross the 16 kb window boundaries, and have
unplaced unmapped reads. The bigWig and bigBed are written with tiny
R-tree nodes and blocks, so that their index has several levels, and the
contig c4 has no records. The FASTA has records of many lengths and line
widths, some ending on a full line, in plain and bgzipped copies with
their `.fai` and `.gzi`. Run from this directory with pysam, and with
UCSC's bedGraphToBigWig and bedToBigBed on the path:

    uv run --project ../../python/oxbow python make.py
"""

import os
import random
import subprocess

import pysam

random.seed(7)
CONTIGS = [("c1", 400_000), ("c2", 150_000), ("c3", 20_000)]


def bam():
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": n, "LN": l} for n, l in CONTIGS]}
    reads = []
    for tid, (_, length) in enumerate(CONTIGS):
        for _ in range(length // 60):
            span = min(random.choice([50, 100, 3_000, 20_000]), length // 2)
            start = random.randrange(0, length - span)
            reads.append((tid, start, span))
    reads.sort()
    with pysam.AlignmentFile("multi.bam", "wb", header=header) as out:
        for i, (tid, start, span) in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            a.reference_id = tid
            a.reference_start = start
            a.mapping_quality = 60
            a.query_sequence = "ACGT" * 12 + "AC"
            a.cigarstring = f"25M{span - 50}N25M" if span > 50 else "50M"
            a.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(a)
        for i in range(500):
            a = pysam.AlignedSegment()
            a.query_name = f"u{i}"
            a.flag = 4
            a.reference_id = -1
            a.reference_start = -1
            a.query_sequence = "ACGT" * 12 + "AC"
            a.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(a)
    pysam.index("multi.bam")


def variants():
    lines = ["##fileformat=VCFv4.2"]
    lines += [f"##contig=<ID={n},length={l}>" for n, l in CONTIGS]
    lines += ['##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="length">']
    lines += ['##INFO=<ID=END,Number=1,Type=Integer,Description="end">']
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for name, length in CONTIGS:
        positions = sorted(random.sample(range(1, length // 2), length // 40))
        for pos in positions:
            if random.random() < 0.05:
                svlen = random.choice([5_000, 25_000])
                lines.append(f"{name}\t{pos}\t.\tN\t<DEL>\t.\tPASS\tSVLEN=-{svlen};END={pos + svlen}")
            else:
                lines.append(f"{name}\t{pos}\t.\tA\tG\t50\tPASS\t.")
    with open("multi.vcf", "w") as f:
        f.write("\n".join(lines) + "\n")
    pysam.tabix_compress("multi.vcf", "multi.vcf.gz", force=True)
    pysam.tabix_index("multi.vcf.gz", preset="vcf", force=True)
    with pysam.VariantFile("multi.vcf.gz") as src, pysam.VariantFile("multi.bcf", "wb", header=src.header) as out:
        for rec in src:
            out.write(rec)
    pysam.tabix_index("multi.bcf", preset="bcf", csi=True, force=True)
    os.remove("multi.vcf")


def bbi():
    with open("multi.sizes", "w") as f:
        for name, length in CONTIGS + [("c4", 10_000)]:
            f.write(f"{name}\t{length}\n")
    # Runs of varying length, with gaps between some of them.
    with open("multi.bedGraph", "w") as f:
        for name, length in CONTIGS:
            pos = 0
            while True:
                pos += random.choice([0, 0, 50])
                end = pos + random.choice([20, 100, 400])
                if end > length:
                    break
                f.write(f"{name}\t{pos}\t{end}\t{random.randint(0, 99)}\n")
                pos = end
    # Overlapping features, some long enough to cross many blocks.
    features = []
    for name, length in CONTIGS:
        for _ in range(length // 100):
            span = min(random.choice([10, 200, 5_000, 25_000]), length // 2)
            start = random.randrange(0, length - span)
            features.append((name, start, start + span))
    features.sort()
    with open("multi.bed", "w") as f:
        for i, (name, start, end) in enumerate(features):
            f.write(f"{name}\t{start}\t{end}\tf{i}\n")
    tiny = ["-blockSize=4", "-itemsPerSlot=4"]
    subprocess.run(["bedGraphToBigWig", *tiny, "multi.bedGraph", "multi.sizes", "multi.bw"], check=True)
    subprocess.run(["bedToBigBed", *tiny, "-type=bed4", "multi.bed", "multi.sizes", "multi.bb"], check=True)
    for f in ["multi.sizes", "multi.bedGraph", "multi.bed"]:
        os.remove(f)


def fasta():
    with open("multi.fa", "w") as f:
        for i in range(300):
            width = random.choice([60, 70, 80])
            length = random.choice([width * random.randint(1, 40), random.randint(1, 5_000)])
            seq = "".join(random.choice("ACGTN") for _ in range(length))
            f.write(f">s{i} record {i}\n")
            f.write("".join(seq[j:j + width] + "\n" for j in range(0, length, width)))
    pysam.tabix_compress("multi.fa", "multi.fa.gz", force=True)
    pysam.faidx("multi.fa")
    pysam.faidx("multi.fa.gz")


bam()
variants()
bbi()
fasta()
