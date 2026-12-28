"""Make the CRAM fixtures: a small synthetic reference, a BAM of reads drawn
from it, and CRAM versions of that BAM written by htslib (through pysam).

    uv run --project python python scripts/make-cram-fixtures.py

The output is deterministic for a given pysam/htslib version and is
committed under fixtures/cram/. The reads cover what a CRAM decoder has to
get right: every CIGAR operation, both strands, paired, secondary and
unmapped reads, missing sequence and quality, every tag type, slices that
span several contigs, and reads on slice boundaries.
"""

import array
import os
import random

import pysam

OUT = os.path.join(os.path.dirname(__file__), "..", "fixtures", "cram")
BIG = {"c1": 30_000, "c2": 20_000}
SMALL = {f"s{i}": 600 for i in range(40)}
SEQS_PER_SLICE = 100


def reference(rng):
    return {name: "".join(rng.choice("ACGT") for _ in range(n)) for name, n in {**BIG, **SMALL}.items()}


def mutate(base, rng):
    return rng.choice([b for b in "ACGT" if b != base])


def aligned_read(ref, start, length, rng, ops):
    """A read drawn from `ref` at `start`, with the CIGAR operations in
    `ops` applied; returns (sequence, cigar tuples, number of edits)."""
    seq, cigar, pos, edits = [], [], start, 0

    def add(op, n):
        if cigar and cigar[-1][0] == op:
            cigar[-1] = (op, cigar[-1][1] + n)
        else:
            cigar.append((op, n))

    if "H" in ops:
        add(5, 3)
    if "S" in ops:
        clip = "".join(rng.choice("ACGT") for _ in range(5))
        seq.append(clip)
        add(4, 5)
    remaining = length
    events = sorted(rng.sample(range(10, max(11, length - 10)), k=min(3, max(0, length - 20))))
    last = 0
    for e in events + [length]:
        n = e - last
        if n > 0:
            chunk = list(ref[pos : pos + n])
            if "X" in ops and n > 2:
                # Sequence match and mismatch operations instead of M.
                chunk[1] = mutate(chunk[1], rng)
                add(7, 1)
                add(8, 1)
                add(7, n - 2)
                edits += 1
            else:
                if rng.random() < 0.5 and n > 1:
                    i = rng.randrange(n)
                    chunk[i] = mutate(chunk[i], rng)
                    edits += 1
                add(0, n)
            seq.append("".join(chunk))
            pos += n
            remaining -= n
        last = e
        if e == length:
            break
        kind = rng.choice([k for k in ["I", "D", "N"] if k in ops] or ["none"])
        if kind == "I":
            ins = "".join(rng.choice("ACGT") for _ in range(2))
            seq.append(ins)
            add(1, 2)
            edits += 2
        elif kind == "D":
            add(2, 2)
            pos += 2
            edits += 2
        elif kind == "N":
            add(3, 50)
            pos += 50
    if "S" in ops:
        seq.append("".join(rng.choice("ACGT") for _ in range(4)))
        add(4, 4)
    if "H" in ops:
        add(5, 2)
    return "".join(seq), cigar, edits


def reads(ref, header, rng):
    out = []
    names = list(BIG) + list(SMALL)
    tid = {n: i for i, n in enumerate(names)}
    k = 0
    for name in names:
        n_reads = 450 if name in BIG else 4
        for _ in range(n_reads):
            k += 1
            length = rng.choice([50, 75, 100, 150])
            span_room = 600 if name in BIG else 200
            start = rng.randrange(0, len(ref[name]) - length - span_room)
            ops = set(rng.sample(["I", "D", "N", "S", "H", "X"], k=rng.randrange(0, 3)))
            seq, cigar, edits = aligned_read(ref[name], start, length, rng, ops)
            a = pysam.AlignedSegment(header)
            a.query_name = f"r{k}"
            a.reference_id = tid[name]
            a.reference_start = start
            a.cigartuples = cigar
            a.mapping_quality = rng.choice([0, 20, 60, 255])
            flag = 0
            if rng.random() < 0.5:
                flag |= 0x10
            paired = name in BIG and rng.random() < 0.3
            if paired:
                flag |= 0x1 | 0x2 | 0x40
            if not paired and rng.random() < 0.05:
                flag |= 0x100
            a.flag = flag
            if flag & 0x100 and rng.random() < 0.5:
                a.query_sequence = None
            else:
                a.query_sequence = seq
                if rng.random() > 0.1:
                    a.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + rng.randrange(2, 41)) for _ in seq))
            tags = [("NM", edits), ("AS", rng.randrange(0, 200)), ("RG", "rg1" if k % 2 else "rg2")]
            if k % 3 == 0:
                tags += [("XA", "x"), ("XF", rng.random() * 10), ("XC", "Q", "A")]
            if k % 5 == 0:
                tags += [("XB", array.array("b", [1, -2, 3])), ("XU", array.array("H", [100, 200])), ("XG", array.array("f", [0.5, 1.5]))]
            if k % 7 == 0:
                tags += [("XH", "1AE301", "H")]
            for t in tags:
                a.set_tag(*t)
            out.append(a)
            if paired:
                # The mate: 300 bases on, on the other strand, so both reads
                # usually share a slice (which lets htslib drop their names
                # under `lossy_names`).
                m_start = start + 300
                m_seq, m_cigar, _ = aligned_read(ref[name], m_start, length, rng, set())
                m = pysam.AlignedSegment(header)
                m.query_name, m.reference_id, m.reference_start = a.query_name, tid[name], m_start
                m.cigartuples, m.mapping_quality = m_cigar, 60
                m.flag = 0x1 | 0x2 | 0x80 | (0x0 if flag & 0x10 else 0x10) | (0x20 if flag & 0x10 else 0)
                a.flag = flag | (0x0 if flag & 0x10 else 0x20)
                m.query_sequence = m_seq
                m.query_qualities = pysam.qualitystring_to_array("I" * len(m_seq))
                for x, y in [(a, m), (m, a)]:
                    x.next_reference_id, x.next_reference_start = y.reference_id, y.reference_start
                tlen = m.reference_end - a.reference_start
                a.template_length, m.template_length = tlen, -tlen
                m.set_tag("RG", "rg1")
                out.append(m)
    # A placed unmapped read: chrom and position set, no CIGAR.
    for i in range(3):
        k += 1
        a = pysam.AlignedSegment(header)
        a.query_name, a.flag, a.reference_id, a.reference_start = f"r{k}", 0x4, tid["c1"], 5000 + i
        a.query_sequence = "".join(rng.choice("ACGT") for _ in range(60))
        a.query_qualities = pysam.qualitystring_to_array("I" * 60)
        out.append(a)
    out.sort(key=lambda a: (a.reference_id, a.reference_start))
    # Unplaced unmapped reads come last.
    for i in range(20):
        k += 1
        a = pysam.AlignedSegment(header)
        a.query_name, a.flag, a.reference_id, a.reference_start = f"r{k}", 0x4, -1, -1
        a.query_sequence = "".join(rng.choice("ACGT") for _ in range(80))
        a.query_qualities = pysam.qualitystring_to_array("5" * 80)
        a.set_tag("RG", "rg1")
        out.append(a)
    return out


def long_containers():
    """`reads-long.cram`: two containers, each longer than the 64 KiB that a
    reader asks for to learn a container's length, in CRAM 3.1, whose codecs
    noodles decodes with more than 2 MB of stack in a release build."""
    rng = random.Random(20261227)
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": 100_000}]})
    path = os.path.join(OUT, "reads-long.cram")
    with pysam.AlignmentFile(path, "wc", header=header, format_options=[b"no_ref=1", b"version=3.1", b"seqs_per_slice=1000"]) as f:
        for i in range(2_000):
            a = pysam.AlignedSegment(header)
            a.query_name, a.flag, a.reference_id, a.reference_start = f"r{i}", 0, 0, i * 40
            a.mapping_quality, a.cigartuples = 60, [(0, 100)]
            a.query_sequence = "".join(rng.choice("ACGT") for _ in range(100))
            q = [30]
            while len(q) < 100:
                q.append(min(40, max(2, q[-1] + rng.randint(-6, 6))))
            a.query_qualities = array.array("B", q)
            f.write(a)
    pysam.index(path)


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = random.Random(20261203)
    ref = reference(rng)
    fa = os.path.join(OUT, "ref.fa")
    with open(fa, "w") as f:
        for name, s in ref.items():
            f.write(f">{name}\n")
            for i in range(0, len(s), 60):
                f.write(s[i : i + 60] + "\n")
    pysam.faidx(fa)
    # The same reference bgzipped, with the .fai and .gzi that samtools
    # faidx writes for it; it spans more than one BGZF block.
    pysam.tabix_compress(fa, fa + ".gz", force=True)
    pysam.faidx(fa + ".gz")
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": n, "LN": len(s)} for n, s in ref.items()],
        "RG": [{"ID": "rg1", "SM": "a"}, {"ID": "rg2", "SM": "b"}],
    }
    bam = os.path.join(OUT, "reads.bam")
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        for a in reads(ref, out.header, rng):
            out.write(a)
    pysam.index(bam)
    variants = {
        "reads.cram": ["version=3.0"],
        "reads-3.1.cram": ["version=3.1", "use_fqz=1", "use_tok=1"],
        "reads-embed.cram": ["version=3.0", "embed_ref=1"],
        "reads-noref.cram": ["version=3.0", "no_ref=1"],
        "reads-lossy.cram": ["version=3.0", "lossy_names=1"],
        # Several slices per container, so a region can choose some of a
        # container's slices and not others.
        "reads-multislice.cram": ["version=3.0", "slices_per_container=4"],
    }
    for name, opts in variants.items():
        path = os.path.join(OUT, name)
        opts = opts + [f"seqs_per_slice={SEQS_PER_SLICE}"]
        with pysam.AlignmentFile(bam) as src, pysam.AlignmentFile(path, "wc", template=src, reference_filename=fa, format_options=[o.encode() for o in opts]) as dst:
            for a in src.fetch(until_eof=True):
                dst.write(a)
        pysam.index(path)
    # The same reads in shuffled order, as an aligner writes them before
    # sorting: SO:unsorted, and no index, since only a sorted file has one.
    with pysam.AlignmentFile(bam) as src:
        hdr = src.header.to_dict()
        hdr["HD"]["SO"] = "unsorted"
        records = [a.to_string() for a in src.fetch(until_eof=True)]
    random.Random(7).shuffle(records)
    path = os.path.join(OUT, "reads-unsorted.cram")
    with pysam.AlignmentFile(path, "wc", header=hdr, reference_filename=fa, format_options=[b"version=3.0", f"seqs_per_slice={SEQS_PER_SLICE}".encode()]) as dst:
        for text in records:
            dst.write(pysam.AlignedSegment.fromstring(text, dst.header))
    for f in sorted(os.listdir(OUT)):
        print(f"{os.path.getsize(os.path.join(OUT, f)):>8}  {f}")


if __name__ == "__main__":
    main()
    long_containers()
