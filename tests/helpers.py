from __future__ import annotations

import pysam


def write_bam(path, contigs, reads):
    """Write a small coordinate-sorted/indexed BAM.

    contigs: [(name, length)]
    reads: [(contig, pos0, flag, seq_len, cigar_tuples_or_None), ...]
    """
    header = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"SN": n, "LN": int(l)} for n, l in contigs]}
    names = [n for n, _ in contigs]
    reads_sorted = sorted(reads, key=lambda r: (r[0], r[1], r[2]))
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, (contig, pos0, flag, seq_len, cigar) in enumerate(reads_sorted):
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            a.query_sequence = "A" * seq_len
            a.flag = flag
            a.reference_id = names.index(contig)
            a.reference_start = pos0
            a.mapping_quality = 60
            a.cigartuples = cigar if cigar is not None else [(0, seq_len)]
            a.query_qualities = pysam.qualitystring_to_array("I" * seq_len)
            out.write(a)
    pysam.index(str(path))
    return path


def write_annotation(path, rows, header=True):
    """rows: [(name, chrom, strand, txStart, txEnd, gene)]"""
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        if header:
            fh.write(
                "#bin\tname\tchrom\tstrand\ttxStart\ttxEnd\tcdsStart\tcdsEnd\t"
                "exonCount\texonStarts\texonEnds\tscore\tname2\tcdsStartStat\t"
                "cdsEndStat\texonFrames\n"
            )
        for name, chrom, strand, start, end, gene in rows:
            fh.write(
                f"0\t{name}\t{chrom}\t{strand}\t{start}\t{end}\t{start}\t{end}\t"
                f"1\t{start},\t{end},\t0\t{gene}\tunk\tunk\t-1,\n"
            )
    return path
