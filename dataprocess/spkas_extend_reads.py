#!/usr/bin/env python3
"""Extend single-end spKAS reads by 150 bp in their mapped direction."""
import argparse
import re
import pysam

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('bam'); p.add_argument('sizes')
a = p.parse_args()
sizes = {x.split()[0]: int(x.split()[1]) for x in open(a.sizes) if x.strip()}
with pysam.AlignmentFile(a.bam, 'rb') as bam:
    for read in bam.fetch(until_eof=True):
        if read.flag & 0xF04 or read.mapping_quality < 10:
            continue
        if read.is_paired:
            raise ValueError('Expected single-end spKAS reads')
        chrom = read.reference_name
        if chrom.startswith('chrM') or chrom in ('M', 'MT') or chrom not in sizes:
            continue
        # Match the SAMtoBED geometry used by KAS-pipe2: query length + D - I - S.
        length = read.query_length
        for n, op in re.findall(r'(\d+)([DIS])', read.cigarstring):
            length += int(n) if op == 'D' else -int(n)
        if read.is_reverse:
            end = read.reference_start + length
            start = end - 150
        else:
            start = read.reference_start
            end = start + 150
        start, end = max(0, start), min(sizes[chrom], end)
        if end > start:
            strand = '-' if read.is_reverse else '+'
            print(chrom, start, end, read.query_name, read.mapping_quality, strand, sep='\t')
