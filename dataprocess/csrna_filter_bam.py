#!/usr/bin/env python3
"""Keep primary, unique (NH=1), MAPQ>=10, unspliced/unclipped alignments.
Duplicates are retained: repeated 5' positions encode transcription initiation.
"""
import argparse
import collections
import json
from pathlib import Path
import pysam

def filter_bam(source, target, stats_path, fiveprime_bed=None):
    stats = collections.Counter()
    # Aggregate one chromosome at a time; BED remains weighted integer counts.
    bed = open(fiveprime_bed, 'w') if fiveprime_bed else None
    positions = collections.Counter()
    read_lengths = collections.Counter()
    current_chrom = None
    def flush():
        if bed:
            for (pos, strand), count in sorted(positions.items()):
                bed.write(f'{current_chrom}\t{pos}\t{pos+1}\t.\t{count}\t{strand}\n')
        positions.clear()
    with pysam.AlignmentFile(str(source), 'rb') as inp, pysam.AlignmentFile(str(target), 'wb', template=inp) as out:
        if inp.header.to_dict().get('HD', {}).get('SO') != 'coordinate':
            raise ValueError('Input BAM must be coordinate sorted')
        for r in inp.fetch(until_eof=True):
            stats['records_total'] += 1
            if r.is_unmapped:
                stats['unmapped'] += 1; continue
            if r.is_secondary or r.is_supplementary:
                stats['secondary_or_supplementary'] += 1; continue
            if r.is_paired:
                raise ValueError('Expected single-end csRNA reads')
            if r.mapping_quality < 10:
                stats['mapq_lt10'] += 1; continue
            if not r.has_tag('NH'):
                raise ValueError('Missing NH tag: require STAR --outSAMattributes Standard')
            if r.get_tag('NH') != 1:
                stats['NH_not1'] += 1; continue
            stats['unique_primary_mapq10_before_cigar_filter'] += 1
            ops = {op for op, length in (r.cigartuples or [])}
            if not ops:
                raise ValueError('Mapped read has no CIGAR')
            if 3 in ops or 4 in ops:
                stats['spliced_or_softclipped'] += 1; continue
            if bed:
                chrom = r.reference_name
                if chrom != current_chrom:
                    flush(); current_chrom = chrom
                pos = r.reference_end - 1 if r.is_reverse else r.reference_start
                positions[(pos, '-' if r.is_reverse else '+')] += 1
            out.write(r)
            stats['tss_usable_reads'] += 1
            read_lengths[r.query_length] += 1
            stats['minus_reads' if r.is_reverse else 'plus_reads'] += 1
            if r.is_duplicate:
                stats['duplicate_flag_retained'] += 1
    flush()
    if bed:
        bed.close()
    if not stats['tss_usable_reads']:
        raise ValueError('No reads pass the TSS filters')
    with Path(stats_path).with_suffix('.read_lengths.tsv').open('w') as lengths:
        lengths.write('read_length\tread_count\n')
        for length, count in sorted(read_lengths.items()):
            lengths.write(f'{length}\t{count}\n')
    Path(stats_path).write_text(json.dumps(dict(stats), indent=2) + '\n')
    return dict(stats)

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input'); p.add_argument('output'); p.add_argument('stats')
    p.add_argument('--fiveprime-bed')
    a = p.parse_args(); filter_bam(a.input, a.output, a.stats, a.fiveprime_bed)
