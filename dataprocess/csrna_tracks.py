#!/usr/bin/env python3
"""Write signed 5-prime tracks in reads per ten million retained reads."""
import argparse
import os
import subprocess
import tempfile
from pathlib import Path
import pyBigWig

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('bed'); p.add_argument('sizes'); p.add_argument('prefix')
a = p.parse_args()
sizes = dict(line.split()[:2] for line in open(a.sizes) if line.strip())
with tempfile.TemporaryDirectory(prefix='csrna_tracks_') as work:
    raw = {s: open(Path(work) / s, 'w') for s in ('plus', 'minus')}
    total = 0
    with open(a.bed) as handle:
        for line in handle:
            chrom, start, end, _, count, strand = line.split()
            start, end, count = int(start), int(end), int(count)
            if end != start + 1 or count < 1 or strand not in ('+', '-'):
                raise ValueError('Expected weighted one-base BED6')
            suffix = 'plus' if strand == '+' else 'minus'
            raw[suffix].write(f'{chrom}\t{start}\t{end}\t{count}\n')
            total += count
    for handle in raw.values():
        handle.close()
    if total == 0:
        raise ValueError('No retained reads')
    for suffix, sign in [('plus', 1), ('minus', -1)]:
        ordered = Path(work) / (suffix + '.sorted')
        with open(ordered, 'w') as handle:
            subprocess.run(['sort', '-k1,1', '-k2,2n', str(Path(work) / suffix)],
                           stdout=handle, env=dict(os.environ, LC_ALL='C'), check=True)
        with pyBigWig.open(f'{a.prefix}.5p.{suffix}.rpm10m.bw', 'w') as bw:
            bw.addHeader(sorted((c, int(n)) for c, n in sizes.items()))
            chroms, starts, ends, values = [], [], [], []
            with open(ordered) as handle:
                for line in handle:
                    chrom, start, end, count = line.split()
                    chroms.append(chrom); starts.append(int(start)); ends.append(int(end))
                    values.append(sign * int(count) * 1e7 / total)
                    if len(values) == 100000:
                        bw.addEntries(chroms, starts, ends=ends, values=values)
                        chroms, starts, ends, values = [], [], [], []
            if values:
                bw.addEntries(chroms, starts, ends=ends, values=values)
