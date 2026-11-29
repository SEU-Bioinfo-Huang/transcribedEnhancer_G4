from scan_config import load_config
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import pysam


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def fasta_read(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts)
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
        if name is not None:
            yield name, ''.join(parts)


def fasta_write(path, records):
    with open(path, 'w') as f:
        for name, seq in records:
            f.write('>' + name + '\n' + seq + '\n')


def run_logged(cmd, log, stdout=None):
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, 'w') as f:
        f.write('$ ' + shlex.join([str(x) for x in cmd]) + '\n')
        f.flush()
        subprocess.run([str(x) for x in cmd], stdout=stdout or f, stderr=f, check=True)


def select_group(df, peak_type, strand_group, g4_group):
    a = df[df.peak_type.eq(peak_type) & df.valid.eq(1)]
    if strand_group != 'all':
        a = a[a.strand.eq(strand_group)]
    if g4_group == 'G4any':
        a = a[a.relative_status.ne('none')]
    elif g4_group != 'all':
        a = a[a.relative_status.eq(g4_group)]
    return a


def prepare(root, cfg):
    shared = root / '0shared'
    shared.mkdir(exist_ok=True)
    (shared / 'logs').mkdir(exist_ok=True)
    genome = Path(cfg['paths']['genome'])
    if not Path(str(genome) + '.fai').is_file():
        raise ValueError('Require existing FASTA index; never index upstream genome automatically.')
    inputs = [genome, Path(str(genome) + '.fai'), Path(cfg['paths']['meme_db']), Path(cfg['paths']['homer_db'])]
    fa = pysam.FastaFile(str(genome))
    chromosomes = dict(zip(fa.references, fa.lengths))
    records = []
    sequences = {}
    up, down = cfg['upstream_bp'], cfg['downstream_bp']
    for cell in cfg['cells']:
        for peak_type in ('bidirectional', 'unidirectional'):
            prefix = f'{cell}_states_merged_enhancer_overlap_csRNAseq_PINTs_{peak_type}_peaks'
            folder = '2bidirectional' if peak_type == 'bidirectional' else '3unidirectinal'
            bed = Path(cfg['paths']['tss_classified']) / folder / (prefix + '_TSS.bed')
            if not bed.is_file():
                bed = Path(cfg['paths']['tss_source']) / (prefix + '_TSS.bed')
            subdir = '1bidirectional' if peak_type == 'bidirectional' else '2unidirectional'
            groupfile = Path(cfg['paths']['g4_source']) / subdir / '4tables' / (prefix + '_strandG4_TSS_groups.csv')
            inputs += [bed, groupfile]
            b = pd.read_csv(bed, sep='\t', header=None, names=['chr', 'start', 'end', 'peak_name', 'score', 'genomic_strand'])
            g = pd.read_csv(groupfile).rename(columns={'peak.name':'peak_name', 'relative.status':'relative_status', 'strand':'genomic_strand'})
            keys = ['chr', 'start', 'end', 'peak_name', 'genomic_strand']
            if b.duplicated(keys).any() or g.duplicated(keys).any():
                raise ValueError(f'Duplicate TSS keys in {cell} {peak_type}')
            if set(map(tuple, b[keys].values)) != set(map(tuple, g[keys].values)):
                raise ValueError(f'TSS BED / G4 classification mismatch: {cell} {peak_type}')
            b = b.merge(g[keys + ['relative_status']], on=keys, validate='one_to_one').sort_values(keys, kind='stable')
            assert b.end.sub(b.start).eq(1).all()
            assert set(b.genomic_strand).issubset({'+', '-'})
            assert set(b.relative_status).issubset({'same_only','opposite_only','both','none'})
            parent_counts = b.groupby('peak_name').genomic_strand.agg(list)
            assert all(sorted(x) == ['+', '-'] for x in parent_counts) if peak_type == 'bidirectional' else all(len(x) == 1 for x in parent_counts)
            for r in b.itertuples(index=False):
                strand = 'plus' if r.genomic_strand == '+' else 'minus'
                seq_id = f'{cell}_{r.peak_name}_TSS_{strand}'
                if seq_id in sequences:
                    raise ValueError('Duplicate sequence ID: ' + seq_id)
                ws = int(r.start - up) if strand == 'plus' else int(r.end - down)
                we = int(r.start + down) if strand == 'plus' else int(r.end + up)
                reason = ''
                seq = ''
                if r.chr not in chromosomes:
                    reason = 'chromosome_missing'
                elif ws < 0 or we > chromosomes[r.chr]:
                    reason = 'window_out_of_bounds'
                else:
                    seq = fa.fetch(r.chr, ws, we).upper()
                    if strand == 'minus':
                        seq = seq.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]
                    if set(seq) - set('ACGT'):
                        reason = 'ambiguous_reference_bases'
                    assert len(seq) == up + down
                valid = int(not reason)
                if valid:
                    sequences[seq_id] = seq
                records.append(dict(seq_id=seq_id, cell=cell, peak_type=peak_type, chr=r.chr, start=int(r.start), end=int(r.end), peak_name=r.peak_name, score=r.score, strand=strand, genomic_strand=r.genomic_strand, window_start=ws, window_end=we, relative_status=r.relative_status, valid=valid, exclude_reason=reason, gc_fraction=(seq.count('G')+seq.count('C'))/len(seq) if seq else np.nan, cpg_fraction=seq.count('CG')/(len(seq)-1) if seq else np.nan, parent_bed=str(bed), g4_table=str(groupfile)))
    fa.close()
    meta = pd.DataFrame(records)
    meta['locus_id'] = ''
    for (cell, chrom), indexes in meta[meta.valid.eq(1)].groupby(['cell','chr']).groups.items():
        sub = meta.loc[indexes].sort_values(['window_start','window_end','seq_id'])
        stop, cluster = -1, 0
        for ix, r in sub.iterrows():
            if r.window_start >= stop:
                cluster += 1
                stop = r.window_end
            else:
                stop = max(stop, r.window_end)
            meta.loc[ix, 'locus_id'] = f'{cell}_{chrom}_locus{cluster}'
    meta.to_csv(shared / 'tss_metadata.tsv', sep='\t', index=False)
    meta[meta.valid.eq(0)].to_csv(shared / 'excluded_TSS.tsv', sep='\t', index=False)
    fasta_write(shared / 'all_cells_oriented_TSS.fa', sequences.items())
    run_logged([cfg['paths']['markov'], '-dna', '-m', '0', '-nostatus', shared / 'all_cells_oriented_TSS.fa', shared / 'shared_zero_order_background.txt'], shared / 'logs' / 'markov.log')
    groups = []
    for cell in cfg['cells']:
        cm = meta[meta.cell.eq(cell)]
        fasta_write(shared / f'{cell}_all_enhancer_TSS.fa', ((r.seq_id, sequences[r.seq_id]) for r in cm[cm.valid.eq(1)].itertuples()))
        for study in ('1TSS','2TSSG4'):
            for d in ('1TSS_bed', '2sequence', '5tables','7logs'):
                (root / study / d).mkdir(parents=True, exist_ok=True)
            for pt in ('bidirectional','unidirectional'):
                for strand in ('all','plus','minus'):
                    for g4 in (['all'] if study == '1TSS' else ['G4any','none','same_only','opposite_only','both']):
                        selected = select_group(cm, pt, strand, g4)
                        strand_suffix = '' if strand == 'all' else '_' + strand
                        g4_suffix = '' if g4 == 'all' else '_strandG4_' + {'G4any':'overlap','none':'nooverlap'}.get(g4,g4)
                        name = f'{cell}_states_merged_enhancer_overlap_csRNAseq_PINTs_{pt}_peaks_TSS{strand_suffix}{g4_suffix}'
                        bedpath = root / study / '1TSS_bed' / (name + '.bed')
                        selected[['chr','start','end','peak_name','score','genomic_strand']].to_csv(bedpath, sep='\t', header=False, index=False)
                        selected[['chr','window_start','window_end','seq_id','score','genomic_strand']].to_csv(root / study / '1TSS_bed' / (name + f'_up{up}_down{down}.bed'), sep='\t',header=False,index=False)
                        fasta = root / study / '2sequence' / (name + f'_up{up}_down{down}.fa')
                        bg = root / study / '2sequence' / (name + f'_up{up}_down{down}_dinuc_shuffle{cfg["shuffle_copies"]}.fa')
                        fasta_write(fasta, ((r.seq_id, sequences[r.seq_id]) for r in selected.itertuples()))
                        group_id = f'{cell}_{pt}_{strand}_{g4}'
                        if len(selected):
                            run_logged([cfg['paths']['shuffle'],'-dna','-kmer','2','-seed',str(cfg['seed']),'-copies',str(cfg['shuffle_copies']),fasta,bg], root / study / '7logs' / (group_id + '_shuffle.log'))
                            observed = 0
                            for sid, s in fasta_read(bg):
                                original_id = sid.split('_shuf')[0]
                                original = sequences[original_id]
                                assert len(s) == len(original)
                                assert Counter(zip(s,s[1:])) == Counter(zip(original,original[1:])), (sid, 'dinucleotide mismatch')
                                observed += 1
                            assert observed == len(selected) * cfg['shuffle_copies']
                        else:
                            bg.write_text('')
                        groups.append(dict(study=study, group_id=group_id, cell=cell, peak_type=pt, strand_group=strand, g4_group=g4, n_tss=len(selected), n_parent=selected.peak_name.nunique(), n_locus=selected.locus_id.nunique(),fasta=str(fasta),background=str(bg),bed=str(bedpath),statistical_role='descriptive_pooled' if strand=='all' else ('insufficient_n' if len(selected)<cfg['min_n_enrichment'] else 'strand_resolved')))
    groups = pd.DataFrame(groups)
    groups.to_csv(shared / 'groups.tsv',sep='\t',index=False)
    for study in ('1TSS','2TSSG4'):
        groups[groups.study.eq(study)].to_csv(root / study / '5tables' / 'group_manifest.tsv',sep='\t',index=False)
        meta.to_csv(root / study / '5tables' / 'TSS_coordinate_G4_metadata.tsv',sep='\t',index=False)
    manifest = [dict(path=str(p),size_bytes=p.stat().st_size,sha256=digest(p)) for p in dict.fromkeys(inputs)]
    pd.DataFrame(manifest).to_csv(shared / 'input_manifest_sha256.tsv',sep='\t',index=False)
    (shared / 'prepare_complete.json').write_text(json.dumps(dict(n_tss=len(meta),n_valid=int(meta.valid.sum()),n_excluded=int((meta.valid==0).sum()),config=cfg),indent=2)+'\n')
    print(f'Prepared {len(meta)} TSS, {int(meta.valid.sum())} valid windows; {len(groups)} groups.',flush=True)


def scan_cell(root,cfg,cell):
    shared=root/'0shared'
    output=shared/f'{cell}_motif_presence.npz'
    done=shared/f'{cell}_fimo_complete.json'
    fasta=shared/f'{cell}_all_enhancer_TSS.fa'
    bg=shared/'shared_zero_order_background.txt'
    db=Path(cfg['paths']['meme_db'])
    cmd=[cfg['paths']['fimo'],'--text','--thresh',str(cfg['fimo_site_p']), '--bfile',str(bg),'--verbosity','1',str(db),str(fasta)]
    signature=dict(command=cmd,fasta_sha256=digest(fasta),db_sha256=digest(db),background_sha256=digest(bg),metadata_sha256=digest(shared/'tss_metadata.tsv'),code_sha256=digest(__file__),binary_sha256=digest(cfg['paths']['fimo']))
    cache = json.loads(done.read_text()) if done.is_file() else {}
    cache_outputs = cache.get('outputs', {})
    complete = bool(cache_outputs) and all((shared/name).is_file() and digest(shared/name)==sha for name,sha in cache_outputs.items())
    if output.is_file() and complete and cache.get('signature')==signature:
        print(cell+': validated FIMO cache',flush=True)
        return
    meta=pd.read_csv(shared/'tss_metadata.tsv',sep='\t')
    meta=meta[meta.cell.eq(cell)&meta.valid.eq(1)].reset_index(drop=True)
    names=[]; labels=[]
    with open(db) as f:
        for line in f:
            if line.startswith('MOTIF '):
                fields=line.strip().split(maxsplit=2)
                names.append(fields[1]); labels.append(fields[2] if len(fields)>2 else fields[1])
    assert len(names)==len(set(names))
    meta_rows=list(meta.itertuples(index=False))
    seqix={x:i for i,x in enumerate(meta.seq_id)}; motifix={x:i for i,x in enumerate(names)}
    count=np.zeros((len(meta),len(names)),dtype=np.uint16)
    plus=np.zeros_like(count); minus=np.zeros_like(count)
    raw=shared/f'{cell}_FIMO_hits.tsv.gz'
    annotated=shared/f'{cell}_FIMO_genomic_hits.tsv.gz'
    logpath=shared/'logs'/f'{cell}_FIMO.log'
    start=time.time(); total=0
    with open(logpath,'w') as log, gzip.open(str(raw)+'.partial','wt') as rawout, gzip.open(str(annotated)+'.partial','wt') as out:
        log.write('$ '+shlex.join(cmd)+'\n');log.flush()
        process=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log,text=True,bufsize=1)
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow(['cell','seq_id','peak_name','peak_type','TSS_strand','relative_G4_status','motif_id','motif_label','chr','motif_start_bed0','motif_end_bed0','motif_genomic_strand','motif_strand_relative_TSS','relative_start','relative_end','site_p_value','score','matched_sequence'])
        try:
            header=None
            for line in process.stdout:
                rawout.write(line)
                if not line.strip() or line.startswith('#'):
                    continue
                if header is None:
                    header=line.rstrip('\n').split('\t')
                    if 'motif_id' not in header: raise ValueError('Unexpected FIMO header: '+line)
                    continue
                fields=line.rstrip('\n').split('\t')
                hit=dict(zip(header,fields))
                i,j=seqix[hit['sequence_name']],motifix[hit['motif_id']]
                r=meta_rows[i]
                a,b=int(hit['start'])-1,int(hit['stop'])
                assert 0<=a<b<=cfg['upstream_bp']+cfg['downstream_bp']
                forward=hit['strand']=='+'
                if r.strand=='plus':
                    gs,ge=int(r.window_start)+a,int(r.window_start)+b
                    genomic=hit['strand']
                else:
                    gs,ge=int(r.window_end)-b,int(r.window_end)-a
                    genomic='-' if forward else '+'
                count[i,j]+=1
                (plus if forward else minus)[i,j]+=1
                writer.writerow([cell,r.seq_id,r.peak_name,r.peak_type,r.genomic_strand,r.relative_status,names[j],labels[j],r.chr,gs,ge,genomic,'same' if forward else 'opposite',a-cfg['upstream_bp'],b-cfg['upstream_bp'],hit['p-value'],hit['score'],hit.get('matched_sequence','')])
                total+=1
            code=process.wait()
            if code: raise RuntimeError(f'FIMO failed for {cell}: exit {code}; {logpath}')
        except BaseException:
            process.kill()
            process.wait()
            raise
    os.replace(str(raw)+'.partial',raw);os.replace(str(annotated)+'.partial',annotated)
    np.savez_compressed(output,matrix=count>0,counts=count,same_orientation_counts=plus,opposite_orientation_counts=minus,seq_ids=np.asarray(meta.seq_id,dtype=str),motif_ids=np.asarray(names,dtype=str),motif_labels=np.asarray(labels,dtype=str))
    burden=meta[['seq_id','cell','peak_type','strand','relative_status','gc_fraction','locus_id']].copy()
    burden['n_motif_models_matched']=(count>0).sum(axis=1)
    burden['n_motif_sites']=count.sum(axis=1)
    burden.to_csv(shared/f'{cell}_motif_model_counts_per_TSS.tsv',sep='\t',index=False)
    pd.DataFrame(count>0,index=meta.seq_id,columns=names).astype(np.uint8).to_csv(shared/f'{cell}_motif_presence.tsv.gz',sep='\t',index_label='seq_id')
    artifacts=[output,raw,annotated,shared/f'{cell}_motif_model_counts_per_TSS.tsv',shared/f'{cell}_motif_presence.tsv.gz']
    done.write_text(json.dumps(dict(signature=signature,outputs={p.name:digest(p) for p in artifacts},n_tss=len(meta),n_motifs=len(names),n_hits=total,seconds=time.time()-start),indent=2)+'\n')
    print(f'{cell}: scanned {len(meta)} TSS x {len(names)} motifs; {total} sites, {time.time()-start:.1f}s',flush=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--step',choices=['prepare','scan'],required=True)
    args=p.parse_args(); root=args.root.resolve();cfg=load_config(root)
    if args.step=='prepare': prepare(root,cfg)
    else:
        with ThreadPoolExecutor(max_workers=2) as executor:
            for result in executor.map(lambda cell: scan_cell(root,cfg,cell),cfg['cells']): pass

if __name__=='__main__':
    main()
