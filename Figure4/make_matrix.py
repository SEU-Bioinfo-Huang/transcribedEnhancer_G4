#!/usr/bin/env python3
"""Extract 10-bp coverage bins around TSSs classified by RNA and G4 strand."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import numpy as np
import pandas as pd
import pyBigWig
import config as cfg



def load_rows(cell):
    frames, sources = [], []
    for peak_type in cfg.PEAK_FOLDERS:
        path = cfg.tss_file(cell, peak_type)
        if not path.is_file():
            raise FileNotFoundError(f'Run Figure4/run_strand_g4.R first; missing file: {path}')
        tab = pd.read_csv(path)
        required = ['cell', 'category', 'peak.type', 'G4.replicates', 'chr', 'start', 'end',
                    'peak.name', 'score', 'strand', 'n.G4.plus', 'n.G4.minus', 'relative.status']
        if not set(required).issubset(tab):
            raise ValueError(f'TSS 表缺少字段：{path}')
        if tab[required].isna().any().any():
            raise ValueError(f'TSS 表包含缺失字段：{path}')
        for name, expected in [('cell', cell), ('category', 'merged_enhancer'),
                               ('peak.type', peak_type), ('G4.replicates', cfg.G4_REPLICATES[cell])]:
            if not tab[name].eq(expected).all():
                raise ValueError(f'{path}: {name} 与预期 {expected} 不符')
        for name in ['start', 'end', 'n.G4.plus', 'n.G4.minus']:
            vals = pd.to_numeric(tab[name], errors='raise')
            if not np.isfinite(vals).all() or not vals.eq(np.floor(vals)).all() or (vals < 0).any():
                raise ValueError(f'{path}: 非法整数列 {name}')
            tab[name] = vals.astype('int64')
        if not tab['end'].sub(tab['start']).eq(1).all() or not tab['strand'].isin(['+', '-']).all():
            raise ValueError(f'{path}: 必须为 1-bp BED0、明确正负链的 TSS')
        plus, minus = tab['n.G4.plus'].gt(0), tab['n.G4.minus'].gt(0)
        same = np.where(tab['strand'].eq('+'), plus, minus)
        opposite = np.where(tab['strand'].eq('+'), minus, plus)
        expected = np.select([same & opposite, same, opposite], ['both', 'same_only', 'opposite_only'], default='none')
        if not np.array_equal(expected, tab['relative.status'].values):
            raise ValueError(f'{path}: G4 相对链分类与命中数不一致')
        tab['row_id'] = (cell + '|' + peak_type + '|' + tab['peak.name'].astype(str) + '|' +
                         tab['chr'] + ':' + tab['start'].astype(str) + ':' + tab['strand'])
        if tab['row_id'].duplicated().any():
            raise ValueError(f'{path}: 重复 TSS 身份，请先检查上游表')
        sizes = tab.groupby('peak.name').size()
        if not sizes.eq(2 if peak_type == 'bidirectional' else 1).all():
            raise ValueError(f'{path}: parent peak 与 TSS 个数不符')
        if peak_type == 'bidirectional' and not tab.groupby('peak.name')['strand'].nunique().eq(2).all():
            raise ValueError(f'{path}: 双向 peak 缺少一条链')
        frames.append(tab)
        sources.append(str(path))
    rows = pd.concat(frames, ignore_index=True)
    if rows.empty:
        raise ValueError(f'{cell}: 没有可提取的 TSS')
    # Keep distinct parent-peak assignments that share a genomic TSS.
    rows['shared_genomic_TSS'] = rows.duplicated(['chr', 'start', 'end', 'strand'], keep=False)
    return rows, sources


def load_tracks(cell):
    tracks = pd.read_csv(cfg.TRACK_FILE, sep='\t', keep_default_na=False)
    required = ['cell', 'assay', 'channel', 'replicate', 'path', 'multiplier', 'unit', 'color', 'enabled', 'notes']
    if not set(required).issubset(tracks):
        raise ValueError(f'tracks.tsv 需要列：{required}')
    tracks = tracks.loc[(tracks['cell'] == cell) & tracks['enabled'].astype(str).isin(['1', 'True', 'true'])].copy()
    if tracks.empty:
        raise ValueError(f'{cell}: 未启用轨道')
    tracks['multiplier'] = pd.to_numeric(tracks['multiplier'], errors='raise')
    if (not np.isfinite(tracks['multiplier']).all()) or tracks['multiplier'].eq(0).any():
        raise ValueError('multiplier 必须为非零有限数')
    if tracks.duplicated(['assay', 'channel', 'replicate']).any():
        raise ValueError('重复的 assay/channel/replicate')
    for assay, subset in tracks.groupby('assay', sort=False):
        channels = set(subset['channel'])
        if channels not in ({'plus', 'minus'}, {'unstranded'}):
            raise ValueError(f'{cell}/{assay}: 必须有成对 plus/minus，或 unstranded')
        if subset['unit'].nunique() != 1:
            raise ValueError(f'{assay}: 单位不一致')
        if channels == {'plus', 'minus'}:
            if set(subset.loc[subset.channel == 'plus', 'replicate']) != set(subset.loc[subset.channel == 'minus', 'replicate']):
                raise ValueError(f'{assay}: 正负链重复不匹配')
        for channel, entries in subset.groupby('channel'):
            if entries['color'].nunique() != 1:
                raise ValueError(f'{assay}/{channel}: 配色不一致')
    records = tracks.to_dict('records')
    for track in records:
        path = cfg.PROJECT_ROOT / track['path']
        if not path.is_file():
            raise FileNotFoundError(f'Missing bigWig: {path}')
        track['path'] = str(path.resolve())
        with pyBigWig.open(str(path)) as bw:
            if not bw.isBigWig() or bw.chroms().get('chr1') != cfg.EXPECTED_CHR1_LENGTH:
                raise ValueError(f'请确认 hg38 / chr 命名：{path}')
    return records


def extract_track(track, rows):
    """精确读取每 bp；有效染色体内的覆盖度空档为零，越界/缺染色体为 NA。"""
    flank, step = cfg.FLANK_BP, cfg.BIN_BP
    bins = 2 * flank // step
    matrix = np.full((len(rows), bins), np.nan, dtype='float32')
    missing_chrom, edge_rows, sparse_bp, valid_bp = 0, 0, 0, 0
    with pyBigWig.open(track['path']) as bw:
        chroms = bw.chroms()
        for i, row in enumerate(rows.itertuples(index=False)):
            if row.chr not in chroms:
                missing_chrom += 1
                continue
            boundary = row.start if row.strand == '+' else row.end
            lo, hi = int(boundary - flank), int(boundary + flank)
            left, right = max(0, lo), min(chroms[row.chr], hi)
            if left >= right:
                edge_rows += 1
                continue
            if left != lo or right != hi:
                edge_rows += 1
            vector = np.full(2 * flank, np.nan, dtype='float32')
            values = np.asarray(bw.values(row.chr, left, right, numpy=True), dtype='float32')
            values *= float(track['multiplier'])
            if np.isinf(values).any() or np.any(values[np.isfinite(values)] < -1e-6):
                raise ValueError(f"{track['path']}: 还原后的覆盖度为负/无穷；检查链符号和 multiplier")
            sparse_bp += int(np.isnan(values).sum())
            valid_bp += len(values)
            if cfg.SPARSE_GAPS == 'zero':
                values[np.isnan(values)] = 0
            values[np.isfinite(values) & (values < 0)] = 0  # 仅容忍浮点舍入。
            vector[left - lo:right - lo] = values
            if row.strand == '-':
                vector = vector[::-1]
            # mean 而非 nanmean：越界/真实缺失部分的 bin 不按缩小分母计算。
            matrix[i] = vector.reshape(bins, step).mean(axis=1)
    if not np.isfinite(matrix).any():
        raise ValueError(f"{track['path']}: 所有 TSS 均无有效信号坐标")
    qc = {k: track[k] for k in ['cell', 'assay', 'channel', 'replicate', 'path', 'multiplier', 'unit']}
    qc.update(n_TSS=len(rows), missing_chrom_rows=missing_chrom, boundary_rows=edge_rows,
              stored_gap_bp=sparse_bp, requested_valid_bp=valid_bp,
              stored_gap_fraction=sparse_bp / valid_bp if valid_bp else np.nan,
              matrix_NA_fraction=float(np.isnan(matrix).mean()))
    return matrix, qc


def assemble_channels(rows, tracks, extracted):
    """等权平均已统一分母的重复；保留任一重复缺失导致的 NA，不选择性换分母。"""
    channels, matrices = [], []
    plus_tss = rows['strand'].eq('+').to_numpy()[:, None]
    for assay in dict.fromkeys(t['assay'] for t in tracks):
        subset = [(i, t) for i, t in enumerate(tracks) if t['assay'] == assay]
        raw = {}
        colors = {}
        for channel in dict.fromkeys(t['channel'] for _, t in subset):
            indices = [i for i, t in subset if t['channel'] == channel]
            raw[channel] = np.mean(np.stack([extracted[i][0] for i in indices]), axis=0)
            colors[channel] = next(t['color'] for _, t in subset if t['channel'] == channel)
        if 'unstranded' in raw:
            output = [('unstranded', raw['unstranded'], colors['unstranded'])]
        else:
            output = [('same', np.where(plus_tss, raw['plus'], raw['minus']), colors['plus']),
                      ('opposite', np.where(plus_tss, raw['minus'], raw['plus']), colors['minus'])]
        for relative, matrix, color in output:
            matrices.append(matrix)
            channels.append(dict(id=f'{assay}_{relative}', assay=assay, label=assay,
                                 relative=relative, color=color, unit=subset[0][1]['unit']))
    return np.stack(matrices, axis=1), channels


def make_cell(cell, output_dir=cfg.OUTPUT_DIR, check_only=False):
    if cfg.FLANK_BP <= 0 or cfg.BIN_BP <= 0 or (2 * cfg.FLANK_BP) % cfg.BIN_BP:
        raise ValueError('2 * FLANK_BP 必须被 BIN_BP 整除，且两者为正数')
    if cfg.SPARSE_GAPS not in ('zero', 'nan'):
        raise ValueError('SPARSE_GAPS 必须为 zero 或 nan')
    rows, sources = load_rows(cell)
    tracks = load_tracks(cell)
    print(f'{cell}: {len(rows):,} TSSs; {len(tracks)} bigWigs; hg38 headers OK', flush=True)
    if check_only:
        print(rows.groupby(['peak.type', 'relative.status']).size().to_string(), flush=True)
        return
    with ThreadPoolExecutor(max_workers=cfg.WORKERS) as pool:
        extracted = []
        for index, item in enumerate(pool.map(lambda track: extract_track(track, rows), tracks)):
            extracted.append(item)
            track = tracks[index]
            print(f"  {cell} [{index + 1}/{len(tracks)}] {track['assay']} "
                  f"{track['channel']} rep{track['replicate']}", flush=True)
    data, channels = assemble_channels(rows, tracks, extracted)
    output_dir = Path(output_dir)
    matrix_dir, bed_dir, table_dir = (output_dir / x for x in ('2matrix', '1TSS_groups', '4tables'))
    for directory in (matrix_dir, bed_dir, table_dir):
        directory.mkdir(parents=True, exist_ok=True)
    prefix = matrix_dir / f'{cell}_enhancer_TSS_strandG4'
    offsets = np.arange(-cfg.FLANK_BP, cfg.FLANK_BP, cfg.BIN_BP) + cfg.BIN_BP / 2
    np.savez_compressed(str(prefix) + '.matrix.npz', data=data, offsets_bp=offsets)
    rows.to_csv(str(prefix) + '.rows.csv', index=False)
    metadata = dict(cell=cell, channels=channels,
                    matrix_config=dict(flank_bp=cfg.FLANK_BP, bin_bp=cfg.BIN_BP,
                                       sparse_gaps=cfg.SPARSE_GAPS, reference='TSS 5prime boundary',
                                       center_summary_window_bp=cfg.SORT_WINDOW_BP,
                                       negative_TSS='reverse bins and swap strand channels',
                                       replicate_summary='equal-weight arithmetic mean; propagate NA'),
)
    Path(str(prefix) + '.metadata.json').write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + '\n')
    center = np.abs(offsets) <= cfg.SORT_WINDOW_BP
    signals = rows[['row_id', 'peak.name', 'peak.type', 'chr', 'start', 'end', 'strand', 'relative.status']].copy()
    for j, channel in enumerate(channels):
        # 中心区域只要缺失一个 bin 即保留 NA，避免忽略边界造成不同分母。
        signals[channel['id']] = np.mean(data[:, j, center], axis=1)
    signals.to_csv(table_dir / f'{cell}_TSS_center_signal.csv', index=False)
    for peak_type in cfg.PEAK_FOLDERS:
        for status in cfg.GROUP_ORDER:
            subset = rows.loc[rows['peak.type'].eq(peak_type) & rows['relative.status'].eq(status)]
            name = f'{cell}_states_merged_enhancer_overlap_csRNAseq_PINTs_{peak_type}_peaks_TSS_{status}_strandG4.bed'
            subset[['chr', 'start', 'end', 'peak.name', 'score', 'strand']].to_csv(
                bed_dir / name, sep='\t', header=False, index=False)
    print(f'Saved {prefix}.matrix.npz  {data.shape}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cells', nargs='+', choices=cfg.CELLS, default=cfg.CELLS)
    parser.add_argument('--output-dir', type=Path, default=cfg.OUTPUT_DIR)
    parser.add_argument('--check-only', action='store_true', help='只核对分组表和 BW 头，不提取信号/写结果')
    args = parser.parse_args()
    for cell in args.cells:
        make_cell(cell, args.output_dir, args.check_only)


if __name__ == '__main__':
    main()
