from scan_config import load_config
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd


def require(condition, message):
    if not bool(condition):
        raise ValueError(message)


def write_tsv(frame, path):
    tmp = path.with_name(path.name + '.tmp')
    frame.to_csv(tmp, sep='\t', index=False)
    tmp.replace(path)


def bh_log(log_p):
    values = np.asarray(log_p, dtype=float)
    require(np.isfinite(values).all() and (values <= 1e-8).all(), 'Invalid natural-log P')
    order = np.argsort(values, kind='stable')
    result = np.zeros(len(values))
    bound = 0.0
    for rank in range(len(order), 0, -1):
        ix = order[rank - 1]
        bound = min(bound, values[ix] + math.log(len(order) / rank))
        result[ix] = bound
    return result


def decimal_probability(log_p):
    if log_p >= 0:
        return '1'
    exponent = math.floor(log_p / math.log(10))
    return f'{math.exp(log_p - exponent * math.log(10)):.8g}e{exponent:+d}'


def database_models(path):
    blocks, current = [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith('>') and current:
            blocks.append(current)
            current = []
        if line.strip():
            current.append(line)
    if current:
        blocks.append(current)
    models = defaultdict(list)
    for index, block in enumerate(blocks, 1):
        fields = block[0].split('\t')
        require(len(fields) >= 2, 'Malformed HOMER database header')
        models[fields[1]].append((index, block))
    evidence = []
    for name, records in models.items():
        reference = records[0][1]
        require(all(block == reference for _, block in records),
                f'Same model name has different complete PWM blocks: {name}')
        evidence.append(dict(motif_id=name, duplicate_model_copies=len(records),
            database_entry_indices=';'.join(str(i) for i, _ in records),
            motif_block_sha256=hashlib.sha256(('\n'.join(reference)+'\n').encode()).hexdigest(),
            pwm_width=len(reference)-1, complete_blocks_identical=True))
    return models, pd.DataFrame(evidence), len(blocks)


def refine_homer(root, study, cfg):
    out = root / study / '5tables'
    path = out / 'homer_known_enrichment.tsv'
    if not path.exists():
        return
    before_mtime = path.stat().st_mtime_ns
    h = pd.read_csv(path, sep='\t', dtype={'q_value': str}, low_memory=False)
    models, database_audit, n_original = database_models(cfg['paths']['homer_db'])
    n_unique = len(models)
    multiplicities = Counter({name: len(blocks) for name, blocks in models.items()})
    info = database_audit.set_index('motif_id').to_dict('index')
    refined, group_audit, duplicate_audit = [], [], []
    for gid, current in h.groupby('group_id', sort=False):
        raw_path = root / study / '3HOMER' / gid / 'knownResults.txt'
        raw = pd.read_csv(raw_path, sep='\t', dtype=str, keep_default_na=False)
        require(len(raw) == n_original and Counter(raw['Motif Name']) == multiplicities,
                f'Raw HOMER model multiplicities disagree with frozen database: {gid}')
        for name, copies in raw.groupby('Motif Name', sort=False):
            require(len(copies.drop_duplicates()) == 1,
                    f'Repeated model has distinct raw results: {gid}/{name}')
        raw['_original_log_q'] = bh_log(raw['Log P-value'].astype(float))
        unique = raw.drop_duplicates('Motif Name', keep='first').copy()
        require(len(unique) == n_unique, 'Unique-model count mismatch')
        unique['_unique_log_q'] = bh_log(unique['Log P-value'].astype(float))
        require(set(current.motif_id) == set(models), f'Derived/raw model sets differ: {gid}')
        base = current.drop_duplicates('motif_id', keep='first').set_index('motif_id')
        tc = next(c for c in raw if c.startswith('# of Target Sequences with Motif'))
        bc = next(c for c in raw if c.startswith('# of Background Sequences with Motif'))
        for result in unique.to_dict('records'):
            name = result['Motif Name']
            row = base.loc[name].to_dict()
            row['motif_id'] = name
            target_count, background_count = float(result[tc]), float(result[bc])
            n_target = int(row['n_tss'])
            n_background = n_target * int(cfg['shuffle_copies'])
            rt = float(result['% of Target Sequences with Motif'].rstrip('%'))
            rb = float(result['% of Background Sequences with Motif'].rstrip('%'))
            reported_fold = (math.log2(rt / rb) if rt > 0 and rb > 0 else
                             (math.inf if rt > 0 else (-math.inf if rb > 0 else 0.0)))
            tp, bp = 100 * target_count / n_target, 100 * background_count / n_background
            with np.errstate(divide='ignore', invalid='ignore'):
                fold = float(np.log2(np.divide(tp, bp)))
            row.update(target_motif_count=target_count, background_motif_count=background_count,
                target_percent=tp, background_percent=bp, log2_enrichment=fold,
                n_background_sequences=n_background, homer_reported_target_percent=rt,
                homer_reported_background_percent=rb, homer_reported_log2_enrichment=reported_fold,
                log_p=float(result['Log P-value']), q_value=decimal_probability(result['_unique_log_q']),
                neglog10_q=-result['_unique_log_q']/math.log(10),
                original_full_database_q_value=decimal_probability(result['_original_log_q']),
                original_full_database_neglog10_q=-result['_original_log_q']/math.log(10),
                homer_raw_q_value_reported=result.get('q-value (Benjamini)', ''),
                n_hypotheses_original=n_original, n_hypotheses_unique=n_unique,
                frequency_source='exact motif count / actual FASTA N',
                correction_source='BH over unique complete PWM models within group',
                duplicate_model_copies=info[name]['duplicate_model_copies'],
                database_entry_indices=info[name]['database_entry_indices'],
                motif_block_sha256=info[name]['motif_block_sha256'])
            refined.append(row)
            if info[name]['duplicate_model_copies'] > 1:
                duplicate_audit.append(dict(group_id=gid, motif_id=name,
                    copies_in_original_database=info[name]['duplicate_model_copies'],
                    rows_removed=info[name]['duplicate_model_copies']-1,
                    database_entry_indices=info[name]['database_entry_indices'],
                    motif_block_sha256=info[name]['motif_block_sha256'],
                    complete_database_blocks_identical=True, raw_result_rows_identical=True,
                    original_full_database_q_value=row['original_full_database_q_value'],
                    unique_model_q_value=row['q_value'], raw_source=str(raw_path)))
        group_audit.append(dict(group_id=gid, n_raw_rows=n_original, n_unique_models=n_unique,
            n_duplicate_rows_removed=n_original-n_unique,
            correction_family='all unique complete PWM models in this group', raw_source=str(raw_path)))
    require(path.stat().st_mtime_ns == before_mtime, 'HOMER summary changed during refinement; rerun after upstream summarizer finishes')
    h = pd.DataFrame(refined)
    require(not h.duplicated(['group_id','motif_id']).any(), 'Refined HOMER identities are not unique')
    primary_columns = ['group_id','cell','peak_type','strand_group','g4_group','n_tss',
                       'motif_id','motif_label','consensus','target_percent','background_percent',
                       'log2_enrichment','log_p','neglog10_q','q_value','target_motif_count',
                       'background_motif_count','source_table']
    primary_columns = [column for column in primary_columns if column in h]
    h = h[primary_columns + sorted(set(h.columns) - set(primary_columns))]
    write_tsv(h, path)
    write_tsv(database_audit, out/'homer_database_model_audit.tsv')
    write_tsv(pd.DataFrame(group_audit), out/'homer_deduplication_summary.tsv')
    write_tsv(pd.DataFrame(duplicate_audit), out/'homer_duplicate_model_audit.tsv')
    u = h[h.peak_type.eq('unidirectional') & h.log2_enrichment.gt(0)].copy()
    u['BH_q_lt_005'] = u.neglog10_q.gt(-np.log10(.05))
    u['interpretation'] = 'Positive enrichment in unidirectional TSS versus matched shuffled sequence; not necessarily preference over bidirectional TSS; significance is separately flagged'
    write_tsv(u.sort_values(['cell','strand_group','neglog10_q','log2_enrichment'], ascending=[True,True,False,False]), out/'unidirectional_enriched_vs_dinucleotide_background.tsv')
    method = out/'homer_summary_methods.json'
    methods = json.loads(method.read_text()) if method.exists() else {}
    methods.update(frequency_refinement='Exact unweighted motif counts / actual FASTA counts; original reported percentages preserved. 0/0 fold is NA; positive/0 is +inf; 0/positive is -inf.',
        duplicate_model_policy='Collapse repeated motif IDs only after complete frozen-database PWM blocks AND complete raw result rows are proven identical. Frozen database and raw HOMER output are untouched.',
        n_hypotheses_original=n_original, n_hypotheses_unique=n_unique,
        multiple_testing='Log-space BH over all unique complete PWM models separately within each group; never over selected unidirectional candidates.',
        original_q_provenance='original_full_database_q_value and original_full_database_neglog10_q preserve BH using all raw database entries; homer_raw_q_value_reported preserves HOMER rounded display.',
        idempotence='Each refinement reconstructs counts and both BH families from unchanged raw knownResults.txt and the frozen database; repeated runs produce identical derived values.')
    tmp = method.with_name(method.name+'.tmp'); tmp.write_text(json.dumps(methods,indent=2)+'\n'); tmp.replace(method)
    print(f'{study}: {n_original} raw HOMER entries -> {n_unique} unique PWM models per group; both BH families saved.',flush=True)


def focus_differential(root, study):
    out = root/study/'5tables'; path = out/'motif_differential.tsv'
    if study != '1TSS' or not path.exists():
        return
    d = pd.read_csv(path,sep='\t',low_memory=False)
    u = d[d.status.eq('ok') & d.log2_odds_ratio.lt(0)].copy()
    u['unidirectional_log2_odds_ratio'] = -u.log2_odds_ratio
    u['unidirectional_ci_low'] = -u.ci_high
    u['unidirectional_ci_high'] = -u.ci_low
    u['unidirectional_percent'] = u.control_percent
    u['bidirectional_percent'] = u.case_percent
    u['BH_q_lt_005'] = u.q_value.lt(.05)
    u['interpretation'] = 'Positive reoriented effect indicates greater motif occurrence in unidirectional than bidirectional TSS, adjusted for GC/CpG; significance is separately flagged'
    write_tsv(u.sort_values(['cell','strand_group','q_value','unidirectional_log2_odds_ratio'],ascending=[True,True,True,False]),out/'unidirectional_preferred_vs_bidirectional.tsv')
    sides=[]
    for cell,x in d.groupby('cell',sort=False):
        wide=x.pivot(index=['motif_id','motif_label'],columns='strand_group',values=['log2_odds_ratio','q_value','q_value_global','status'])
        wide.columns=[f'{metric}_{strand}' for metric,strand in wide.columns]
        wide=wide.reset_index();wide.insert(0,'cell',cell)
        for strand in ['plus','minus']:
            wide[f'uni_preferred_{strand}']=pd.to_numeric(wide[f'log2_odds_ratio_{strand}'],errors='coerce').lt(0)&wide[f'status_{strand}'].eq('ok')
            wide[f'uni_preferred_q_lt_005_{strand}']=wide[f'uni_preferred_{strand}']&pd.to_numeric(wide[f'q_value_{strand}'],errors='coerce').lt(.05)
        wide['uni_direction_consistent_both_strands']=wide.uni_preferred_plus&wide.uni_preferred_minus
        wide['uni_q_lt_005_both_strands']=wide.uni_preferred_q_lt_005_plus&wide.uni_preferred_q_lt_005_minus
        sides.append(wide)
    write_tsv(pd.concat(sides,ignore_index=True),out/'unidirectional_preference_strand_consistency.tsv')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--study',choices=['1TSS','2TSSG4'],required=True);a=p.parse_args()
    root=a.root.resolve();cfg=load_config(root)
    refine_homer(root,a.study,cfg);focus_differential(root,a.study)


if __name__=='__main__':
    main()
