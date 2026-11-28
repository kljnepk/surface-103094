"""Recompute the original benchmark or the continuity study using the Python standard library."""
import argparse
from collections import Counter, defaultdict
import csv
import io
import itertools
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
METHODS = ('NO_FILL','LINEAR','PCHIP','CUBIC','MCP_INTENSITY','MCP_SATO','PCHIP_R094',
           'PCHIP_R103','H13_GEOMETRY_ONLY','H13_R094','H13_R103')
CATEGORIES = ('target_proxy','neighbor_proxy','other','missing','reference_uncertain','multiple')


def summarize(path):
    with path.open(newline='',encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream))
    keys = {(r['panel'],r['case'],r['arm'],r['method']) for r in rows}
    if len(keys)!=len(rows):
        raise ValueError('Duplicate case records.')
    specification = json.loads((ROOT / 'evidence' / 'panel_specification.json').read_text())
    expected_cases = {
        (panel, task['id']): (task['roi'], task['direction'], task['gap'][1] - task['gap'][0])
        for panel in ('S018', 'S019') for task in specification[panel]['tasks']
    }
    groups=defaultdict(list)
    for r in rows:
        case = (r['panel'], r['case'])
        description = (r['region'], r['direction'], int(r['gap_rows']))
        if expected_cases.get(case) != description:
            raise ValueError(f'Case does not match the panel specification: {case}.')
        if r['method'] not in METHODS or r['arm'] not in ('RAW', 'ACCEPTED'):
            raise ValueError(f'Unknown method or processing stage for {case}.')
        planned=int(r['planned'])
        if planned!=7*int(r['gap_rows']):
            raise ValueError('Incorrect planned stations.')
        if r['filled'] not in ('0', '1'):
            raise ValueError(f'Invalid completion flag for {case}.')
        for count, error in (('eligible_emitted', 'sum_abs_proxy_error'),
                             ('hidden_emitted', 'sum_abs_hidden_error')):
            total_error = float(r[error])
            if not 0 <= int(r[count]) <= planned or not math.isfinite(total_error) or total_error < 0:
                raise ValueError(f'Invalid {count} or {error} for {case}.')
        for tolerance in (1, 2, 3):
            counts = [int(r[f'{category}_{tolerance}']) for category in CATEGORIES]
            if min(counts) < 0 or sum(counts) != planned:
                raise ValueError(f'Invalid threshold counts for {case} at {tolerance} voxels.')
        for length in ('ALL',r['gap_rows']):
            groups[r['panel'],r['arm'],length,r['method']].append(r)
    result=[]
    for panel in ('S018','S019'):
        n=48 if panel=='S018' else 24
        for arm,length,method in itertools.product(('ACCEPTED','RAW'),('ALL','10','20','30'),METHODS):
            sub=groups[panel,arm,length,method]
            if len(sub)!=(n if length=='ALL' else n//3):
                raise ValueError('Incomplete method or panel quantity.')
            sums=Counter()
            for col in ('planned','filled','eligible_emitted','hidden_emitted',*(f'{c}_{t}' for t in (1,2,3) for c in CATEGORIES)):
                sums[col]=sum(int(r[col]) for r in sub)
            sums['cases']=len(sub)
            for prefix,num,den in (('mae_proxy','sum_abs_proxy_error','eligible_emitted'),('mae_hidden','sum_abs_hidden_error','hidden_emitted')):
                sums[prefix]=f'{math.fsum(float(r[num]) for r in sub)/sums[den]:.9f}' if sums[den] else ''
            result.append(dict(panel=panel,arm=arm,gap_rows=length,method=method,**sums))
    return result


def serialize(rows):
    out=io.StringIO(newline='')
    w=csv.DictWriter(out,fieldnames=rows[0],lineterminator='\n')
    w.writeheader(); w.writerows(rows)
    return out.getvalue()


CONTINUITY_PANELS = {'S021': 72, 'S022': 162, 'S023': 132, 'UCL': 48, 'BIL': 24}
CONTINUITY_METHODS = ('LINEAR', 'PCHIP', 'CUBIC', 'MCP_INTENSITY', 'MCP_SATO', 'H13_R094',
                      'H13_R103', 'H13_R103_REVERSE', 'BI_BLEND_R103', 'BI_AGREE_R103')
POLICIES = ('raw', 'geometry', 'evidence', 'relaxed', 'coherent', 'cubic_veto',
            'witness_strict', 'witness_veto')
OUTCOMES = ('visible_returned', 'visible_cases', 'visible_hits2', 'visible_points',
            'false_joins', 'terminated_cases', 'blind_returned', 'blind_cases')


def summarize_continuity(directory):
    with (directory / 'scenarios.csv').open(newline='', encoding='utf-8') as stream:
        scenarios = list(csv.DictReader(stream))
    cases = {r['case_id']: r for r in scenarios}
    if len(cases) != len(scenarios) or Counter(r['panel'] for r in scenarios) != CONTINUITY_PANELS:
        raise ValueError('Unexpected continuity case identifiers or panel size.')

    blind_pairs = defaultdict(dict)
    for case in scenarios:
        label = case['label']
        if (label not in ('terminated', 'continuous_blind', 'continuous_visible')
                or int(case['gap_rows']) not in (10, 20, 30)):
            raise ValueError(f"Unknown label or gap length in {case['case_id']}.")
        planned = 0 if label == 'terminated' else 7 * int(case['gap_rows'])
        if not 0 <= int(case['eligible_points']) <= planned:
            raise ValueError(f"Invalid eligible point count in {case['case_id']}.")
        if case['condition'] in ('BLIND_GAP', 'BLIND_END'):
            blind_pairs[case['panel'], case['source']][case['condition']] = case
    if len(blind_pairs) != 42:
        raise ValueError('The synthetic panels require 42 paired blind observations.')

    totals = defaultdict(Counter)
    decisions = {}
    with (directory / 'decisions.csv').open(newline='', encoding='utf-8') as stream:
        for row in csv.DictReader(stream):
            case_id, method = row['case_id'], row['method']
            key = case_id, method
            if key in decisions or case_id not in cases or method not in CONTINUITY_METHODS:
                raise ValueError(f'Duplicate or unregistered continuity decision for {key}.')
            if any(row[p] not in ('0', '1') for p in POLICIES):
                raise ValueError(f'Invalid return flag for {key}.')
            flags = {p: int(row[p]) for p in POLICIES}
            status = row['witness_status']
            if (status not in ('CONSISTENT', 'INCONSISTENT', 'UNKNOWN', 'NO_CANDIDATE')
                    or flags['raw'] != (status != 'NO_CANDIDATE')
                    or flags['geometry'] > flags['raw']
                    or any(flags[p] > flags['geometry'] for p in ('evidence', 'relaxed', 'coherent'))
                    or flags['cubic_veto'] > flags['relaxed']
                    or flags['witness_strict'] != (flags['relaxed'] and status == 'CONSISTENT')
                    or flags['witness_veto'] != (flags['relaxed'] and status != 'INCONSISTENT')):
                raise ValueError(f'Inconsistent selection policy for {key}.')
            case = cases[case_id]
            hits = int(row['raw_hits2'])
            if not 0 <= hits <= flags['raw'] * int(case['eligible_points']):
                raise ValueError(f'Invalid two-voxel hit count for {key}.')
            decisions[key] = (flags, status)
            for policy, returned in flags.items():
                total = totals[case['panel'], method, policy]
                if case['label'] == 'terminated':
                    total['terminated_cases'] += 1
                    total['false_joins'] += returned
                elif case['label'] == 'continuous_blind':
                    total['blind_cases'] += 1
                    total['blind_returned'] += returned
                else:
                    total['visible_cases'] += 1
                    total['visible_returned'] += returned
                    total['visible_points'] += 7 * int(case['gap_rows'])
                    total['visible_hits2'] += hits * returned

    if len(decisions) != len(cases) * len(CONTINUITY_METHODS):
        raise ValueError('Missing case and method combinations.')
    for pair in blind_pairs.values():
        if set(pair) != {'BLIND_GAP', 'BLIND_END'}:
            raise ValueError('Incomplete blind pair.')
        gap, end = pair['BLIND_GAP'], pair['BLIND_END']
        if (gap['label'] != 'continuous_blind' or end['label'] != 'terminated'
                or any(gap[k] != end[k] for k in ('gap_rows', 'ct_sha256', 'visible_sha256'))
                or any(decisions[gap['case_id'], m] != decisions[end['case_id'], m]
                       for m in CONTINUITY_METHODS)):
            raise ValueError(f"Blind pair mismatch for {gap['panel']} seed {gap['source']}.")

    rows = []
    for panel, method, policy in itertools.product(CONTINUITY_PANELS, CONTINUITY_METHODS, POLICIES):
        counts = totals[panel, method, policy]
        rows.append(dict(panel=panel, method=method, policy=policy,
                         **{name: counts[name] for name in OUTCOMES}))
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write',type=Path,help='Write another copy of the resulting CSV to a new file')
    p.add_argument('--continuity', action='store_true', help='Verify the follow-up continuity experiments')
    args=p.parse_args()
    directory = ROOT / 'evidence'
    if args.continuity:
        directory = directory / 'continuity'
        rows = summarize_continuity(directory)
    else:
        rows = summarize(directory / 'cases.csv')
    body=serialize(rows)
    expected=(directory / 'summary.csv').read_bytes()
    if body.encode()!=expected:
        raise SystemExit('The per-case recalculation differs from the expected summary.')
    if args.write:
        with args.write.open('x',newline='',encoding='utf-8') as f:
            f.write(body)
    print('Verified all',len(rows),'summary rows.')
    if args.continuity:
        print('S023 synthetic panel       policy          visible returned   false joins')
        for r in rows:
            if (r['panel'] == 'S023' and r['method'] in ('CUBIC', 'H13_R103')
                    and r['policy'] in ('relaxed', 'cubic_veto', 'witness_veto', 'witness_strict')):
                print(f"{r['method']:26} {r['policy']:15} {r['visible_returned']:3}/{r['visible_cases']:<10}"
                      f" {r['false_joins']:3}/{r['terminated_cases']}")
        return
    print('panel method             target_at_2 / planned   filled_cases      proxy_MAE')
    for r in rows:
        if r['arm']=='ACCEPTED' and r['gap_rows']=='ALL':
            print(f"{r['panel']:5} {r['method']:18} {r['target_proxy_2']:4}/{r['planned']:<6}"
                  f"         {r['filled']:2}/{r['cases']:<2}        {r['mae_proxy'] or '-'}")


if __name__=='__main__':
    main()
