"""Rebuild all published cells from the paired case table using the Python standard library."""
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
        if any(sum(int(r[f'{c}_{t}']) for c in CATEGORIES)!=planned for t in (1,2,3)):
            raise ValueError('Threshold classes do not cover planned stations.')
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


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write',type=Path,help='Write another copy of the resulting CSV to a new file')
    args=p.parse_args()
    rows=summarize(ROOT/'evidence/cases.csv')
    body=serialize(rows)
    expected=(ROOT/'evidence/summary.csv').read_bytes()
    if body.encode()!=expected:
        raise SystemExit('The per-case recalculation differs from the expected summary.')
    if args.write:
        with args.write.open('x',newline='',encoding='utf-8') as f:
            f.write(body)
    print('Verified all',len(rows),'summary rows.')
    print('panel method             target_at_2 / planned   filled_cases      proxy_MAE')
    for r in rows:
        if r['arm']=='ACCEPTED' and r['gap_rows']=='ALL':
            print(f"{r['panel']:5} {r['method']:18} {r['target_proxy_2']:4}/{r['planned']:<6}"
                  f"         {r['filled']:2}/{r['cases']:<2}        {r['mae_proxy'] or '-'}")


if __name__=='__main__':
    main()
