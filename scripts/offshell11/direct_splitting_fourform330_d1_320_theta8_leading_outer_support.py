#!/usr/bin/env python3
"""Exclude outer radical grades from the central symbol and scalar rows."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta8_leading_outer_support.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths=[BASE/name for name in ('theta8_preflight.json',
                                  'theta8_leading_selected_rows.json',
                                  'theta8_leading_scalar_target.json')]
    preflight,rows,target=(json.loads(path.read_text()) for path in paths)
    if not all(x['passed'] for x in (preflight,rows,target)):
        raise AssertionError('unpassed input')
    source=preflight['theta8_source_by_radical_degree']
    outer=(0,1,2,6,7,8)
    counts=[source[k]['physical_total'] for k in outer]
    if counts!=[3,15,32,32,15,3] or sum(counts)!=100:
        raise AssertionError('outer source character')
    selected_grades={int(k) for k,count in rows['target_radical_degrees'].items()
                     if count}
    if selected_grades!={3,4}:
        raise AssertionError('central target grades')
    target_grades={(mask&65535).bit_count()
                   for basis in target['physical_basis'] for mask,*_ in basis}
    if target_grades!={3}:
        raise AssertionError('scalar target grade')
    symbol_reach={k:[k-1,k] for k in outer}
    scalar_reach={k:[k-2,k-1,k] for k in outer}
    if any(selected_grades.intersection(x) for x in symbol_reach.values()):
        raise AssertionError('outer symbol overlap')
    if any(target_grades.intersection(x) for x in scalar_reach.values()):
        raise AssertionError('outer L overlap')
    report={
        'schema':'direct-splitting-fourform330-320-theta8-leading-outer-support-v1',
        'passed':True,'outer_radical_degrees':list(outer),
        'outer_channel_counts':counts,'outer_channel_total':sum(counts),
        'central_source_channel_total':sum(source[k]['physical_total']
                                           for k in (3,4,5)),
        'central_selected_target_grades':sorted(selected_grades),
        'scalar_target_grades':sorted(target_grades),
        'ordinary_derivative_reachable_grades':symbol_reach,
        'two_derivative_L_reachable_grades':scalar_reach,
        'all_outer_channels_zero_on_central_rows_and_L':True,
        'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
        'boundary':'Exact radical-degree support for 100 omitted theta-eight '
                   'source channels. It excludes their contribution to the '
                   'chosen central d0 rows and both L scalar coordinates, '
                   'not their full projected-D image at outer target grades.',
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'outer':sum(counts),
                      'central':report['central_source_channel_total']}))


if __name__=='__main__':main()
