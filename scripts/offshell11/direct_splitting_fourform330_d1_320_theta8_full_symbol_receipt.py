#!/usr/bin/env python3
"""Bind all exact theta-seven target grades for one 28-term p=0 source."""
import hashlib
import json
import struct
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CANDIDATE=BASE/'theta8_leading_28term_selected_difference.json'
COMBINED=BASE/'theta8_leading_28term_abstract_combine.json'
BOUND=BASE/'theta8_leading_28term_full_action_bound.json'
ACTION=BASE/'theta8_leading_projected_actions.bin'
GROUPS=[BASE/f'theta8_leading_28term_physical_{name}.json'
        for name in ('3_84p','4_126','4_36','5_84n')]
CODE_J2=ROOT/'scripts/offshell11/theta8_full_j2_cpu_reference.cpp'
CODE_CENTRAL=ROOT/'scripts/offshell11/theta8_full_symbol_cpu.cpp'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def scan(j):
    path=BASE/f'theta8_leading_28term_full_j{j}_cpu.bin'
    with path.open('rb') as handle:
        if handle.read(8)!=b'TH8OUT01':raise AssertionError(('magic',j))
        count=struct.unpack('<Q',handle.read(8))[0]
        previous=-1;nonzero=0;first=None;max_abs=0
        for _ in range(count):
            key,re,im=struct.unpack('<Qqq',handle.read(24))
            if key<=previous:raise AssertionError(('sort/unique',j))
            previous=key
            if (key&65535).bit_count()!=j:
                raise AssertionError(('radical grade',j,key))
            if re or im:
                nonzero+=1
                if first is None:first=[key,re,im]
                max_abs=max(max_abs,abs(re),abs(im))
        if handle.read(1):raise AssertionError(('trailing bytes',j))
    return path,{'target_keys':count,'nonzero_keys':nonzero,
                 'first_nonzero':first,'max_component_abs':max_abs,
                 'payload_sha256':sha(path),'payload_bytes':path.stat().st_size}


def main():
    candidate=json.loads(CANDIDATE.read_text())
    combined=json.loads(COMBINED.read_text())
    bound=json.loads(BOUND.read_text())
    if not all(x['passed'] for x in (candidate,combined,bound)):
        raise AssertionError('source preflight')
    if candidate['source_support']!=28 or candidate['scalar_coordinates']!=[
            [3717120,1],[-50181120,1]]:
        raise AssertionError('source/scalar fingerprint')
    if sum(x['aggregate_support'] for x in combined['groups'].values())!=4179632:
        raise AssertionError('source support')
    if bound['global_output_absolute_sum_bound']>=2**63:
        raise AssertionError('i64 bound')
    checks={};paths=[CANDIDATE,COMBINED,BOUND,ACTION,CODE_J2,CODE_CENTRAL]
    for j in (2,3,4,5):
        path,report=scan(j)
        if report['nonzero_keys']:
            raise AssertionError(('nonzero full symbol',j,report['first_nonzero']))
        checks[str(j)]=report
        paths.append(path)
    for path in GROUPS:
        group=json.loads(path.read_text())
        if not group['passed'] or group['action_sha256']!=sha(ACTION):
            raise AssertionError('physical group')
        payload=ROOT/group['physical_payload']
        if group['physical']['sha256']!=sha(payload):
            raise AssertionError('physical payload hash')
        paths.extend((path,payload))
    if checks['2']['target_keys']!=2844160 or checks['5']['target_keys']!=2844160:
        raise AssertionError('outer key count')
    if checks['3']['target_keys']!=7430192 or checks['4']['target_keys']!=7430192:
        raise AssertionError('central key count')
    out=BASE/'theta8_leading_28term_full_symbol_receipt.json'
    report={'schema':'direct-splitting-fourform330-320-theta8-28term-full-symbol-v1',
            'passed':True,'source_terms':28,
            'source_radical_degrees':[3,4,5],
            'all_possible_target_radical_degrees':[2,3,4,5],
            'structural_outer_target_degrees_zero':[0,1,6,7],
            'scalar_coordinates':candidate['scalar_coordinates'],
            'full_target_checks':checks,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Exact p=0 leading-symbol witness for P320 ordinary '
                       'theta derivative on one 28-term Spin9-singlet source. '
                       'Source covariance, scalar-target completeness and '
                       'independent binary replay require separate audits. '
                       'Nonzero null momentum, theta9/theta10 lift, C_sigma, '
                       'Fhat and physical quotient remain open.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'target_keys':{j:x['target_keys'] for j,x in checks.items()},
                      'scalar_coordinates':report['scalar_coordinates']}))


if __name__=='__main__':main()
