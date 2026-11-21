#!/usr/bin/env python3
"""Bind exact full-j2 CPU reduction, selected controls and mutation payload."""
import hashlib
import json
import struct
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE=BASE/'theta8_leading_28term_physical_k3_84p.bin'
SOURCE_RECEIPT=BASE/'theta8_leading_28term_physical_3_84p.json'
ACTION=BASE/'theta8_leading_projected_actions.bin'
OUTPUT=BASE/'theta8_leading_28term_full_j2_cpu.bin'
MUTATED=BASE/'theta8_leading_28term_full_j2_cpu_mutated.bin'
OUTER=BASE/'theta8_leading_joint_j2_outer_probe.json'
BOUND=BASE/'theta8_leading_28term_full_action_bound.json'
CODE=ROOT/'scripts/offshell11/theta8_full_j2_cpu_reference.cpp'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path,selected):
    with path.open('rb') as handle:
        if handle.read(8)!=b'TH8OUT01':raise AssertionError('output magic')
        count=struct.unpack('<Q',handle.read(8))[0]
        nonzero=0;first=None;selected_values={}
        max_abs=0;prev=-1
        for _ in range(count):
            key,re,im=struct.unpack('<Qqq',handle.read(24))
            if key<=prev:raise AssertionError('output sort/unique')
            prev=key
            if ((key&0xffffffff)&65535).bit_count()!=2:
                raise AssertionError('non-j2 output')
            if key in selected:selected_values[key]=[re,im]
            if re or im:
                nonzero+=1
                if first is None:first=[key,re,im]
                max_abs=max(max_abs,abs(re),abs(im))
        if handle.read(1):raise AssertionError('trailing output')
    return {'target_keys':count,'nonzero_keys':nonzero,
            'first_nonzero':first,'max_component_abs':max_abs,
            'selected_keys_present':len(selected_values),
            'selected_nonzero':sum(any(v) for v in selected_values.values())}


def main():
    source=json.loads(SOURCE_RECEIPT.read_text())
    if not source['passed'] or source['physical']['sha256']!=sha(SOURCE):
        raise AssertionError('source binding')
    if source['action_sha256']!=sha(ACTION):raise AssertionError('action binding')
    outer=json.loads(OUTER.read_text())
    rows=outer['rows'][:100]
    selected={(a<<37)|(alpha<<32)|mask for a,alpha,mask in rows}
    if len(selected)!=100:raise AssertionError('selected keys')
    normal=read(OUTPUT,selected)
    mutated=read(MUTATED,selected) if MUTATED.exists() else None
    if (normal['target_keys']!=2844160 or normal['nonzero_keys'] or
            normal['first_nonzero'] is not None or normal['selected_nonzero']):
        raise AssertionError('full j2 discrepancy')
    if mutated and sha(MUTATED)==sha(OUTPUT):
        raise AssertionError('mutation undetected')
    out=BASE/'theta8_leading_28term_full_j2_cpu_receipt.json'
    paths=(SOURCE_RECEIPT,SOURCE,ACTION,OUTPUT,OUTER,BOUND,CODE)
    if mutated:paths+= (MUTATED,)
    report={'schema':'direct-splitting-fourform330-320-theta8-full-j2-cpu-v1',
            'passed':True,'source_physical_records':source['physical']['physical_records'],
            'projected_emissions':source['physical']['physical_records']*3*11,
            'normal':normal,'mutated':mutated,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Full radical-degree-two target reduction for one fixed '
                       '28-term source only. All target keys are exactly zero, '
                       'but the other target radical degrees and complete '
                       '280-channel source kernel are separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'normal':normal,'mutated':mutated}))


if __name__=='__main__':main()
