#!/usr/bin/env python3
"""Append every degree-ten target coordinate in the grade-15 extremal sector."""

import argparse
import json
from pathlib import Path
import struct

import numpy as np

from stage_frozen_literal_highest import LiteralPackets
from verify_descendant_prolongation_certificate import sha


WEIGHT = (12, 0, 0, 0)
RADICAL_POWER = 10


def stage(fixture, src, manifest, dest, augmented):
    x = json.loads(manifest.read_text())
    assert x['source_grade'] == 15 and x['inputs']['clifford'] == sha(fixture)
    b, = [q for q in x['blocks'] if tuple(q['doubled_highest_weight']) == WEIGHT]
    source = src / 'w-12_0_0_0'
    target = dest / source.name
    target.mkdir(parents=True,exist_ok=True)
    for k in ('input','plan'):
        assert sha(source/f'{k}.bin') == b[f'{k}_sha256']
    Q = LiteralPackets(json.loads(fixture.read_text()),257,16,5)
    coords = Q.coords(WEIGHT)
    select = []
    for i,(pkt,_,rad,_) in enumerate(coords):
        R = Q.packets[pkt][2]
        degrees={16-m.bit_count() for m in R.d[rad]}
        degree,=degrees
        if degree>=RADICAL_POWER:
            assert pkt in (4,6) and degree==RADICAL_POWER
            select.append(i)
    m,n = b['raw_target_with_redundant_U'],b['sampled_source_count']
    assert len(coords)==m and len(select)==16
    A = np.fromfile(source/'input.bin',dtype='<u2').reshape(m,n)
    E = np.zeros((m,n+len(select)),dtype='<u2')
    E[:,:n]=A
    E[select,n+np.arange(len(select))]=1
    E.tofile(target/'input.bin')
    raw=(source/'plan.bin').read_bytes()
    assert raw[:8]==b'FKHWCS01' and struct.unpack_from('<II',raw,8)==(m,n)
    (target/'plan.bin').write_bytes(raw[:12]+struct.pack('<I',E.shape[1])+raw[16:])
    b.update(source_only_sampled_columns=n,sampled_source_count=E.shape[1],
             includes_artificial_target_probes=True,
             artificial_target_probe_power=RADICAL_POWER,
             artificial_target_coordinate_rows=select,
             original_input_sha256=b['input_sha256'],original_plan_sha256=b['plan_sha256'],
             input_sha256=sha(target/'input.bin'),plan_sha256=sha(target/'plan.bin'))
    x['blocks']=[b]
    augmented.write_text(json.dumps(x,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','src','manifest','dest','augmented'):
        p.add_argument(k,type=Path)
    stage(**vars(p.parse_args()))
