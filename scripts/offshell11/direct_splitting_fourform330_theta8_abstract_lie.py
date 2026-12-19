#!/usr/bin/env python3
"""Exact Chevalley singlet check on one theta-eight abstract source group."""
import argparse
import gzip
import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import p06_grade24_h3_type768_highest_gate as spin

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE / 'theta8_leading_28term_abstract_combine.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def actions(length, root):
    exts = list(itertools.combinations(range(9), length))
    index = {x: i for i, x in enumerate(exts)}
    source_to_actual = []
    for src in exts:
        actual = tuple(sorted(8 - i for i in src))
        paired, metric = image.inverse_form_metric(actual)
        if paired != src:
            raise AssertionError('inverse external pairing')
        source_to_actual.append((actual, metric))
    ext_action = []
    for ext in exts:
        moves = []
        for position, old in enumerate(ext):
            raised = spin.vector_raise(old, root)
            if raised is None:
                continue
            changed = ext[:position] + (raised[0],) + ext[position+1:]
            orientation = image.sign(changed)
            if orientation:
                moves.append((index[tuple(sorted(changed))], raised[1]*orientation))
        ext_action.append(moves)
    spin_action = []
    for mask in range(1 << 16):
        moves = []
        for old in range(16):
            if not (mask >> old & 1):
                continue
            raised = spin.spin_raise(old, root)
            if raised is None or ((mask ^ (1 << old)) >> raised & 1):
                continue
            remaining = mask ^ (1 << old)
            lower = -1 if (mask & ((1 << old)-1)).bit_count() & 1 else 1
            upper = -1 if (remaining & ((1 << raised)-1)).bit_count() & 1 else 1
            moves.append((remaining | (1 << raised), lower*upper))
        spin_action.append(moves)
    return source_to_actual, ext_action, spin_action


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('group', choices=('3:84p','4:126','4:36','5:84n'))
    parser.add_argument('root', type=int, choices=range(4))
    args = parser.parse_args()
    data = json.loads(SOURCE.read_text())
    item = data['groups'][args.group]
    payload = ROOT / item['payload']
    if sha(payload) != item['payload_sha256']:
        raise AssertionError('source hash')
    length = {'36':2,'84':3,'126':4}[item['external_type']]
    pair, ext_action, spin_action = actions(length, args.root)
    residual = defaultdict(int)
    read = 0
    mutation = None
    with gzip.open(payload, 'rb') as handle:
        if handle.read(8) != b'TH8ABS01':
            raise AssertionError('source magic')
        count, dimension, scale = struct.unpack('<IIq', handle.read(16))
        if count != item['aggregate_support'] or dimension != len(pair) or scale != 1:
            raise AssertionError('source shape')
        for _ in range(count):
            key, coefficient = struct.unpack('<Qq', handle.read(16))
            source_ext = key >> 32
            mask_r = (key >> 16) & 65535
            mask_a = key & 65535
            ext, metric = pair[source_ext]
            actual_index = image_index[length][ext]
            value = coefficient * metric
            for new_ext, factor in ext_action[actual_index]:
                newkey = (new_ext << 32) | (mask_r << 16) | mask_a
                residual[newkey] += value * factor
                if mutation is None and value * factor:
                    mutation = [read, newkey, metric * factor]
            for newmask, factor in spin_action[mask_r]:
                newkey = (actual_index << 32) | (newmask << 16) | mask_a
                residual[newkey] += value * factor
                if mutation is None and value * factor:
                    mutation = [read, newkey, metric * factor]
            for newmask, factor in spin_action[mask_a]:
                newkey = (actual_index << 32) | (mask_r << 16) | newmask
                residual[newkey] += value * factor
                if mutation is None and value * factor:
                    mutation = [read, newkey, metric * factor]
            read += 1
        if handle.read(1):
            raise AssertionError('source trailing bytes')
    nonzero = [(key, value) for key, value in residual.items() if value]
    if nonzero:
        raise AssertionError(('Lie residual', args.group, args.root, nonzero[:3]))
    if mutation is None or mutation[2] == 0:
        raise AssertionError('inactive source coefficient mutation')
    out = BASE / f'theta8_leading_28term_abstract_lie_{args.group.replace(":","_")}_r{args.root}.json'
    report = {
        'schema':'direct-splitting-fourform330-theta8-abstract-lie-v1',
        'passed':True,'group':args.group,'root':args.root,
        'source_records':read,'residual_union_keys':len(residual),
        'nonzero_residual_keys':0,
        'single_source_coefficient_plus_one_mutation_control': mutation,
        'bindings':{str(SOURCE.relative_to(ROOT)):sha(SOURCE),
                    str(payload.relative_to(ROOT)):sha(payload)},
        'boundary':'Exact abstract diagonal Chevalley raising action after inverse external coevaluation. Physical Spin9 frame bridge is separately certified. No momentum lift.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'records':read,'residual_keys':len(residual)}),flush=True)


image_index={length:{ext:i for i,ext in enumerate(itertools.combinations(range(9),length))}
             for length in (2,3,4)}

if __name__=='__main__':
    main()
