#!/usr/bin/env python3
"""Combine the 28-term theta-eight source in abstract exterior coordinates."""
import gzip
import hashlib
import itertools
import json
import math
import struct
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta8_leading_outer_probe as probe
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering

BASE=probe.BASE
CANDIDATE=BASE/'theta8_leading_28term_selected_difference.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def bitmask(indices):
    out=0
    for index in indices:
        if out>>index&1:raise AssertionError('duplicate spinor index')
        out|=1<<index
    return out


def main():
    source=json.loads(CANDIDATE.read_text())
    if not source['passed'] or len(source['coefficients'])!=28:
        raise AssertionError('28-term candidate')
    groups=defaultdict(list)
    for k,branch,copy,weight in source['coefficients']:
        label='84' if branch in ('84p','84n') else branch
        groups[k,label,branch].append((copy,weight))
    summary={};bindings={str(CANDIDATE.relative_to(ROOT)):sha(CANDIDATE)}
    for (k,label,branch),terms in sorted(groups.items()):
        aggregate=defaultdict(Fraction)
        exts=list(itertools.combinations(range(9),lowering.LENGTHS[label]))
        per_batch=defaultdict(list)
        for copy,weight in terms:
            path,_=probe.transport_path(k,label,copy)
            per_batch[path].append((copy,weight))
        input_records=0
        for path,batch_terms in sorted(per_batch.items()):
            receipt=json.loads(path.read_text())
            payload_path=ROOT/receipt['payload']
            if sha(payload_path)!=receipt['payload_sha256']:
                raise AssertionError('payload hash')
            bindings[str(path.relative_to(ROOT))]=sha(path)
            bindings[str(payload_path.relative_to(ROOT))]=sha(payload_path)
            with gzip.open(payload_path,'rt') as handle:
                payload=json.load(handle)['rows']
            if len(payload)!=len(exts):raise AssertionError('external dimension')
            for copy,weight in batch_terms:
                local=receipt['copies'].index(copy)
                for ext_index,row in enumerate(payload):
                    for radial,active,num,den in row[local]:
                        key=(ext_index<<32)|(bitmask(radial)<<16)|bitmask(active)
                        aggregate[key]+=Fraction(weight*num,den)
                        input_records+=1
            print(json.dumps({'group':[k,label,branch],'batch':path.name,
                              'input_records':input_records,
                              'current_keys':len(aggregate)}),flush=True)
        aggregate={key:value for key,value in aggregate.items() if value}
        scale=1
        for value in aggregate.values():
            scale=math.lcm(scale,value.denominator)
        maximum=max(abs(value*scale) for value in aggregate.values())
        if maximum>=1<<63:raise AssertionError('int64 coefficient overflow')
        stem=f'theta8_leading_28term_abstract_k{k}_{branch}'
        payload_path=BASE/f'{stem}.bin.gz'
        with payload_path.open('wb') as raw:
            with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,
                               compresslevel=6) as zipped:
                zipped.write(b'TH8ABS01')
                zipped.write(struct.pack('<IIq',len(aggregate),len(exts),scale))
                for key,value in sorted(aggregate.items()):
                    zipped.write(struct.pack('<Qq',key,int(value*scale)))
        summary[f'{k}:{branch}']={'external_type':label,
                                  'external_dimension':len(exts),
                                  'source_terms':len(terms),
                                  'input_records':input_records,
                                  'aggregate_support':len(aggregate),
                                  'uniform_denominator':scale,
                                  'max_scaled_coefficient':int(maximum),
                                  'payload':str(payload_path.relative_to(ROOT)),
                                  'payload_sha256':sha(payload_path),
                                  'payload_bytes':payload_path.stat().st_size}
        print(json.dumps({'group':[k,label,branch],**summary[f'{k}:{branch}']}),
              flush=True)
    out=BASE/'theta8_leading_28term_abstract_combine.json'
    report={'schema':'direct-splitting-fourform330-320-theta8-28term-abstract-combine-v1',
            'passed':True,'groups':summary,'bindings':bindings,
            'boundary':'Exact abstract source combination and size/denominator '
                       'preflight. Physical form/spinor transport and full '
                       'P320 derivative are not computed here.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'total_support':sum(x['aggregate_support'] for x in summary.values())}))


if __name__=='__main__':main()
