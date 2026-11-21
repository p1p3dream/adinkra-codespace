#!/usr/bin/env python3
"""Exact Chevalley transport of all 30 quartic-theta scalar-source channels."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import deque
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
import p06_selector_n1_128_live_total768_couplings as lower
from direct_splitting_fourform330_d1_fivecol import sign

IN=ROOT/'results/direct_splitting_fourform330_d1_20261031/theta4_highest.json'
OUT=ROOT/'results/direct_splitting_fourform330_d1_20261031/theta4_lowering.json'
PAYLOAD=OUT.with_name('theta4_intertwiners.json.gz')
SPIN_LOWER=[{spin.spin_raise(i,r):i for i in range(16)
             if spin.spin_raise(i,r) is not None} for r in range(4)]
LENGTHS={'36':2,'84':3,'126':4}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def put(out,key,value):
    out[key]=out.get(key,Fraction(0))+value
    if not out[key]:del out[key]


def ext_lower(source,root):
    out={}
    for form,value in source.items():
        for slot,old in enumerate(form):
            moved=lower.vector_lower(old,root)
            if moved is None:continue
            changed=form[:slot]+(moved[0],)+form[slot+1:]
            orientation=sign(changed)
            if orientation:put(out,tuple(sorted(changed)),value*moved[1]*orientation)
    return out


def source_lower(source,root):
    out={}
    for (radical,active),value in source.items():
        for factor,items in enumerate((radical,active)):
            for slot,old in enumerate(items):
                moved=SPIN_LOWER[root].get(old)
                if moved is None:continue
                changed=items[:slot]+(moved,)+items[slot+1:]
                orientation=sign(changed)
                if not orientation:continue
                key=(tuple(sorted(changed)),active) if factor==0 else (radical,tuple(sorted(changed)))
                put(out,key,value*orientation)
    return out


def subtract(out,old,factor):
    for key,value in old.items():put(out,key,-factor*value)


def transport(label,columns):
    length=LENGTHS[label]
    highest=tuple(range(length))
    seeds=[{(tuple(radical),tuple(active)):Fraction(value)
            for radical,active,value in column['seed']} for column in columns]
    queue=deque([({highest:Fraction(1)},seeds,())])
    basis={};paths=[];dependent=0;maximum=0
    while queue:
        external,sources,path=queue.popleft()
        e=dict(external);k=[dict(x) for x in sources]
        while e:
            pivot=min(e);old=basis.get(pivot)
            if old is None:break
            factor=e[pivot]
            subtract(e,old[0],factor)
            for target,prior in zip(k,old[1]):subtract(target,prior,factor)
        if not e:
            if any(k):raise AssertionError(f'{label} lowering path {path}')
            dependent+=1;continue
        pivot=min(e);scale=e[pivot]
        e={key:value/scale for key,value in e.items()}
        k=[{key:value/scale for key,value in row.items()} for row in k]
        basis[pivot]=(e,k);paths.append(list(path));maximum=max(maximum,len(path))
        for root in range(4):
            nxt=ext_lower(external,root)
            if nxt:queue.append((nxt,[source_lower(x,root) for x in sources],path+(root,)))
    expected={2:36,3:84,4:126}[length]
    if len(basis)!=expected:raise AssertionError(f'{label} external dimension {len(basis)}')
    standard=[]
    for ext in itertools.combinations(range(9),length):
        remaining={ext:Fraction(1)}
        result=[{} for _ in columns]
        while remaining:
            pivot=min(remaining);prior=basis[pivot];factor=remaining[pivot]
            subtract(remaining,prior[0],factor)
            for target,source in zip(result,prior[1]):
                for key,value in source.items():put(target,key,factor*value)
        standard.append([[[list(rad),list(active),value.numerator,value.denominator]
                          for (rad,active),value in sorted(row.items())]
                         for row in result])
    return {'dimension':expected,'copies':len(columns),'paths':paths,
            'dependent_path_checks':dependent,'max_depth':maximum,
            'support_by_copy':[sum(len(row[j]) for row in standard)
                               for j in range(len(columns))]},standard


def main():
    data=json.loads(IN.read_text());summary={};payload={}
    for label in LENGTHS:
        columns=[]
        for k in range(5):
            for index,seed in enumerate(data['modules'][str(k)][label]['basis']):
                columns.append({'radical_degree':k,'copy':index,'seed':seed})
        summary[label],payload[label]=transport(label,columns)
        summary[label]['copy_labels']=[[x['radical_degree'],x['copy']] for x in columns]
    encoded=json.dumps({'schema':'direct-splitting-fourform330-d1-320-theta4-intertwiners-v1',
                        'modules':payload},separators=(',',':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    receipt={'schema':'direct-splitting-fourform330-d1-320-theta4-lowering-v1',
             'passed':True,'modules':summary,'highest_sha256':sha(IN),
             'payload':str(PAYLOAD.relative_to(ROOT)),'payload_sha256':sha(PAYLOAD),
             'boundary':'Complete abstract 30-copy lowering and all alternate-path checks. Physical split-spinor label join, external invariant contraction, P320 derivative image and C_sigma remain separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'dimensions':{label:x['dimension'] for label,x in summary.items()},
                      'copies':{label:x['copies'] for label,x in summary.items()},
                      'payload_sha256':sha(PAYLOAD)}))


if __name__=='__main__':main()
