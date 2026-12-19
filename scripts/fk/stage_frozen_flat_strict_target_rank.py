#!/usr/bin/env python3
"""Stage exact root-plus-Clifford-trace matrices for a strict flat target."""

import argparse
from collections import defaultdict
from itertools import combinations
from math import lcm
from pathlib import Path
import struct

import numpy as np

from classify_frozen_flat29_quadratic import roots
from classify_frozen_flat30_quadratic import old_order, setup
from run_frozen_flat_top_leading import load, put, sh


def weight(indices, weights):
    return tuple(sum(weights[a][i] for a in indices) for i in range(5))


def sub(a, b):
    return tuple(x-y for x, y in zip(a,b,strict=True))


def integer_rows(rows, offset, indices, values):
    count = 0
    for row in rows:
        terms = [(k,v) for k,v in row.items() if v]
        if not terms:
            continue
        common = lcm(*(getattr(v,'denominator',1) for _,v in terms))
        for c,v in terms:
            indices.append((offset+count,c))
            values.append(int(v*common))
        count += 1
    return count


def stage(fixture, inventory, out, *, minimum, maximum):
    ledger = load(inventory)
    assert ledger['fixture_sha256'] == sh(fixture)
    holes=32-ledger['PBW_degree']
    sw,vw,_,_,gamma,injection,scale,ops=setup(fixture)
    weights={tuple(x):i for i,x in enumerate(sw)}
    assert len(weights)==32 and scale
    # Each auxiliary has spinor weight. Validate the individual nonzero
    # gamma and two-form injection coefficients rather than trusting labels.
    for a in range(11):
        for s in range(32):
            assert all(sub(sw[r],sw[s]) == tuple(vw[a]) for r,_ in gamma[a][s])
    for s, terms in enumerate(injection):
        for (form,r),v in terms.items():
            assert v and sub(sw[s],sw[r]) == weight(form,vw)

    out.mkdir(parents=True,exist_ok=True)
    vv=[(f,weight(f,vw)) for f in combinations(range(11),3)]
    buckets=defaultdict(list)
    for f in combinations(range(32),holes):
        buckets[weight(f,sw)].append(f)
    packets=[]
    for j,c in enumerate(ledger['cases']):
        n=c['highest_weight_slot_count']
        if not minimum<=n<=maximum:
            continue
        w=old_order(c['highest_weight'])
        basis=[(f,s) for f,v in vv for s in buckets.get(sub(w,v),())]
        assert len(basis)==n
        spectators=sorted({s[:i]+s[i+1:] for _,s in basis for i in range(holes)})
        auxiliaries=[(x,weights[v]) for x in spectators if (v:=sub(w,weight(x,sw))) in weights]
        columns=n+len(auxiliaries)
        coords=[]; coeff=[]
        root_count=integer_rows(roots(basis,ops),0,coords,coeff)
        tr=defaultdict(lambda: defaultdict(int))
        for k,(form,spin) in enumerate(basis):
            for i,s in enumerate(spin):
                spectator=spin[:i]+spin[i+1:]
                for l,a in enumerate(form):
                    f=form[:l]+form[l+1:]
                    sign=-1 if (i+l)&1 else 1
                    for r,v in gamma[a][s]:
                        tr[f,r,spectator][k] += sign*v
        for k,(spectator,s) in enumerate(auxiliaries,n):
            for (f,r), v in injection[s].items():
                tr[f,r,spectator][k] -= v
        trace_count=integer_rows(tr.values(),root_count,coords,coeff)
        rows=max(1,root_count+trace_count)
        cr=np.asarray(coords,dtype=np.uint64).reshape(-1,2)
        index=cr[:,0]+cr[:,1]*rows
        order=np.argsort(index)
        assert rows*columns<2**48 and (np.diff(index[order])>0).all()
        data=np.empty(len(coords),dtype=[('index','<u8'),('coefficient','<i8')])
        data['index']=index[order]
        data['coefficient']=np.asarray(coeff,dtype=np.int64)[order]
        assert (data['coefficient']!=0).all()
        p=out/f'sector-{j:02}.signed-coo'
        with p.open('xb') as f:
            f.write(struct.pack('<8sQQQ',b'FKRSIG01',rows,columns,len(data)))
            data.tofile(f)
        packets.append(dict(**c,ordinal=j,root_rows=root_count,trace_rows=trace_count,
            rows=rows,columns=columns,auxiliaries=len(auxiliaries),signed_entries=len(data),
            signed_file=p.name,signed_sha256=sh(p)))
        print(j,c['highest_weight'],rows,columns,len(data),flush=True)
    put(out/'layout.json',dict(schema='11d-exact-strict-flat-target-combined-rank-v1',
        PBW_degree=ledger['PBW_degree'],fixture_sha256=sh(fixture),inventory_sha256=sh(inventory),
        gamma_injection_left_inverse_scale=scale,lower_slots=minimum,upper_slots=maximum,packets=packets))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('fixture','inventory','out'):
        p.add_argument(n,type=Path)
    p.add_argument('--minimum',type=int,required=True)
    p.add_argument('--maximum',type=int,default=1000000)
    stage(**vars(p.parse_args()))
