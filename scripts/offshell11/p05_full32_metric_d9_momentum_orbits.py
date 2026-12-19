#!/usr/bin/env python3
"""Disjoint signed orbit atlas for the whole fixed-pair two-complement readout."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from math import comb, prod
from pathlib import Path
import gzip
import hashlib
import json

import numpy as np

import p05_full32_metric_d9_momentum_block_audit as A

W = A.W
D = A.S.DIR
BLOCK_SHA = '44ab8414cba1d80011ae6cd83df6dcfe26b9cef0120cc1f9156c5d7c3eb8ff24'
D2_SHA = '3db0e4408b0819bd3b3abff1715ffe020c057728a327204a9499d42e0b73fb40'
CONTROL = (0,1,2,4,5,6)


def operators():
    G,c=A.literal_clifford()
    path=D/'p05_full32_metric_c10_stripped_support-20261203-stabilizer.txt.gz'
    raw=gzip.decompress(path.read_bytes())
    assert hashlib.sha256(raw).hexdigest()==A.GROUP_SHA
    cp=np.argmax(abs(c),axis=0)
    cs=c[cp,range(32)]
    ops=[]
    eye=np.eye(32,dtype=np.int64)
    arg=(eye[:,16],eye[:,18])
    for line in raw.decode().splitlines()[2:]:
        q=list(map(int,line.split()))
        p=[0]*16+[16+q[j] for j in range(0,32,2)]
        if p[20]!=20:continue
        s=[0]*16+[(-1)**q[j] for j in range(1,32,2)]
        for j in range(16,32):
            p[cp[j]]=int(cp[p[j]])
            s[cp[j]]=int(s[j]*cs[p[j]]*cs[j])
        assert sorted(p)==list(range(32)) and set(p[16:])==set(range(16,32))
        rn=eye[:,p]*s
        assert np.array_equal(rn.T@c@rn,c)
        assert np.array_equal(rn@G[0],G[0]@rn) and np.array_equal(rn@G[1],G[1]@rn)
        image=[]
        for j in range(2,11):
            lhs=rn@G[j]@rn.T
            matches=[(k,u) for k in range(2,11) for u in (1,-1) if np.array_equal(lhs,u*G[k])]
            assert len(matches)==1
            image.append(matches[0])
        perm=[k for k,u in image]
        assert sorted(perm)==list(range(2,11))
        assert prod(u for k,u in image)*(-1)**sum(i>j for i,j in combinations(perm,2))==1
        phase=(s[16],0) if p[16]==16 else (0,s[18])
        assert np.array_equal(rn@arg[0],phase[0]*arg[0]-phase[1]*arg[1])
        assert np.array_equal(rn@arg[1],phase[1]*arg[0]+phase[0]*arg[1])
        assert p[20]==20 and set(p[i] for i in (16,18))=={16,18}
        # gF=c^3 s_v F as an exterior class. Transport of coefficients
        # uses its inverse; c^{-3}=c since c^4=1.
        ops.append((tuple(p),tuple(s),W.sm(s[20],phase)))
    assert len(ops)==384 and len(set(ops))==384
    return ops


def word(w,op):
    p,s,_=op
    u=tuple(p[j] for j in w)
    return tuple(sorted(u)),prod(s[j] for j in w)*(-1)**sum(a>b for a,b in combinations(u,2))


def transport_back(op,pair):
    p=op[0]
    return tuple(sorted(p.index(j) for j in pair))


def inventory(ops):
    radical_words=list(combinations(range(16),6))
    pairs=A.PAIRS
    rem=set(radical_words)
    blocks=[]
    allparts=Counter()
    samples=Counter()
    for r in radical_words:
        if r not in rem:continue
        tr={}
        same=[]
        for i,g in enumerate(ops):
            t,sg=word(r,g)
            tr.setdefault(t,(i,sg))
            if t==r:same.append((i,sg))
        assert len(tr)*len(same)==len(ops) and tr.keys()<=rem
        rem-=tr.keys()
        alive=set(pairs)
        bands=[]
        opening='saved-block' if A.RADICAL in tr else 'unjoined'
        betapull=transport_back(ops[tr[A.BETA[:6]][0]],A.BETA[6:]) if A.BETA[:6] in tr else None
        for pair in pairs:
            if pair not in alive:continue
            rows={}
            forced=False
            for j,sg in same:
                pp,q=word(pair,ops[j])
                phase=W.sm(sg*q,ops[j][2])
                old=rows.setdefault(pp,phase)
                if phase!=old:
                    forced=True
            assert rows.keys()<=alive
            alive-=rows.keys()
            label=('forced-zero' if forced else 'sealed-block' if opening=='saved-block'
                   else 'sealed-beta' if betapull in rows else 'unjoined')
            y=len(rows)*len(tr)
            allparts[label]+=y
            samples[label]+=1
            bands.append(dict(pair=pair,labels=label,rows=y,
                              members=sorted((p,s) for p,s in rows.items())))
        assert not alive and sum(a['rows'] for a in bands)==91*len(tr)
        assert sum(b['labels']=='sealed-beta' for b in bands)==int(betapull is not None)
        blocks.append(dict(representative=r,radical_size=len(tr),setwise_ops=len(same),
                           rad_transports=sorted((k,t[0],t[1]) for k,t in tr.items()),orbits=bands,
                           contains_zero_control=CONTROL in tr))
    assert not rem and sum(allparts.values())==comb(16,6)*comb(14,2)==728728
    return blocks,dict(literal_counts=allparts,orbit_counts=samples,radical_orbits=len(blocks))


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument('prefix',type=Path)
    args=a.parse_args()
    old=D/'p05_full32_metric_d9_momentum_block-20261203.json'
    d2=D/'p05_full32_metric_d9_momentum_d2_stabilizer-20261203.json'
    assert W.digest(old)==BLOCK_SHA and W.digest(d2)==D2_SHA
    ops=operators()
    blocks,sums=inventory(ops)
    ch=D/'p05_full32_nonminimal_metric_filtration_characters-20261203.json'
    chars=json.loads(ch.read_bytes())
    assert chars['unrestricted_active_B8_top_singlets']==128 and chars['active_q0_closed_compact_top_size']==42
    manifest=dict(blocks=blocks,operator_order=ops)
    payload=(json.dumps(manifest,sort_keys=True,separators=(',',':'))+'\n').encode()
    gz=Path(str(args.prefix)+'-atlas.json.gz')
    gz.write_bytes(gzip.compress(payload,mtime=0))
    zero=next(q for q in blocks if q['contains_zero_control'])
    receipt=dict(schema='p05-d9-momentum-signed-orbit-atlas-v1',
                 group_sha=A.GROUP_SHA,signed_operators=len(ops),**sums,atlas_sha256=W.digest(gz),
                 prior_48=BLOCK_SHA,prior_D2=D2_SHA,upper_width_source=W.digest(ch),
                 compact_joint_rank_upper_bound=128,top_fibre_rank_upper_bound=86,
                 rank_budget_after_saved_48=80,
                 previously_literal_zero_source=dict(radical=CONTROL,orbit_rep=zero['representative'],
                   live_reps=[q['pair'] for q in zero['orbits'] if q['labels']=='unjoined']))
    Path(str(args.prefix)+'.json').write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps(receipt,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
