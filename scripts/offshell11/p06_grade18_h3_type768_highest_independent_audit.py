#!/usr/bin/env python3
"""Independent Spin9 weight-space raising ranks for N3 type768 sources."""
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SOURCE=P06/'actual-image-curvature-fourform-grade18-h3-type768-highest.json'
OUT=P06/'actual-image-curvature-fourform-grade18-h3-type768-highest-independent-audit.json'
V=(1,2,3,4,0,-4,-3,-2,-1)
TARGET=(3,3,3,1)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def sw(s):return tuple(1-2*((s>>(3-a))&1) for a in range(4))
def vw(v):return tuple(2 if V[v]==a+1 else -2 if V[v]==-(a+1) else 0 for a in range(4))
SPIN={sw(s):s for s in range(16)}
def smove(s,r):
    w=list(sw(s));w[r]+=2
    if r<3:w[r+1]-=2
    return SPIN.get(tuple(w))
def vmove(v,r):
    x=V[v]
    if r<3:
        k=r+1
        if x==k+1:return V.index(k),1
        if x==-k:return V.index(-(k+1)),-1
    elif x==0:return V.index(4),2
    elif x==-4:return V.index(0),-1
    return None
def phase(seq):return -1 if sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))&1 else 1
def move(key,r,kind):
    vectors,spinors=key;out=defaultdict(int)
    for slot,v in enumerate(vectors):
        mv=vmove(v,r)
        if mv is None:continue
        seq=list(vectors);seq[slot]=mv[0]
        if kind=='84' and len(set(seq))<3:continue
        out[tuple(sorted(seq)),spinors]+=mv[1]*(phase(seq) if kind=='84' else 1)
    for slot,s in enumerate(spinors):
        ns=smove(s,r)
        if ns is None:continue
        seq=list(spinors);seq[slot]=ns
        if len(set(seq))<3:continue
        out[vectors,tuple(sorted(seq))]+=phase(seq)
    return {k:v for k,v in out.items() if v}
def rank_mod(rows,p):
    basis={}
    for full in rows:
        row={i:x%p for i,x in enumerate(full) if x%p}
        while row:
            k=min(row);z=row[k]
            if k not in basis:
                inv=pow(z,-1,p)
                basis[k]={i:(v*inv)%p for i,v in row.items() if (v*inv)%p}
                break
            for i,v in basis[k].items():
                value=(row.get(i,0)-z*v)%p
                if value:row[i]=value
                else:row.pop(i,None)
    return len(basis)
def main():
    target=json.loads(SOURCE.read_text());assert target['passed']
    results={}
    for kind in ('84','44'):
        vector_basis=(itertools.combinations(range(9),3) if kind=='84' else
                      itertools.combinations_with_replacement(range(9),2))
        cols=[(tuple(v),tuple(s)) for v in vector_basis
              for s in itertools.combinations(range(16),3)
              if tuple(sum(vw(x)[a] for x in v)+sum(sw(x)[a] for x in s) for a in range(4))==TARGET]
        images=[[move(key,r,kind) for key in cols] for r in range(4)]
        rows=[]
        for block in images:
            for key in set().union(*(set(x) for x in block)):
                rows.append([col.get(key,0) for col in block])
        ranks=[rank_mod(rows,p) for p in (65521,65519)]
        expected=target['envelopes'][kind]
        assert len(cols)==expected['weight_columns']
        assert ranks==[expected['raising_rank']]*2
        for vector in expected['highest_vectors']:
            coefficients={(tuple(v),tuple(s)):c for v,s,c in vector}
            for r in range(4):
                out=defaultdict(int)
                for key,c in coefficients.items():
                    for dest,value in move(key,r,kind).items():out[dest]+=c*value
                assert not any(out.values())
        assert len(expected['highest_vectors'])==len(cols)-ranks[0]
        results[kind]={'weight_columns':len(cols),'raising_rows':len(rows),
                       'rank_two_primes':ranks,'highest_multiplicity':len(cols)-ranks[0],
                       'exact_highest_vectors_checked':len(expected['highest_vectors'])}
    report={'schema':'p06-grade18-h3-type768-highest-independent-audit-v1','passed':True,
            'envelopes':results,'source_sha256':sha(SOURCE),
            'scope':'Independent modular rank and exact highest-vector checks for 84/44 tensor radical Lambda3 spinor type768. Physical phase, C_sigma and Fhat are separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT),results)
if __name__=='__main__':main()
