#!/usr/bin/env python3
"""Independent all-metric old-gravitino redundancy replay at two momenta."""
import hashlib
import json
import mmap
import struct
from itertools import combinations_with_replacement
from pathlib import Path

from p04_aux330_composition_screen import ETA,gamma_data

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
LAYOUT=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'
OUT=BASE/'new_fermion32_320_metric_redundancy_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    G,C=gamma_data()
    layout=json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
    source=ROOT/layout['path'];assert sha(source)==layout['sha256']
    offset=next(row['offset'] for row in layout['arrays'] if row['name']=='six_FB')
    metric_basis=list(combinations_with_replacement(range(11),2))
    assert len(metric_basis)==66
    def word(a,p,spin):
        t,z=G[p][spin]
        t,w=G[a][t]
        return t,z*w
    totals={}
    with source.open('rb') as file:
        blob=mmap.mmap(file.fileno(),0,access=mmap.ACCESS_READ)
        for p in (0,2):
            checked=mismatch=nonzero_u=nonzero_fb=0
            first_u=None
            for boson,(a,b) in enumerate(metric_basis):
                h={(a,b):1} if a==b else {(a,b):1,(b,a):1}
                trace_h=sum(ETA[u]*value for (u,v),value in h.items() if u==v)
                for alpha in range(32):
                    raw=[]
                    for k in range(3):
                        psi=[[0]*32 for _ in range(11)]
                        if k==0:
                            for (v,c),value in h.items():
                                if c==p:psi[v][alpha]+=ETA[c]*value
                        elif k==1:
                            psi[p][alpha]+=trace_h
                        else:
                            for (v,c),value in h.items():
                                t,z=word(c,p,alpha);psi[v][t]+=value*z
                        spin_trace=[0]*32
                        for v in range(11):
                            for s,value in enumerate(psi[v]):
                                t,z=G[v][s];spin_trace[t]+=value*z
                        projected=[[11*psi[v][s] for s in range(32)] for v in range(11)]
                        for v in range(11):
                            for s,value in enumerate(spin_trace):
                                t,z=G[v][s];projected[v][t]-=ETA[v]*z*value
                        raw.append(projected)
                    chi=[0]*32
                    for (v,c),value in h.items():
                        if c==p:
                            t,z=G[v][alpha];chi[t]+=ETA[c]*value*z
                    lifted=[[0]*32 for _ in range(11)]
                    for v in range(11):
                        for s,value in enumerate(chi):
                            t,z=G[v][s];lifted[v][t]+=ETA[v]*z*value
                    for v in range(11):
                        for s in range(32):
                            u22=raw[0][v][s]+raw[1][v][s]-raw[2][v][s]+lifted[v][s]
                            index=((p*32+alpha)*352+32*v+s)*231+boson
                            six_fb=struct.unpack_from('<i',blob,offset+4*index)[0]
                            rhs=33*trace_h*int(v==p and s==alpha)
                            mismatch+=int(3*u22+11*six_fb!=rhs)
                            checked+=1;nonzero_u+=bool(u22);nonzero_fb+=bool(six_fb)
                            if first_u is None and u22:first_u=[boson,alpha,v,s,u22,six_fb,rhs]
            totals[str(p)]={'cells':checked,'mismatch':mismatch,
                            'nonzero_U22':nonzero_u,'nonzero_six_FB':nonzero_fb,
                            'first_U22_cell':first_u}
        blob.close()
    assert totals['0']['cells']==totals['2']['cells']==66*32*352
    assert totals['0']['mismatch']==0
    # The second momentum is a genuine nonnull holdout, not implied by the
    # recorded e0 slice until this exact array replay passes.
    assert totals['2']['mismatch']==0
    receipt={'schema':'p04-new-fermion32-320-metric-redundancy-independent-audit-v1',
             'passed':True,
             'identity':'3*(22 U_mixed)+11*six_FB=33 tr(h) p tensor epsilon, all 66 symmetric metrics, 32 charges, 352 fermion cells at p=e0 and p=e2',
             'momentum_results':totals,
             'deduction':'U_mixed=-FB_old+(1/2) p tensor tr(h) epsilon, so the mixed W32+W320 correction is an old-gravitino duplicate modulo the old fermion gauge direction on this metric slice.',
             'scope':'Exact metric-to-fermion polynomial identity at two basis momenta. It does not identify a new irreducible off-shell multiplet, nor settle three-form inputs or full Q closure.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (LAYOUT,source)}}
    OUT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT),totals)
if __name__=='__main__':main()
