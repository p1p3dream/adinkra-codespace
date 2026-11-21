#!/usr/bin/env python3
"""Independent gamma-traceless projection of two P04 cross-block cells."""
import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from p04_aux330_composition_screen import ETA, gamma_data
from certify_charge_channel_basis import product

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
TARGET=BASE/'new_fermion320_cross_slice.json'
OUT=BASE/'new_fermion320_cross_independent_audit.json'
LAYOUT=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    layout=json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
    path=ROOT/layout['path'];assert sha(path)==layout['sha256']
    offsets={row['name']:row['offset'] for row in layout['arrays']}
    gamma,charge=gamma_data()
    def trace(psi):
        out=[0]*32
        for u in range(11):
            for s,value in enumerate(psi[u]):
                t,sign=gamma[u][s]
                out[t]+=sign*value
        return out
    def embed(chi):
        out=[[0]*32 for _ in range(11)]
        for u in range(11):
            for s,value in enumerate(chi):
                t,sign=gamma[u][s]
                out[u][t]+=ETA[u]*sign*value
        return out
    for s in range(32):
        chi=[int(t==s) for t in range(32)]
        assert trace(embed(chi))==[11*x for x in chi]
    with path.open('rb') as file:
        raw=mmap.mmap(file.fileno(),0,access=mmap.ACCESS_READ)
        def fb(alpha,v,s,b):
            k=(alpha*352+32*v+s)*231+b
            return struct.unpack_from('<i',raw,offsets['six_FB']+4*k)[0]
        def bf(alpha,b,v,s):
            k=(alpha*231+b)*352+32*v+s
            return struct.unpack_from('<i',raw,offsets['BF']+4*k)[0]
        old_to_psi=[[fb(0,u,s,20) for s in range(32)] for u in range(11)]
        scalar_y=[[0]*32 for _ in range(11)]
        for u in range(11):
            t,sign=product(gamma[0],gamma[u])[0]
            scalar_y[u][t]=ETA[u]*sign
        def form_x(psi):
            return 2*ETA[1]*sum(sign*psi[1][s] for s,(t,sign) in enumerate(charge) if t==0)
        def metric_bf(psi):
            return 2*sum(bf(0,11,u,s)*psi[u][s] for u in range(11) for s in range(32))
        def project_value(psi,function):
            return Fraction(function(embed(trace(psi))),11)
        forward_full=form_x(old_to_psi)
        forward_trace=project_value(old_to_psi,form_x)
        reverse_full=metric_bf(scalar_y)
        reverse_trace=project_value(scalar_y,metric_bf)
        raw.close()
    assert (forward_full,forward_trace)==(-6,0)
    assert (reverse_full,reverse_trace)==(-4,Fraction(-36,11))
    forward_320=forward_full-forward_trace
    reverse_320=reverse_full-reverse_trace
    assert forward_320==-6 and reverse_320==Fraction(-8,11)
    assert Fraction(forward_320,6)==-1
    assert Fraction(-135,22)*reverse_320==Fraction(540,121)
    assert Fraction(-1)*Fraction(540,121)==Fraction(-540,121)
    # The momentum-linear spinor-to-320 map is nonzero on every basis vector.
    for s in range(32):
        eps=[int(t==s) for t in range(32)]
        psi=[[0]*32 for _ in range(11)]
        psi[0]=eps
        projected=embed(trace(psi))
        assert Fraction(psi[0][s])-Fraction(projected[0][s],11)==Fraction(10,11)
    receipt={'schema':'p04-new-fermion320-cross-independent-audit-v1',
             'passed':True,'j_t_identity':'t j = 11 I on all 32 spinor basis vectors; j_u=eta_u Gamma_u',
             'forward_raw_and_trace':[str(forward_full),str(forward_trace)],
             'reverse_raw_and_trace':[str(reverse_full),str(reverse_trace)],
             'projected_candidate_diagonal':['-1','540/121'],
             'projected_candidate_determinant':'-540/121',
             'scalar_to_320_rank_witness':'P320(e0 tensor e_s) has time component 10/11 for every spinor basis s',
             'scope':'Two exact cross cells and projector typing only; does not establish simultaneous Q closure or minimality.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (TARGET,LAYOUT,path)}}
    OUT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
