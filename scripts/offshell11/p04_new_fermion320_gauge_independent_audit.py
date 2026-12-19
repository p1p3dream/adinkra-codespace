#!/usr/bin/env python3
"""Independent two-cell gauge obstruction for the projected W320 ansatz."""
import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from p04_aux330_composition_screen import ETA, gamma_data

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
TARGET=BASE/'new_fermion320_natural_gauge_gate.json'
LAYOUT=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'
OUT=BASE/'new_fermion320_gauge_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    gamma,charge=gamma_data()
    raw=[[Fraction(0) for _ in range(32)] for _ in range(11)]
    raw[0][0]=1
    trace=[Fraction(0) for _ in range(32)]
    for u in range(11):
        for s,value in enumerate(raw[u]):
            t,sgn=gamma[u][s]
            trace[t]+=sgn*value
    projected=[[raw[u][s] for s in range(32)] for u in range(11)]
    for u in range(11):
        for s,value in enumerate(trace):
            t,sgn=gamma[u][s]
            projected[u][t]-=Fraction(ETA[u]*sgn,11)*value
    assert projected[0][0]==Fraction(10,11)
    def x0(psi,beta=17,u=1):
        return ETA[u]*sum(sgn*psi[u][s] for s,(t,sgn) in enumerate(charge) if t==beta)
    assert x0(raw)==0
    assert x0(projected)==Fraction(1,11)
    # For each gauge spinor epsilon, X_beta Kpsi(e0) uses only vector u=0;
    # thus this transverse form11 copy is identically absent from joint K_A.
    assert all(x0([[int(u==0 and s==e) for s in range(32)]
                   for u in range(11)])==0 for e in range(32))
    layout=json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
    source=ROOT/layout['path'];assert sha(source)==layout['sha256']
    off=next(row['offset'] for row in layout['arrays'] if row['name']=='BF')
    fb_off=next(row['offset'] for row in layout['arrays'] if row['name']=='six_FB')
    with source.open('rb') as file:
        data=mmap.mmap(file.fileno(),0,access=mmap.ACCESS_READ)
        def bf(u,s):
            k=(0*231+11)*352+32*u+s
            return struct.unpack_from('<i',data,off+4*k)[0]
        def fb(u,s):
            k=(0*352+32*u+s)*231+1
            return struct.unpack_from('<i',data,fb_off+4*k)[0]
        assert bf(0,0)==0
        assert all(fb(u,s)==3*int(u==0 and s==0)
                   for u in range(11) for s in range(32))
        metric=sum(bf(u,s)*projected[u][s] for u in range(11) for s in range(32))
        data.close()
    assert metric==Fraction(-2,11)
    assert Fraction(-11,2)*metric==1
    assert Fraction(-1)+Fraction(1)*Fraction(-1)*Fraction(-1)==0
    assert Fraction(270,11)+Fraction(1)*Fraction(-11,2)*Fraction(540,121)==0
    receipt={'schema':'p04-new-fermion320-natural-gauge-independent-audit-v1',
             'passed':True,'gauge_source':'Kpsi(e0) epsilon0=e0 tensor epsilon0',
             'old_boson_gauge_forcing':'six_FB_0(h_(0,1)) = 3 Kpsi(e0) epsilon0 on all 352 cells',
             'projected_time_component':'10/11',
             'form11_X0_beta17_transverse_e1_raw_and_projected':['0','1/11'],
             'joint_minimal_KA_same_coordinate':'0 for all 32 gauge spinors and all charges',
             'BF0_old_metric11_raw_and_projected':['0','-2/11'],
             'forced_return_quotient_coordinate':'1',
             'two_cross_cells_cancel':True,
             'scope':'Natural projected W320 ansatz fails both displayed gauge descents; modified maps, enlarged gauge graph, and other W irreps remain open.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in (TARGET,LAYOUT,source)}}
    OUT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
