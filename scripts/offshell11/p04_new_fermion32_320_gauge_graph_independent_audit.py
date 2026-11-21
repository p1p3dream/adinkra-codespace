#!/usr/bin/env python3
"""Independent diagonal mixed-fermion gauge graph and BF quotient replay."""
import hashlib
import json
import mmap
import struct
from itertools import combinations,combinations_with_replacement
from pathlib import Path

from p04_aux330_composition_screen import ETA,gamma_data

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
TARGET=BASE/'new_fermion32_320_gauge_graph.json'
MIXED=BASE/'new_fermion32_320_mixed_independent_audit.json'
C_MODE=BASE/'aux_c_mode_independent_audit.json'
LAYOUT=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'
OUT=BASE/'new_fermion32_320_gauge_graph_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    assert json.loads(MIXED.read_text())['passed']
    assert json.loads(C_MODE.read_text())['passed']
    G,C=gamma_data()
    def word(a,p,spin):
        t,z=G[p][spin]
        t,w=G[a][t]
        return t,z*w
    cells=transverse=longitudinal=0
    h00=[]
    for u in range(11):
        h={(0,u):1} if u==0 else {(0,u):1,(u,0):1}
        for alpha in range(32):
            raw=[]
            for k in range(3):
                psi=[[0]*32 for _ in range(11)]
                if k==0:
                    for (v,a),value in h.items():
                        if a==0:psi[v][alpha]+=ETA[a]*value
                elif k==1:
                    psi[0][alpha]+=sum(ETA[v]*value for (v,a),value in h.items() if v==a)
                else:
                    for (v,a),value in h.items():
                        t,z=word(a,0,alpha);psi[v][t]+=value*z
                trace=[0]*32
                for v in range(11):
                    for s,value in enumerate(psi[v]):
                        t,z=G[v][s];trace[t]+=value*z
                projected=[[11*psi[v][s] for s in range(32)] for v in range(11)]
                for v in range(11):
                    for s,value in enumerate(trace):
                        t,z=G[v][s]
                        projected[v][t]-=ETA[v]*z*value
                raw.append(projected)
            # W32 map1 is Γ(h dot p)epsilon. Its image in F_old is
            # j(chi)_v=eta_v Gamma_v chi.
            chi=[0]*32
            for (v,a),value in h.items():
                if a==0:
                    t,z=G[v][alpha];chi[t]+=ETA[a]*value*z
            lifted=[[0]*32 for _ in range(11)]
            for v in range(11):
                for s,value in enumerate(chi):
                    t,z=G[v][s];lifted[v][t]+=ETA[v]*z*value
            for v in range(11):
                for s in range(32):
                    value=raw[0][v][s]+raw[1][v][s]-raw[2][v][s]+lifted[v][s]
                    cells+=1
                    if v:transverse+=bool(value)
                    else:longitudinal+=bool(value)
                    if u==0 and v==0:h00.append((alpha,s,value))
    assert cells==123904 and transverse==0 and longitudinal==352
    assert all(value==(-11 if alpha==s else 0) for alpha,s,value in h00)
    layout=json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
    source=ROOT/layout['path'];assert sha(source)==layout['sha256']
    offset=next(row['offset'] for row in layout['arrays'] if row['name']=='BF')
    old_quotient=[i for i,(a,b) in enumerate(combinations_with_replacement(range(11),2)) if a>0]
    old_quotient += [66+i for i,(a,b,c) in enumerate(combinations(range(11),3)) if a>0]
    assert len(old_quotient)==175
    checked=nonzero=0
    with source.open('rb') as file:
        blob=mmap.mmap(file.fileno(),0,access=mmap.ACCESS_READ)
        for charge in range(32):
            for eps in range(32):
                for b in old_quotient:
                    index=(charge*231+b)*352+eps
                    value=struct.unpack_from('<i',blob,offset+4*index)[0]
                    checked+=1;nonzero+=bool(value)
        blob.close()
    assert checked==179200 and nonzero==0
    receipt={'schema':'p04-new-fermion32-320-gauge-graph-independent-audit-v1',
             'passed':True,'embedded_metric_gauge_cells':cells,
             'embedded_transverse_nonzero':transverse,
             'embedded_longitudinal_nonzero':longitudinal,
             'h00_charge_to_spinor_block':'-11 I32 after scale22',
             'K_W_rank_at_e0':32,
             'BF_old_boson_quotient_cells':checked,
             'BF_old_boson_quotient_nonzero':nonzero,
             'full_KA_longitudinal_lift':'Bound by independent C-mode receipt; pure form11-X0 time vector lies in full ten-copy K_A at e0.',
             'scope':'Displayed mixed metric-source/form11-return gauge graph at p=e0 only. Old threeform source, reverse cross, other auxiliary copies, all momenta and full Q closure remain open.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path)
                              for path in (TARGET,MIXED,C_MODE,LAYOUT,source)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
