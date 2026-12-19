#!/usr/bin/env python3
"""Seal the characteristic-zero Maxwell endpoint and check full device parity."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def sh(a):
    h=sha256()
    with a.open('rb') as f:
        while b:=f.read(1<<20):h.update(b)
    return h.hexdigest()


def load(d,k):
    return json.loads((d/k).read_text())


def split(a,i,p):
    return (a[0].numerator*pow(a[0].denominator,-1,p)+
            i*a[1].numerator*pow(a[1].denominator,-1,p))%p


def run(d):
    stage=load(d,'stage.json')
    donor=stage['donor']
    assert Q(donor['initial_slot_after_projection']) and donor['exact_simple_raising_zero']
    R=load(d,'B5-rational.json')
    assert R['simple_raises_exact_zero']==5
    div=int(R['shared_denominator'])
    probe=[Q(int(v),div) for v in R['probe_numerators']]
    L=load(d,'B5-exact-literal-covector.json')
    E=[tuple(map(Q,v)) for v in L['exact_coefficients']]
    slots=load(d,'rotated-slots.json')
    assert len(E)==len(probe)==len(slots)==56 and sum(bool(a or b) for a,b in E)==44
    scalar=(Q(0),Q(0))
    for v,(a,b),(m,h,r,i) in zip(probe,E,slots,strict=True):
        r,i=Q(r),Q(i)
        d2=r*r+i*i
        scalar=(scalar[0]+v*(a*r+b*i)/d2,scalar[1]+v*(b*r-a*i)/d2)
    assert any(scalar)
    exact=d/'B5-projected-rational.tsv'
    data=np.loadtxt(exact,skiprows=1,dtype=np.int64)
    with exact.open() as f:
        assert int(f.readline())==div
    assert (data[1:,0]>data[:-1,0]).all() and (data[:,1]!=0).all()
    assert len(data)==R['final_support']
    keys=data[:,0]
    for v,(m,h,_,__) in zip(probe,slots,strict=True):
        k=(int(m)<<9)|h
        j=np.searchsorted(keys,k)
        value=Q(int(data[j,1]),div) if j<len(keys) and keys[j]==k else 0
        assert v==value
    receipts=[]
    for q in stage['cases']:
        p,i=q['prime'],q['i']
        tag=f'B5-{p}-{i}'
        G=load(d,tag+'.gpu.json')
        assert split(scalar,i,p)==G['functional_residue']!=0
        mod_div=pow(div,-1,p)
        red=data[:,1]%p*mod_div%p
        F=d/(tag+'.projected.bin')
        a=np.fromfile(F,dtype=[('key','<u8'),('value','<u4')])
        active=red!=0
        assert G['simple_raises_zero']==5 and len(a)==G['final_support']
        assert np.array_equal(keys[active],a['key']) and np.array_equal(red[active],a['value'])
        receipts.append(dict(prime=p,i=i,bottom_residue=G['functional_residue'],
            nonzero_projection_coordinates=len(a),full_modular_vector_matches=True,sha256=sh(F)))
    a,b=scalar
    inv=(a/(a*a+b*b),-b/(a*a+b*b))
    out=dict(schema='11d-frozen-Maxwell-degree-six-global-bottom-v1',
        carrier='Lambda^19 S tensor gamma-traceless vector-spinor',
        donor='R_6 tensor Lambda^4 V, restricted to its multiplicity-one W0 summand',
        doubled_highest_weight=stage['doubled_dominant_weight'],
        donor_projected_open_pair_nonzero=True,donor_projected_open_pair_terms=donor['support'],
        receiver_exact_raising_equations_zero=5,receiver_exact_projected_coordinates=len(data),
        receiver_shared_denominator=div,open_pair_A16_Cartan_bottom_face_exact=list(map(str,scalar)),
        multiplier_to_unit_A16_Cartan_bottom_face=list(map(str,inv)),
        exact_gpu_full_vector_replays=receipts,
        hashes={k:sh(d/k) for k in ('stage.json','B5-rational.plan','B5-projected-rational.tsv',
                    'B5-exact-literal-covector.json','rotated-slots.json')},
        scope='The degree-six globally polynomial frame bottom map exists and can be normalized. The complete coupled lift, off-shell K and 77-column test do not follow.')
    (d/'global-endpoint-seal.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('globally covariant A16 bottom coefficient',a,b,'i',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    run(p.parse_args().directory)
