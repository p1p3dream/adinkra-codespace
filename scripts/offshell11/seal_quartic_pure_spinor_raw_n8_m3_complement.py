#!/usr/bin/env python3
"""Build a three-symbol projector complement; certify the eleven-column minor."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

from build_quartic_pure_spinor_raw_n8_m3_gamma_rank import insert
from build_quartic_pure_spinor_raw_n8_m3_channel_highests import casimir4


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def det_mod(rows,p):
    a=[list(r) for r in rows]
    out=1
    for i in range(len(a)):
        k=next((j for j in range(i,len(a)) if a[j][i]%p),None)
        if k is None:return 0
        if k!=i:
            a[i],a[k]=a[k],a[i]
            out=-out
        x=a[i][i]%p
        out=out*x%p
        inv=pow(x,-1,p)
        for j in range(i+1,len(a)):
            y=a[j][i]*inv%p
            a[j]=[(b-y*c)%p for b,c in zip(a[j],a[i])]
    return out%p


def get_matrices(pc,leads,sel=None):
    h=0
    desc=[]
    for c in pc['channels']:
        key=(tuple(c['lambda_irrep']),tuple(c['exterior_irrep']))
        assert c['capacity']==c['rank_both_primes']
        desc.append((key,h,h+c['capacity']))
        h+=c['capacity']
    assert h==11
    # Unique pair of central characters per contributing irreducible block;
    # not a unique eigenvalue on the entire exterior factor.
    pairs=[tuple(casimir4(h) for h in k) for k,_,_ in desc]
    assert len(pairs)==len(set(pairs))
    # Denominators of both Lagrange projectors are units at both primes.
    E=sorted({c['casimir_scaled'] for c in leads['all_exterior_irreps']})
    L=sorted({casimir4(c['weight']) for c in leads['p3_irreps']})
    assert L==[135,195]
    for p in pc['primes']:
        for values in (E,L):
            assert len(values)==len({v%p for v in values})

    minor=[];tested=[]
    for t,p in enumerate(pc['primes']):
        A=[r for c in pc['channels'] for r in c['rows_by_prime'][t]]
        cols=list(zip(*A))
        basis={}
        assert all(insert(r,basis,p) is not None for r in cols)
        assert len(basis)==8
        if sel is None:
            pick=[]
            for j,(_,lo,hi) in enumerate(desc):
                for g in range(8):
                    v=[A[i][g] if lo<=i<hi else 0 for i in range(11)]
                    if insert(v,basis,p) is not None:
                        cols.append(v)
                        pick.append((j,g+1))
                        if len(basis)==11:break
                if len(basis)==11:break
            assert len(pick)==3
            sel=pick
        else:
            for j,g in sel:
                _,lo,hi=desc[j]
                v=[A[i][g-1] if lo<=i<hi else 0 for i in range(11)]
                assert insert(v,basis,p) is not None
                cols.append(v)
        assert len(basis)==11
        mat=[list(r) for r in zip(*cols)]
        d=det_mod(mat,p)
        assert d
        minor.append(dict(prime=p,determinant=d,matrix=mat))
    return E,L,desc,sel,minor


def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('highest_receipt');pa.add_argument('channel_receipt')
    a=pa.parse_args()
    leads=json.loads(Path(a.highest_receipt).read_text())
    reps=json.loads(Path(a.channel_receipt).read_text())
    assert sha(a.highest_receipt)==reps['highest_receipt_sha256']
    assert leads['primes']==reps['primes']
    E,L,desc,sel,minor=get_matrices(reps,leads)
    first=[]
    for i,g in sel:
        k,lo,hi=desc[i]
        x,y=[casimir4(h) for h in k]
        first.append(dict(original_graph=g,lambda_irrep=k[0],exterior_irrep=k[1],
                          lambda_casimir_scaled=x,exterior_casimir_scaled=y,
                          lambda_projector_roots=[q for q in L if q!=x],
                          exterior_projector_roots=[q for q in E if q!=y],
                          channel_row_range=[lo,hi]))
    print(json.dumps(dict(schema='raw-n8-m3-global-projector-complement-v1',
                          highest_sha256=sha(a.highest_receipt),
                          irrep_evaluation_sha256=sha(a.channel_receipt),
                          complete_character_dimension=11,
                          exterior_casimir_values=E,lambda_casimir_values=L,
                          added_projector_symbols=first,
                          full_minors=minor,
                          scope='Complete covariant basis in the m=3 slot. No product or common-input pencil verdict on the new symbols.'),
                     separators=(',',':')))

if __name__=='__main__':
    main()
