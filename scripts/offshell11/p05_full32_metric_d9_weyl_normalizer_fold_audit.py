#!/usr/bin/env python3
"""Check finite actions, witness signs and bounded prices without incidence expansion."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json
import numpy as np

from p05_full32_metric_d9_weyl_normalizer_fold import A,P,Q,LIVE,PILOT,SEED,CONTROL,Fold,WeylFrame,Relations,Budget,sha


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    a=p.parse_args().receipt
    d=A.load(a)
    assert d['previous']==PILOT and d['seed']==SEED and not d.get('blocker')
    assert d['no_old_incidence_expansion'] and d['no_physical_contractions']
    o=d['fold_result']; s=d['sealed_control']; z=d['root_trace_price']
    assert o['input_terms']==285240 and s['archive']==CONTROL
    assert d['normalizer']['order']==384 and d['normalizer']['torus_collisions']==2305
    assert d['metered_slot_work']<=Q.CAP and o['actual_seed_slot_work']==7626808
    q=a.with_name(a.stem+'-folded.json.gz')
    assert sha(q)==o['payload']
    data=json.loads(gzip.decompress(q.read_bytes()))
    f=WeylFrame()
    T=Relations(f)
    G=Fold(f,Budget(0))
    assert G.words==d['normalizer']['representatives']
    Gam=f.F.Qgamma.reshape(11,-1)
    m=Q.B.minor(Gam)['cols']
    Mi=Q.T.inverse(Gam[:,m])
    curvature=0
    form=0
    for lab,a0,v in G.gens:
        g=G.edges[0,lab]
        S=np.zeros((32,32),dtype=np.int64)
        for j,(k,c) in enumerate(a0):S[k,j]=c
        X=(S.T[None]@f.F.Qgamma@S[None]).reshape(11,-1)%P
        assert np.array_equal(X[:,m]@Mi%P@Gam%P,X)
        for j,row in enumerate(f.curv_constraints):
            x,c=G.right(g,(0,0,0,0,j))
            # Remove the common four-spin scalar for the curvature check.
            c=c*pow(pow(a0[0][1],4,P),-1,P)%P
            out={}
            for tag,w in row.items():
                k=[v[i][0] for i in tag[1:]]
                z=1
                for i in tag[1:]:z=z*v[i][1]%P
                if tag[0]==6:
                    z=z*(-1)**sum(a>b for i,a in enumerate(k) for b in k[i+1:])%P
                    k=sorted(k)
                Q.B.push(out,(tag[0],*k),w*z)
            assert out=={k:c*w%P for k,w in f.curv_constraints[x[4]].items()}
            curvature+=1
            y,z0=T.br(x)
            z,z1=T.br((0,0,0,0,j))
            w,z2=G.right(g,z)
            cx=G.right(g,(0,0,0,0,j))[1]
            assert y==w and z0==cx*z1*z2%P
            form+=1
    terms=data['folded']
    assert len(terms)==o['folded_terms']==88156
    assert len({k[0] for k,v in terms})==o['folded_masks']==1548
    assert all(0<v<P for k,v in terms)
    for m,k,h in data['negative_stabilizers']:
        key=(m,tuple(k))
        assert G.move(h,key)==(key,P-1)
    assert len(data['negative_stabilizers'])==o['negative_orbit_records']==30
    # Check that sample recorded representatives really are minimal by
    # independent exhaustive enumeration, not by the mask-first path.
    for i in range(0,len(terms),len(terms)//12):
        key=terms[i][0]; key=(key[0],tuple(key[1]))
        vals=[G.move(g,key) for g in range(384)]
        assert min(a for a,b in vals)==key
        assert all(c==1 for a,c in vals if a==key)
    price=d['root_trace_price']
    assert price['sample_rows']==24 and price['root_types_in_normalizer_orbits']==48
    c=price['unique_origin_root_columns']+price['unique_origin_trace_columns']
    assert c==3023 and price['nonzero_reduced_columns']==2953
    print(json.dumps(dict(schema='p05-signed-weyl-normalizer-fold-audit-v1',fold_receipt=sha(a),prime=P,
                          group_order=384,torus_collisions_checked=2305,
                          gamma_kernel_checks=7,finite_curvature_trace_checks=curvature,
                          finite_raw_bilinear_checks=form,negative_stabilizers_verified=30,
                          exact_folded_support=len(terms),exact_seed_slot_work=o['actual_seed_slot_work'],
                          sampled_columns=c,sampled_unobserved_folded_rows=price['one_step_unobserved_keys'],
                          naive_first_frontier_sample_rate_columns=c*len(terms)/price['sample_rows'],
                          naive_first_frontier_sample_rate_terms=price['post_fold_column_terms']*len(terms)/price['sample_rows'],
                          sample_rates_are_not_bounds=True,
                          folded_nonzero_is_not_an_invariant_witness=True,global_feasibility_not_certified=True),
                     indent=2,sort_keys=True))


if __name__=='__main__':
    main()
