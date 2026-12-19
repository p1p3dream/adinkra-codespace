#!/usr/bin/env python3
"""Verify the automatic matter-curvature zeroes in all three metric packets."""
import argparse
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np

from run_frozen_Maxwell_complete_packet import J,sha
from seal_frozen_Maxwell_B5_frame import dump


def run(fixture,weights,out):
    from stage_frozen_Maxwell_top_intertwiners import action_basis
    from stage_frozen_Maxwell_weighted_rows import halves,stage_coords,sumw
    sw,vw,*_=action_basis(J(fixture))
    T=halves(sw,16)
    W=np.load(weights)
    chart=[tuple(map(int,i)) for i in W['metric_chart_fields']]
    assert len(chart)==55 and all(8 not in q for q in chart)
    form=tuple(combinations(range(11),3))
    use=np.array([8 not in f for f in form])
    f3=[sumw(vw,q) for q in form]; mt=[sumw(vw,q) for q in chart]
    ps=[tuple(a+b for a,b in zip(v,z,strict=True)) for v in vw for z in sw]
    h={}
    records=[]
    for sector,l,wt in (('Maxwell',(2,2,2,2,0),34),('Rarita',(1,3,1,3,1),35),('Einstein',(0,4,0,4,0),36)):
        assert wt-l[3]==32
        sizes={}
        rays=[]
        for r in range(wt%2,33,2):
            assert (wt-r)%2==0
            X=stage_coords(T,f3,r,(wt+2-r)//2,l)
            m=stage_coords(T,mt,r,(wt-r)//2,l)
            visible=int(use[X[:,1]].sum())
            assert not visible
            assert not any(7 in chart[i] for i in m[:,1])
            assert all(all(sw[j][3]==1 or int(k)>>j&1 for j in range(32)) for k,_ in m)
            sizes[str(r)]=dict(A3=len(X),A3_quotient=visible,metric=len(m))
            rays.append(m)
        e={}
        for r in range((wt+1)%2,33,2):
            a=stage_coords(T,ps,r,(wt+3-r)//2,l)
            e[str(r)]=dict(psi=len(a),psi_quotient=int(np.count_nonzero(a[:,1]//32!=8)))
            assert not e[str(r)]['psi_quotient']
        h[sector]=np.concatenate(rays)
        records.append(dict(sector=sector,rotated_generator_weight=l,metric_PBW_plus_2p_weight=wt,
                            frame_source_weight=wt-1,scale_source_weight=wt,A3_metric=sizes,psi=e,
                            quotient_sizes=dict(A3=0,psi=0,metric=len(h[sector]))))
        print(sector,'metric rows',len(h[sector]),'A3 and psi quotients vanish',flush=True)
    out.mkdir(parents=True,exist_ok=True)
    f=out/'metric-coordinates.npz'
    np.savez_compressed(f,**h,chart=np.asarray(chart,dtype=np.int16))
    dump(out/'metric-weights.json',dict(schema='11d-frozen-physical-all-metric-packet-weight-proof-v1',
         proof='The fourth weight is r-34 for A3 and r-35 for psi. Removing the momentum vector leaves below the uniform exterior lower bound. The metric quotient has r-32 and contains the entire radical volume.',
         sectors=records,operands_sha256=sha(f),fixture_sha256=sha(fixture),weights_sha256=sha(weights)))


def top(results,fixture,weights,layout,raw_metric,raw_kernel,source,out):
    from stage_frozen_Maxwell_weighted_packet import metric_bank
    from frozen_Maxwell_signed_limbs import decode_signed
    W=np.load(weights)
    f=layout/'metric-coordinates.npz'
    z=J(layout/'metric-weights.json');assert z['operands_sha256']==sha(f)
    chart=np.load(f)
    h=chart['Einstein']
    a=h[np.bitwise_count(h[:,0])==32]
    assert len(a)==1 and int(a[0,0])==(1<<32)-1 and list(chart['chart'][a[0,1]])==[3,3]
    meta=J(source/'H31-frame.json'); assert (meta['sector'],meta['packet'])==('Einstein','metric')
    f=source/'H31-exact-frame.npz'; assert sha(f)==meta['complete_frame_sha256']
    S=np.load(f); X=decode_signed(S)
    assert X.shape==(16,2)
    needed={k:W[k] for k in ('VI','VI_div','metric_chart_fields')}
    needed['Top']=a
    out.mkdir(parents=True,exist_ok=True)
    metric_bank(results,raw_metric,raw_kernel,S['coordinates'],needed,out,labels=('Top',))
    f=out/'metric-gauge.npz'; U=np.load(f)
    assert U['sector_ends'].tolist()==[1]
    ids=U['indices'];D=int(U['denominator'])
    def coeff(v):return [str(Fraction(sum(int(x)*int(y) for x,y in zip(v,X[ids,j],strict=True)),D)) for j in range(2)]
    real,imag=coeff(U['real']),coeff(U['imag'])
    reco=list(map(list,zip(real,imag,strict=True)))
    assert any(any(Fraction(v) for v in w) for w in reco)
    dump(out/'Einstein-top-exact.json',dict(schema='11d-frozen-Einstein-top-exact-output-v1',
       exterior_degree=32,rank=1,metric_chart_tensor=['v_2_plus','v_2_plus'],allowed_input_frame_columns=2,
       scale_top_dimension=0,exact_gaussian_coefficients=reco,chart_operand_sha256=sha(f),
       root_frame_sha256=meta['complete_frame_sha256'],
       physical='Transverse traceless highest metric polarization. Does not impose the lower metric selector target.'))
    print('Einstein top exact',reco,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    for n,seq in (('run',('fixture','weights','out')),
                  ('top',('results','fixture','weights','layout','raw_metric','raw_kernel','source','out'))):
        a=q.add_parser(n)
        for k in seq:a.add_argument(k,type=Path)
    v=vars(p.parse_args());globals()[v.pop('act')](**v)
