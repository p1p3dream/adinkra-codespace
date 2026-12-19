#!/usr/bin/env python3
"""One alternative final-axis candidate with a ten-cell archived complement."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    A,B,N,Q,P,Dual,inputs,load,fold,compress,graph,measure,projection_form,weyl)
from p05_full32_metric_d9_panel83_weyl_scalar_preflight import FROZEN
from p05_full32_metric_d9_schur_continuation import mix

ID=('symmetric_traceless','22100',0,3,'full')


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('preflight',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    st=monotonic()
    d=A.load(x.preflight)
    assert 'blocked' in d and 'value' not in d
    a=A.load(FROZEN.with_suffix('.json'))
    assert d['prior']==N.W.digest(FROZEN.with_suffix('.json'))
    ell=np.array(a['functional'],dtype=np.int64)
    led,_,_,W,r,raw,piv,_,K,_=load()
    assert not (ell@K%P).any() and ID in raw and ID not in piv
    vals=raw[ID]
    miss=[i for i,e in enumerate(vals) if e is None and ell[i]]
    assert [i+42 for i in miss]==[72,73,75,76,78,79,80,81,82,83]
    fixed=int(sum(int(c)*v for c,v in zip(ell,vals,strict=True) if v is not None)%P)
    words,_=inputs()
    wl=[words[i+42] for i in miss]
    w=ell[miss]
    out=dict(schema='p05-d9-symmetric-traceless-22100-final-complement-v1',parent=N.W.digest(x.preflight),
        carry=a['carry'],target=a['target_residue'],prime=P,old_unit=a['old_unit'],id=ID,
        cap=Q.CAP,prior_literal_cells=vals,old_contribution=fixed,missing_cells=[i+42 for i in miss],
        functional_weights=w.tolist(),full_functional=ell.tolist(),
        old_cells_not_replayed=True,no_top_or_source_reads=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    save()
    f,lo,hi,n=Dual(wl,w[None,:],lambda _:None,check_left=False).reader.high(*ID[:2])
    nm=n['copy_normalization']
    ix=ID[3]
    T=Q.T.inverse(np.array(nm['change_matrix'],dtype=np.int64))[ix]
    v=mix(hi,T)
    norm=projection_form(f,v,weyl(f,v))
    assert norm==nm['original_highest_copy_gram'][ix][ix]!=0
    q=N.W.digest(Q.DOC/'p05_full32_metric_b8_traceless_block-20261203.json')
    out.update(normalization=n,character_reference=q,raw_right_conversion=T.tolist(),raw_norm=norm)
    h=tuple(map(int,ID[1]))
    pp=Q.packets(f,True,wl)+Q.packets(f,False,wl)
    q0,src=compress(fold(pp,w,0),h,emit=True,nrows=1,work_cap=Q.CAP)
    pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
    pl=Q.FactoredPlan(f,h,{p[2] for p in pk})
    g=graph(pl,pk)
    out['cost_preflight']=dict(raw_packets=len(pp),compressed_packets=len(pk),
        packet_sha256=q0['compressed_packet_digest'],preparation=sum(q0['arithmetic_work']),
        weighted_exterior=q0['multiplicity_weighted_entries_after'][0],
        paths=len(g[1]),abstract_work=pl.work)
    a0={}
    out['axis']=a0
    save()
    measure(f,pp,w,h,lo[ID[2]],[v],[norm],[ID],a0,save,x.out.with_name(x.out.stem+'-dots.json'),
            prepared=(q0,pk,pl,g))
    if 'values' in a0:
        z=(fixed+a0['values'][0])%P
        out['final_read']=z
        if z:
            c0=34630*pow(z,-1,P)%P
            assert c0*z%P==34630
            out['unit84']=dict(value=62750*z%P,coefficient=c0,rows=[0,83],integer_interval=True,
                               literal_carry=False)
    save()


if __name__=='__main__':
    main()
