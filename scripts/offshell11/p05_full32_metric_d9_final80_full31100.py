#!/usr/bin/env python3
"""Read the distinct full-quadric 31100 copy on the final Schur axis."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_final80_coverage_dual import (
    A,B,N,P,Q,F,R79,ERRORS,Dual,Budget,inputs,fixed,fixed_q77,fold,compress,
    graph,build_masks,fused,literal_check,make_seeds,right_reverse,projection_form)

PRE='5ab445bf1c705475155437c675f546f48862afc04f9e81c92ecda9103a858ab6'
KEYS=[(F,'31100',0,j,'full') for j in range(3)]
FOCUS=KEYS[1]


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    base=Q.DOC/'p05_full32_metric_d9_genuine_final80_coverage_dual-20261203'
    ap=base.with_suffix('.json')
    lp=base.with_name(base.name+'-ledger.json')
    assert N.W.digest(ap)==PRE
    a=A.load(ap)
    assert N.W.digest(lp)==a['ledger']
    old=A.load(lp)
    cov={tuple(v['id']):v['corrected'] for v in old['complete_raw_top_joins']}
    assert FOCUS==tuple(a['distinct_next_id']) and FOCUS not in cov
    assert cov[KEYS[0]]==cov[KEYS[2]]==0
    c,q=fixed_q77()
    assert a['unit79']==c['retained_unit79']==R79
    assert a['residual']==c['residual_mod_prime']==58748
    w=np.asarray(c['final_schur_vector'],dtype=np.int64)
    assert w.tolist()==q['residual_functional'] and w.shape==(38,) and w.all()
    src=next(z for z in old['options'] if z['shape']==list(FOCUS[:2]))
    assert src['new_ids']==[list(FOCUS)]
    pan,_,_,_=fixed()
    raw={tuple(k):v for k,v in pan['raw_cache']}
    assert [int(w@raw[KEYS[j]]%P) for j in (0,2)]==[0,0]
    out=dict(schema='p05-d9-final80-full31100-v1',parent=PRE,prime=P,unit79=R79,
             target_residue=a['residual'],functional=w.tolist(),focus=FOCUS,
             expected_full_controls={str(j):cov[KEYS[j]] for j in (0,2)},
             scope='full quadric only',mask_progress={},fused_progress={},cap=Q.CAP)
    cc=Budget(0)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   moves=cc.used,meter=cc.note())
        e=x.out.with_suffix('.tmp')
        e.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        e.replace(x.out)
    stage='full packet construction'
    save()
    try:
        ww,_=inputs()
        words=[ww[i] for i in range(42,80)]
        f,lo,hi,n=Dual(words,w[None,:],lambda _:None,check_left=False).reader.high(*FOCUS[:2])
        assert len(lo)==1 and len(hi)==3
        out['normalization']=n
        out['left_seed_digest']=sha256(json.dumps(sorted(lo[0].items()),separators=(',',':')).encode()).hexdigest()
        pp=fold(Q.packets(f,True,words)+Q.packets(f,False,words),w,0)
        h=tuple(map(int,FOCUS[1]))
        stage='polynomial packet compression'
        zz,emit=compress(pp,h,emit=True,nrows=1,work_cap=Q.CAP-cc.used)
        del pp
        assert sum(zz['arithmetic_work'])==src['prep_moves']
        assert zz['multiplicity_weighted_entries_after'][0]==src['weighted_exterior_after']
        cc.meter('polynomial_compression',sum(zz['arithmetic_work']))
        pk=[(0,k,k,dict(y),dict(e[0]),()) for k,y,e in emit]
        del emit
        pl=Q.FactoredPlan(f,h,{z[2] for z in pk})
        rg=graph(pl,pk)
        assert len(rg[1])==src['selected_descendant_nodes']
        out['compression']=zz
        out['descendant_nodes']=len(rg[1])
        save()
        stage='memoized masks'
        d,m,info=build_masks(f,pl,pk,rg,cc,out['mask_progress'])
        out['memoized_masks']=info
        save()
        stage='fused exterior contraction'
        v,ns=fused(f,pl,pk,lo[0],rg,d,m,cc,out['fused_progress'])
        del d,m
        cp=x.out.with_name(x.out.stem+'-dots.json')
        assert not cp.exists()
        cp.write_text(json.dumps(dict(dots=[(j,p,v0) for (j,p),v0 in sorted(v.items())]),sort_keys=True)+'\n')
        out['dots_digest']=N.W.digest(cp)
        save()
        stage='literal exterior validation'
        l=literal_check(f,pl,pk,lo[0],rg[0],v,[j for j in ns if pl.path[j][1]>=0],cc)
        assert l['root_path'] and l['compared_nonzero']
        out['literal_branch']=l
        stage='right seed assembly'
        v0,r0=make_seeds(f,pl,rg[0],v,pk,Q.CAP-cc.used)
        cc.meter('right_seed_assembly',r0['moves'])
        out['right_seeds']=r0
        save()
        stage='right transpose'
        rr,r1=right_reverse(f,pl,v0,cc)
        out['right_transpose']=r1
        stage='normalized native right slots'
        vals=[]
        for j,k in enumerate(hi):
            rho=B.S.weyl(f,k)
            cc.meter('native_norm_control',len(rho))
            norm=n['copy_normalization']['unit_norms'][j]
            assert projection_form(f,k,rho)==norm and norm
            cc.meter('right_highest_pairing',len(k))
            u=sum(rr.get(i,0)*t for i,t in k.items())%P
            par=u*pow(norm,-1,P)%P
            vals.append(dict(id=KEYS[j],numerator=u,norm=norm,S=par))
        out['readouts']=vals
        assert [vals[j]['S'] for j in (0,2)]==[0,0]
        z=vals[1]['S']
        if z:
            k=a['residual']*pow(z,-1,P)%P
            assert z*k%P==a['residual']
            out.update(unit80=R79*z%P,coefficient=k,natural_append_sign=1)
        else:
            out['whole_left0_block_modular_zero']=True
    except ERRORS as exc:
        out['blocker']=dict(stage=stage,detail=repr(exc))
    save()


if __name__=='__main__':
    main()
