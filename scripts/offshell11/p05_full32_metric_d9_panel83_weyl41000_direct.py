#!/usr/bin/env python3
"""Read the two direct Weyl top folds, then only the necessary lower combination."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,B,N,P,Q,J,B8,Dual,WeylFrame,weyl,restore,H,measure,fold,compress,inputs,load,ERRORS)
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_d9_panel83_weyl_scalar_preflight import FROZEN
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose
from p05_full32_metric_b8_traceless_weyl import LiteralWeyl
from p05_full32_metric_d9_schur_continuation import mix

PARENT='1c9a845ab84310709d78d245b09fc0d41d4520fc890e86e2480f49cfbf289811'
IDS=[('weyl','41000',0,j) for j in range(2)]


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    start=monotonic()
    p=d9('panel83_grouped_cache_audit')
    assert sha(p)==PARENT
    a=A.load(p)
    info=a['direct_weyl_next']
    assert info['ids']==json.loads(json.dumps(IDS))
    upper=np.array(info['weighted_upper_rows'],dtype=np.int64)
    b=A.load(FROZEN.with_suffix('.json'))
    ell=np.array(b['functional'],dtype=np.int64)
    _,_,_,W,r,raw,piv,_,K,_=load()
    assert not (ell@K%P).any() and (r[2]-np.array(b['elimination_coefficients'])@r[:2])%P==34630
    fp=DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json'
    assert sha(fp)==info['top_chart_ref']
    top=A.load(fp)
    U=np.array(top['genuine_chart_square_in_natural_row_order'],dtype=np.int64)
    ids0=list(map(tuple,top['selected_genuine_id_certificate']['selected_genuine_ids']))
    j=ids0.index(tuple(info['remaining_uncached_pivot']))
    assert J.determinant(U,P)==8949
    assert np.array_equal(upper@U%P,np.stack((np.eye(42,dtype=np.int64)[j],info['known_top_lower_functionals'])))
    words,_=inputs()
    us=np.flatnonzero(ell)
    wl=[words[42+i] for i in us]
    out=dict(schema='p05-d9-panel83-direct-weyl41000-v1',parent=PARENT,old_unit=62750,target=34630,prime=P,
        cap=Q.CAP,ids=IDS,top_weights=upper.tolist(),lower_weights=ell.tolist(),
        missing_old_pivot=ids0[j],no_old_top_or_source_or_highest_solve=True,upper=[],lower=[])
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    save()
    stage='binding archive'
    try:
        f=WeylFrame()
        vr,nu,old=restore(f)
        f0,lo,_,proof=Dual(wl,ell[us][None,:],lambda _:None,check_left=False).reader.high(
            'symmetric_traceless','41000')
        assert f0.F.up==f.F.up and f0.F.down==f.F.down and proof['E']==old['reused_left_highest']
        seed=lo[0]
        out.update(native_right_norms=nu,left_highest=proof['E'],highest_system=old['right_highest'])
        for rt in (*Q.B.ROOTS[1:],*(-z for z in Q.B.ROOTS[1:])):
            s={}
            for k,c in f.polar.items():
                for a0,v in f.vec_terms[rt][k].items():Q.B.push(s,a0,c*v)
            assert not s
        stage='two weighted new upper packet rows only'
        chart=DOC/'p05_full32_metric_top_chart-20261203.json'
        rows=A.load(chart)['chart_rows']
        pk,n=LiteralWeyl(f).packets(rows,sorted(set(np.nonzero(upper)[1])))
        v,src=compress(fold(pk,upper[0],0)+fold(pk,upper[1],1),H,emit=True,nrows=2,work_cap=Q.CAP)
        t=[(0,w,w,dict(q),{},()) for w,q,e in src]
        plan=Q.FactoredPlan(f,H,{z[2] for z in t})
        prep=sum(v['arithmetic_work'])
        used=prep
        out.update(upper_plan=dict(chart=sha(chart),literal_inverse_packet_checks=n,preparation=prep,
            upper_packet_hash=v['compressed_packet_digest'],nodes=len(plan.path),chart_top_read_rows=2,
            both_weights_one_packet_compression=True,arrows='direct B8 curvature polarization'))
        save()
        for k,(u,norm) in enumerate(zip(vr,nu,strict=True)):
            stage=f'new upper copy {k}: sparse shared right'
            R,p0=B.factored_read_right(f,plan,u,t,Q.CAP-used,weyl_form=weyl)
            assert p0['full_highest_norm']==norm
            used+=p0['moves']
            a0=dict(id=IDS[k],right=p0,reads=[],cost_after_right=used)
            out['upper'].append(a0)
            save()
            stage=f'new upper copy {k}: literal adjoint left folds'
            for i in range(2):
                e=[(0,w,w,{},dict(ee[i]),()) for w,q,ee in src]
                r0={j:{p:v for p,v in b.items() if e[p][4]} for j,b in R.items()}
                r0={j:b for j,b in r0.items() if b}
                c,l=left_transpose(f,plan,[seed],e,r0,Q.CAP-used)
                used+=l['moves']
                assert used<=Q.CAP
                a0['reads'].append(dict(fold=i,value=c[0],proof=l))
                save()
                if c[0] and 'upper_literal_control' not in out:
                    stage='forward upper check on one nonzero fold'
                    v0,p1=B.C.compact_columns(f,plan,seed,e,[r0],1,Q.CAP-used)
                    used+=p1['moves']+p1['dot_terms']
                    assert used<=Q.CAP and v0==[c]
                    out['upper_literal_control']=dict(id=IDS[k],fold=i,value=c[0],forward=p1,backward=l)
                    save()
            a0['charged_at_end']=used
        out['upper_charged']=used
        alpha=[v['reads'][0]['value'] for v in out['upper']]
        beta=[v['reads'][1]['value'] for v in out['upper']]
        out.update(alpha=alpha,beta=beta)
        need=([(0,1)] if not alpha[1] and alpha[0] else
              [(1,0)] if alpha[1] and not alpha[0] else
              [(alpha[1],-alpha[0]%P)] if all(alpha) else [(1,0),(0,1)])
        assert all(sum(x*y for x,y in zip(alpha,a))%P==0 for a in need)
        save()
        stage='only slope-annihilating new direct lower fold'
        p1=N.E.packets(f,wl)
        assert len(p1)==info['literal_direct_packets']
        for i,c0 in enumerate(need):
            a0=dict(original_column_coefficients=c0,
                    divided_native_copy_coefficients=[c*pow(n,-1,P)%P for c,n in zip(c0,nu,strict=True)],
                    cached_top_subtraction=sum(c*b for c,b in zip(c0,beta,strict=True))%P,
                    missing_top_coefficient=sum(c*a for c,a in zip(c0,alpha,strict=True))%P)
            out['lower'].append(a0)
            u=mix(vr,a0['divided_native_copy_coefficients'])
            assert u and a0['missing_top_coefficient']==0
            # The pairing is linear in this vector.  Its coefficients
            # already include the two native norm divisions.
            measure(f,p1,ell[us],H,seed,[u],[1],[tuple(c0)],a0,save,
                    x.out.with_name(x.out.stem+f'-lower{i}-dots.json'))
            if 'values' not in a0:break
            s=a0['values'][0]
            z=(s-a0['cached_top_subtraction'])%P
            a0.update(direct_raw=s,z=z)
            if z:
                c=34630*pow(z,-1,P)%P
                assert c*z%P==34630
                out['unit84']=dict(determinant=62750*z%P,z=z,coefficient=c,
                    ids=IDS,original_column_coefficients=c0,literal_full_carry_verified=False)
                break
        save()
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
        save()


if __name__=='__main__':
    main()
