#!/usr/bin/env python3
"""Read the complete first Schur functional on distinct genuine Weyl directions."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,B,N,P,Q,J,B8,Dual,WeylFrame,weyl,restore,H,measure,fold,compress,graph,inputs,ERRORS)
from p05_full32_metric_d9_panel83_weyl_scalar_preflight import FROZEN,native
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_b8_traceless_weyl import LiteralWeyl

PARENT='f18d071c2408043fa8f5703b1eb1097daed12e759fd801ac57fadcc3fa2e852d'
D0=('weyl','41000',0,0)
D1=('weyl','41000',0,1)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    t0=monotonic()
    p=d9('panel84_87_gauge_cache_audit')
    assert sha(p)==PARENT
    chk=A.load(p)
    q=A.load(x.carry)
    b=d9('panel84_87_grouped_resume')
    a=A.load(b)
    assert a['carry']==sha(x.carry)
    assert q['natural_unit84']==52470 and q['wave_substitution_exact_mod_prime']
    assert a['old_all_84_columns_on_new_rows_verified']
    words,y=inputs()
    assert q['verified_product']==y[:84].tolist()
    assert (y[84],a['old_witness_values'][0],a['projected_target'][0])==(0,26563,38958)
    lay=np.array(a['prefix_eliminator'],dtype=np.int64)
    W=np.column_stack((-lay,np.eye(4,dtype=np.int64)))%P
    K=np.vstack((q['corrected_kernel'],a['old_kernel_cross']))
    assert not (W@K%P).any()
    tops=list(map(tuple,q['top_ids']))
    U=np.array(q['top_matrix'],dtype=np.int64)
    assert J.determinant(U,P)==8949
    ui=Q.T.inverse(U)
    raw={tuple(k):v[:] for k,v in q['raw_cache']}
    for k,v in a['rows84_87_cache']:raw[tuple(k)].extend(v)
    R=np.array([raw[k] for k in tops],dtype=np.int64).T
    C=W@R@ui%P
    assert np.array_equal(C@U%P,W@R%P)
    vt=U@np.array(q['top_tau_new_direct'])%P
    A1=W@np.array(raw[D1])%P
    assert np.array_equal(A1,C@vt%P)
    path=d9('panel83_weyl41000_direct')
    parent=A.load(path)
    V=np.array(parent['top_weights'],dtype=np.int64)
    assert V.shape==(2,42)
    ix=sorted(Q.B.minor(V)['cols'])
    assert len(ix)==2
    a0=np.column_stack((parent['alpha'],parent['beta']))
    assert np.array_equal(V@vt%P,a0[1])
    dc=C[:,ix]@Q.T.inverse(V[:,ix])%P
    cc=(C-dc@V)%P
    assert not cc[:,ix].any()
    s0=cc@vt%P
    assert np.array_equal((A1-s0)%P,dc@a0[1]%P)
    out=dict(schema='p05-d9-row84-folded-genuine-weyl-v1',parent=PARENT,carry=sha(x.carry),cross=sha(b),
             natural_unit84=52470,rho84=38958,prime=P,cap=Q.CAP,first_lower_weights=W[0].tolist(),
             first_upper_subtraction=C[0].tolist(),prior_top_fold_refs=sha(path),stages=[],
             control_cached_selected_copy=dict(id=D1,raw_lower=int(A1[0]),full_top_subtract=int(C[0]@vt%P),
                     reuse_coefficients=dc[0].tolist(),new_top_remainder=int(s0[0]),
                     expected_shared_adjoint_read=int((A1[0]-s0[0])%P)),
             no_old_cross_source_or_capped_route_replay=True)
    def save():
        out.update(seconds=monotonic()-t0,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    save()
    stage='bind common direct sources'
    try:
        f=WeylFrame()
        wr=list(range(42,88))
        us=np.flatnonzero(W[0])
        wl=[words[42+i] for i in us]
        rd=Dual(wl,W[0,us][None,:],lambda _:None,check_left=False).reader
        cp=DOC/'p05_full32_metric_top_chart-20261203.json'
        chart=A.load(cp)['chart_rows']
        rr=N.E.packets(f,wl)
        tw=LiteralWeyl(f)
        vr,nu,p0=restore(f)
        tf,e,_,n=rd.high('symmetric_traceless','41000')
        assert tf.F.up==f.F.up and n['E']==p0['reused_left_highest']
        out['top_chart']=sha(cp)
        def do(h,seed,right,norm,ids,c,label,known):
            sm=np.flatnonzero(c)
            ss,t=tw.packets(chart,sm)
            signs=(-c)%P
            pp=fold(rr,W[0,us],0)+fold(ss,signs,0)
            z,src=compress(pp,h,emit=True,nrows=1,work_cap=Q.CAP)
            pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
            plan=Q.FactoredPlan(f,h,{r[2] for r in pk})
            gg=graph(plan,pk)
            aa={}
            oo=dict(ids=ids,type=label,upper_subtraction=c.tolist(),known_upper_offsets=known,
                    axes=aa,new_upper_coordinate_support=sm.tolist(),inverse_upper_packet_controls=t,
                    prep=sum(z['arithmetic_work']),compressed_packets=len(pk),graph_nodes=len(gg[1]))
            out['stages'].append(oo)
            save()
            measure(f,pp,[1],h,seed,right,norm,ids,aa,save,
                    x.out.with_name(x.out.stem+f'-{label}-dots.json'),prepared=(z,pk,plan,gg))
            if 'values' not in aa:return None
            z0=[(v-k)%P for v,k in zip(aa['values'],known,strict=True)]
            oo['corrected_row84']=z0
            save()
            return z0
        stage='direct 41000 one adjoint plus cached nonzero control'
        ans=do(H,e[0],vr,nu,[D0,D1],cc[0],'41000',[(int(dc[0]@x)%P) for x in a0])
        if ans is None:return
        assert ans[1]==0
        assert (out['stages'][0]['axes']['values'][1]==out['control_cached_selected_copy']['expected_shared_adjoint_read'])
        out['cached_selected_control_matched']=True
        save()
        if ans[0]:
            use=(D0,ans[0])
        else:
            # This is direct 42000 on a new functional, not the capped
            # full-quadric row-83 route. Reuse only its exact native basis.
            stage='distinct direct 42000 on the fused Schur functional'
            other=A.load(FROZEN.with_suffix('.json'))
            v0=native(f,other)
            norms=other['norms']
            th,le,_,nn=rd.high('symmetric_traceless','42000')
            assert th.F.up==f.F.up and nn['E']==other['left']['reused']
            ids=[('weyl','42000',0,j) for j in range(2)]
            zz=do((4,2,0,0,0),le[0],v0,norms,ids,C[0],'42000',[0,0])
            if zz is None:return
            use=next(((i,z) for i,z in zip(ids,zz,strict=True) if z),None)
        if use:
            k,z=use
            cf=38958*pow(z,-1,P)%P
            assert cf*z%P==38958
            out['first_gain']=dict(id=k,schur_value=z,provisional_natural85_unit=52470*z%P,
                                   row84_coefficient=cf,verified_extended_prefix=False)
        else:
            out['covered_zero_ids']=[D0,('weyl','42000',0,0),('weyl','42000',0,1)]
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    save()


if __name__=='__main__':
    main()
