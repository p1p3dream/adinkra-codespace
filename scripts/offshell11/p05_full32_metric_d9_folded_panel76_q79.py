#!/usr/bin/env python3
"""Read one costed q79 representative and recover the natural triple."""
from argparse import ArgumentParser
from itertools import combinations
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_folded_panel76_left1 import (
    A,B,N,P,Q,ERRORS,inputs,F,Budget,graph,build_masks,literal_check,
    make_seeds,right_reverse,projection_form,fixed,M,FIRST,J,Dual)
from p05_full32_metric_d9_fused_left0_31110 import fused
from p05_full32_metric_d9_momentum_orbit_schur import fold
from p05_full32_metric_d9_shared_q_cross_preflight import compress
from p05_full32_metric_b8_traceless_block import weight_multiplicity

PRE='a3c3037e82280485ba1c95941c802fc5d9be6e7b21745f06e43022ad1c00f02a'
AUD='ba2cb1f3d28e8abade0286e98fe631cffb811b3c8ce01e8a3ea1af5f73af5aa5'
INV=51780
C3=np.array([-43368,-12680,1],dtype=np.int64)


def choose_axis(q,w,pp,h,cc):
    # All support-changing offsets lie on the finite arrangement of
    # affine vanishing lines. Nonnegative weighted cost attains a
    # minimum at the origin, one line witness, or a crossing of two
    # nonparallel lines. Cost is a packet-size proxy, not a cap proof.
    p=len(q)
    cost=np.zeros(p,dtype=np.int64)
    mt={}
    for i,_,k,f,e,_ in pp:
        cc.meter('axis_score_packet_records',1)
        if k not in mt:mt[k]=weight_multiplicity(h,k)
        cost[i]+=mt[k]*(len(f)+len(e))
    cand={(0,0)}
    nn=[j for j in range(p) if w[:,j].any()]
    for j in nn:
        cc.meter('axis_affine_line_probes',1)
        i=0 if w[0,j] else 1
        z=[0,0];z[i]=(-int(q[j])*pow(int(w[i,j]),-1,P))%P
        cand.add(tuple(z))
    for j,k in combinations(nn,2):
        cc.meter('axis_line_pair_probes',1)
        a,b=map(int,w[:,j]);c,d=map(int,w[:,k])
        z=(a*d-b*c)%P
        if z:
            u=int(q[j]);v=int(q[k]);i=pow(z,-1,P)
            cand.add(((-u*d+v*b)*i%P,(c*u-a*v)*i%P))
    def score(v):
        c=(q+np.asarray(v,dtype=np.int64)@w)%P
        cc.meter('axis_score_columns',p)
        ix=np.flatnonzero(c)
        return int(cost[ix].sum()),len(ix),sum(bool(a) for a in v),v
    rows=sorted(map(score,cand))
    c,n,_,a=rows[0]
    plain=int(cost[np.flatnonzero(q)].sum())
    return a,dict(candidates=len(rows),weight_costs=cost.tolist(),plain_cost=plain,
                  selected_cost=c,selected_support=n,best_alternatives=rows[:4],
                  measured_cost_not_solver_bound=True)


def analyze(H,Y):
    known=[76,78,79]
    rr=Q.B.minor(H)
    rank=rr['rank']
    ar=Q.B.minor(np.column_stack((H,Y)))['rank']
    assert rank>=2
    # Earliest natural combination, deterministic raw copy order.
    choose=None
    for I in combinations(range(3),rank):
        for K in combinations(range(3),rank):
            mm=H[np.ix_(I,K)]
            v=J.determinant(mm,P)
            if v:
                choose=(list(I),list(K),v)
                break
        if choose is not None:break
    I,K,z=choose
    rr=[known[i] for i in I]
    G=H[np.ix_(I,K)]
    c=Q.T.inverse(G)@Y[I]%P
    return dict(rank=rank,modular_augmented_rank=ar,selected_natural_rows=rr,selected_raw_rights=[1+j for j in K],
                unit_natural=57032*z%P,minor=G.tolist(),minor_det=z,natural_row_sort_sign=1,
                coefficients=c.tolist(),residual=((Y-H[:,K]@c)%P).tolist(),
                exact_rows=[*range(76),*rr])


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    d=Q.DOC/'p05_full32_metric_d9_genuine_folded_panel76_left1-20261203'
    paths=[d.with_name(d.name+'-ledger.json'),d.with_suffix('.json')]
    assert list(map(N.W.digest,paths))==[PRE,AUD]
    old,cert=map(A.load,paths)
    b,ab,carry,seed=fixed()
    assert cert['transformed_unit']==7735
    A1,B1=np.asarray(cert['projected_residues'],dtype=np.int64)
    assert ((np.vstack((A1,B1))@C3)%P==0).all()
    assert (37674-8597)*INV%P==1
    W=np.column_stack((-np.asarray(b['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    Z=M@W%P
    assert np.array_equal(Z[2],W[3])
    assert (np.asarray(cert['transformed_target'],dtype=np.int64)==[52836,26114]).all()
    use=np.flatnonzero(np.any(Z[:3],axis=0))
    words,_=inputs()
    lut=[words[42+i] for i in use]
    d=Dual(lut,Z[:3,use],lambda _:None,check_left=False)
    f,lo,hi,n=d.reader.high(*FIRST[:2])
    assert sha256(json.dumps(sorted(lo[1].items()),separators=(',',':')).encode()).hexdigest()==seed['fixed_seed']['literal_sparse_sha256']
    out=dict(schema='p05-d9-folded-panel76-q79-v1',parent=PRE,retained76=57032,retained_transformed_unit=7735,
             prime=P,fixed_left=1,old_projection=[A1.tolist(),B1.tolist()],
             conditioned_column_combination=C3.tolist(),fused_progress={},
             no_A_B_or_old47_replay=True,one_bounded_q79_route=True)
    cc=Budget(0)
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   charged=cc.used,meter=cc.note())
        z=a.out.with_suffix('.tmp');z.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        z.replace(a.out)
    save()
    try:
        lit=Q.packets(f,True,lut)+Q.packets(f,False,lut)
        gh=(3,1,1,1,0)
        (u,v),prof=choose_axis(Z[2,use],Z[:2,use],lit,gh,cc)
        sw=(Z[2]+u*Z[0]+v*Z[1])%P
        out.update(costed_affine_axis=dict(q79_coeff=1,A_coeff=u,B_coeff=v,profile=prof,
                                          literal_functional=sw.tolist()))
        raw={tuple(k):x for k,x in b['raw_cache']}
        assert sw@raw[FIRST]%P==0
        sq,src=compress(fold(lit,sw[use],0),gh,emit=True,nrows=1)
        cc.meter('chosen_axis_polynomial_compression',sum(sq['arithmetic_work']))
        pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
        out['packet_compression']=sq
        plan=Q.FactoredPlan(f,gh,{u[2] for u in pk})
        rg=graph(plan,pk)
        masks,mid,md=build_masks(f,plan,pk,rg,cc,{})
        out.update(memoized_masks=md,moves_before_fused=cc.used)
        save()
        z,ns=fused(f,plan,pk,lo[1],rg,masks,mid,cc,out['fused_progress'])
        del masks,mid
        dots=a.out.with_name(a.out.stem+'-dots.json')
        dots.write_text(json.dumps(dict(q79_affine_pre_normalization=[(i,j,x) for (i,j),x in sorted(z.items())]),
                                   sort_keys=True)+'\n')
        out['dot_digest']=N.W.digest(dots)
        save()
        chk=literal_check(f,plan,pk,lo[1],rg[0],z,[i for i in ns if plan.path[i][1]>=0],cc)
        assert chk.get('compared_nonzero') and chk['root_path']
        out['literal_check']=chk
        rs,rd=make_seeds(f,plan,rg[0],z,pk,Q.CAP-cc.used)
        cc.meter('right_seed_assembly',rd['moves'])
        ret,rp=right_reverse(f,plan,rs,cc)
        out.update(right_seeds=rd,right=rp,abstract_gram_work=plan.work)
        vals=[]
        norm=n['copy_normalization']['unit_norms']
        assert norm==[13051,37000,47986,50510]
        for j,h in enumerate(hi):
            l=B.S.weyl(f,h)
            cc.meter('literal_native_right_norm_entries',len(l))
            assert projection_form(f,h,l)==norm[j]
            cc.meter('native_right_projection_terms',len(h))
            t=sum(v*ret.get(k,0) for k,v in h.items())*pow(norm[j],-1,P)%P
            vals.append(t)
        assert vals[0]==0
        v79=(np.asarray(vals[1:],dtype=np.int64)-u*A1-v*B1)%P
        v78=(B1-A1-52752*v79)*INV%P
        v76=(A1-8597*v78)%P
        N0=np.vstack((v76,v78,v79))
        det=J.determinant(N0,P)
        c=int(v79@C3%P)
        assert det==50670*INV*c%P
        y=np.asarray(b['residual_after_old_witness'],dtype=np.int64)[[0,2,3]]
        z=analyze(N0,y)
        out.update(right0_control=0,affine_axis_raw_values=vals,right_ids=[(F,'31110',1,j,'full') for j in (1,2,3)],
                   natural_rows=[76,78,79],natural_values=N0.tolist(),third_column_q79=c,
                   natural_triple_det=det,natural_triple_screen=z)
        if not det:
            out['remaining_column_kernel']=C3.tolist()
        else:
            out['only_missing_natural_row_in_four_panel']=77
        # The q77 exterior dots were not on this fused axis. A second
        # fused exterior/adjoint route would require another stage; reserve
        # and report the actual remaining budget rather than reset it.
        out['q77_not_measured']=True
        out['remaining_original_cap']=Q.CAP-cc.used
        out['earlier_two_axis_preparation_reference']=min(5537818,cc.used)
    except ERRORS as e:
        out['blocker']=repr(e)
    save()


if __name__=='__main__':
    main()
