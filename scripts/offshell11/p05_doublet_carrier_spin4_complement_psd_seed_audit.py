"""Independent literal and integer audit of the supplied PSD rank-two seed."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_returns import da,read
from p05_doublet_carrier_spin4_complement_rank22_transfer import high_type
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def lower(z):
    return max(abs(F(str(z.x))),abs(F(str(z.y))))


def upper(z):
    return abs(F(str(z.x)))+abs(F(str(z.y)))


def add(D,k,v):
    val=D.get(k,0)+v
    if val:D[k]=val
    elif k in D:del D[k]


def finish(D):
    return {k:s.expand(value) for k,value in D.items() if s.expand(value)}


def verify_linear(row,inv,K,allowed,Fused,T):
    S=dm(row)
    assert S.inv()==dm(inv)
    lit=finish(allowed)
    alt={}
    for weight,m in zip((4,2,4),K):
        for (i,a),x in m.todok().items():
            for (j,b),y in m.todok().items():
                add(alt,(i,j,a,b),-weight*x*s.conjugate(y))
    alt=finish(alt)
    assert lit==alt
    d=dm(s.diag(*([s.Rational(1,4)]*2+[s.Rational(1,2)]*2+[s.Rational(1,4)]*2)))
    U=dm(T)*Fused
    V=[dm(f)*U for f in K];V=V[0].hstack(*V[1:])
    C=d-da(V)*S.inv()*V
    W=U*da(U)
    M={}
    ww=W.to_dok()
    for (i,j,a,b),v in lit.items():
        if (a,b) in ww:add(M,(i,j),W.domain.from_sympy(v)*ww[a,b])
    from sympy.polys.matrices import DomainMatrix
    actual=S+DomainMatrix.from_dok(M,S.shape,S.domain)
    assert actual==S-V*d.inv()*da(V)
    # Restrict the map to arbitrary 12x12 coefficient matrix before the row swap.
    pool={i:j for (i,j),e in T.todok().items() if e==1}
    assert len(pool)==16
    factored={}
    for (i,j,a,b),v in lit.items():
        if a in pool and b in pool:add(factored,(i,j,pool[a],pool[b]),v)
    return actual,C,finish(factored),len(lit)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--seed',required=True);ap.add_argument('--out',required=True)
    a=ap.parse_args()
    raw=Path(a.seed).read_bytes();z=json.loads(raw,parse_float=F)
    assert z['js']==[1,1] and z['ep']==1 and len(z['x'])==60 and len(set(z['cols']))==36
    x=z['x']
    r,h=read('p05_doublet_carrier_spin4_complement_rank2_h33-20261202.json',
              '27b7c483fa22607f880dd2b34eefa0ec9a1345c698011fd2b2f66a2e2de5b102')
    rr,hh=read('p05_doublet_carrier_spin4_complement_rank2_h33_matrix-20261202.json',r['witness_matrix_sha256'])
    tr,ht=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',
               r['source_transfer_receipt_sha256'])
    mat,hm=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',tr['witness_matrix_sha256'])
    T=s.SparseMatrix(20,12,{(2+i,i%12):1 for i in range(16)})
    tau=array(dict(shape=(20,20),entries=rr['input_flavor_swap']))
    assert tau*T==T and dm(T).rank()==12
    F0=dm(s.SparseMatrix(12,2,{divmod(i,2):s.Rational(x[i])+s.I*s.Rational(x[24+i]) for i in range(24)}))
    z0=dm(s.SparseMatrix(6,1,{(i,0):s.Rational(x[48+i])+s.I*s.Rational(x[54+i]) for i in range(6)}))
    target=z0*da(z0)
    channel_perm=dm(s.SparseMatrix(6,6,{(i,j):(-1 if i in (2,3) else 1) for i,j in enumerate((4,5,2,3,0,1))}))
    det=[]
    for k,ty in enumerate(('1,3','3,1')):
        ba=mat['blocks'][ty];sec=tr['isotypes'][ty];n=sec['adapted_size']
        minor=next(t['fixed_minor'] for t in sec['nonzero_branch_fixed_minors']
                   if t['allowed_nonzero_types']==['24','42'])
        ix=minor['rows']; iy=minor['columns']; assert ix==iy and len(ix)==14
        ii={j:i for i,j in enumerate(ix)}
        S=array(dict(shape=(n,n),entries=ba['base'])).extract(ix,iy)
        assert S==array(dict(shape=(14,14),entries=rr['exact_base_S0'][k]))
        P={}
        for ij,c,z1 in ba['transfer']:
            i,j=divmod(ij,n)
            if i not in ii or j not in ii:continue
            c=mat['selected_high_rows'][c]
            assert high_type(c) not in ('24','42')
            if c<296:continue
            w1,w2=divmod(c-296,20);P[ii[i],ii[j],w1,w2]=s.sympify(z1)
        K=[array(dict(shape=(14,20),entries=e)) for e in rr['kraus_14x20'][k]]
        B,C,lin,nz=verify_linear(S,array(dict(shape=(14,14),entries=rr['exact_inverse_S0'][k])),
                                 K,P,F0,T)
        residual=C-(target if k==0 else da(channel_perm)*target*channel_perm)
        zbound=max((upper(v) for v in residual.to_dok().values()),default=F(0))
        assert zbound<F(1,10**11),(k,float(zbound))
        det.append((S,B,lin,nz,zbound))
    perm=list(range(4,8))+list(range(4))+list(range(8,14))
    assert det[1][0]==det[0][0].extract(perm,perm)
    assert det[1][1]==det[0][1].extract(perm,perm)
    assert det[1][2]=={(i,j,a,b):v for (k,l,a,b),v in det[0][2].items() for i,j in [(perm[k],perm[l])]}
    # Exact nonvanishing estimates apply throughout a radius-1e-8 real box.
    rs=F(1,10**8)
    bound=F(0);minor=None
    for i,j in combinations(range(12),2):
        X=F0.extract([i,j],[0,1])
        e=2*rs*sum(upper(y) for y in X.to_dok().values())+8*rs**2
        d=lower(X.det())-e
        if d>bound:bound=d;minor=[i,j]
    assert minor is not None and bound>0
    vz=max(lower(v) for v in z0.to_dok().values())-rs
    assert vz>0
    signed,hs=read('p05_doublet_carrier_spin4_complement_signed_joint-20261202.json',r['source_signed_allocations_sha256'])
    a0,_=read('p05_doublet_carrier_spin4_complement_signed_joint_allocations-20261202.json',signed['filtered_allocations_sha256'])
    z0=a0['rosters'][0]
    ia=[v for v,pl,nl in z0['allocations_with_min_H33_indices'] if pl<=2<=v[5] and nl==0 and
        all(v[j]==4 and z0['roster_multiplicities'][j]-v[j]==5 for j in (1,4))]
    assert len(ia)==1728
    record=dict(schema='p05-six-c0-PSD-rank2-literal-seed-audit-v1',
      source_seed_sha256=sha256(raw).hexdigest(),source_reduction_receipt_sha256=h,
      source_reduction_matrix_sha256=hh,source_transfer_receipt_sha256=ht,source_transfer_matrix_sha256=hm,
      source_signed_receipt_sha256=hs,rationalized_seed_core_residual_upper_bound=[str(t[4]) for t in det],
      exact_linear_nonzero_coefficients_per_literal_detector=[t[3] for t in det],
      exact_plus_restricted_transfer_swap=True,right_core_z_encoding='reverse channel positions 0 and 2, negate channel 1',nonvanishing_radius=str(rs),
      U_minor_rows=minor,U_minor_abs_lower_bound=str(bound),z_component_abs_lower_bound=str(vz),
      H33_inertia_if_root=[2,0,18],core_inertia_if_root=[1,0,5],
      exact_detector_inertia_if_root=[4,5,5],exact_detector_ranks_if_root=[9,9],
      compatible_shared_allocation_count=len(ia),one_compatible_positive_allocation=ia[0],
      exact_root_certified_by_this_audit=False,
      scope='independent literal and allocation audit of supplied seed; ranks conditional on separate existence proof; no new search or full tensor claim')
    with open(a.out,'w') as f:json.dump(record,f,indent=2);f.write('\n')


if __name__=='__main__':main()
