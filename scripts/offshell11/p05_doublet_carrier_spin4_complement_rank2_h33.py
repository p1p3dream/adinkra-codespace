"""Exact joint Schur system and structural exclusions for the c=0 rank-two H33 gate."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json

from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_complement_gram import entries
from p05_doublet_carrier_spin4_complement_rank22_transfer import high_type
from p05_doublet_carrier_spin4_complement_rank4 import obj_m
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_doublet_gauge_spin32 import eye,s
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_six_silent_one_form_exact import dm

TESTS=('1,3','3,1')
WCH=('A','B','C','D')
SSI=(2,0)
WIDTH=20


def detector(ty,r,w):
    sec=r['isotypes'][ty];n=sec['adapted_size']
    f=next(b['fixed_minor'] for b in sec['nonzero_branch_fixed_minors']
           if b['allowed_nonzero_types']==['24','42'])
    ii=f['rows'];assert ii==f['columns'] and len(ii)==14
    idx={j:i for i,j in enumerate(ii)}
    data=w['blocks'][ty]
    S=dm(array(dict(shape=(n,n),entries=data['base']))).extract(ii,ii)
    assert S==da(S) and S.det()
    assert inertia(S)['inertia']==[9,5,0]
    R={}
    for h,k,t in data['transfer']:
        i,j=divmod(h,n)
        if i not in idx or j not in idx:continue
        k=w['selected_high_rows'][k]
        g=high_type(k)
        assert g not in ('24','42')
        if g!='33':continue
        a,b=divmod(k-296,20)
        R[idx[i]*20+a,idx[j]*20+b]=-s.sympify(t)
    Ch0=dm(s.SparseMatrix(280,280,R));Ch=Ch0
    assert Ch==da(Ch)
    cols=[];weights=[];piv=[]
    for _ in range(3):
        x=min(i for (i,j),z in Ch.to_dok().items() if i==j)
        t=Ch.to_dok()[x,x];assert t.x>0 and not t.y
        w=Ch.extract(list(range(280)),[x]).scalarmul(Ch.domain.one/t)
        Ch=Ch-(w*da(w)).scalarmul(t)
        vals={divmod(u,20):z for (u,_),z in w.to_dok().items()}
        cols.append(obj_m(14,20,vals,Ch.domain));weights.append(t);piv.append(x)
    assert Ch.is_zero_matrix
    assert not any(i in (0,1,18,19) for F in cols for _,i in F.to_dok())
    used=sorted({i for F in cols for _,i in F.to_dok()})
    assert used==list(range(2,18))
    return S,cols,weights,Ch0,piv


def Iperm(i,d,sgs=None):
    return dm(s.SparseMatrix(d,d,{(u,v):1 if sgs is None else sgs[u] for u,v in enumerate(i)}))


def shape_check(K):
    # CG flavor action is scalar identity into each four-coordinate row group
    # and scalar first-two projection into the last row group.
    A=dm(eye(4));R=dm(eye(4)[:2,:])
    ans=[]
    for F in K:
        ts=[]
        for off,n,B in [(0,4,A),(4,4,A),(8,4,A),(12,2,R)]:
            ls=[]
            for a in range(4):
                X=F.extract(list(range(off,off+n)),list(range(2+4*a,6+4*a)))
                val=X.to_dok().get((0,0),X.domain.zero)
                assert X==B.scalarmul(val)
                ls.append(str(X.domain.to_sympy(val)))
            ts.append(ls)
        ans.append(ts)
    return ans


def factor_data(S,K,weights):
    T=S.inv()
    checks=[]
    for a,F in enumerate(K):
        for b,E in enumerate(K):
            M=da(F)*T*E
            checks.append(dict(detector_channel_pair=[a,b],shape=list(M.shape),entries=entries(M)))
    return checks


def exact_scoped(S,K,weights):
    # T-odd support: U=[A,0,0,-A] in the four copy slots.
    n=K[0].domain
    W=zeros(20,4).to_dok()
    for i in range(4):
        W[2+i,i]=n.one;W[14+i,i]=-n.one
    W=obj_m(20,4,W,n)
    U0,U1,U2=[F*W for F in K]
    Z=dm(eye(4));R=dm(eye(4)[:2,:])
    RR=R.scalarmul(n.from_sympy(s.I))
    assert [n.to_sympy(w) for w in weights]==[4,2,4]
    assert U0==zeros(8,4).vstack(Z,RR)
    assert U1==(-Z).vstack(-Z,zeros(6,4))
    assert U2==zeros(8,4).vstack(-Z,RR)
    a=list(range(8));b=list(range(8,14))
    assert S.extract(a,b).is_zero_matrix and S.extract(b,a).is_zero_matrix
    Si=S.extract(a,a).inv();Bi=S.extract(b,b).inv()
    T=(da(Z.vstack(Z))*Si*Z.vstack(Z)).scalarmul(n.from_sympy(s.Rational(1,4)))
    Bmm=Bi.extract(list(range(4)),list(range(4)))
    Bee=Bi.extract([4,5],[4,5])
    Bme=Bi.extract(list(range(4)),[4,5])
    assert inertia(Bee)['inertia']==[2,0,0]
    L=da(Bme).nullspace(divide_last=True).transpose()
    rL=R*L
    assert L.shape==(4,2) and rL.rank()==2
    X=da(L)*Bmm*L
    Y=da(rL)*Bee*rL
    assert inertia(X)['inertia']==[1,1,0] and inertia(Y)['inertia']==[2,0,0]
    D1=T-Bmm;D2=T-da(RR)*Bee*RR
    D3=-Bme*RR
    D=D1.hstack(D3).vstack(da(D3).hstack(D2))
    ii=inertia(D)
    assert ii['inertia']==[5,3,0]
    return dict(top_8_inertia=inertia(S.extract(a,a))['inertia'],
                bottom_6_inertia=inertia(S.extract(b,b))['inertia'],
                special_Bee_inertia=[2,0,0],cross_kernel_L=entries(L),
                cross_kernel_rank_after_special_projection=2,
                bottom_nullity_four_impossible_by_diagonal_mismatch=dict(mid=inertia(X)['inertia'],extra=inertia(Y)['inertia']),
                compressed_bottom_ambient_inertia_after_top_core_zero=ii['inertia'],bottom_ambient_entries=entries(D),
                conclusion='rank-two H on the minus eigenspace of the flavor swap must be positive definite on its image, or either tensor detector exceeds cap nine')


def feasible_signatures(spec):
    alloc=spec['rosters'][0];m=alloc['roster_multiplicities']
    report=[]
    for p,n in [(0,2),(1,1),(2,0)]:
        counters=Counter();examples={}
        for v,pl,nl in alloc['allocations_with_min_H33_indices']:
            neg=[b-a for a,b in zip(v,m)]
            if not(pl<=p<=v[5] and nl<=n<=neg[5]):continue
            good=[]
            for a,b in [(0,0),(1,0),(0,1)]:
                sp,sn=9+a-3*p,5+b-3*n
                if min(sp,sn)<0:continue
                if all(sp<=v[i] and sn<=neg[i] for i in (1,4)):
                    good.append((a,b))
            if not good:continue
            for css in product(good,repeat=2):counters[css]+=1;examples.setdefault(css,v)
        report.append(dict(H33_inertia=[p,n],compatible_core_sign_pairs=[
            dict(core1=list(a),core2=list(b),allocation_count=v,example_complement=examples[a,b])
            for (a,b),v in sorted(counters.items())]))
    assert all(x['compatible_core_sign_pairs'] for x in report)
    return report


def main():
    pp=argparse.ArgumentParser();pp.add_argument('--out',required=True);pp.add_argument('--matrix',required=True)
    args=pp.parse_args()
    r,hr=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',
              '2b95cc39f83be665f4a7abf886c886ad931dad9430c32491e5b4500cc96ff1b5')
    w,hw=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',r['witness_matrix_sha256'])
    a,ha=read('p05_doublet_carrier_spin4_complement_signed_joint-20261202.json',
               '0b191f5ae13610f83c46e561c3ec6c0e47d01a409eb9d686ed2e8e25ed06dcd4')
    aa,_=read('p05_doublet_carrier_spin4_complement_signed_joint_allocations-20261202.json',a['filtered_allocations_sha256'])
    det=[detector(t,r,w) for t in TESTS]
    S,K,m,Ch,p=det[0];Sv,Kv,mv,Chv,pv=det[1]
    R=Iperm(list(range(4,8))+list(range(4))+list(range(8,14)),14)
    tau=Iperm([0,1]+list(range(14,18))+list(range(6,14))+list(range(2,6))+[18,19],20)
    assert R*S*da(R)==Sv and tau*tau==dm(eye(20)) and tau==da(tau)
    assert m==mv and K[0]!=K[2]
    # Both channels have identical base and transformed data after the literal
    # row swap, input A-D swap, and permuting the three Kraus factors.
    assert Kv[0]==R*K[2]*tau and Kv[1]==-R*K[1]*tau and Kv[2]==R*K[0]*tau
    forms=[shape_check(k) for _,k,_,_,_ in det]
    constraints=feasible_signatures(aa)
    scoped=exact_scoped(S,K,m)
    data=dict(exact_base_S0=[entries(t[0]) for t in det],exact_inverse_S0=[entries(t[0].inv()) for t in det],
              kraus_14x20=[[entries(F) for F in t[1]] for t in det],
              weighted_core_coefficients=[factor_data(t[0],t[1],t[2]) for t in det],
              detector_output_swap=entries(R),input_flavor_swap=entries(tau),scoped_support_data=scoped)
    text=json.dumps(data,separators=(',',':'))+'\n'
    result=dict(schema='p05-six-c0-rank-two-H33-exact-Schur-gate-v1',
                source_transfer_receipt_sha256=hr,source_transfer_matrix_sha256=hw,source_signed_allocations_sha256=ha,
                c=0,H33_rank_tested=2,tensor_cap=9,base_inertia=[9,5,0],
                choi_psd_weights=[[str(x.domain.to_sympy(v)) for v in t[2]] for t,x in zip(det,(S,Sv))],
                exact_factor_patterns=forms,choi_pivot_indices=[p,pv],
                invisible_H33_indices=[0,1,18,19],visible_H33_dimension=16,core_size=6,required_core_rank_at_most=1,
                signature_screen=constraints,
                exact_scoped_obstructions=[
                    'one common form flavor line (any chirality and J): update rank <=4, so target rank >=10',
                    'tau H tau = -H on the visible block (any rank <=3): two disjoint >=5-dimensional nullspaces cannot lie in a common space of dimension <=3 rank(H)',
                    'visible image in tau-minus eigenspace: mixed and negative definite rank-two signatures excluded; positive-definite case not decided'],
                remaining_visible_rank_two_real_dimension=60,
                full_rank_two_gate_decided=False,witness_matrix_sha256=sha256(text.encode()).hexdigest(),
                scope='no global nonlinear fit or tilt. Unrestricted shared rank-two cores remain open; no roster exclusion and no claim at higher ranks')
    with open(args.out,'w') as f:json.dump(result,f,indent=2);f.write('\n')
    with open(args.matrix,'w') as f:f.write(text)


if __name__=='__main__':main()
