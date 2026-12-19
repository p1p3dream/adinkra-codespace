"""Exact conditional (2,2) floor and affine transfer on nonzero high blocks."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json

from p05_doublet_carrier_spin4_complement_gram import edge_action, entries, hs, kron, low_chart
from p05_doublet_carrier_spin4_complement_rank4 import (
    L as TL,R as TR,V as VV,flatten,lie,new_bases,obj_m,u_pair_chart,wedge_pair)
from p05_doublet_carrier_spin4_complement_rank33 import JOINT
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_invariant_gram import PAIRS,progress
from p05_doublet_carrier_spin4_returns import chart,da,read,zeros
from p05_doublet_gauge_spin32 import Data,Lift,eye,s,simp
from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_doublet_uncontracted_euler_first_bracket import adj,old
from p05_six_silent_one_form_exact import dm

TYPE=(1,1)
USET=(TL,TR,VV)


def compatible(a,b,t):
    return all(abs(a[j]-b[j])<=t[j]<=a[j]+b[j] and (a[j]+b[j]-t[j])%2==0 for j in range(2))


def adapted_basis(d,physical,r,typ=TYPE):
    _,_,lu,_,um=physical
    ql=Lift(d.E)
    e={ab:edge_action(dm(ql.coordinates(d.g[ab[0]]*d.g[ab[1]]*d.E/2))) for ab in PAIRS}
    le,_,em,_=low_chart(e,28,{(0,0):6,(0,2):1,(1,1):4,(2,0):1})
    vectors=[];allvec=[];terms=[];ix=[];groups=[]
    # Column order exactly matches edge-tensor charts in the previous receipt.
    for a,(oe,me,he) in em.items():
        for b,(ou,mu,hu) in um.items():
            if not compatible(a,b,typ):continue
            n,m=len(he),len(hu)
            ea=lie(*a,r);ub=lie(*b,r)
            H,E,F=tuple([dm(s.kronecker_product(j,eye(m))+s.kronecker_product(eye(n),k))
                         for j,k in zip(x,y)] for x,y in zip(ea,ub))
            tp={(p,q):1 for p in range(abs(a[0]-b[0]),a[0]+b[0]+1,2)
                         for q in range(abs(a[1]-b[1]),a[1]+b[1]+1,2)}
            S,_,meta=chart(H,E,F,r,n*m,tp)
            start,_,_=meta[typ]
            sp=S.extract(list(range(n*m)),[start]).to_dok()
            group=[]
            for x,y in product(range(me),range(mu)):
                w=zeros(896,1);z0=[]
                for (k,_),h in sp.items():
                    c,f=divmod(k,m)
                    k1=oe+c*me+x;k2=ou+f*mu+y
                    col1=le.extract(list(range(28)),[k1]);col2=lu.extract(list(range(32)),[k2])
                    w=w+kron(col1,col2).scalarmul(h)
                    z0.append((h,k1,b,y,f,col1))
                j=len(allvec)
                allvec.append(w)
                if b in USET:
                    ix.append(j);group.append(len(vectors));vectors.append(w);terms.append(z0)
            if group:groups.append(dict(edge=list(a),form=list(b),indices=group))
    return hs(allvec),hs(vectors),terms,ix,groups


def all_param(m4):
    return sorted((a,b,t,c,x,y) for a,b in product(USET,repeat=2)
                  for t,(_,n,_) in m4.items() if compatible(a,b,t)
                  for c,x,y in product(range(n),range(4 if a==VV else 2),range(4 if b==VV else 2)))


def build_low(terms,S4i,m4,r,params):
    col_map={p:i for i,p in enumerate(params)}
    wedges={};U={}; blocks={}
    vals={}
    dim=len(terms)
    for i,j in product(range(dim),repeat=2):
        srow=i*dim+j
        for h,e,a,x,u,left in terms[i]:
            hc=S4i.domain(h.x,-h.y)
            for k,f,b,y,v,right in terms[j]:
                key=(e,f)
                if key not in wedges:wedges[key]=(S4i*wedge_pair(left,right)).to_dok()
                if not wedges[key]:continue
                kU=(a,b,u,v)
                if kU not in U:
                    if (a,b) not in blocks:blocks[a,b]=u_pair_chart(a,b,r)
                    li,md=blocks[a,b]
                    raw=u*(b[0]+1)*(b[1]+1)+v
                    zz=li.extract(list(range(li.shape[0])),[raw]).to_dok()
                    coeff={}
                    for t,(o,_,n) in md.items():
                        if t not in m4:continue
                        for j0 in range(len(n)):
                            z=zz.get((o+j0,0))
                            if z:
                                x1,y1=divmod(j0,t[1]+1)
                                x1=t[0]-x1;y1=t[1]-y1
                                assert t not in coeff
                                coeff[t]=(x1*(t[1]+1)+y1,z*(-1)**(x1+y1))
                    U[kU]=coeff
                for t,(w,s0) in U[kU].items():
                    ob,num,_=m4[t]
                    for c in range(num):
                        z=wedges[e,f].get((ob+w*num+c,0))
                        if z:
                            cc=col_map[a,b,t,c,x,y]
                            ix=srow,cc
                            vals[ix]=vals.get(ix,S4i.domain.zero)+hc*k*z*s0
    return obj_m(dim*dim,len(params),{k:v for k,v in vals.items() if v},S4i.domain)


def minor(A,r=None):
    cc=A.rref(method='GJ')[1]
    nc=len(cc) if r is None else r
    assert len(cc)>=nc
    cc=list(cc[:nc])
    J=A.extract(list(range(A.shape[0])),cc)
    rr=list(J.transpose().rref(method='GJ')[1])
    assert len(rr)==nc
    det=A.extract(rr,cc).det()
    assert det
    return dict(rank=nc,rows=rr,columns=cc,determinant=str(A.domain.to_sympy(det)))


def rectangle_search(A,M,ix):
    # A literal all-fixed submatrix can transfer without any high-rank assumption.
    # A greedy search is a detector, not a completeness claim about such subspaces.
    n=A.shape[0]
    rv=M.to_dod()
    stable=[{j for j in range(n) if ix[i]*48+ix[j] not in rv} for i in range(n)]
    ans=None
    for start in range(n):
        cols=set(stable[start]);rows=[start];used={start}
        while cols:
            test=A.extract(rows,sorted(cols))
            k=test.rank()
            if k and (ans is None or k>ans['rank']):
                p=minor(test)
                ans=dict(rank=k,rows=[ix[rows[i]] for i in p['rows']],
                         columns=[ix[sorted(cols)[j]] for j in p['columns']],
                         determinant=p['determinant'])
            candidates=[(min(len(rows)+1,len(cols&stable[j])),len(cols&stable[j]),-j) for j in range(n) if j not in used]
            if not candidates:break
            r0,_,q=max(candidates)
            if not r0:break
            q=-q;used.add(q);rows.append(q);cols&=stable[q]
    return ans


def mat_norm(A):
    # Rational upper bound for spectral norm of Hermitian row-sum matrix.
    m={}
    for (i,j),z in A.to_dok().items():m[i]=m.get(i,0)+abs(z.x)+abs(z.y)
    return max(m.values(),default=0)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    args=p.parse_args()
    rec,h=read('p05_doublet_carrier_spin4_complement_rank33-20261202.json',
               '5f930ed5c7da0954ac2325825362feeded84957e8bc05cf4d5cfd5dd9b131da6')
    w,hw=read('p05_doublet_carrier_spin4_complement_rank33_matrix-20261202.json',rec['witness_matrix_sha256'])
    z,hq=read('p05_doublet_carrier_image_quotient-20261202.json',rec['quotient_sha256'])
    pi=array(z['shaped_arrays']['quotient_pi']);pid=dm(pi)
    d=Data();gb,gf,_=d.gauge_coefficients();B,F,fo,bo,K=old(d,gb,gf)
    _,kp,_,_=form_euler(d);U=simp(kp[0,0]*B[14:,12:])
    E=pid*kron(dm(eye(8)),dm(U))
    L=pid*kron(dm(eye(8)),dm(adj(d.A)*d.A))*da(pid)*da(E).nullspace(divide_last=True).transpose()
    _,_,(S4i,m4),r,_,_,physical,left,right=new_bases(d,B,F,pi,E,U,L,types=JOINT,full=True)
    params=all_param(m4)
    archived=[(tuple(a),tuple(b),tuple(t),c,x,y) for a,b,t,c,x,y in w['parameter_coordinates']]
    assert params==archived and len(params)==664
    count=Counter()
    for a,b,*_ in params:
        count['v-v' if a==b==VV else 'v-t/t-v' if VV in (a,b) else 'same t-t' if a==b else 'opposite t-t']+=1
    assert dict(count)=={'v-v':288,'v-t/t-v':256,'same t-t':112,'opposite t-t':8}
    high=dm(array(dict(shape=(696,664),entries=w['projected_kernel_entries'])))
    rr=list(high.transpose().rref(method='GJ')[1]);assert len(rr)==664
    H=high.extract(rr,list(range(664))); Hi=H.inv()
    assert H*Hi==dm(eye(664))
    allE,sub,terms,I,groups=adapted_basis(d,physical,r)
    assert allE.shape==(896,64) and sub.shape==(896,48) and right[TYPE].shape[1]==4
    assert allE==left[TYPE] and sub==left[TYPE].extract(list(range(896)),I)
    S=dm(array(dict(shape=(68,68),entries=w['extended_correction_forms']['2,2'])))
    S0=S.extract(I,I);sig=inertia(S0)
    floor=48-sig['inertia'][2]
    mm=minor(S0);assert mm['rank']==floor>19
    progress(f'complete 664-parameter chart and exact principal rank {floor}, inertia {sig["inertia"]}')
    A=build_low(terms,S4i,m4,r,params)
    Phi=A*Hi
    assert Phi*H==A
    progress(f'constructed exact nonzero-high affine transfer, {Phi.shape}, {len(Phi.to_dok())} entries')
    rect=rectangle_search(S0,A,list(range(48)))
    # A quantitative transfer valid regardless of the ranks of the high blocks.
    # Keep the largest certifiably invertible literal principal pivot if full S0
    # is nonsingular. ||delta||_∞ bounds its spectral norm (Hermitian).
    robust=None
    pin=list(S0.rref(method="GJ")[1])
    principal38=S0.extract(pin,pin)
    assert principal38.det()
    if floor:
        inv=principal38.inv()
        rho=mat_norm(inv)
        row_weight={}
        # With forbidden blocks zero, the first 288 rows are the two chiral
        # blocks, 288..295 forbidden, and 296..695 are the (3,3) block.
        for (k,j),v in Phi.to_dok().items():
            k0,k1=divmod(k,48)
            if k0 not in pin or k1 not in pin:continue
            selected=rr[j]
            if 288<=selected<296:continue
            group='24' if selected<144 else '42' if selected<288 else '33'
            row_weight[k0,group]=row_weight.get((k0,group),0)+abs(v.x)+abs(v.y)
        weights={t:max(row_weight.get((i,t),0) for i in range(48)) for t in ('24','42','33')}
        robust=dict(inverse_row_norm_rational_bound=str(rho),transfer_linf_to_row_sum_bound={k:str(v) for k,v in weights.items()},
                    criterion='rho * (w24*maxabs(H24)+w42*maxabs(H42)+w33*maxabs(H33)) < 1 preserves the exact nonsingular rank-38 principal minor and its inertia; rank at most 19 therefore requires the opposite inequality',
                    note='exact sufficient magnitude condition for Hermitian high blocks, not a consequence of rank caps')
    principal_det=str(S0.domain.to_sympy(principal38.det()))
    data=dict(principal_minor_indices=pin,adapted_index_in_68=I,adapted_groups=groups,principal_48=entries(S0),
              invariant_parameter_order=params,selected_high_rows=rr,
              low_kernel_entries=entries(A),affine_transfer_entries=entries(Phi))
    enc=json.dumps(data,separators=(',',':'))+'\n'
    out=dict(schema='p05-six-complement-rank22-conditional-floor-transfer-v1',source_receipt_sha256=h,
              source_matrix_sha256=hw,quotient_sha256=hq,parameter_counts=dict(count),
              high_zero_projection_rank=664,full_multiplicity=68,non_scalar_exterior_principal=48,
              removed_scalar=16,removed_Q_tensor_L=4,adapted_rank=floor,adapted_inertia=sig['inertia'],
              exact_minor=mm,hermitian_principal_minor=dict(rank=floor,indices=pin,determinant=principal_det),rank_cap=19,zero_branch_rejected=True,
              best_literal_fixed_rectangle_detector=rect,affine_transfer_shape=list(Phi.shape),
              quantitative_transfer=robust,witness_matrix_sha256=sha256(enc.encode()).hexdigest(),
              scope='fixed pure-time W returns; zero high branch excluded, allowed nonzero ranks 4,4,7/6/5 not excluded')
    with open(args.out,'w') as f:json.dump(out,f,indent=2);f.write('\n')
    with open(args.matrix,'w') as f:f.write(enc)


if __name__=='__main__':main()
