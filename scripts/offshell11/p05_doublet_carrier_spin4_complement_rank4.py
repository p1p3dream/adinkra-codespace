"""Complete projected polarization kernel for the (4,2),(2,4) complement gate."""
import argparse
from hashlib import sha256
from itertools import combinations,product
import json
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_spin4_complement_gram import (
    EDGES, FORBID, action, edge_action, entries, hs, kron, low_chart, tensor_seeds)
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_invariant_gram import PAIRS, progress, roots
from p05_doublet_carrier_spin4_returns import chart, da, lie, read, zeros
from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_gauge_spin32 import Data, Lift, Z, eye, s, simp
from p05_doublet_uncontracted_carrier_boost import exterior
from p05_doublet_uncontracted_euler_first_bracket import adj, old
from p05_six_silent_one_form_exact import dm

TYPES=((1,3),(3,1),(0,4),(4,0))
L=(2,0);R=(0,2);V=(1,1)
Q4=list(combinations(range(8),4))
I4={a:i for i,a in enumerate(Q4)}
HEDGES={a:i for i,a in enumerate(EDGES)}
PM=tuple(range(8))


def obj_m(rows,cols,vals,d):
    return DomainMatrix.from_dok(vals,(rows,cols),d)


def wt_slice(n,start,nc,om):
    return list(range(n)), list(range(start+om*nc,start+(om+1)*nc))


def top(chart,meta,t):
    a,n,_=meta[t]
    return chart.extract(*wt_slice(chart.shape[0],a,n,0))


def wedge_one(a,b):
    x=a.to_dok();y=b.to_dok()
    o={}
    for i,j in EDGES:
        h=x.get((i,0),a.domain.zero)*y.get((j,0),a.domain.zero)-x.get((j,0),a.domain.zero)*y.get((i,0),a.domain.zero)
        if h:o[HEDGES[i,j],0]=h
    return obj_m(28,1,o,a.domain)


def wedge_pair(a,b):
    # Charges on the first edge are conjugated. Edge wedge is symmetric,
    # and the underlying four-charge coefficients are alternating.
    out={}
    for (i,_),x in a.to_dok().items():
        aa=EDGES[i];xc=a.domain(x.x,-x.y)
        for (j,_),y in b.to_dok().items():
            bb=EDGES[j];z=aa+bb
            if len(set(z))!=4:continue
            sg=(-1)**sum(i>j for i in aa for j in bb)
            k=I4[tuple(sorted(z))],0
            out[k]=out.get(k,a.domain.zero)+xc*y*sg
    return obj_m(70,1,{k:v for k,v in out.items() if v},a.domain)


def u_pair_chart(aa,bb,r):
    a,b=aa;c,d=bb
    d1=(a+1)*(b+1); d2=(c+1)*(d+1)
    ah,ae,af=lie(a,b,r);bh,be,bf=lie(c,d,r)
    # Complementary complex basis: conjugation negates H and swaps E,F
    # with a minus sign in the fixed compact-root normalization.
    groups=[]
    for x,y in [([-v for v in ah],bh),([-v for v in af],be),([-v for v in ae],bf)]:
        groups.append([dm(s.kronecker_product(k,eye(d2))+s.kronecker_product(eye(d1),l)) for k,l in zip(x,y)])
    types={(i,j):1 for i in range(abs(a-c),a+c+1,2) for j in range(abs(b-d),b+d+1,2)}
    _,Ui,meta=chart(*groups,r,d1*d2,types)
    return Ui,meta


def u_pair(aa,bb,r):
    Ui,meta=u_pair_chart(aa,bb,r)
    coords=Ui.extract(list(range(Ui.shape[0])),[0]).to_dok()
    ret={}
    for (m,n),(off,one,hn) in meta.items():
        z=[(d,v) for d in range(len(hn)) if (v:=coords.get((off+d,0)))]
        assert len(z)<=1
        if z:
            (a,b),x=divmod(z[0][0],n+1),z[0][1]
            # Pair dual weights in the invariant bilinear on each sl2 factor.
            ret[m,n]=((m-a)*(n+1)+(n-b),x*(-1)**(m-a+n-b))
    return ret


def new_bases(d,B,F,pi,E,qu,L0,types=TYPES,full=False):
    q,u,l,e=action(d,B,pi,qu,E,L0)
    le,_,em,r=low_chart(e,28,{(0,0):6,(0,2):1,(1,1):4,(2,0):1})
    lu,lui,um,_=low_chart(u,32,{(0,0):4,(0,2):2,(1,1):4,(2,0):2})
    lq,_,qm,_=low_chart(q,8,{(0,1):2,(1,0):2})
    ll,_,lm,_=low_chart(l,4,{(0,1):1,(1,0):1})
    base=tensor_seeds(le,em,lu,um,r)
    rest=tensor_seeds(lq,qm,ll,lm,r)
    assert not (set(types)&set(rest))
    ql=top(lq,qm,(1,0));qr=top(lq,qm,(0,1))
    # Canonical v edge top is a tensor of the two chiral multiplicity spaces.
    mixed=[wedge_one(ql.extract(PM,[a]),qr.extract(PM,[b])) for a,b in product(range(2),repeat=2)]
    Utop={t:top(lu,um,t) for t in (L,R,V)}
    etop={t:top(le,em,t) for t in (L,R)}
    mvec=lambda t:[(e,t,u) for e in mixed for u in range(2)]
    pvec=lambda t:[(etop[t],V,u) for u in range(4)]
    fvec=lambda t:[(etop[t],t,u) for u in range(2)]
    labels={(3,1):pvec(L)+mvec(L),(1,3):pvec(R)+mvec(R),
            (4,0):fvec(L),(0,4):fvec(R)}
    if (2,2) in types:
        labels[2,2]=([(etop[R],L,i) for i in range(2)]
                     +[(e,V,i) for e in mixed for i in range(4)]
                     +[(etop[L],R,i) for i in range(2)])
    assert set(labels)==set(types)
    transforms={}
    for t,vs in labels.items():
        H=hs([kron(e,Utop[w].extract(list(range(32)),[m])) for e,w,m in vs])
        P=base[t]
        rows=da(P).rref(method='GJ')[1]
        assert len(rows)==P.shape[1]
        rows=list(rows); cols=list(range(P.shape[1]))
        S=P.extract(rows,cols).inv()*H.extract(rows,cols)
        assert H==P*S and S.rank()==len(vs)
        transforms[t]=S
    # Full exterior-four representation, not just the chiral volume lines.
    q4={ab:dm(exterior(x.to_Matrix(),Q4)) for ab,x in q.items()}
    s4,s4i,m4,_=low_chart(q4,70,{(a,b):None for a,b in product(range(3),repeat=2) if (a+b)%2==0})
    result=labels,transforms,(s4i,m4),r,ql,qr,(q4,u,lu,lui,um)
    return (*result,base,rest) if full else result


def map_rows(labels,S4i,m4,r,types=TYPES):
    rows=[]; V4={}; ucache={}; co=set()
    for t in types:
        vs=labels[t];n=len(vs)
        for i,j in product(range(n),repeat=2):
            e, a, x=vs[i]; f,b,y=vs[j]
            key=(id(e),id(f))
            if key not in V4:V4[key]=(S4i*wedge_pair(e,f)).to_dok()
            if (a,b) not in ucache:ucache[a,b]=u_pair(a,b,r)
            c={}
            for u,(h,s0) in ucache[a,b].items():
                if u not in m4:continue
                off,mc,_=m4[u]
                for p in range(mc):
                    key=(a,b,u,p,x,y)
                    co.add(key)
                    z=V4[id(e),id(f)].get((off+h*mc+p,0))
                    if z:c[key]=z*s0
            rows.append(c)
    cols=sorted(co); lookup={t:i for i,t in enumerate(cols)}
    M=obj_m(len(rows),len(cols),{(i,lookup[k]):x for i,r in enumerate(rows) for k,x in r.items()},S4i.domain)
    return M,cols


def literal_certificate(parameters, x, labels, r, S4i, m4, physical, rhs,types=TYPES):
    q4,u,lu,lui,um=physical
    tmp=[{} for _ in range(70)]
    cache={}
    charge=S4i.to_dod()
    for (j,_),val in x.to_dok().items():
        a,b,t,c,g,h=parameters[j]
        if (a,b) not in cache:cache[a,b]=u_pair_chart(a,b,r)
        Li,meta=cache[a,b]; cd=Li.to_dod()
        ia,na,ha=um[a];ib,nb,hb=um[b]
        i4,m4c,h4=m4[t]; offset,_,_=meta[t]; m,n=t
        for w in range(len(h4)):
            wc,wk=divmod(w,n+1)
            spinw=(m-wc)*(n+1)+(n-wk)
            for v,cg in cd.get(offset+w,{}).items():
                la,lb=divmod(v,len(hb));ij=ia+la*na+g,ib+lb*nb+h
                v0=val*cg*(-1)**(m-wc+n-wk)
                for i,z in charge.get(i4+spinw*m4c+c,{}).items():
                    tmp[i][ij]=tmp[i].get(ij,x.domain.zero)+v0*z
    left=da(lui)
    C=[]
    for src in tmp:
        w=obj_m(32,32,{k:z for k,z in src.items() if z},x.domain)
        C.append(left*(w+da(w)).scalarmul(x.domain.from_sympy(s.Rational(1,2)))*lui)
    assert all(a==da(a) for a in C)
    for ab in PAIRS:
        J=u[ab];Jd=da(J);q4cols=q4[ab].transpose().to_dod()
        for i in range(70):
            a=Jd*C[i]+C[i]*J
            for k,z in q4cols.get(i,{}).items():a=a+C[k].scalarmul(z)
            assert a.is_zero_matrix,(ab,i,'covariance of literal correction')
    topU={t:top(lu,um,t) for t in (L,R,V)}
    flat=[]
    for t in types:
        topL=labels[t];m=len(topL)
        for i,j in product(range(m),repeat=2):
            e,a,k=topL[i];f,b,l=topL[j]
            va=topU[a].extract(list(range(32)),[k]);vb=topU[b].extract(list(range(32)),[l])
            z=zeros(1,1)
            for (p,_),c in wedge_pair(e,f).to_dok().items():
                z=z+(da(va)*C[p]*vb).scalarmul(c)
            flat.append(z)
    assert flat[0].vstack(*flat[1:])==rhs
    return [entries(x) for x in C]


def make_trace(M,t,Q):
    # Top block order is pure (4 columns), then lcopy, rcopy, formcopy.
    # Contract the spectator with the inverse of its actual positive metric.
    g=da(Q)*Q
    gi=g.inv()
    m=12
    side=t==(3,1)
    def ix(a,b,c):
        return 4+4*(a if side else b)+2*(b if side else a)+c
    data={}
    for h,k in product(range(4),repeat=2):
        a,c=divmod(h,2);b,d=divmod(k,2)
        for i,j in product(range(2),repeat=2):
            val=gi.to_dok().get((j,i))
            if val:data[h*4+k,ix(a,i,c)*m+ix(b,j,d)]=val
    trace=obj_m(16,m*m,data,M.domain)
    assert trace.rank()==16
    f=gi.to_dok()[0,0]
    def compress(S):
        S=trace*flatten(S)
        cells={}
        for h,k in product(range(4),repeat=2):
            a,c=divmod(h,2);b,d=divmod(k,2)
            z=S.to_dok().get((4*h+k,0))
            if z:cells[ix(a,0,c),ix(b,0,d)]=z/f
        X=obj_m(m,m,cells,M.domain)
        assert trace*flatten(X)==S and X==da(X)
        return X
    return trace,compress


def flatten(a):
    return obj_m(a.shape[0]*a.shape[1],1,{(i*a.shape[1]+j,0):z for (i,j),z in a.to_dok().items()},a.domain)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    rec,hr=read('p05_doublet_carrier_spin4_complement_gram-20261202.json',
                '1178ef0843a5e29027cb0162a558dcd7af4fa9974156dc37a66a374074d57af4')
    mat,hm=read('p05_doublet_carrier_spin4_complement_gram_matrix-20261202.json',rec['witness_matrix_sha256'])
    z,hq=read('p05_doublet_carrier_image_quotient-20261202.json',rec['quotient_sha256'])
    pi=array(z['shaped_arrays']['quotient_pi']); piD=dm(pi)
    d=Data();gb,gf,_=d.gauge_coefficients();B,F,fo,bo,K=old(d,gb,gf)
    _,kp,_,_=form_euler(d)
    qu=simp(kp[0,0]*B[14:,12:]); E=dm(pi*s.kronecker_product(eye(8),qu))
    L0=piD*kron(dm(eye(8)),dm(adj(d.A)*d.A))*da(piD)*da(E).nullspace(divide_last=True).transpose()
    labels,C,(S4i,m4),r,ql,qr,physical=new_bases(d,B,F,pi,E,qu,L0)
    progress(f'bound the actual top charts and full exterior-four types {[(x,t[1]) for x,t in m4.items()]}')
    M,parameters=map_rows(labels,S4i,m4,r)
    assert M.shape[0]==296
    progress(f'formed the support-aware projected kernel map {M.shape}')
    reps={}; rhs=[]; sigs=[]
    for off,t,sp in [(0,(1,3),ql),(144,(3,1),qr)]:
        n=12
        typ=f'{t[0]+1},{t[1]+1}'
        M0=dm(array(dict(shape=(n,n),entries=mat['invariant_multiplicity_forms'][typ])))
        S=da(C[t])*M0*C[t]
        Tr,compress=make_trace(M,t,sp)
        assert (Tr*M.extract(list(range(off,off+144)),list(range(M.shape[1])))).is_zero_matrix
        X=compress(S)
        rhs.append(flatten(X-S))
        sf=Tr*flatten(S)
        sm=obj_m(4,4,{divmod(k,4):v for (k,_),v in sf.to_dok().items()},M.domain)
        from p05_doublet_uncontracted_active_dual_star import inertia
        res=inertia(sm)
        rk=X.rank()
        assert rk==4-res['inertia'][2] and rk<=4
        reps[typ]=dict(initial_top=entries(S),chosen_top=entries(X),fixed_partial_trace=entries(sm),
                       change_to_factored_chart=entries(C[t]),partial_trace_operator=entries(Tr))
        sigs.append(dict(type=[t[0]+1,t[1]+1],rank=rk,inertia=[*res['inertia'][:2],12-rk],
                         fixed_partial_trace_inertia=res['inertia']))
    rhs=rhs[0].vstack(rhs[1],zeros(8,1))
    # Removing 32 trace constraints gives 264 free joint coordinates,
    # including eight separate forbidden entries, before imposing their zero.
    R,pc=M.hstack(rhs).rref(method='GJ')
    assert len(pc)==264 and max(pc)<M.shape[1],pc
    x=obj_m(M.shape[1],1,{(p,0):z for (i,j),z in R.to_dok().items() if j==M.shape[1] and (p:=pc[i])<M.shape[1]},M.domain)
    assert M*x==rhs
    actual=M.extract(list(range(288,296)),list(range(M.shape[1]))).rank()
    assert actual==8
    raw=literal_certificate(parameters,x,labels,r,S4i,m4,physical,rhs)
    data=dict(literal_exterior_four_correction=raw,parameter_coordinates=[dict(left_form=list(a),right_form=list(b),charge_type=list(t),
                                   charge_copy=c,left_form_copy=x,right_form_copy=y)
                                   for a,b,t,c,x,y in parameters],
              projected_kernel_shape=list(M.shape),projected_kernel_entries=entries(M),
              common_solution_before_Hermitian_symmetrization=entries(x),
              right_hand_side=entries(rhs),blocks=reps)
    enc=json.dumps(data,separators=(',',':'))+'\n'
    report=dict(schema='p05-six-complement-rank4-chiral-block-pass-v1',source_Gram_receipt_sha256=hr,
             source_Gram_matrix_sha256=hm,quotient_sha256=hq,full_four_charge_dimension=70,
             exterior_four_types=[[a+1,b+1,m] for (a,b),(_,m,_) in m4.items()],
             complementary_Q_tensor_L_contribution=0,projected_kernel_shape=list(M.shape),
             joint_projection_rank_including_forbidden=264,forbidden_projection_rank=8,
             joint_projection_rank_while_forbidden_zero=256,cap=4,
             chiral_blocks=sigs,one_joint_exact_parameter_choice=True,
             direct_raw_compact_generator_checks=420,direct_raw_projected_cells=296,
             Hermitian_witness='take half the raw correction plus its adjoint; projected change is unchanged',
             witness_matrix_sha256=sha256(enc.encode()).hexdigest(),
             scope='two chiral blocks only, on fixed pure-time W returns; no claim about other isotypes or realization')
    with open(a.out,'w') as f:json.dump(report,f,indent=2);f.write('\n')
    with open(a.matrix,'w') as f:f.write(enc)


if __name__=='__main__':main()
