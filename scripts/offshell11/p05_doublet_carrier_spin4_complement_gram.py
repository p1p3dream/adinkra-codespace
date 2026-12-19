"""Factored exact witness for the bounded complement-only Gram relaxation."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_image_quotient import invleft
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_invariant_gram import PAIRS, progress, roots
from p05_doublet_carrier_spin4_returns import chart, da, lie, metric_rotation, read, zeros
from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_gauge_spin32 import Data, EXT, Lift, Z, eye, s, simp
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_doublet_uncontracted_carrier_boost import exterior
from p05_doublet_uncontracted_euler_first_bracket import adj, old, root
from p05_doublet_euler_dressed_ward import row_conditions
from p05_doublet_dirac_quadratic_ward import exact_kernel
from p05_six_silent_one_form_exact import dm

EDGES=list(combinations(range(8),2))
EDICT={a:i for i,a in enumerate(EDGES)}
N=928
NI=896
FORBID=((0,4),(4,0))
TDIM={(0,0):48,(0,2):36,(0,4):2,(1,1):68,(1,3):12,(2,0):36,(2,2):20,(3,1):12,(4,0):2}


def hs(ms):return ms[0].hstack(*ms[1:])


def kron(a,b):
    n,m=b.shape
    return DomainMatrix.from_dok({(i*n+k,j*m+l):x*y for (i,j),x in a.to_dok().items()
                for (k,l),y in b.to_dok().items()},(a.shape[0]*n,a.shape[1]*m),a.domain)


def edge_action(j):
    d=defaultdict(lambda:j.domain.zero)
    by_col=j.transpose().to_dod()
    for col,(a,b) in enumerate(EDGES):
        for row,x in by_col.get(a,{}).items():
            if row!=b:d[EDICT[tuple(sorted((row,b)))],col]+=x*(1 if row<b else -1)
        for row,x in by_col.get(b,{}).items():
            if row!=a:d[EDICT[tuple(sorted((a,row)))],col]+=x*(1 if a<row else -1)
    return DomainMatrix.from_dok({k:v for k,v in d.items() if v},(28,28),j.domain)


def action(d,B,pi0,U,E,L):
    pi=dm(pi0);P=dm(invleft(pi0.T).T)
    qa=Lift(d.E);fa=Lift(d.A);fu=Lift(d.A*B[14:,12:])
    Lleft=dm(invleft(L.to_Matrix()))
    DQ={};DU={};DL={};JE={}
    for a,b in PAIRS:
        t=s.SparseMatrix(11,11,{(a,b):1,(b,a):-1})
        ex=exterior(t,EXT[3])
        q=qa.coordinates(d.g[a]*d.g[b]*d.E/2)
        assert q.conjugate()==q and q.T==-q
        k=-adj(fa.coordinates(ex*d.A))
        raw=dm(s.kronecker_product(q,eye(44))+s.kronecker_product(eye(8),k))
        ja=pi*raw*P
        assert ja*pi==pi*raw
        g=dm(q);u=dm(fu.coordinates(ex*d.A*B[14:,12:]))
        assert ja*E==E*(kron(g,dm(eye(32)))+kron(dm(eye(8)),u))
        l=Lleft*ja*L
        assert L*l==ja*L
        DQ[a,b]=g;DU[a,b]=u;DL[a,b]=l;JE[a,b]=edge_action(g)
    return DQ,DU,DL,JE


def low_chart(j,dim,types):
    h,e,f,r=roots(j)
    L,Li,m=chart(h,e,f,r,dim,types)
    return L,Li,m,r


def tensor_seeds(SA,a_meta,SB,b_meta,r):
    ans=defaultdict(list)
    for (p,q),(a,na,ha) in a_meta.items():
        for (u,v),(b,nb,hb) in b_meta.items():
            da0,db0=len(ha),len(hb)
            aa=SA.extract(list(range(SA.shape[0])),list(range(a,a+da0*na)))
            bb=SB.extract(list(range(SB.shape[0])),list(range(b,b+db0*nb)))
            al=lie(p,q,r);bl=lie(u,v,r)
            g=tuple([dm(s.kronecker_product(z,eye(db0))+s.kronecker_product(eye(da0),w))
                      for z,w in zip(x,y)] for x,y in zip(al,bl))
            want={(e,f):1 for e in range(abs(p-u),p+u+1,2) for f in range(abs(q-v),q+v+1,2)}
            Sl,_,mt=chart(*g,r,da0*db0,want)
            for t,(offset,_,_) in mt.items():
                x=zeros(SA.shape[0]*SB.shape[0],na*nb)
                for (k,_),val in Sl.extract(list(range(da0*db0)),[offset]).to_dok().items():
                    i,j=divmod(k,db0)
                    x=x+kron(aa.extract(list(range(SA.shape[0])),list(range(i*na,(i+1)*na))),
                             bb.extract(list(range(SB.shape[0])),list(range(j*nb,(j+1)*nb)))).scalarmul(val)
                ans[t].append(x)
    return dict((t,hs(ks)) for t,ks in ans.items())


def prep_d(fo,bo,K):
    f=list(map(dm,fo)); b=list(map(dm,bo));k=dm(K)
    KB=(da(f[0])*k*f[0]).scalarmul(k.domain.from_sympy(s.Rational(1,4)))
    assert KB==da(KB)
    for i in range(8):
        assert KB*b[i]==da(f[i])*k
        for j in range(8):
            assert b[i]*f[j]+b[j]*f[i]==dm(eye(44)).scalarmul(8*(i==j))
    D={(i,j):b[i]*f[j]-dm(eye(44)).scalarmul(4*(i==j)) for i,j in product(range(8),repeat=2)}
    assert all(D[i,j]==-D[j,i] for i,j in D)
    return f,b,k,KB,D


def old_parts(KB,D):
    # B_old=D^dagger KB D-4 KB L-16 KB standard exterior metric.
    ds=hs([D[e].extract(list(range(44)),list(range(12,44))) for e in EDGES])
    kab=KB.extract(list(range(12,44)),list(range(12,44)))
    kds={e:(KB*D[e]).extract(list(range(12,44)),list(range(12,44))) for e in D}
    out={}
    for a,(i,l) in enumerate(EDGES):
        for b,(j,k) in enumerate(EDGES):
            x=zeros(32,32)
            if i==j:x=x+kds[l,k]
            if i==k:x=x-kds[l,j]
            if l==j:x=x-kds[i,k]
            if l==k:x=x+kds[i,j]
            x=x.scalarmul(-4)
            if a==b:x=x-kab.scalarmul(16)
            for (u,v),z in x.to_dok().items():out[32*a+u,32*b+v]=z
    K0=DomainMatrix.from_dok(out,(NI,NI),KB.domain)
    assert K0==da(K0)
    return ds,K0


def volume(qL):
    # Coordinates of the real four-plane; its volume is Spin(4)-invariant.
    v=[]
    for a,b in EDGES:
        v.append(qL.extract(list(range(4)),[a,b]))
    vals={}
    for i,x in enumerate(v):
        for j,y in enumerate(v):
            w=x.hstack(y)
            value=w.det()
            if value:vals[i,j]=value
    eps=DomainMatrix.from_dok(vals,(28,28),qL.domain)
    assert da(eps)==eps
    return eps


def attach_forbidden(DQ,eq,umeta,qu,ui,H,ds,KB,K0):
    # Highest-weight U metric adjusted independently on each chirality.
    h,_,_,_=roots(DQ)
    qA=h[1].nullspace(divide_last=True).transpose()
    qB=h[0].nullspace(divide_last=True).transpose()
    assert qA.shape==qB.shape==(8,4)
    qinv=qA.hstack(qB).inv()
    correction=[]
    for t,ii,u in [((4,0),list(range(4)),(2,0)),((0,4),list(range(4,8)),(0,2))]:
        eps=volume(qinv.extract(ii,list(range(8))))
        e,n,_=eq[1][u]
        assert n==1
        edgevec=eq[0].extract(list(range(28)),[e])
        normal=(da(edgevec)*eps*edgevec).to_dok()[0,0]
        assert normal and normal.y==0
        v=H[t].extract(list(range(NI)),list(range(2)))
        old=(da(ds*v)*KB*(ds*v)) + da(v)*K0*v
        # Chart highest basis is exactly the tensor product of the two tops.
        a,m,hs0=umeta[u]; assert m==2
        assert v==kron(edgevec,qu.extract(list(range(32)),[a,a+1]))
        value=old.scalarmul(-1/normal)
        valu={}
        for w,coef in enumerate(hs0):
            for (i,j),z in value.to_dok().items():
                valu[a+2*w+i,a+2*w+j]=z*value.domain.convert(coef)
        Q0=da(ui)*DomainMatrix.from_dok(valu,(32,32),value.domain)*ui
        assert Q0==da(Q0)
        correction.append((eps,Q0))
    return correction


def plan():
    z,hq=read('p05_doublet_carrier_image_quotient-20261202.json',
              'b747c0b8f95634edb03715b73b7138f44a9506614831edcb35e8dddc1399d047')
    pi=array(z['shaped_arrays']['quotient_pi'])
    g,hg=read('p05_doublet_carrier_spin4_invariant_gram-20261202.json',
              'be7a5fd3324795baf392d526438e8bfd64af3af5a01f049fcc2307db952a1695')
    gg,hm=read('p05_doublet_carrier_spin4_invariant_gram_matrix-20261202.json',g['matrix_sha256'])
    G=dm(array(dict(shape=[278,278],entries=gg)))
    p,hp=read('p05_doublet_carrier_spin4_returns-20261202.json',
              '26ec088e6020ecb8baac96e362ed1057b63ef61f369450d1d9c686bc5a471efc')
    raw=gzip.decompress((root()/'p05_doublet_carrier_spin4_returns_matrix-20261202.json.gz').read_bytes())
    assert sha256(raw).hexdigest()==p['return_matrix_sha256']
    P=[dm(array(dict(shape=[278,260],entries=x))) for x in json.loads(raw)]
    del raw
    d=Data(); gb,gf,_=d.gauge_coefficients();B,F,fo,bo,K=old(d,gb,gf)
    f,b,k,KB,D=prep_d(fo,bo,K)
    R=row_conditions([x[:,:12] for x in fo])
    Ns,_=exact_kernel(R)
    V=[dm(Ns[80*i:80*(i+1),:].T) for i in range(8)]
    _,kp,_,_=form_euler(d)
    U=simp(kp[0,0]*B[14:,12:])
    E=dm(pi*s.kronecker_product(eye(8),U))
    piD=dm(pi)
    # The raw form dual carries the inverse Euclidean form. Its pushed-forward
    # inverse yields a compact-orthogonal complement to the actual image.
    cof=piD*kron(dm(eye(8)),dm(adj(d.A)*d.A))*da(piD)
    L=cof*da(E).nullspace(divide_last=True).transpose()
    assert L.shape==(260,4) and E.hstack(L).rank()==260
    q,u,l,e=action(d,B,pi,U,E,L)
    progress('bound the actual compact I plus 4 complement chart')
    ei=[E.extract(list(range(260)),list(range(i*32,(i+1)*32))) for i in range(8)]
    fU=[a.extract(list(range(80)),list(range(12,44))) for a in f]
    # Delta=P+V F_star in the I plus L chart; verify all 36 symmetric
    # identities on I exactly, not a rank-only descent.
    pd=[p*E for p in P]
    ds0={}
    for i,j in product(range(8),repeat=2):
        ds0[i,j]=pd[i].extract(list(range(278)),list(range(j*32,(j+1)*32)))+V[i]*fU[j]
    assert all((ds0[i,j]+ds0[j,i]).is_zero_matrix for i,j in ds0)
    DT=hs([ds0[a] for a in EDGES]+[p*L for p in P])
    progress('descended the frozen corrected maps to the 928-slot exterior source')
    le,_,em,r=low_chart(e,28,{(0,0):6,(0,2):1,(1,1):4,(2,0):1})
    lu,lui,um,_=low_chart(u,32,{(0,0):4,(0,2):2,(1,1):4,(2,0):2})
    lq,_,qm,_=low_chart(q,8,{(0,1):2,(1,0):2})
    ll,_,lm,_=low_chart(l,4,{(0,1):1,(1,0):1})
    w1=tensor_seeds(le,em,lu,um,r); w2=tensor_seeds(lq,qm,ll,lm,r)
    H={}
    for t,dim in TDIM.items():
        a=w1.get(t,zeros(NI,0));b=w2.get(t,zeros(32,0))
        H[t]=a.vstack(zeros(32,a.shape[1])).hstack(zeros(NI,b.shape[1]).vstack(b))
        assert H[t].shape==(N,dim)
    D_old,K0=old_parts(KB,D)
    correction=attach_forbidden(q,(le,em),um,lu,lui,H,D_old,KB,K0)
    corr=[kron(e,v) for e,v in correction]
    progress('constructed compact exterior-volume correction for the missing types')
    info=[]; mats={}
    for (a,b),h in sorted(H.items()):
        m=h.shape[1];hI=h.extract(list(range(NI)),list(range(m)))
        dh=DT*h; bh=D_old*hI
        M=da(bh)*KB*bh + da(hI)*(K0+corr[0]+corr[1])*hI - da(dh)*G*dh
        assert M==da(M)
        if (a,b) in FORBID:
            assert dh.is_zero_matrix and M.is_zero_matrix
        r=inertia(M)
        report=dict(type=[a+1,b+1],multiplicity=m,inertia=r['inertia'],
                    rank=m-r['inertia'][2],pivot_chain_sha256=r['pivot_chain_sha256'])
        info.append(report)
        mats[f'{a+1},{b+1}']=entries(M)
        progress(f'{a+1,b+1}: rank {report["rank"]}, inertia {report["inertia"]}')
    def roster(c):
        return {(1,1):21-9*c,(1,3):9+3*c,(3,1):9+3*c,(2,2):19,
                (3,3):7-c,(2,4):4,(4,2):4}
    compare=[dict(c=c,capacity={str(t):v for t,v in roster(c).items()},
                  over_capacity=[dict(type=x['type'],rank=x['rank'],capacity=roster(c).get(tuple(x['type']),0))
                                 for x in info if x['rank']>roster(c).get(tuple(x['type']),0)])
             for c in range(3)]
    data=dict(invariant_multiplicity_forms=mats,chirality_volume_corrections=[
        dict(exterior_epsilon=entries(e),forms_metric=entries(a)) for e,a in correction])
    out=dict(schema='p05-six-complement-only-invariant-Gram-relaxation-v1',frozen_returns_sha256=hp,
             invariant_gram_receipt_sha256=hg,quotient_sha256=hq,T_dim=N,
             target_equations=36,linear_consistency=True,missing_types=[[1,5],[5,1]],
             support_correction='invariant four-charge volume tensor times invariant U-form; kills both missing blocks and contributes zero to polarization',
             witness_isotype_summary=info,witness_roster_comparisons=compare,
             full_rank=sum(x['rank']*x['type'][0]*x['type'][1] for x in info),
             full_inertia=[sum(x['inertia'][j]*x['type'][0]*x['type'][1] for x in info) for j in range(3)],
             scope='fixed pure-time W return family; a linear Gram witness only, not a realization in Z or a universal no-go')
    return out,data


def entries(M):
    return [[i,j,str(M.domain.to_sympy(v))] for (i,j),v in sorted(M.to_dok().items())]


def verify_old_covariance():
    d=Data();gb,gf,_=d.gauge_coefficients();B,F,fo,bo,K=old(d,gb,gf)
    f,b,k,KB,_=prep_d(fo,bo,K)
    rawB=d.B*B;rawF=d.F*F
    lb=Lift(rawB);lf=Lift(rawF);lq=Lift(d.E)
    for a,c in PAIRS:
        t=s.SparseMatrix(11,11,{(a,c):1,(c,a):-1})
        j=d.g[a]*d.g[c]/2
        jb=dm(lb.coordinates(s.diag(metric_rotation(t),exterior(t,EXT[3]))*rawB))
        jf=dm(lf.coordinates((s.kronecker_product(t,eye(32))+s.kronecker_product(eye(11),j))*rawF))
        q=lq.coordinates(j*d.E)
        assert q==q.conjugate() and q.T==-q
        assert (da(jb)*KB+KB*jb).is_zero_matrix
        assert (da(jf)*k+k*jf).is_zero_matrix
        for i in range(8):
            xf=zeros(80,44);xb=zeros(44,80)
            for z in range(8):
                w=q[z,i]
                if w:xf=xf+f[z].scalarmul(k.domain.convert(w));xb=xb+b[z].scalarmul(k.domain.convert(w))
            assert jf*f[i]-f[i]*jb==xf
            assert jb*b[i]-b[i]*jf==xb
    print(json.dumps(dict(schema='p05-six-complement-old-factor-covariance-v1',
               compact_rotation_generators=6,old_pairing_identities=12,
               old_forward_identities=48,old_reverse_identities=48),indent=2))


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out');p.add_argument('--matrix')
    p.add_argument('--verify-old-covariance',action='store_true')
    a=p.parse_args()
    if a.verify_old_covariance:
        verify_old_covariance()
        return
    if not a.out or not a.matrix:p.error('--out and --matrix are required for the complement witness')
    report,data=plan()
    text=json.dumps(data,separators=(',',':'))+'\n'
    report['witness_matrix_sha256']=sha256(text.encode()).hexdigest()
    with open(a.matrix,'w') as f:f.write(text)
    with open(a.out,'w') as f:json.dump(report,f,indent=2);f.write('\n')


if __name__=='__main__':main()
