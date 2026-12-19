"""Exact real-charge spectator signatures and shared complement allocations."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json

from p05_doublet_carrier_image_quotient import invleft
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_invariant_gram import PAIRS,progress,roots
from p05_doublet_carrier_spin4_returns import da,read
from p05_doublet_gauge_spin32 import Data,Lift,EXT,s,eye
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_doublet_uncontracted_carrier_boost import exterior
from p05_doublet_uncontracted_euler_first_bracket import adj,root
from p05_six_silent_one_form_exact import dm

TYPES=((1,1),(1,3),(2,2),(2,4),(3,1),(3,3),(4,2))


def actual_groups(d,pi0):
    pi=dm(pi0)
    sel=dm(invleft(pi0.T).T)
    assert pi*sel==dm(eye(260))
    qlift=Lift(d.E); form=Lift(d.A)
    q={};a={}
    for i,j in PAIRS:
        t=s.SparseMatrix(11,11,{(i,j):1,(j,i):-1})
        q0=qlift.coordinates(d.g[i]*d.g[j]*d.E/2)
        assert q0.conjugate()==q0 and q0.T==-q0
        k=-adj(form.coordinates(exterior(t,EXT[3])*d.A))
        Je=dm(s.kronecker_product(q0,eye(44))+s.kronecker_product(eye(8),k))
        u=pi*Je*sel
        assert u*pi==pi*Je
        q[i,j]=dm(q0);a[i,j]=u
    return q,a


def highest(H,E,F,expected):
    dim=H.shape[0]
    unit=dm(eye(dim))
    out={};dims=0
    for hw in range(4):
        M=(H-unit.scalarmul(hw)).vstack(E)
        N=M.nullspace(divide_last=True).transpose()
        assert N.shape[1]==expected[hw]
        dims+=(hw+1)*N.shape[1]
        x=N
        for j in range(hw+1):
            assert H*x==x.scalarmul(hw-2*j)
            x=F*x
        assert x.is_zero_matrix
        out[hw+1]=N
    assert dims==dim
    return out


def qvector(H,E,F):
    N=H.vstack(E,F).nullspace(divide_last=True)
    assert N.shape==(4,8)
    no=[]
    for j in range(4):
        x=N.extract([j],list(range(8))).transpose()
        z=x.to_dok()
        assert all(v.y==0 for v in z.values())
        no.append(x)
    q=min(no,key=lambda x:(len(x.to_dok()),tuple((i,v.x) for (i,_),v in sorted(x.to_dok().items()))))
    assert not q.is_zero_matrix and all((A*q).is_zero_matrix for A in (H,E,F))
    return q


def data_for_charges(qall,aa,G,rawp):
    hq,eq,fq,_=roots(qall)
    h,e,f,_=roots(aa)
    QS=[qvector(hq[i],eq[i],fq[i]) for i in range(2)]
    assert QS[0].hstack(QS[1]).rank()==2
    result={}
    images={}
    for i,q in enumerate(QS):
        side=('L','R')[i]
        charge=q.to_dok()
        P0=None
        for (k,_),v in sorted(charge.items()):
            if k not in images:
                images[k]=dm(array(dict(shape=(278,260),entries=rawp[k])))
            p=images[k].scalarmul(v)
            P0=p if P0 is None else P0+p
        # The exact equivariant return and invariant G are pinned by the
        # source receipt, and this particular charge is spectator-fixed.
        Ir=highest(h[i],e[i],f[i],(58,57,24,4))
        blocks={}
        for typ,N in Ir.items():
            X=P0*N
            K=-da(X)*G*X
            assert K==da(K)
            ii=inertia(K)
            blocks[str(typ)]=dict(dimension=typ,multiplicity=N.shape[1],inertia=ii['inertia'],
                                rank=N.shape[1]-ii['inertia'][2],pivot_chain_sha256=ii['pivot_chain_sha256'],
                                top_matrix_sha256=matrix_hash(K))
            progress(f'spectator {side}: dim {typ}, multiplicity {N.shape[1]}, inertia {ii["inertia"]}')
        result[side]=dict(charge_chirality=('R','L')[i],
                          pinned_real_charge=[str(q.domain.to_sympy(charge[i,0])) if (i,0) in charge else '0' for i in range(8)],
                          spectator_charge_annihilation_checks=3,blocks=blocks,
                          whole_inertia=[sum(x['dimension']*x['inertia'][j] for x in blocks.values()) for j in range(3)])
    return result


def matrix_hash(M):
    data=[[i,j,str(M.domain.to_sympy(v))] for (i,j),v in sorted(M.to_dok().items())]
    return sha256(json.dumps(data,separators=(',',':')).encode()).hexdigest()


def caps(c):
    M=(21-9*c,9+3*c,19,4,9+3*c,7-c,4)
    assert sum(a*b*m for (a,b),m in zip(TYPES,M))==278
    return M


def inequalities(c,obs):
    m=caps(c);out=[]
    for s in ('L','R'):
        for j in range(1,5):
            row=tuple(b*(a==j) if s=='L' else a*(b==j) for a,b in TYPES)
            cap=sum(x*y for x,y in zip(row,m))
            p,n,_=obs[s]['blocks'][str(j)]['inertia']
            out.append(dict(spectator=s,irrep_dimension=j,row=row,total=cap,
                            lower=p,upper=cap-n,target_positive=p,target_negative=n))
    return out


def allocation(c,req):
    M=caps(c)
    # Deterministic finite integer census with interval propagation.
    restrict=[(r['row'],r['lower'],r['upper']) for r in req]
    suffix=[[sum(r[k]*M[k] for k in range(i,len(M))) for r,_,_ in restrict] for i in range(len(M)+1)]
    result=[]
    seen=Counter()
    def walk(v,acc):
        j=len(v);seen[j]+=1
        if any(a>b or a+suffix[j][i]<l for i,(a,(_,l,b)) in enumerate(zip(acc,restrict))):return
        if j==len(M):
            result.append(v);return
        for k in range(M[j]+1):
            walk(v+(k,),[a+k*r[j] for a,(r,_,_) in zip(acc,restrict)])
    walk((),[0]*len(restrict))
    return result,dict(seen)


def roster(c,ob):
    m=caps(c);req=inequalities(c,ob)
    sol,hits=allocation(c,req)
    infeasible=None
    if not sol:
        core=req[:]
        for r in req:
            t=[x for x in core if x is not r]
            if not allocation(c,t)[0]:core=t
        infeasible=core
    return dict(c=c,roster_multiplicities=list(m),constraints=req,feasible_count=len(sol),
                exhaustive_prefix_nodes=hits,
                positive_ranges=[[min(x[j] for x in sol),max(x[j] for x in sol)] for j in range(7)] if sol else None,
                negative_ranges=[[m[j]-max(x[j] for x in sol),m[j]-min(x[j] for x in sol)] for j in range(7)] if sol else None,
                infeasible_core=infeasible),sol


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--allocations',required=True)
    a=p.parse_args()
    z,hq=read('p05_doublet_carrier_image_quotient-20261202.json',
              'b747c0b8f95634edb03715b73b7138f44a9506614831edcb35e8dddc1399d047')
    pi=array(z['shaped_arrays']['quotient_pi'])
    r,hp=read('p05_doublet_carrier_spin4_returns-20261202.json',
              '26ec088e6020ecb8baac96e362ed1057b63ef61f369450d1d9c686bc5a471efc')
    g,hg=read('p05_doublet_carrier_spin4_invariant_gram-20261202.json',r['invariant_gram_receipt_sha256'])
    bb,hgm=read('p05_doublet_carrier_spin4_invariant_gram_matrix-20261202.json',g['matrix_sha256'])
    G=dm(array(dict(shape=(278,278),entries=bb)))
    raw=gzip.decompress((root()/'p05_doublet_carrier_spin4_returns_matrix-20261202.json.gz').read_bytes())
    assert sha256(raw).hexdigest()==r['return_matrix_sha256']
    pp=json.loads(raw);del raw
    q,aa=actual_groups(Data(),pi)
    obs=data_for_charges(q,aa,G,pp)
    rr=[];allsol=[]
    for c in range(3):
        r,sol=roster(c,obs)
        rr.append(r);allsol.append(dict(c=c,positive_allocations=sol))
        progress(f'c={c}: {r["feasible_count"]} shared integer signature allocations')
    body=json.dumps(dict(type_order=TYPES,rosters=allsol),separators=(',',':'))+'\n'
    rec=dict(schema='p05-six-real-charge-spectator-signature-screen-v1',
        quotient_sha256=hq,frozen_return_receipt_sha256=hp,invariant_gram_receipt_sha256=hg,
        invariant_gram_matrix_sha256=hgm,type_order=TYPES,charge_screens=obs,
        rosters=rr,shared_allocation_sha256=sha256(body.encode()).hexdigest(),
        scope='necessary signature screen under all high block values at actual caps; feasibility does not realize a complement')
    with open(a.out,'w') as f:json.dump(rec,f,indent=2);f.write('\n')
    with open(a.allocations,'w') as f:f.write(body)


if __name__=='__main__':main()
