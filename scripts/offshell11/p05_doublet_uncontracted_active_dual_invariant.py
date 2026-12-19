"""Free-U necessary edge-Gram relaxation for the uncontracted constant odd block."""
import json
from hashlib import sha256
from fractions import Fraction
from functools import lru_cache
from itertools import combinations

from p05_doublet_form_only_gram_relaxation import old
from p05_doublet_uncontracted_euler_first_bracket import gram,adj,root
from p05_doublet_gauge_spin32 import s,Z
from p05_six_silent_one_form_exact import dm

EDGES=list(combinations(range(8),2))
IDX={e:i for i,e in enumerate(EDGES)}


def add(d,x,c):
    for k,v in x.items():
        t=d.get(k,0)+c*v
        if t:d[k]=t
        elif k in d:del d[k]


def row(i,j,l,k):
    out={}
    for a,b in [(i,j)]+([(j,i)] if i!=j else []):
        if a==l or b==k:continue
        u=IDX[tuple(sorted((a,l)))];v=IDX[tuple(sorted((b,k)))]
        add(out,{(u,v):1},(1 if a<l else -1)*(1 if b<k else -1))
    return out


def bind_state():
    f,b,K=old()
    V,G,digest=gram(f)
    p=root()/'p05_doublet_uncontracted_euler_dual_full-20261202.json'
    h=sha256(p.read_bytes()).hexdigest()
    assert h=='8071cd4ba4cfba75c8f0ae0cc0710e98ebe80a79d2f51b4c298908305bdcdf48'
    c={(i,k):{} for i in range(8) for k in range(8)}
    for i,k,r,u,x in json.loads(p.read_bytes())['result']['witness']['entries']:
        v=s.sympify(x);c[i,k][r,u]=v;c[k,i][r,u]=-v
    C={ik:dm(s.SparseMatrix(278,32,d)) for ik,d in c.items()}
    V=list(map(dm,V)); G=dm(G); F=[dm(x[:,12:]) for x in f]
    X={(i,k):-(V[i]*F[k]) for i in range(8) for k in range(8)}
    Y={v:G*x+C[v] for v,x in X.items()}
    return X,Y,C,G,h,digest


def bind():
    X,Y,C,G,h,digest=bind_state()
    xl={ik:dm(adj(x.to_Matrix())) for ik,x in X.items()}
    cl={ik:dm(adj(x.to_Matrix())) for ik,x in C.items()}
    @lru_cache(maxsize=None)
    def one(i,l,j,k):return xl[i,l]*Y[j,k]+cl[i,l]*X[j,k]
    def literal(q):
        i,j,l,k=q
        r=one(i,l,j,k)
        if i!=j:r=r+one(j,l,i,k)
        return r
    return literal,h,digest


def main():
    literal,h,digest=bind()
    piv={}; checks=[]; cert=None
    for name,ps in [('diagonal',[(i,i) for i in range(8)]),('polarized',EDGES)]:
        dep=0; nv=0
        for i,j in ps:
            for l in range(8):
                for k in range(8):
                    q=(i,j,l,k);nv+=1
                    a=row(*q); d={q:Fraction(1)}
                    while a and (m:=min(a)) in piv:
                        c=a[m];b,p=piv[m];add(a,b,-c);add(d,p,-c)
                    if a:
                        t=Fraction(a[m]);piv[m]=({x:Fraction(y)/t for x,y in a.items()},
                                                {x:y/t for x,y in d.items()})
                        continue
                    dep+=1
                    # Exact dependency over all edge-Gram coefficients.
                    test={}
                    for x,w in d.items():add(test,row(*x),w)
                    assert not test
                    r=dm(Z(32,32))
                    for x,w in d.items():r=r+literal(x)*s.Rational(w.numerator,w.denominator)
                    if not r.is_zero_matrix:
                        e=sorted(r.to_Matrix().todok().items())[0]
                        cert=dict(stage=name,algebraic_dependency=[[list(x),str(w)] for x,w in sorted(d.items())],
                                  form_cell=list(e[0]),nonzero_target_for_ordered_witness=str(-e[1]),
                                  arbitrary_U_changes_annihilated=True)
                        break
                if cert:break
            if cert:break
        checks.append(dict(stage=name,scalar_charge_rows_processed=nv,dependencies_checked=dep,
                           edge_gram_constraint_rank_so_far=len(piv)))
        if cert:break
    print(json.dumps(dict(schema='p05-six-active-dual-free-U-edge-gram-v1',common_gram_sha256=digest,
       saved_return_sha256=h,paired_edge_count=28,stage_checks=checks,certificate=cert,
       scope='exact linear edge-Gram relaxation, not a nonlinear U fit'),indent=2))


if __name__=='__main__':main()
