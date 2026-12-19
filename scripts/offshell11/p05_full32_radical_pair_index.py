"""Exact projected covolumes for the two-word index identity."""
import json
from hashlib import sha256
from itertools import combinations,product
from pathlib import Path
import sympy as s

def run():
    path=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05/p05_full32_oblique_elementary_link-20261203.json"
    digest=sha256(path.read_bytes()).hexdigest()
    assert digest=="f4294fab965fa6cc98ff590ba1de81ded0f29a17c678a7d3348a6fe0a51dd302"
    t=s.Symbol("delta", real=True)
    def q(j):
        out=s.zeros(4)
        for a in range(4):
            out[a^(1<<j),a]=(-1)**((a&((1<<j)-1)).bit_count())*(1 if a&(1<<j) else t)
        return out
    Q=[q(0),q(1)]
    W=Q[0]*Q[1]
    assert W**2==-t**2*s.eye(4)
    def val(x):
        n,d=s.fraction(s.cancel(x))
        return min(i[0] for i in s.Poly(n,t).monoms())-min(i[0] for i in s.Poly(d,t).monoms())
    def projected_vol(P,C):
        rows=list(P.T.rref()[1])
        A=(P*C)[rows,:]
        ds=[s.expand(A[:,I].det()) for I in combinations(range(A.cols),len(rows))]
        return min(val(x) for x in ds if x!=0)
    def test(C):
        w=(C.inv()*W*C).applyfunc(s.cancel)
        P=[(s.eye(4)+u*s.I*W/t)/2 for u in (1,-1)]
        projected=[projected_vol(p,C)-projected_vol(p,s.eye(4)) for p in P]
        orders=val(C.det())
        ranks=[m.subs(t,0).rank() for m in (W,w)]
        assert projected[0]==projected[1]
        assert orders==sum(projected)+ranks[1]-ranks[0]
        return [int(orders),list(map(int,projected)),list(map(int,ranks))]
    tests=[]
    for degrees in product(range(3),repeat=3):
        w=(0,)+degrees
        if not all(0<=w[a | 1<<j]-w[a]<=1 for a in range(4) for j in (0,1)):
            continue
        C=s.diag(*(t**k for k in w))
        tests.append(test(C))
    # In the complex-only countercontrol the eigenline indices are unequal.
    D=s.diag(1,t);Z=s.diag(s.I*t,-s.I*t);C0=s.eye(2)
    ix=[projected_vol(p,D)-projected_vol(p,C0) for p in
        [(C0+z*s.I*Z/t)/2 for z in (1,-1)]]
    assert sorted(ix)==[0,1] and Z.subs(t,0).rank()==(D.inv()*Z*D).subs(t,0).rank()==0
    return dict(oblique_receipt=digest,real_examples_length_projected_indices_null_ranks=tests,
                unmatched_complex_projected_indices=list(map(int,ix)),
                scope="Projector-index calculation for a finite strict equal-square anticommuting pair. Arbitrary finite colength requires proof, not finite testing.")
if __name__=='__main__':print(json.dumps(run(),indent=2))
