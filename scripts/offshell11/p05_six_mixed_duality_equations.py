"""Doubled 5D bosonic equations for the measured H,T plane; not an action."""
import json
from itertools import combinations
from sympy import Matrix, eye, zeros, diag

indices = [list(combinations(range(5), k)) for k in range(6)]
eta = (-1, 1, 1, 1, 1)

def wedge(p, k):
    return Matrix([[sum((-1)**s*p[j] for s,j in enumerate(out)
                        if out[:s]+out[s+1:]==inp)
                    for inp in indices[k]] for out in indices[k+1]])

star = zeros(10)
for i, row in enumerate(indices[3]):
    col = tuple(j for j in range(5) if j not in row)
    seq = row + col
    inv = sum(x > y for j,x in enumerate(seq) for y in seq[j+1:])
    star[i,indices[2].index(col)] = (-1)**inv * eta[col[0]] * eta[col[1]]

def check(p, screen=None):
    d0,d1,d2,d3 = [wedge(p, k) for k in range(4)]
    # H=i h on the measured plane; use h as normalized vector below.
    D = (-star*d1).row_join(d2)
    G = diag(d0,d1)
    M = d3*star*d1  # independent Maxwell field A
    assert D*G==zeros(10,6) and M*d0==zeros(5,1)
    assert d3*D==(-M).row_join(zeros(5,10))
    r = 15-D.rank()-G.rank()
    ra = 5-M.rank()-d0.rank()
    assert r==ra==(3 if screen else 0)
    if screen:
        waves = []
        for j,h in enumerate(screen):
            u,v = (screen[(j+a)%3] for a in (1,2))
            t = wedge(u,1)*v
            waves.append(h.col_join(t))
        W=Matrix.hstack(*waves)
        assert D*W==zeros(10,3) and G.row_join(W).rank()==G.rank()+3
        # Untouched vector or tensor alone is not the measured wave.
        for j in range(3):
            assert D[:,:5]*W[:5,j]!=zeros(10,1) and D[:,5:]*W[5:,j]!=zeros(10,1)
        # Both summands have nonzero curvatures on the entire polarization basis.
        assert (d1*W[:5,:]).rank()==(d2*W[5:,:]).rank()==3
        assert (M*Matrix.hstack(*screen))==zeros(5,3)
    return dict(p=list(map(int,p)),duality_rank=D.rank(),gauge_rank=G.rank(),
                mixed_waves=r,independent_Maxwell_waves=ra)

if __name__=='__main__':
    u = [eye(5)[:,j] for j in range(5)]
    cases=[check(u[0]),check(u[1]),check(u[0]+u[1],u[2:5]),
           check(u[0]+u[2],[-u[1],u[3],u[4]])]
    print(json.dumps(dict(schema='p05-doubled-bosonic-equations-v1',cases=cases),indent=2))
