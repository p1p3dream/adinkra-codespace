"""Null rotations on the ordinary 5D potential quotient. No source Euler equations."""
from itertools import combinations
import json
from sympy import Matrix, eye, zeros

def null_rotations(degree):
    # Quotient by the covector p; use a null coframe (p,n,e1,e2,e3)
    # with p.n=1. N_i n=e_i, N_i e_j=-delta_ij p before quotient.
    basis=list(combinations(range(4),degree))  # 0=n, 1..3=screen
    gens=[]
    for i in range(1,4):
        G=zeros(len(basis))
        for j,indices in enumerate(basis):
            if 0 not in indices or i in indices:continue
            t=[i if k==0 else k for k in indices]
            sign=(-1)**sum(x>y for a,x in enumerate(t) for y in t[a+1:])
            G[basis.index(tuple(sorted(t))),j]=sign
        gens.append(G)
    joint=Matrix.vstack(*gens)
    screen=[j for j,t in enumerate(basis) if 0 not in t]
    assert joint.rank()==len(basis)-len(screen)
    assert joint[:,screen]==zeros(joint.rows,len(screen))
    return dict(quotient_dim=len(basis),joint_translation_rank=joint.rank(),
                fixed_dim=len(screen))

def main():
    V=null_rotations(1); B=null_rotations(2)
    cases=[]
    for r in range(5):
        a,b=(4-r)*V['fixed_dim'],r*B['fixed_dim']
        assert a<12 or b<6
        cases.append(dict(two_forms=r,old_vector_curl_ceiling=a,old_tensor_curl_ceiling=b))
    print(json.dumps(dict(schema='p05-injective-four-partner-little-group-v1',
        null_rotation_tests=[V,B],required_old_curl_ranks=[12,6],cases=cases),indent=2))

if __name__=='__main__':main()
