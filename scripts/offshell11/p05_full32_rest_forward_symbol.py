"""Exact highest-weight test for the degree-two graviton entrance of the 120 twist."""
from collections import defaultdict,deque
from itertools import combinations
from functools import lru_cache
import json
import sympy as s

S=[i for i in range(32) if i.bit_count()%2]
W=list(combinations(S,2)); N=len(W)
WI={w:i for i,w in enumerate(W)}
def wt(i):return tuple(2*((i>>j)&1)-1 for j in range(5))
def add(a,b,sg=1):return tuple(x+sg*y for x,y in zip(a,b))
def ladder(i,j,create):
    if ((i>>j)&1)==create:return None
    return i^(1<<j),(-1)**((i% (1<<j)).bit_count())
@lru_cache(None)
def spin(i,r,down):
    ops=[(r+1,False),(r,True)] if r<4 else [(4,True),(3,True)]
    if down:ops=[(j,not e) for j,e in reversed(ops)]
    c=1
    for j,e in ops:
        ans=ladder(i,j,e)
        if ans is None:return []
        i,v=ans;c*=v
    return [(i,c)]
@lru_cache(None)
def on_w(i,r,down):
    a=W[i];o=[]
    for slot in range(2):
        for b,c in spin(a[slot],r,down):
            pair=list(a);pair[slot]=b
            if pair[0]==pair[1]:continue
            o.append((WI[tuple(sorted(pair))],c*(1 if pair[0]<pair[1] else -1)))
    return o
def clean(d):return {k:v for k,v in d.items() if v}
def act(M,r,down):
    d=defaultdict(int)
    for (i,j),v in M.items():
        for k,c in on_w(i,r,down):d[k,j]+=c*v
        for k,c in on_w(j,r,not down):d[i,k]-=c*v
    return clean(d)
def combine(vec,coef):
    d=defaultdict(int)
    for a,c in zip(vec,coef):
        for k,v in a.items():d[k]+=c*v
    return clean(d)
def null(maps):
    keys=sorted(set().union(*(d.keys() for d in maps)))
    return s.Matrix(len(keys),len(maps),lambda i,j:maps[j].get(keys[i],0)).nullspace()
def raised(M):
    return {(r,k):v for r in range(5) for k,v in act(M,r,False).items()}
def keep(B,v):
    if not v:return False
    keys=sorted(set(v).union(*(b.keys() for b in B)))
    mat=s.Matrix(len(keys),len(B)+1,lambda i,j:(B+[v])[j].get(keys[i],0))
    return mat.rank()>len(B)
def calc():
    weights=[add(wt(i),wt(j)) for i,j in W]
    h=(4,0,0,0,0);g=(3,1,1,1,-1)
    units=[{(i,j):1} for i in range(N) for j in range(N) if add(weights[i],weights[j],-1)==h]
    ns=null([raised(m) for m in units]);assert len(ns)==1
    H=combine(units,ns[0]);assert not raised(H)
    basis=defaultdict(list);basis[h]=[H];stack=deque([(h,H)])
    roots=[tuple(2*(int(j==r)-int(j==r+1)) for j in range(5)) for r in range(4)]+[(0,0,0,2,2)]
    while stack:
        k,v=stack.popleft()
        for r in range(5):
            kk=add(k,roots[r],-1);vv=act(v,r,True)
            if vv and keep(basis[kk],vv):
                basis[kk].append(vv);stack.append((kk,vv))
    assert sum(map(len,basis.values()))==54
    # Highest-weight gamma-traceless channel in S tensor H.
    panel=[(i,v) for i in S for v in basis[add(g,wt(i),-1)]]
    def upper(i,v):
        d=defaultdict(int)
        for r in range(5):
            for j,c in spin(i,r,False):
                for k,a in v.items():d[r,j,k]+=a*c
            for k,a in act(v,r,False).items():d[r,i,k]+=a
        return clean(d)
    coeff=null([upper(i,v) for i,v in panel]);assert len(coeff)==1
    def wedge(i,v):
        d=defaultdict(int)
        for (a,b),c in v.items():
            j,k=W[a]
            if i!=j and i!=k:
                d[tuple(sorted((i,j,k))),b]+=(-1)**(int(i>j)+int(i>k))*c
        return clean(d)
    image=combine([wedge(i,v) for i,v in panel],coeff[0]);assert image
    # Scalar type: use the identity of End(W) as an independent control.
    ident={(i,i):1 for i in range(N)};assert not raised(ident)
    tr=wedge(31,ident);assert tr
    k=min(image)
    return dict(twist="dual exterior square of positive spinor, dimension 120",
        graviton_component_dimension=54,weight_panel_columns=len(panel),
        gamma_highest_line_dim=1,wedge_image_nonzero_cells=len(image),
        highest_witness=dict(three_spinor_masks=k[0],dual_pair_masks=W[k[1]],value=str(image[k])),
        trace_creation_nonzero_cells=len(tr),scope="complex rest-frame forward creation channel; no physical coefficient, action or global lift assumed")
if __name__=='__main__':print(json.dumps(calc(),indent=2))
