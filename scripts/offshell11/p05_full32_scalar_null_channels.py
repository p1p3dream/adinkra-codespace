"""Spin(9) and active-charge readout slots on the null theta filtration."""
from collections import Counter
from itertools import product,permutations
import json
def run():
    S=list(product((-1,1),repeat=4));z=(0,)*4
    a=[Counter({z:1})]+[Counter() for i in S]
    for i,w in enumerate(S):
        for j in reversed(range(i+1)):
            a[j+1].update({tuple(x+y for x,y in zip(k,w)):v for k,v in a[j].items()})
    rho=(7,5,3,1);sh=[]
    for p in permutations(range(4)):
        s=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        for f in S:
            sh.append((tuple(f[i]*rho[p[i]]-rho[i] for i in range(4)),s*(-1)**f.count(-1)))
    def m(d,h):return sum(s*d[tuple(x-y for x,y in zip(h,k))] for k,s in sh)
    targets={'44':(4,0,0,0),'84':(2,2,2,0),'128':(3,1,1,1)}
    counts=[[m(c,h) for h in targets.values()] for c in a]
    assert counts==counts[::-1] and counts[:3]==[[0,0,0],[0,0,0],[0,1,0]]
    assert [sum(c.values()) for c in a]==[__import__('math').comb(16,j) for j in range(17)]
    return dict(scope="Ambient necessary active-Clifford and Spin(9) slots by vanishing-half theta degree, not a selected field/gauge or K solution.",
                target_order=list(targets),counts_by_degree_0_to_16=counts)
if __name__=="__main__":print(json.dumps(run(),indent=2))
