"""Exact Clifford word reductions modulo the gamma trace of a spinor-valued two-form."""
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import json
import sympy as s
n=16
pairs=list(combinations(range(n),2))
def word(seq):
    mask=0; c=1
    for i in seq:
        c*=(-1)**((mask>>(i+1)).bit_count());mask^=1<<i
    return c,mask
def run():
    results=[]
    for r in range(4):
        I=tuple(range(r)); mi=word(I)[1]
        D=s.zeros(len(pairs),n);V=s.zeros(len(pairs),1);W=s.zeros(len(pairs),1)
        for row,(a,b) in enumerate(pairs):
            coeff,w=word((a,b)+I);V[row]=coeff
            assert w==mi^(1<<a)^(1<<b)
            for u,v,sgn in [(a,b,1),(b,a,-1)]:
                m=mi^(1<<v)
                pre=tuple(i for i in range(n) if (1<<i)&m)
                c,w=word(pre+(u,))
                assert w==mi^(1<<a)^(1<<b)
                D[row,v]=sgn*c
            if r>=2 and a in I and b in I:
                k=tuple(i for i in I if i not in (a,b))
                perm=k+(a,b)
                sg=(-1)**sum(i>j for i,j in combinations(perm,2))
                W[row]=-4*sg
        rd=D.rank();assert D.row_join(V-W).rank()==rd
        assert D.row_join(V).rank()==rd+(r>=2)
        results.append([r,rd,D.row_join(V).rank()])
    # The two physical intertwiners occur once per right copy: spectator S16 is
    # 44+84+128, and exterior^2 of the 16 axes is 36+84 under Spin(9).
    p=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05/p05_full32_scalar_null_channels-20261203.json"
    raw=p.read_bytes();data=json.loads(raw)
    assert data['counts_by_degree_0_to_16'][:4]==[[0,0,0],[0,0,0],[0,1,0],[0,0,1]]
    return dict(ambient_slot_sha=sha256(raw).hexdigest(),trace_rank_and_augmented=list(results),
        rank_two_symbol_multiplier=-4,rank_three_wedge_multiplier=-4,
        injectivity_contraction_of_wedge_on_tracefree=n-4,
        expected_ordinary_type_multiplicity=2,trait_theta_degrees=[2,3],
        scope="Associated grading of the full 120 isotype along the specified null trait. Not an Euler kernel or full physical readout.")
if __name__=="__main__":print(json.dumps(run(),indent=2))
