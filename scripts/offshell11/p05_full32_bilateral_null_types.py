"""Word-level head and socle for the two null site modules (active factor suppressed)."""
import json
from hashlib import sha256
from pathlib import Path

P=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'

def site(n,weighted):
    full=(1<<n)-1
    f=lambda m:int(weighted and m==full)
    def apply(m,j):
        bit=1<<j
        u=m^bit
        exponent=int(not (m & bit))+f(m)-f(u)
        assert exponent in (0,1)
        return (u,(-1)**((m & (bit-1)).bit_count())) if exponent==0 else (None,0)
    outputs=set()
    soc=[]
    for m in range(full+1):
        killed=True
        for j in range(n):
            u,_=apply(m,j)
            if u is not None:
                killed=False
                outputs.add(u)
        if killed:soc.append(m)
    top=sorted(set(range(full+1))-outputs)
    # Every individual q_j is a partial signed permutation, so these
    # coordinate counts compute the common kernel and the quotient.
    if weighted:
        assert set(top)=={full^(1<<j) for j in range(n)} and soc==[0,full]
        # Check all columns of all length-(n-1) words, not just their
        # restriction to the head. Each creation costs one delta; the two
        # endpoint weights telescope across the intervening arrows.
        for word in top:
            surviving = []
            for m in range(full+1):
                target = m ^ word
                valuation = (word & ~m).bit_count() + f(m) - f(target)
                assert valuation >= 0
                if valuation == 0:
                    surviving.append((m, target))
            assert surviving == [(word, 0)]
        for a in top:
            for b in top:
                u,coef=b,1
                for j in range(n):
                    if (a>>j)&1:
                        u,sg=apply(u,j)
                        coef*=sg
                        if u is None:break
                assert (abs(coef),u if coef else None)==((1,0) if a==b else (0,None))
    else:
        assert top==[full] and soc==[0]
    return dict(head=len(top),socle=len(soc),dimension=full+1)

def run():
    raw=(P/'p05_full32_bilateral_single_defect-20261203.json').read_bytes()
    h=sha256(raw).hexdigest()
    assert h=='acc579b1f77c1054a2422697dfaa9c112d5888267a57f23071ccaa44e527badd'
    return dict(input_sha256=h,weighted=site(16,True),regular=site(16,False),
                weighted_top_detecting_contraction_matrix_rank=16,
                weighted_power_15_image_dimension=1,
                scope="Archived two site types at null; Hilbert Fredholm conclusion uses the separate module and closed-range proof.")
if __name__=='__main__':print(json.dumps(run(),indent=2))
