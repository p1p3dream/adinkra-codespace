"""Index on closed radical-word images: bilateral single-link symmetrizer test."""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json


def val(mask, word, w):
    # Coefficients of distinct radical actions: contraction on occupied bits,
    # delta times creation on the others. Endpoint weights telescope.
    return (word & ~mask).bit_count() + w[mask] - w[mask ^ word]


def rank(word, w):
    # Each column maps to its own XOR target; rank counts unit coefficients.
    return sum(val(s,word,w)==0 for s in range(len(w)))


def stable(w,n):
    return all(val(s,1<<j,w)>=0 for s in range(1<<n) for j in range(n))


def run():
    p=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05"
    raw=(p/"p05_full32_bilateral_single_defect-20261203.json").read_bytes()
    digest=sha256(raw).hexdigest()
    assert digest=="acc579b1f77c1054a2422697dfaa9c112d5888267a57f23071ccaa44e527badd"
    n=16
    v=[0]*(1<<n)
    l=v.copy()
    l[-1]=1
    data={}
    for d in (1,2,16):
        word=(1<<d)-1
        a,b=rank(word,l)*256,rank(word,v)*256
        data[str(d)]={"left":a,"right":b,"forward_index":a-b,"dual_backward_index":b-a}
    assert [data[str(d)]["forward_index"] for d in (1,2,16)]==[0,-256,-256]
    # Every normalized stable weight on the three-dimensional Boolean cube.
    # When adding a new word its predecessors have already been assigned.
    n=3
    counts={-1:0,1:0}
    lattices=links=0
    def walk(w):
        nonlocal lattices,links
        s=len(w)
        if s != 1<<n:
            pred=[w[s^(1<<j)] for j in range(n) if s>>j&1]
            for a in range(max(pred),min(pred)+2):
                walk(w+[a])
            return
        assert stable(w,n)
        lattices+=1
        for a in range(1<<n):
            u=w.copy()
            u[a]+=1
            if not stable(u,n):
                continue
            links+=1
            for i,j in combinations(range(n),2):
                word=(1<<i)|(1<<j)
                c=val(a,word,w)
                assert c in (0,1) and c+val(a^word,word,w)==2
                diff=rank(word,u)-rank(word,w)
                assert diff==2*c-1
                counts[diff]+=1
    walk([0])
    return dict(link_sha256=digest, archived_word_image_data=data,
                small_all_normalized_lattices=lattices,small_valid_single_word_shrinks=links,
                small_two_word_checks_by_rank_change=counts,
                scope="Bounded invertible same-domain Ward reference symmetrizing the specified two transfers on a componentwise bilateral chain; no site-permutation restriction. Generalized rank jump only for a stable single-word shrink in monomial exterior lattices.")


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
