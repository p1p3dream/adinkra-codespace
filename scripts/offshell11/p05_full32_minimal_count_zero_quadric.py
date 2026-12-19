#!/usr/bin/env python3
"""Identify the count-zero gravitational ring and check the active differential square."""
from collections import defaultdict
import json
import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as gram
import build_quartic_pure_spinor_raw_n8_m3_pivot_rows as pc

rows=defaultdict(lambda:defaultdict(int))
for (i,j,r),v in gram.load_gamma().items():
    if r!=1 or min(i,j)<16:continue
    for word,c in v.items():
        rows[word][tuple(sorted((i-16,j-16)))]+=c
nonzero={w:{m:c for m,c in terms.items() if c} for w,terms in rows.items()}
nonzero={w:d for w,d in nonzero.items() if d}
assert set(nonzero)=={(1,)}
q=nonzero[(1,)]
assert set(q)=={(j,15-j) for j in range(8)} and set(q.values())=={4,-4}
for u in range(256):
    sq=defaultdict(int)
    for i in range(16):
        for v,s in pc.g(i,u).items():
            for j in range(16):
                for w,c in pc.g(j,v).items():sq[tuple(sorted((i,j))),w]+=s*c
    assert {key:2*c for key,c in sq.items() if c}=={(m,u):c for m,c in q.items()}
print(json.dumps(dict(gamma_sha256=gram.GAMMA_SHA,active_vector_word=1,
                     q=[[i,j,c] for (i,j),c in sorted(q.items())],
                     all_masks_checked=256,square_over_q="1/2"),indent=2))
