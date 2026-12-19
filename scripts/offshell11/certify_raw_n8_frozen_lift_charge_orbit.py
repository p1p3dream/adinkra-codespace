#!/usr/bin/env python3
"""Compact exact rank lower bound on the frozen source witness's charge orbit."""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

DOCS=Path(__file__).resolve().parents[2]/'docs'
SOURCE=DOCS/'scalar-superfield-pure-spinor-raw-n8-spinor-source-lift-20261201.json'
SHA='4461da202ba90f121815b9a914e520445cd60895a49dd8d433983516dab63a01'


def main():
    data=SOURCE.read_bytes()
    assert sha256(data).hexdigest()==SHA
    row=json.loads(data)['witness']
    fields=defaultdict(F)
    for src in row['source_two_singlets']:
        for u,word,value in src:
            assert u.bit_count()%2==0 and len(set(word))==len(word)==8
            fields[u,tuple(word)]+=F(value)
    fields={k:v for k,v in fields.items() if v}
    assert len(fields)==row['common_support']==12896
    (u,I),a=min(fields.items())
    assert (u,I,a)==(0,(0,1,10,11,12,13,14,15),80)
    top=set(I)
    complement=tuple(i for i in range(16) if i not in top)
    cols=[]
    for n in range(9):
        for J in combinations(complement,n):
            proj={}
            for (v,O),c in fields.items():
                if u!=v or set(J)&set(O):continue
                if not top<=set(O)|set(J):continue
                word=O+J
                s=(-1)**sum(x>y for i,x in enumerate(word) for y in word[i+1:])
                proj[tuple(sorted(word))]=s*c
            out=tuple(sorted(I+J))
            assert set(proj)=={out} and abs(proj[out])==80
            cols.append([J,out,str(proj[out])])
    assert len(cols)==len({tuple(r[1]) for r in cols})==256
    parity=[sum(len(r[0])%2==p for r in cols) for p in (0,1)]
    assert parity==[128,128]
    # The projection above uses right exterior multiplication. Q for
    # a word differs only by a nonzero parity sign on this homogeneous
    # source. The other factor is the 256-dimensional active right Fock
    # module, with parity 128|128. Its full matrix algebra acts on the
    # single fixed nonzero right spectator.
    print(json.dumps(dict(
        schema='raw-n8-frozen-lift-right-charge-orbit-lower-bound-v1',
        source_lift_sha256=SHA, selected_left_fock_mask=u,octad=I,coefficient=str(a),
        complementary_radical_generators=complement,
        projected_radical_words=cols,projected_radical_rank=256,
        derived_active_simple_count_lower_bound=256,
        conditional_euler_kernel_dimension_lower_bound_by_parity=[32768,32768],
        hypothesis='E(k) kills the frozen lift and the actual gauge-quotient Euler kernel is invariant under the literal strict right charges.',
    ),separators=(',',':')))


if __name__=='__main__':main()
