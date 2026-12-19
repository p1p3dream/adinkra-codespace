#!/usr/bin/env python3
"""Independent character and Hilbert audit of regular four-form source-map module."""
import hashlib
import json
from collections import Counter
from itertools import combinations
from pathlib import Path

import p06_fourform_source_hom_exact_independent_audit as character
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
EXACT=P06/'actual-image-curvature-fourform-source-hom-exact-inventory.json'
NOTE=P06/'actual-image-curvature-fourform-regular-koszul-relation-audit-20261031.md'
PRODUCER=P06/'actual-image-curvature-fourform-koszul-finite-presentation.json'
OUT=P06/'actual-image-curvature-fourform-regular-koszul-rank-independent-audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert json.loads(EXACT.read_text())['free_C_s_rank']==310
    levels={n:fixture(max(n,32-n)) for n in range(33)}
    weights={label:character.highest(label) for data in levels.values() for label in data}
    shifts=character.rho_shifts()
    producer=json.loads(PRODUCER.read_text());assert producer['passed']
    rows=[]
    per_level=[]
    for k in range(6):
        form=Counter()
        for choice in combinations(range(11),k):
            w=character.ZERO
            for i in choice:w=character.add(w,character.V[i])
            form[w]+=1
        row=[]
        level_row={n:[] for n in levels}
        for m in range(10):
            harmonic=character.symmetric(m)
            for w,v in character.symmetric(m-2).items():harmonic[w]-=v
            source=character.tensor(+harmonic,form)
            mult={}
            for label,lam in weights.items():
                if lam is None:continue
                count=sum(sign*source.get(character.add(lam,delta),0)
                          for delta,sign in shifts.items())
                assert count>=0
                if count:mult[label]=count
            for n,data in levels.items():
                level_row[n].append(sum(mult.get(label,0)*copies
                                        for label,copies in data.items()))
            row.append(sum(level_row[n][-1] for n in levels))
        rows.append(row)
        per_level.append(level_row)
    ranks=[sum(row) for row in rows]
    assert ranks==[35,61,103,231,310,296]
    assert {str(k):v for k,v in enumerate(ranks)}==producer['free_C_s_ranks_E0_to_E5']
    assert rows[4]==[18,22,70,58,72,38,22,7,3,0]
    # Exact dual Koszul complex: 0->E0->E1->E2->E3->E4.
    # δ raises momentum degree one, so the Hilbert numerator of im δ3 is
    # t E3 - t² E2 + t³ E1 - t⁴ E0.
    primitive=[]
    for q in range(13):
        value=sum(sign*rows[k][q-shift]
                  for k,shift,sign in ((3,1,1),(2,2,-1),(1,3,1),(0,4,-1))
                  if 0<=q-shift<len(rows[k]))
        primitive.append(value)
    assert primitive[:9]==[0,18,21,24,40,29,13,6,3]
    assert all(value==0 for value in primitive[9:])
    assert sum(primitive)==154==ranks[3]-ranks[2]+ranks[1]-ranks[0]
    # Rebuild fixed source grades from primitive C[s] rows, not from the
    # producer's grade table. A factor s raises q by two at unchanged n.
    grade_controls={}
    for grade in (20,22,24,26):
        detail=[]
        for q in range(17):
            n=grade+2*q
            if n>32:break
            def hom(k,q0):
                if q0<0:return 0
                return sum(per_level[k][n][m] for m in range(q0+1)
                           if (q0-m)%2==0 and m<len(per_level[k][n]))
            four=hom(4,q)
            descend=hom(3,q-1)-hom(2,q-2)+hom(1,q-3)-hom(0,q-4)
            assert descend>=0
            detail.append({'q':q,'theta':n,'hom':four,'regular_descent':descend})
        assert detail==producer['grade_controls'][str(grade)]['rows']
        grade_controls[str(grade)]={'hom':sum(x['hom'] for x in detail),
                                    'regular_descent':sum(x['regular_descent'] for x in detail)}
        assert grade_controls[str(grade)]['hom']==producer['grade_controls'][str(grade)]['hom']
        assert grade_controls[str(grade)]['regular_descent']==producer['grade_controls'][str(grade)]['regular_descent']
    receipt={'schema':'p06-regular-fourform-koszul-rank-independent-audit-v1',
             'passed':True,'E_k_primitive_momentum_counts_k0_to5':rows,
             'E_k_free_C_s_ranks_k0_to5':ranks,
             'descending_fourform_primitive_momentum_counts_q0_to8':primitive[:9],
             'descending_fourform_free_C_s_rank':154,
             'grade_controls':grade_controls,
             'freeness_argument':'D4=im δ3 is a submodule of free E4 over PID C[s], hence free; exactness follows from regular-sequence dual Koszul complex and degreewise exact Spin invariants.',
             'scope':'Finite rank/Hilbert presentation of regular source-level G4 maps; not C_sigma, image-only descent, selector, or off-shell construction.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (EXACT,NOTE,PRODUCER)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
