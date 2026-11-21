#!/usr/bin/env python3
"""Exact B5 inventory screen for vector-parent scalar operators through grade 14."""
from collections import Counter
from fractions import Fraction
import hashlib
import json
from math import comb, prod
from pathlib import Path
import re
import sys

ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/'src/eleven_dimensional_prepotential.rs'
VALIDATION=ROOT/'results/adynkra_11d_prepotential_inventory_validation.json'
START='const LOWER_LEVEL_FIXTURES: [&str; 17] = ['

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def source_levels():
    text=SOURCE.read_text()
    assert text.count(START)==1
    body=text.split(START,1)[1].split('];',1)[0]
    quoted=re.findall(r'"([^"]*)"',body)
    assert len(quoted)==17
    levels=[]
    for raw in quoted:
        row=Counter()
        for token in raw.split():
            match=re.fullmatch(r'(?:(\d+)\*)?(\d{5})',token)
            assert match,token
            row[match.group(2)]+=int(match.group(1) or 1)
        levels.append(row)
    return body,levels

def label_sym(rank):
    assert 0<=rank<=9
    return str(rank)+'0000'

def b5_dimension(label):
    a=[int(x) for x in label]
    weight=[Fraction(sum(a[i:4]))+Fraction(a[4],2) for i in range(5)]
    rho=[Fraction(9-2*i,2) for i in range(5)]
    dimension=prod((weight[i]+rho[i])/rho[i] for i in range(5))
    dimension*=prod(((weight[i]+rho[i])**2-(weight[j]+rho[j])**2)
                    /(rho[i]**2-rho[j]**2)
                    for i in range(5) for j in range(i+1,5))
    assert dimension.denominator==1
    return int(dimension)

def v_tensor_sym(q):
    # Sym^q V = direct sum H_(q-2j). Orthogonal Pieri:
    # V tensor H_m = H_(m+1) + H_(m-1) + hook_(m,1) for m>=1.
    # For m=0, V tensor H_0=V.
    out=Counter()
    for m in range(q,-1,-2):
        if m==0:
            out['10000']+=1
        else:
            out[label_sym(m+1)]+=1
            out[label_sym(m-1)]+=1
            out[str(m-1)+'1000']+=1
    return out

def main(output):
    body,levels=source_levels()
    assert [b5_dimension(x) for x in ('00000','10000','00001','01000','20000','40000')]==[1,11,32,55,65,935]
    source_dimensions=[sum(mult*b5_dimension(label) for label,mult in row.items()) for row in levels]
    assert source_dimensions==[comb(32,n) for n in range(17)]
    validation=json.loads(VALIDATION.read_text())
    assert validation['source_levels_transcribed']==17
    assert len(validation['level_checks'])==33
    assert all(x['matches_exterior_power'] for x in validation['level_checks'])
    coefficient_dimensions={q:sum(mult*b5_dimension(label) for label,mult in v_tensor_sym(q).items())
                            for q in range(8)}
    assert coefficient_dimensions=={q:11*comb(10+q,q) for q in range(8)}
    rows=[]; first_new=None
    for degree in range(15):
        for n in range(min(degree,16)+1):
            if (degree-n)%2: continue
            q=(degree-n)//2
            candidates=v_tensor_sym(q)
            if n%2:
                # Center of Spin(11) acts -1 on odd exterior powers of S.
                rows.append({'degree':degree,'D_order':n,'momentum_order':q,
                             'reason':'odd-spinor central parity','matches':[]})
                continue
            matches=[]
            for label in sorted(set(levels[n])&set(candidates)):
                count=levels[n][label]*candidates[label]
                matches.append({'label':label,'source_multiplicity':levels[n][label],
                                'coefficient_multiplicity':candidates[label],
                                'channel_multiplicity':count,
                                'factorizes_through_p_dot_v':label=='00000'})
                if label!='00000' and first_new is None:
                    first_new={'degree':degree,'D_order':n,'momentum_order':q,
                               'label':label,'channel_multiplicity':count}
            rows.append({'degree':degree,'D_order':n,'momentum_order':q,
                         'candidate_labels':dict(sorted(candidates.items())),
                         'matches':matches})
    assert first_new=={'degree':14,'D_order':8,'momentum_order':3,
                       'label':'40000','channel_multiplicity':1}
    assert all(m['factorizes_through_p_dot_v']
               for row in rows if row['degree']<14 for m in row['matches'])
    assert sum(m['channel_multiplicity'] for row in rows if row['degree']==2
               for m in row['matches'])==1
    receipt={'schema':'offshell11-vector-scalar-grade-inventory-v2',
             'boundary':'Associated-graded Spin(11) channel inventory for polynomial coefficients in one momentum and PBW antisymmetric D symbols; degrees D=1,p=2. A character match is not an implemented operator or Q-descent certificate.',
             'source_table':'src/eleven_dimensional_prepotential.rs::LOWER_LEVEL_FIXTURES',
             'source_sha256':sha(SOURCE),
             'source_table_body_sha256':hashlib.sha256(body.encode()).hexdigest(),
             'validation_sha256':sha(VALIDATION),
             'source_level_dimensions':source_dimensions,
             'coefficient_space_dimensions':coefficient_dimensions,
             'orthogonal_pieri':'Sym^q V=sum_j H_(q-2j); V tensor H_m=H_(m+1)+H_(m-1)+hook_(m,1), m>=1; V tensor H_0=V',
             'first_nonfactorizing_representation_channel':first_new,
             'rows':rows}
    output=Path(output)
    if output.exists(): raise FileExistsError(output)
    output.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(output),'rows':len(rows),'first_new':first_new},sort_keys=True))

if __name__=='__main__': main(sys.argv[1])
