#!/usr/bin/env python3
"""Independent exact matrix check of the archived 47/31 common-input witness."""
import hashlib
import json
from pathlib import Path
from sympy import Matrix, Rational, zeros

base=Path(__file__).resolve().parents[2]/'docs'/'scalar-superfield-pure-spinor-raw-n8-'
read=lambda n:json.loads(Path(str(base)+n+'-20261201.json').read_text())
mat=lambda rows:Matrix([[Rational(x) for x in r] for r in rows])
vec=lambda row:Matrix([Rational(x) for x in row])
old=read('m2-first-join')
tri=read('m2-channel-screen')
target=read('actual-image')
receipt=Path(str(base)+'m2-fixed-hit-20261201.json').read_bytes()
assert hashlib.sha256(receipt).hexdigest()=='894b236952c917e96632110e7b5ced82364f402a769a3cb96fc25dbdcf401dd2'
tested=json.loads(receipt)
assert tested['input_ratio']==[1,1] and tested['physical_axis_reached']
A=tested['reconstruction']
assert A is not None
d=mat([r[:-1] for r in target['exact_image_and_field_rows']])
y=vec(tri['relaxed_hit']['nonexact_witness']['field'])
J=[]
for g,new,fst,last,part in (
        (3,'field','upper_two_products_Y3','m2_two_products',tri['checked'][0]['field_products']),
        (4,'closure','upper_two_products_d3','m2_two_closure_columns',tri['relaxed_hit']['closure_products'])):
    L=mat([[*(Rational(x)+Rational(z) for x,z in zip(a,b)),sum(map(Rational,c)),sum(map(Rational,t))]
           for (a,b),c,t in zip(old[fst],old[last],part)])
    for n in A['selected_columns']:
        L=L.row_join(vec(n[new]))
    J.append(L)
xl,xc=vec(A['operator_coefficients']),vec(A['degree_two_primitive_coefficients'])
assert Matrix.hstack(xl,xl).rank()==1
assert J[1]*xl==zeros(31,1)
assert J[0]*xl==vec(A['extracted_field'])
assert d*xc==vec(A['exact_correction'])
assert J[0]*xl+d*xc==y==vec(A['reference_field'])
assert d.rank()==12 and d.row_join(J[0]*xl).rank()==13
assert [d.row_join(J[0]).rank(),J[1].rank()]==A['complete_field_closure_ranks']
print('47/31 rows verified; exact ranks',d.rank(),d.row_join(J[0]*xl).rank())
