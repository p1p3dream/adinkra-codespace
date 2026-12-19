#!/usr/bin/env python3
"""Independent signed-gamma X-map source rank audit for repeated forms."""

import hashlib
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from certify_charge_channel_basis import permutation, product

ROOT=Path(__file__).resolve().parents[2]
P=ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json"
S=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


assert sha(P)=="c617cbbe60a7e649362313ce29d5d7aa956582c799bd33d4a11c1af60d20e898"
producer=json.loads(P.read_text());assert producer["passed"]
assert sha(S)==producer["source_sha256"]
solution=json.loads(S.read_text());assert solution["passed"]
gamma_path=ROOT/producer["gamma_source"]
assert sha(gamma_path)==producer["gamma_source_sha256"]
raw=gamma_path.read_bytes();offset=8+2*1024*8
gamma=[permutation(raw[offset+1024*i:offset+1024*(i+1)]) for i in range(11)]
charge=permutation(raw[offset+11*1024:offset+12*1024])
eta=[-1]+[1]*10


def word(axes):
    out=[(i,1) for i in range(32)]
    for a in axes:out=product(out,gamma[a])
    return out


def rank_sparse(rows,p):
    pivots={}
    for original in rows:
        row={c:v%p for c,v in original.items() if v%p}
        while row:
            c=min(row)
            if c in pivots:
                pivot=pivots[c];q=row[c]*pow(pivot[c],-1,p)%p
                for k,v in pivot.items():
                    z=(row.get(k,0)-q*v)%p
                    if z:row[k]=z
                    else:row.pop(k,None)
            else:pivots[c]=row;break
    return len(pivots),hashlib.sha256(",".join(map(str,sorted(pivots))).encode()).hexdigest()


blocks=[]
for k,block in zip((1,2,3),producer["blocks"]):
    assert block["irrep"]==f"form{k}"
    forms=list(combinations(range(11),k));dim=len(forms)
    assert dim==block["dimension"]
    rows=[{} for _ in range(2*dim)]
    entries=0
    for vector in range(11):
        for j,axes in enumerate(forms):
            if vector in axes:
                others=tuple(a for a in axes if a!=vector)
                signed=product(charge,word(others))
                sign=eta[vector]*(-1 if axes.index(vector)%2 else 1)
                copy=0
            else:
                signed=product(charge,word((vector,)+axes))
                sign=1
                copy=1
            row=rows[copy*dim+j]
            for spin,(beta,value) in enumerate(signed):
                assert value in (-1,1)
                col=beta*352+vector*32+spin
                row[col]=row.get(col,0)+sign*value
                if row[col]==0:del row[col]
                entries+=1
    assert entries==block["full_constant_X_surjection"][0]["source_entries"]
    ranks={}
    for prime in (65521,65537):
        r,pivot_sha=rank_sparse(rows,prime)
        assert r==2*dim==block["full_constant_X_surjection"][0]["target_dimension"]
        expected=next(x for x in block["full_constant_X_surjection"] if x["prime"]==prime)
        assert pivot_sha==expected["pivot_column_sha256"]
        ranks[str(prime)]=r
    first,second=block["physical_source_X_minor"]["first"],block["physical_source_X_minor"]["second"]
    assert first["input_vector"]==second["input_vector"]==0
    assert first["input_spinor"]==second["input_spinor"]==0
    for cell in (first,second):
        j=cell["output_form_index"]
        assert list(forms[j])==cell["output_form_axes"]
        beta=cell["output_charge"]
        col=beta*352+cell["input_vector"]*32+cell["input_spinor"]
        assert [rows[copy*dim+j].get(col,0) for copy in (0,1)]==cell["two_X_values"]
    a,b=first["two_X_values"],second["two_X_values"]
    assert a[0]*b[1]-a[1]*b[0]==block["physical_source_X_minor"]["minor"]
    frame=block["displayed_return_frame_minor"]
    source_block=next(x for x in solution["per_irrep"] if x["irrep"]==f"form{k}")
    i,j=frame["columns"]
    vals=[[Fraction(source_block["coefficient_matrix"][r][c]) for c in (i,j)] for r in (0,1)]
    assert [[str(x) for x in row] for row in vals]==frame["values"]
    determinant=vals[0][0]*vals[1][1]-vals[0][1]*vals[1][0]
    assert str(determinant)==frame["minor"] and determinant
    blocks.append({"irrep":f"form{k}","target_dimension":2*dim,
                   "modular_ranks":ranks,"source_entries":entries,
                   "physical_X_minor":block["physical_source_X_minor"]["minor"],
                   "return_frame_minor":str(determinant)})

result={
    "schema":"direct-p04-repeated-form-projector-independent-v1",
    "passed":True,
    "scope":"Independent pinned signed-gamma/charge reconstruction of the full constant X maps to two copies of forms 11,55,165. All target rows have full rank modulo two primes, exact two-cell physical X minors and return coefficient minors match. Conditional one-arrow consequence assumes scalar old-fermion action; no nonscalar old projector, gauge quotient, closure, or irreducibility verdict.",
    "blocks":blocks,"producer_sha256":sha(P),"gamma_source_sha256":sha(gamma_path),
    "solution_sha256":sha(S),
}
out=ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/independent_v1.json"
out.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(out,sha(out))
