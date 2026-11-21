#!/usr/bin/env python3
"""Independent gamma-trace/X/Y first-jet commutant replay."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from pathlib import Path

from certify_charge_channel_basis import permutation, product

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/direct_splitting_p04_form11_two_arrow_commutant_20261101"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


receipt_path=D/"receipt.json"
assert sha(receipt_path)=="73ae71c0471b35b299e70b0ad02bd31c6c8c8916e46ee04d8d82bcf5d13cd1ca"
producer=json.loads(receipt_path.read_text());assert producer["passed"]
x_path=ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/independent_v1.json"
assert sha(x_path)=="e88942ff4cdc5eeb0ccb0ef4eed55b67824cd7a610a2e87d7e9624f15b362467"
cov_path=ROOT/"results/direct_splitting_p04_aux_form1_composition_20261031/variance_canary.json"
assert sha(cov_path)=="0533b784bd42411f7f34ebe0bd1b60f26530529dcef4fed50465b72cb8762e75"
cov=json.loads(cov_path.read_text());assert cov["passed"] and cov["all_55_Lorentz_generators_including_10_boosts"]
source_path=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
assert sha(source_path)==producer["source_sha256"]
solution=json.loads(source_path.read_text());block=next(x for x in solution["per_irrep"] if x["irrep"]=="form1")
A=[[Fraction(x) for x in row] for row in block["coefficient_matrix"]]
gamma_path=ROOT/"docs/11d-offshell-work/P00/fixtures/H1760MJ1.bin"
if not gamma_path.exists():
    gamma_path=ROOT/json.loads((ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json").read_text())["gamma_source"]
assert sha(gamma_path)==producer["gamma_source_sha256"]
raw=gamma_path.read_bytes();offset=8+2*1024*8
gamma=[permutation(raw[offset+1024*i:offset+1024*(i+1)]) for i in range(11)]
charge=permutation(raw[offset+11*1024:offset+12*1024])
eta=[-1]+[1]*10
P=((Fraction(1,11),Fraction(-1,11)),(Fraction(-10,11),Fraction(10,11)))
assert [[str(x) for x in row] for row in P]==producer["P_A_trace_matrix"]
assert all(sum(P[i][k]*P[k][j] for k in (0,1))==P[i][j] for i in (0,1) for j in (0,1))


def add(out,key,value):
    z=out.get(key,0)+value
    if z:out[key]=z
    else:out.pop(key,None)


def old_trace(v,s):
    mid,sgn=gamma[v][s]
    return {(u,gamma[u][mid][0]):Fraction(eta[u]*sgn*gamma[u][mid][1],11) for u in range(11)}


def x_basis(v,s):
    out={}
    beta,sgn=charge[s]
    add(out,(0,v,beta),eta[v]*sgn)
    for axis in range(11):
        if axis==v:continue
        act=product(charge,product(gamma[v],gamma[axis]))
        beta,sgn=act[s]
        add(out,(1,axis,beta),sgn)
    return out


def p_trace_basis(v,s):
    out={}
    mid,sgn=gamma[v][s]
    for u in range(11):
        t,z=gamma[u][mid]
        add(out,(u,t),Fraction(eta[u]*sgn*z,11))
    return out


trace_checks=0;x_cells=0;x_nonzero=0
for v in range(11):
    for s in range(32):
        source=p_trace_basis(v,s)
        twice={}
        for (u,t),a in source.items():
            for key,b in p_trace_basis(u,t).items():add(twice,key,a*b)
        assert twice==source
        base=x_basis(v,s)
        left={}
        for (u,t),a in source.items():
            for key,b in x_basis(u,t).items():add(left,key,a*b)
        right={}
        for (copy,j,beta),a in base.items():
            for output in (0,1):add(right,(output,j,beta),P[output][copy]*a)
        assert left==right
        trace_checks+=1;x_cells+=len(set(left)|set(right));x_nonzero+=len(base)
assert trace_checks==352
assert x_cells==producer["X_full_intertwining_checked_cells"]==7744
assert x_nonzero==producer["X_base_nonzero_cells"]==3872

orders=list(permutations("Apu"))
def y_basis(copy,j,alpha):
    out={}
    for u in range(11):
        for spin in range(32):
            total=0
            words={"A":gamma[j],"p":gamma[0],"u":gamma[u]}
            for c,order in zip(A[copy],orders):
                action=[(i,1) for i in range(32)]
                for name in order:action=product(action,words[name])
                target,sign=action[alpha]
                if target==spin:total+=c*eta[u]*eta[j]*sign
            if total:out[(u,spin)]=total
    return out


first=None;nonzero=0
for j in range(11):
    for alpha in range(32):
        images=[y_basis(copy,j,alpha) for copy in (0,1)]
        for copy in (0,1):
            left={}
            for key,a in images[copy].items():
                for target,b in p_trace_basis(*key).items():add(left,target,a*b)
            right={}
            for inp in (0,1):
                for key,a in images[inp].items():add(right,key,P[inp][copy]*a)
            for key in sorted(set(left)|set(right)):
                delta=left.get(key,0)-right.get(key,0)
                if delta:
                    nonzero+=1
                    if first is None:
                        first={"form_axes":[j],"charge":alpha,"copy":copy,
                               "output_vector":key[0],"output_spinor":key[1],
                               "P32Y":str(left.get(key,0)),"YPA":str(right.get(key,0)),
                               "difference":str(delta)}
assert nonzero==producer["Y_first_jet_nonzero_commutator_cells"]==7744
assert first==producer["first_commutator_witness"]
result={
    "schema":"direct-p04-form11-two-arrow-independent-v1",
    "passed":True,
    "scope":"Independent pinned-gamma reconstruction of the old gamma-trace P32 projector, its 352 basis idempotence tests, full X intertwining PA X=X P32, and all first-momentum Y commutator cells. The nonzero first-jet residual excludes a nontrivial projector only for the frozen two-arrow form11 block with scalar old zero-momentum action. Higher momentum projector jets cannot alter this lowest-degree return equation. No enlarged return arrows, gauge quotient, closure, or irreducibility result.",
    "P32_basis_checks":trace_checks,"X_checked_cells":x_cells,"Y_nonzero_cells":nonzero,
    "first_witness":first,"producer_sha256":sha(receipt_path),
    "constant_X_independent_sha256":sha(x_path),"Lorentz_covariance_canary_sha256":sha(cov_path),
}
out=D/"independent_v1.json"
out.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(out,sha(out))
