#!/usr/bin/env python3
"""Independent two-row exact N_old witness on typed h3 type768 sources."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-physical-source.json"
RANK = P06 / "actual-image-curvature-fourform-grade24-h3-type768-nold-rank.json"
OUT = P06 / "actual-image-curvature-fourform-grade24-h3-type768-nold-independent-audit.json"
ROWS = ((15,1196),(63,764))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(out,key,value):
    a,b=out.get(key,(0,0))
    z=(a+value[0],b+value[1])
    if z==(0,0): out.pop(key,None)
    else: out[key]=z


def mul(x,y):
    return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def radial_pair_word(a,b,state):
    sign1,mid=cd.prime_act(b,state)
    sign2,terminal=cd.prime_act(a,mid)
    out={}
    if sign1*sign2: out[terminal]=sign1*sign2
    contraction=cd.radial_b(a,b)
    if contraction: out[state]=out.get(state,0)-contraction
    return {key:value for key,value in out.items() if value}


def fock_source(records,dual,inverse):
    out={}
    for physical,a,b,re,im in records:
        for radical,rcoef in radial_pair_word(a,b,dual).items():
            for active,acoef in inverse[128+physical].items():
                z=mul((re,im),acoef)
                add(out,(active<<8)|radical,(rcoef*z[0],rcoef*z[1]))
    return out


def q2(out):
    result={}
    for key,value in out.items():
        f,r=key>>8,key&255
        for a in range(16):
            sf,nf=cd.prime_act(15-a,f)
            sr,nr=cd.prime_act(a,r)
            coefficient=-cd.radial_b(a,15-a)*sf*sr
            if coefficient: add(result,(nf<<8)|nr,(coefficient*value[0],coefficient*value[1]))
    return result


def project_q3(source):
    current=source
    for m in range(9):
        if m==3: continue
        nxt=q2(q2(current))
        for key,value in current.items(): add(nxt,key,(-4*m*m*value[0],-4*m*m*value[1]))
        current=nxt
    check=q2(q2(current))
    for key,value in current.items(): add(check,key,(-36*value[0],-36*value[1]))
    assert not check
    return current


def b8_terms():
    manifest=json.loads((cd.WEYL/"receipt.json").read_text())
    terms=defaultdict(int)
    for v in (1,6):
        path=cd.WEYL/f"physical-vector-{v:02d}.bin"
        assert sha(path)==manifest["binary_payload_sha256_by_physical_vector"][str(v)]
        blob=path.read_bytes()
        version,index,count,denominator,degree=struct.unpack_from("<IIIII",blob,8)
        assert (version,index,denominator,degree)==(1,v,130,7)
        for j in range(count):
            _,mask,coefficient=struct.unpack_from("<BIq",blob,28+13*j)
            terms[mask]+=coefficient
    return [(mask,z) for mask,z in terms.items() if z]


def word_on_fock(mask,state,charge):
    f,r=state>>8,state&255
    factor=1
    for label in range(31,-1,-1):
        if not(mask>>label&1):continue
        mapped,sgn=charge[label]
        factor*=sgn
        if mapped<16:
            if f.bit_count()%2:factor=-factor
            step,r=cd.prime_act(mapped,r)
        else:
            step,f=cd.g_act(mapped-16,f)
        factor*=step
        if not factor:return None,0
    return (f<<8)|r,factor


def b8_row(projected,target,terms,charge):
    total=(0,0)
    for mask,z in terms:
        for state,value in projected.items():
            output,factor=word_on_fock(mask,state,charge)
            if output==target and factor:
                total=total[0]+z*factor*value[0],total[1]+z*factor*value[1]
    reference=projected.get(target,(0,0))
    return total[0]-15360*reference[0],total[1]-15360*reference[1]


def main():
    saved=json.loads(RANK.read_text())
    assert sha(SOURCE)==saved["typed_source_sha256"]
    sources=json.loads(SOURCE.read_text())["sources"]
    _,inverse=cd.read_join()
    terms=b8_terms()
    charge=cd.charge_dual()
    matrix=[]
    q3_support=[]
    for dual,target in ROWS:
        row=[]
        for seed in sources:
            source=fock_source(seed["records"],dual,inverse)
            projected=project_q3(source)
            row.append(b8_row(projected,target,terms,charge))
            q3_support.append(len(projected))
        matrix.append(row)
    assert matrix==[[tuple(z) for z in row] for row in saved["matrix_gaussian_integers"]]
    a,b=matrix[0]
    c,d=matrix[1]
    determinant=mul(a,d)
    other=mul(b,c)
    determinant=determinant[0]-other[0],determinant[1]-other[1]
    assert determinant==tuple(saved["determinant_gaussian_integer"])
    result={
        "schema":"p06-grade24-h3-type768-nold-independent-audit-v1",
        "rows":ROWS,
        "matrix_gaussian_integers":[[list(z) for z in row] for row in matrix],
        "determinant_gaussian_integer":determinant,
        "B8_terms":len(terms),
        "q3_support":q3_support,
        "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in [SOURCE,RANK,cd.JOIN,cd.WEYL/"receipt.json"]},
        "branch_scope":"N_old is shared by C_plus and C_minus, so rank two excludes this two-copy type768 N2 source from both branches without testing M_sigma.",
        "frame_scope":"The N_old screen is at unit nonnull momentum and uses typed physical128 source coordinates. The separate Spin rotor is needed to transport the h3 target source; it is not an input to these correction-source rows.",
        "selector_scope":"No F(1) target projection or selector obstruction follows from this source-side rank alone."
    }
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print(OUT,sha(OUT))


if __name__=="__main__":main()
