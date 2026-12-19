#!/usr/bin/env python3
"""Complete ambient N1 raw-weight screen on four grade-six input-zero h2 rows."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as pbw_api
import p06_selector_split_to_unit_fock_adapter as raw_adapter
import p06_selector_split_to_unit_physical_adapter_audit as physical_adapter
import p06_selector_n1_44_left576_128_source_screen as pair_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as morita

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
SOURCE=BASE/"actual-image-curvature-fourform-grade6-h2-input0-full-output-v1.json"
PHASE=BASE/"actual-image-curvature-fourform-grade24-h3-type768-highest.json"
SPIN_JOIN=ROOT/"results/constrained_construction_fock256_join_v1/normal.json.bin"
OUT=BASE/"actual-image-curvature-fourform-grade6-h2-input0-n1-raw-screen-v1.json"
V=(1,2,3,4,0,-4,-3,-2,-1)
TARGET=(3,3,3,1)
SECTORS=(("44","44"),("44","84"),("84","44"),("84","84"),("128","128"))
ZERO=(Fraction(0),Fraction(0))


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def plus(x,y):return x[0]+y[0],x[1]+y[1]


def vnum(i):
    v=V[i]
    if v==0:return ((8,-2),)
    a=abs(v)-1
    return ((2*a,-1),(2*a+1,-1j if v>0 else 1j))


def vw(i):
    v=V[i]
    return tuple(2 if v==j+1 else -2 if v==-(j+1) else 0 for j in range(4))


def sw(i):return tuple(1-2*((i>>(3-j))&1) for j in range(4))


def parity(seq):
    if len(set(seq))<len(seq):return 0
    return -1 if sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))&1 else 1


def shape_weight(typ,shape):
    vectors=shape if typ!="128" else (shape[0],)
    spinor=() if typ!="128" else (shape[1],)
    return tuple(sum(vw(v)[a] for v in vectors)+sum(sw(s)[a] for s in spinor) for a in range(4))


def fhat_rows(outputs):
    states,starts,sizes,offsets,matrix=pbw_api.load_pbw()
    inverse={s:i for i,s in enumerate(states)}
    targets={inverse[out]:out for out in outputs}
    rows={out:{} for out in outputs}
    for i,state in enumerate(states):
        for j in range(sizes[i]):
            col=starts[i]+j
            out=targets.get(col)
            if out is None:continue
            num=matrix[offsets[i]+j]
            assert num%256==0
            value=num//256+(660 if i==col else 0)
            if value:rows[out][state]=value
    return rows


def main():
    p=json.loads(SOURCE.read_text());phase=json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    assert p["passed"] and len(phase)==16
    rotor=raw_adapter.load_h()
    _,join=morita.read_join()
    pair_index=pair_api.pair_index()
    blob=SPIN_JOIN.read_bytes()
    invflat=np.array(struct.unpack_from("<2048q",blob,176),dtype=np.int64).reshape(32,32,2)
    spin_inverse=invflat[:,:,0]+1j*invflat[:,:,1]
    shapes={"44":list(itertools.combinations_with_replacement(range(9),2)),
            "84":list(itertools.combinations(range(9),3)),
            "128":list(itertools.product(range(9),range(16)))}
    triple_index={tri:j for j,tri in enumerate(itertools.combinations(range(9),3))}
    physical_cache={}
    def physical(typ,shape):
        key=(typ,shape)
        if key in physical_cache:return physical_cache[key]
        out=defaultdict(complex)
        if typ=="44":
            for (a,x),(b,y) in itertools.product(vnum(shape[0]),vnum(shape[1])):
                idx=pair_index.get(tuple(sorted((a,b))))
                if idx is not None:out[idx]+=(2 if a==b else 1)*x*y
        elif typ=="84":
            for combo in itertools.product(*(vnum(v) for v in shape)):
                axes=[x[0] for x in combo];s=parity(axes)
                if s:
                    z=s
                    for _,v in combo:z*=v
                    out[44+triple_index[tuple(sorted(axes))]]+=z
        else:
            v,spin=shape
            for axis,x in vnum(v):
                if axis>=8:continue
                for b in range(16):
                    z=spin_inverse[16+b,spin]
                    if z:out[128+axis*16+b]+=phase[spin]*x*z
        result={i:(int(z.real),int(z.imag)) for i,z in out.items() if z}
        assert all(z==complex(*result[i]) for i,z in out.items() if z)
        physical_cache[key]=result
        return result
    rows=((0,4082),(0,6122),(0,7100),(0,8186))
    F=fhat_rows({x[1] for x in rows})
    assert [len(F[out]) for _,out in rows]==[1,1,1,1]
    summaries=[]
    for inp,out in rows:
        inv=raw_adapter.inverse_unit_state(inp,rotor)
        inv={(a,R):(-z if (a.bit_count()*R.bit_count())&1 else z) for (a,R),z in inv.items()}
        basis_cache={};function_cache={}
        def basis(A,R):
            key=(A,R)
            if key not in basis_cache:
                unit=physical_adapter.physical_basis(A,R,rotor)
                basis_cache[key]=sum(value*unit.get(s,0) for s,value in F[out].items())
            return basis_cache[key]
        def functional(rad,L,R):
            key=(rad,L,R)
            if key in function_cache:return function_cache[key]
            z=ZERO
            for (A,dual),coefficient in inv.items():
                step,radial=morita.prime_act(rad,dual)
                if not step:continue
                right=join[R].get(A^255)
                if right is None:continue
                charge=-1 if (A&0xaa).bit_count()&1 else 1
                graded=-1 if A.bit_count()&1 else 1
                for active,left in join[L].items():
                    b=basis(active,radial)
                    if not b:continue
                    term=mul(left,right)
                    z=plus(z,(term[0]*coefficient*step*charge*graded*b,
                              term[1]*coefficient*step*charge*graded*b))
            function_cache[key]=z
            return z
        counts=[];nonzero=[];first=[]
        for left_type,right_type in SECTORS:
            count=0;hits=0;witness=None
            for left in shapes[left_type]:
                wl=shape_weight(left_type,left)
                lp=physical(left_type,left)
                for rad in range(16):
                    wr=sw(rad)
                    need=tuple(TARGET[a]-wl[a]-wr[a] for a in range(4))
                    for right in shapes[right_type]:
                        if shape_weight(right_type,right)!=need:continue
                        count+=1
                        rp=physical(right_type,right)
                        val=ZERO
                        for L,x in lp.items():
                            for R,y in rp.items():
                                val=plus(val,mul(mul(x,y),functional(rad,L,R)))
                        val=(val[0]*phase[rad],val[1]*phase[rad])
                        if val!=ZERO:
                            hits+=1
                            if witness is None:
                                witness={"sector":left_type+"x"+right_type,
                                         "left":list(left),"radical":rad,
                                         "right":list(right),"value":[str(val[0]),str(val[1])]}
            counts.append(count)
            nonzero.append(hits)
            first.append(witness)
        if counts!=[24,63,63,135,351]:print("count_drift",inp,out,counts)
        assert counts==[24,63,63,135,351]
        summaries.append({"input":inp,"output":out,"raw_weight_counts":counts,
                          "fhat_input_support":F[out],
                          "inverse_split_support":len(inv),
                          "nonzero_by_sector":nonzero,"first_nonzero_by_sector":first})
        print(inp,out,nonzero,flush=True)
    report={"schema":"p06-grade6-h2-input0-n1-raw-screen-v1",
            "passed":True,"bindings":{str(x.relative_to(ROOT)):sha(x) for x in
                                    (SOURCE,PHASE,SPIN_JOIN,pbw_api.PBW,morita.JOIN)},
            "rows":summaries,"total_raw_target_weight_columns_per_row":636,
            "scope":"Complete U_phys/Morita/PBW raw target-weight N1 response screen on 636 columns for each of four grade-six h2 input-zero rows. A nonzero raw response is a preflight failure only, not a physical correction witness. Zero on all raw columns certifies that row is correction-free."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),
                      "rows":len(summaries),"columns_per_row":636}))


if __name__=="__main__":main()
