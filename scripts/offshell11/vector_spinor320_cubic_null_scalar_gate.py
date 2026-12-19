#!/usr/bin/env python3
"""Exact full-curve PBW export and first scalar test for the 320 cubic parent."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_incoming_radical as old
import vector_grade14_strict_w1_n2_s1 as prior
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from vector_grade14_weyl_reduction import weyl

BASE = ROOT / "results/direct_splitting_vector_spinor320_cubic_symbol_20261031/receipt.json"
BASE_SHA = "740913454277c808ff968181c4e3ecf126ef751b2b5b3ac7b23122b42f74bc3b"
OUT_BASE = ROOT / "results/direct_splitting_vector_spinor320_cubic_null_20261031"


def zint(value):
    z = int(round(value.real)), int(round(value.imag))
    if complex(*z) != value:
        raise AssertionError("nonintegral Gaussian coefficient")
    return z


def zadd(a, b):
    return a[0]+b[0], a[1]+b[1]


def zscale(a, factor):
    return a[0]*factor, a[1]*factor


def zsub(a, b):
    return a[0]-b[0], a[1]-b[1]


def frame():
    g = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                 dtype=np.int64).reshape(11, 32, 32)
    h = [g[0]] + [g[a]+g[a+5] for a in range(1,6)] + \
        [g[a-5]-g[a] for a in range(6,11)]
    eta = [1]*6+[-1]*5
    lower = [eta[a]*h[a] for a in range(11)]
    c = np.zeros((32,32), dtype=np.int64)
    for a in range(32):
        c[a,31-a] = -1 if (a&21).bit_count()&1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    transverse = [sum(complex(*phase)*g[int(axis)] for axis,phase in entry.items())
                  for entry in screen]
    return g,h,lower,c,transverse


def wedge3(u,v,w):
    mats = (u,v,w)
    total = np.zeros((32,32), dtype=complex)
    for perm in itertools.permutations(range(3)):
        sign = -1 if sum(perm[i]>perm[j] for i in range(3)
                         for j in range(i+1,3))&1 else 1
        total += sign*mats[perm[0]]@mats[perm[1]]@mats[perm[2]]
    # Return twice the normalized gamma wedge. The global factor 2 clears
    # null-basis halves from the two longitudinal internal directions.
    doubled = total/3
    if np.max(np.abs(doubled.real-np.rint(doubled.real))) or \
            np.max(np.abs(doubled.imag-np.rint(doubled.imag))):
        raise AssertionError("cubic gamma wedge denominator exceeds two")
    return doubled


def exterior_coefficients(g,h,lower,c,transverse,mode):
    triples = list(itertools.combinations(range(32),3))
    rows = {mask:idx for idx,mask in enumerate(sum(1<<i for i in t) for t in triples)}
    result = np.zeros((2,16,len(triples)), dtype=np.complex128)
    identity = np.eye(32,dtype=np.int64)
    pairing_matrix = np.zeros((32,16),dtype=np.int64)
    if mode == "lower_w1_pure":
        pairing_matrix[:,:] = c[:,:16]
    else:
        pairing_matrix[:16,:] = (c@g[6])[:16,:16]
    for r,s in itertools.combinations(range(9),2):
        sigma=transverse[r]@transverse[s]
        if not np.array_equal(sigma@pairing_matrix+pairing_matrix@sigma[:16,:16].T,
                              np.zeros((32,16),complex)):
            raise AssertionError("source/external invariant spinor pairing")
    for order,p in enumerate((g[1],g[6])):
        for component in range(10):
            if component < 9:
                u = transverse[component]
                source = (u@pairing_matrix if mode == "p_kernel" else
                          -(u@g[6])@pairing_matrix if mode == "dual_longitudinal" else
                          np.zeros((32,16),dtype=complex))
            else:
                if mode == "p_kernel":
                    u = g[1]
                    source = -9*g[6]@pairing_matrix
                elif mode == "dual_longitudinal":
                    u = g[6]
                    source = 9*pairing_matrix
                elif mode == "upper_v1_pure":
                    u = g[1]
                    source = pairing_matrix
                else:
                    u = g[6]
                    source = pairing_matrix
            if component == 9:
                trace = (u@source).astype(complex)
                for t in transverse:
                    trace += t@(t@pairing_matrix if mode == "p_kernel" else
                                -(t@g[6])@pairing_matrix if mode == "dual_longitudinal" else
                                np.zeros((32,16),dtype=complex))
                if np.any(trace):
                    raise AssertionError("320 source gamma trace")
            for ci in range(11):
                gamma3 = c@wedge3(u,p,lower[ci])
                if not np.array_equal(gamma3.T,-gamma3):
                    raise AssertionError("null-curve C Gamma3 skewness")
                b = c@h[ci]@source
                for index,(i,j,k) in enumerate(triples):
                    result[order,:,index] += gamma3[i,j]*b[k,:] + \
                        gamma3[j,k]*b[i,:] - gamma3[i,k]*b[j,:]
    exterior = {}
    for order in range(2):
        for alpha in range(16):
            for index,triple in enumerate(triples):
                z = zint(result[order,alpha,index])
                if z != (0,0):
                    mask = sum(1<<i for i in triple)
                    exterior[order,alpha,mask] = z
    return exterior


def pbw_reduce(exterior,t):
    out = {}
    for (order,alpha,mask),value in exterior.items():
        transformed,sign = cd.transform_mask(mask,t)
        for word, extra,coefficient in weyl(transformed):
            key = order+extra,alpha,word
            out[key] = zadd(out.get(key,(0,0)),zscale(value,sign*coefficient))
    return {key:value for key,value in out.items() if value != (0,0)}


def primitive_01001_projection(exterior,c):
    """Integral 15T+C wedge Lambda_C(T), killing the unique C wedge S."""
    inverse=-c
    groups=defaultdict(dict)
    for (order,alpha,mask),value in exterior.items():
        groups[order,alpha][mask]=value
    out={}
    contraction_nonzero=0
    for (order,alpha),form in groups.items():
        r=[(0,0) for _ in range(32)]
        for mask,value in form.items():
            a,b,d=[i for i in range(32) if mask&(1<<i)]
            r[d]=zadd(r[d],zscale(value,int(inverse[a,b])))
            r[b]=zsub(r[b],zscale(value,int(inverse[a,d])))
            r[a]=zadd(r[a],zscale(value,int(inverse[b,d])))
        contraction_nonzero+=sum(v!=(0,0) for v in r)
        projected={mask:zscale(value,15) for mask,value in form.items()}
        for a,b,d in itertools.combinations(range(32),3):
            wedge=zadd(zadd(zscale(r[d],int(c[a,b])),
                            zscale(r[a],int(c[b,d]))),
                       zscale(r[b],-int(c[a,d])))
            if wedge!=(0,0):
                mask=(1<<a)|(1<<b)|(1<<d)
                projected[mask]=zadd(projected.get(mask,(0,0)),wedge)
        check=[(0,0) for _ in range(32)]
        for mask,value in projected.items():
            if value==(0,0):continue
            a,b,d=[i for i in range(32) if mask&(1<<i)]
            check[d]=zadd(check[d],zscale(value,int(inverse[a,b])))
            check[b]=zsub(check[b],zscale(value,int(inverse[a,d])))
            check[a]=zadd(check[a],zscale(value,int(inverse[b,d])))
        if any(v!=(0,0) for v in check):
            raise AssertionError("pure01001 charge contraction not zero")
        for mask,value in projected.items():
            if value!=(0,0):out[order,alpha,mask]=value
    if contraction_nonzero==0:
        raise AssertionError("factorizing component absent; projector control unavailable")
    return out,contraction_nonzero


def write_binary(path,magic,records):
    payload=bytearray(magic)
    payload.extend(struct.pack("<II",1,len(records)))
    for (order,alpha,mask),(re,im) in sorted(records.items()):
        payload.extend(struct.pack("<BBIqq",order,alpha,mask,re,im))
    path.write_bytes(payload)
    return hashlib.sha256(payload).hexdigest()


def leading_scalar_symbol(pbw,t):
    l=cd.read_l(t)
    _,inverse=cd.read_join()
    source=[]
    for alpha in range(16):
        x4,x2=raw.source_channels(t,alpha)
        y4=prior.source_symbol(x4,l,inverse)
        y2=prior.source_symbol(x2,l,inverse)
        y={key:zsub(y4.get(key,(0,0)),y2.get(key,(0,0)))
           for key in set(y4)|set(y2)}
        y={key:value for key,value in y.items() if value!=(0,0)}
        if any(state.bit_count()%2!=1 or mask.bit_count()!=2 for state,mask in y):
            raise AssertionError("scalar K16 N2 source parity")
        source.append(y)
    by_alpha=defaultdict(list)
    for (order,alpha,word),value in pbw.items():
        if order==0 and (word&0xffff).bit_count()==1:
            by_alpha[alpha].append(((word&0xffff).bit_length()-1,word>>16,value))
    out={}
    for alpha in range(16):
        for (state,radical),source_value in source[alpha].items():
            for gamma,active_mask,operator in by_alpha[alpha]:
                if radical&(1<<gamma):
                    continue
                step,target=cd.active_word(active_mask,state)
                if not step:
                    continue
                sign=-1 if sum(i<gamma for i in range(16) if radical&(1<<i))&1 else 1
                key=target,radical|(1<<gamma)
                z=zscale(raw.zmul(operator,source_value),step*sign)
                out[key]=zadd(out.get(key,(0,0)),z)
    return {key:value for key,value in out.items() if value!=(0,0)}, [len(x) for x in source]


def main():
    mode = ("lower_w1_pure" if "--lower" in sys.argv[1:] else
            "upper_v1_pure" if "--upper-v1" in sys.argv[1:] else
            "dual_longitudinal" if "--dual" in sys.argv[1:] else "p_kernel")
    pure = "--pure" in sys.argv[1:]
    out_dir = (OUT_BASE / "pure01001" / mode if pure else
               OUT_BASE if mode == "p_kernel" else OUT_BASE / mode)
    for path,digest in ((cd.GAMMA,cd.GAMMA_SHA),(cd.SCREEN,cd.SCREEN_SHA),
                        (cd.JOIN,cd.JOIN_SHA),(cd.SERIES,cd.SERIES_SHA),
                        (BASE,BASE_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise AssertionError(f"bound input drift {path}")
    g,h,lower,c,transverse=frame()
    exterior=exterior_coefficients(g,h,lower,c,transverse,mode)
    contraction_support=0
    if pure:
        exterior,contraction_support=primitive_01001_projection(exterior,c)
    t=cd.charge_dual()
    pbw=pbw_reduce(exterior,t)
    if any(order>2 for order,_,_ in pbw):
        raise AssertionError("cubic PBW s-degree bound")
    out_dir.mkdir(parents=True,exist_ok=True)
    exterior_sha=write_binary(out_dir/"exterior.bin",b"V320E3O1",exterior)
    pbw_sha=write_binary(out_dir/"pbw.bin",b"V320P3O1",pbw)
    symbol,source_support=leading_scalar_symbol(pbw,t)
    rows,inverse=cd.read_join()
    coords=[old.physical_coordinate(symbol,target,rows,inverse) for target in old.TARGETS]
    bcoords=[old.b_coordinate(target) for target in old.TARGETS]
    ratios=[]
    for value,b in zip(coords,bcoords):
        ratios.append(value[0]//b if value[1]==0 and value[0]%b==0 else None)
    proportional=len(set(ratios))==1 and ratios[0] is not None
    unit=proportional and ratios[0]!=0
    report={
        "schema":"direct-splitting-320-cubic-full-curve-scalar-first-v1",
        "passed":True,
        "parent":"gamma-traceless 320 tensor C_sigma, cubic D and one momentum",
        "source_spinor_embedding_mode":mode,
        "pure_01001_charge_primitive_projection":pure,
        "original_charge_contraction_support":contraction_support,
        "pure_projection_formula":"15 T + C wedge Lambda_C(T), with Lambda_C(C wedge v)=-15 v" if pure else None,
        "curve":"p(s)=v1+s*w1, p(s)^2=s",
        "normalization":"2 times normalized Gamma3 wedge; cyclic three-term D exterior antisym",
        "exterior_record_count":len(exterior),
        "exterior_sha256":exterior_sha,
        "pbw_record_count":len(pbw),
        "pbw_sha256":pbw_sha,
        "pbw_order_counts":{str(i):sum(1 for d,_,_ in pbw if d==i) for i in range(3)},
        "source_K16_N2_support_by_spinor":source_support,
        "leading_N3_scalar_symbol_support":len(symbol),
        "four_scalar_coordinate_numerators":[list(x) for x in coords],
        "b_coordinates":bcoords,
        "ratios_numerator_to_b":ratios,
        "leading_scalar_proportional":proportional,
        "leading_scalar_unit_on_this_source":unit,
        "boundary":"Full null-curve cubic PBW operator and one explicit componentwise-C_sigma K16 scalar source. A zero or nonproportional value excludes only this source, not all 320 inputs. No intrinsic odd16 or physical quotient claim.",
    }
    (out_dir/"receipt.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"records":[len(exterior),len(pbw)],"scalar_ratios":ratios,
                      "receipt":str((out_dir/"receipt.json").relative_to(ROOT))}))


if __name__=="__main__":
    main()
