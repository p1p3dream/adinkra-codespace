#!/usr/bin/env python3
"""Independent typed N1 source and exact N_old row replay for grade22."""

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as highest

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
TARGET = BASE / "actual-image-curvature-fourform-grade22-h1-type768-nold-rank.json"
JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
WEYL = ROOT / "results/direct_splitting_grade14_weyl_20261031"
OUT = BASE / "actual-image-curvature-fourform-grade22-h1-type768-nold-independent-audit.json"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def multiply(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]

def add(out, key, value):
    old = out.get(key, (0, 0))
    out[key] = old[0]+value[0], old[1]+value[1]

def g_act(generator, state):
    bit = generator if generator < 8 else 15-generator
    annihilator = generator < 8
    if bool(state >> bit & 1) != annihilator:
        return 0, state
    sign = -1 if (state & ((1 << bit)-1)).bit_count() & 1 else 1
    if annihilator:
        metric = 1 if (bit & 5).bit_count() & 1 else -1
        sign *= 2*metric
    return sign, state ^ (1 << bit)

def prime_act(generator, state):
    sign, target = g_act(generator, state)
    if sign and target.bit_count() & 1:
        sign = -sign
    return sign, target

def charge_apply(source):
    output = {}
    for key, value in source.items():
        f, r = key >> 8, key & 255
        for a in range(16):
            c = -1 if (a & 5).bit_count() & 1 else 1
            sf, nf = prime_act(15-a, f)
            sr, nr = prime_act(a, r)
            z = -c*sf*sr
            if z:
                add(output, (nf << 8) | nr, (z*value[0], z*value[1]))
    return {k: v for k, v in output.items() if v != (0, 0)}

def project(source, target):
    result = source
    for m in range(9):
        if m == target:
            continue
        squared = charge_apply(charge_apply(result))
        for key, value in result.items():
            add(squared, key, (-4*m*m*value[0], -4*m*m*value[1]))
        result = {k: v for k, v in squared.items() if v != (0, 0)}
    checked = charge_apply(charge_apply(result))
    for key, value in result.items():
        add(checked, key, (-4*target*target*value[0],
                           -4*target*target*value[1]))
    assert not any(v != (0, 0) for v in checked.values())
    return result

def charge_dual():
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11,32,32)
    c = np.zeros((32,32), dtype=np.int64)
    for a in range(32):
        c[a,31-a] = -1 if (a & 21).bit_count() & 1 else 1
    matrix = c @ (gamma[1]+gamma[6])
    out = []
    for column in range(32):
        hit = [(row, int(matrix[row,column])) for row in range(32)
               if matrix[row,column]]
        assert len(hit) == 1 and abs(hit[0][1]) == 1
        out.append(hit[0])
    return out

def b8_terms():
    reports = json.loads((WEYL / "receipt.json").read_text())
    output = defaultdict(int)
    for vector in (1, 6):
        path = WEYL / f"physical-vector-{vector:02d}.bin"
        blob = path.read_bytes()
        assert sha(path) == reports["binary_payload_sha256_by_physical_vector"][str(vector)]
        _, index, count, denominator, _ = struct.unpack_from("<IIIII", blob, 8)
        assert index == vector and denominator == 130
        for j in range(count):
            _, mask, coefficient = struct.unpack_from("<BIq", blob, 28+13*j)
            output[mask] += coefficient
    return [(m, c) for m, c in output.items() if c]

def act_word(mask, state, transform):
    f, r = state >> 8, state & 255
    scale = 1
    for generator in range(31, -1, -1):
        if not mask >> generator & 1:
            continue
        mapped, sign = transform[generator]
        scale *= sign
        if mapped < 16:
            scale *= -1 if f.bit_count() & 1 else 1
            step, r = prime_act(mapped, r)
        else:
            step, f = g_act(mapped-16, f)
        scale *= step
        if not scale:
            return 0, 0
    return (f << 8) | r, scale

def main():
    target = json.loads(TARGET.read_text())
    assert target["passed"]
    # Independently assemble the positive complex B=v2 wedge v3 wedge v4
    # into eight real physical84 basis coordinates.
    triples = {J: i for i, J in enumerate(itertools.combinations(range(9),3))}
    physical = defaultdict(lambda: (0,0))
    for choice in itertools.product((0,1), repeat=3):
        axes = choice[0], 2+choice[1], 4+choice[2]
        coefficient = (-1)**3
        for j, choice_bit in enumerate(choice):
            if choice_bit:
                # Relative to the even-axis coefficient -1, the odd-axis
                # coefficient -i contributes a ratio +i.
                coefficient *= 1j
        value = (int(coefficient.real), int(coefficient.imag))
        add(physical, 44+triples[axes], value)
    assert [[k,*v] for k,v in sorted(physical.items())] == target["physical84_terms"]
    assert highest.sw(0) == (1,1,1,1)
    for root in range(4):
        assert highest.spin_raise(0,root) is None
        assert all(highest.vector_raise(v,root) is None or
                   highest.vector_raise(v,root)[0] in (0,1,2)
                   for v in (0,1,2))
    # FK256J01 inverse is indexed (Fock active, physical); parse only the
    # eight needed physical columns, independently of the producer reader.
    blob = JOIN.read_bytes()
    assert blob[:8] == b"FK256J01"
    offset = 8+168+1024*16+65536*16
    inverse = np.frombuffer(blob, dtype="<i8", count=131072,
                            offset=offset).reshape(256,256,2)
    step, radical = prime_act(0,15)
    assert (step,radical) == (2,14)
    source = {}
    for physical_index, coefficient in physical.items():
        for active in range(256):
            factor = tuple(int(x) for x in inverse[active,physical_index])
            if factor != (0,0):
                z = multiply(coefficient, factor)
                add(source, (active<<8)|radical, (step*z[0],step*z[1]))
    source = {k:v for k,v in source.items() if v != (0,0)}
    assert source == {49166:(-128,0)}
    assert project(source,8) == {}
    q3 = project(source,3)
    assert len(q3) == 16
    transform = charge_dual()
    terms = b8_terms()
    b8 = {}
    for mask, coefficient in terms:
        for state, value in q3.items():
            output, step = act_word(mask,state,transform)
            if step:
                add(b8,output,(coefficient*step*value[0],
                               coefficient*step*value[1]))
    residual = dict(b8)
    for key,value in q3.items():
        add(residual,key,(-15360*value[0],-15360*value[1]))
    residual = {k:v for k,v in residual.items() if v != (0,0)}
    assert len(residual) == 32
    first = [min(residual), *residual[min(residual)]]
    assert first == [1736,83577658398474240000,0]
    assert target["dual_column_diagnostics"]["15"]["N_old_first"] == first
    # The Spin9 highest weight is (3,3,3,1), occurring once in 84 x 16.
    # A nonzero equivariant N_old image is injective on that irreducible
    # source. The 44 x 16 sector has total dimension704 <768.
    assert target["N1_type768_source_multiplicity"] == 1
    assert 44*16 < 768
    result = {
        "schema": "p06-grade22-h1-type768-nold-independent-audit-v1",
        "passed": True,
        "typed_source": [[k,*v] for k,v in sorted(source.items())],
        "q8_support": 0, "q3_support": len(q3),
        "N_old_support": len(residual), "N_old_first": first,
        "B8_integer_terms": len(terms),
        "multiplicity_one_inference": "Nonzero equivariant N_old on the unique Spin9 768 in physical84 tensor radical16 excludes N1 type768 from both constrained branches; 44 tensor16 cannot contain 768 by dimension.",
        "scope": "Exact typed N1 source and N_old correction-space exclusion for grade22 h2 selector. The nonzero selector target is a separate receipt.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (TARGET,JOIN,GAMMA,WEYL/"receipt.json")}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(OUT,sha(OUT))

if __name__ == "__main__":
    main()
