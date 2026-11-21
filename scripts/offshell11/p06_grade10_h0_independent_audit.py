#!/usr/bin/env python3
"""Independent exact selected-row replay of the grade-10 first hook jet."""
from __future__ import annotations

from collections import defaultdict
from collections import Counter
from pathlib import Path
import hashlib
import itertools
import json
import struct

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
NAME = "actual-image-curvature-fourform-grade10-q6-theta22-40010"
OUT = P06 / "actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    raw = path.read_bytes()
    assert raw[:8] == magic
    count, = struct.unpack_from("<I", raw, 8)
    assert len(raw) == 12 + 12 * count
    result = dict(struct.unpack_from("<Iq", raw, 12 + 12*i) for i in range(count))
    assert len(result) == count
    return result


def wedge_append(mask, idx):
    if mask >> idx & 1:
        return None
    return mask | (1 << idx), -1 if (mask >> (idx+1)).bit_count() & 1 else 1


def rotor(source, options, active_only):
    out = defaultdict(int)
    for mask, value in source.items():
        terms = {0: value}
        for old in range(32):
            if not (mask >> old & 1):
                continue
            nxt = defaultdict(int)
            for word, coeff in terms.items():
                for index, factor in options[old]:
                    if active_only and index < 16:
                        continue
                    step = wedge_append(word, index)
                    if step:
                        new, sign = step
                        nxt[new] += sign * factor * coeff
            terms = {k:v for k,v in nxt.items() if v}
        for k,v in terms.items():
            out[k] += v
    return {k:v for k,v in out.items() if v}


def metric(i):
    return 1 if ((i & 21).bit_count() + i.bit_count()) & 1 else -1


def generator_action(g, state):
    bit = g if g < 16 else 31-g
    ann = g < 16
    if bool(state >> bit & 1) != ann:
        return 0, state
    sign = -1 if (state & ((1 << bit)-1)).bit_count() & 1 else 1
    if ann:
        sign *= 2*metric(bit)
    return sign, state ^ (1 << bit)


def term_prepare(mask, value):
    annbits = mask & 65535
    crebits = sum(1 << (31-j) for j in range(16,32) if mask >> j & 1)
    ann = annbits & ~crebits
    cre = crebits & ~annbits
    both = annbits & crebits
    parity = both
    scale = value
    inversions = 0
    for j in range(16):
        if (ann | cre) >> j & 1:
            parity ^= (1 << j)-1
        if (ann | both) >> j & 1:
            scale *= metric(j)
        if crebits >> j & 1:
            inversions += (annbits >> (j+1)).bit_count() + (crebits >> (j+1)).bit_count()
    scale *= 1 << ann.bit_count()
    if inversions & 1:
        scale = -scale
    return ann, cre, parity, scale


def action(input_state, prepared):
    out = defaultdict(int)
    for ann, cre, parity, scale in prepared:
        if input_state & ann != ann or input_state & cre:
            continue
        target = input_state ^ (ann | cre)
        out[target] += -scale if (input_state & parity).bit_count() & 1 else scale
    return {k:v for k,v in out.items() if v}


def pbw_selected_row(path, output):
    raw = path.read_bytes()
    assert raw[:8] == b"OMEGAPB1"
    states = np.frombuffer(raw, dtype="<u4", count=65536, offset=64)
    starts = np.frombuffer(raw, dtype="<u4", count=65536, offset=64+4*65536)
    sizes = np.frombuffer(raw, dtype="<u4", count=65536, offset=64+8*65536)
    offsets = np.frombuffer(raw, dtype="<u4", count=65536, offset=64+12*65536)
    matrix_offset = 64+16*65536
    # The saved PBW ABI contains a further header before matrix values.
    # Read its exact offset from the reference loader, then verify independently.
    return raw, states, starts, sizes, offsets, matrix_offset


def main():
    hom_path = P06 / "actual-image-curvature-fourform-grade10-regular-hom-inventory.json"
    highest_path = P06 / (NAME + "-highest-preflight.json")
    field_path = P06 / (NAME + "-field-pairing-preflight.json")
    longitudinal_path = P06 / (NAME + "-longitudinal.json")
    highest_binary_path = P06 / (NAME + "-highest.bin")
    gate_path = P06 / (NAME + "-h0-selector-gate.json")
    jet_path = P06 / (NAME + "-h0-filtered-jet.json")
    formal_path = P06 / (NAME + "-common-formal.bin")
    split_path = P06 / (NAME + "-common-h0-split.bin")
    options_path = P06 / "actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin"
    gamma_path = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
    pbw_path = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
    hom,gate,jet = (json.loads(p.read_text()) for p in (hom_path, gate_path, jet_path))
    highest,field = (json.loads(p.read_text()) for p in (highest_path,field_path))
    rows = hom["complete_irrep_rows"]
    assert sum(r["hom_multiplicity"] for r in rows) == 38
    assert len([r for r in rows if r["first_height_lower_bound"] == 0]) == 1
    assert all(r["first_height_lower_bound"] >= 2 for r in rows if r != hom["unique_possible_h0_channel"])
    import sys
    sys.path.insert(0,str(ROOT/'scripts/offshell11'))
    from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
    from p06_curvature_fourform_grade26_hom_independent import fixture
    source_char = {}
    for k in range(4):
        exterior = Counter(add(*(VECTOR[i] for i in subset))
                           for subset in itertools.combinations(range(11),k))
        for m in range(10):
            harmonic = sym_weights(m)-sym_weights(m-2) if m>=2 else sym_weights(m)
            source_char[k,m] = decompose(tensor(harmonic,exterior))
    rebuilt = []
    for q in range(1,11):
        target = fixture(max(10+2*q,22-2*q))
        for s in range(q//2+1):
            primitive = q-2*s
            labels = Counter()
            for k,sgn,m in ((3,1,primitive-1),(2,-1,primitive-2),
                            (1,1,primitive-3),(0,-1,primitive-4)):
                if m>=0:
                    labels.update({key:sgn*value for key,value in source_char[k,m].items()})
            for label,count in sorted(labels.items()):
                if not count or not target.get(label,0):continue
                d = 22-2*q
                offset = q-1-d//2
                n = max(0,-offset)
                n += (n+offset)&1
                rebuilt.append({'theta':10+2*q,'momentum_degree':q,'s_power':s,
                                'primitive_momentum_degree':primitive,'irrep':label,
                                'source_multiplicity':count,'target_multiplicity':target[label],
                                'hom_multiplicity':count*target[label],
                                'first_height_lower_bound':2*n+offset+2*s})
    assert rebuilt == rows
    from p06_grade18_q4_20010_longitudinal_export import field_step, field_pair
    abstract = {(tuple(x['symmetric_indices']),tuple(x['wedge_indices'])):x['coefficient']
                for x in highest['field']['field_highest_seed']}
    assert all(not field_step(abstract,r,True) for r in range(5))
    combined = defaultdict(int)
    for path,coef in zip(field['final_paths'],field['integer_path_coefficients']):
        if not coef:continue
        state = abstract
        for root in path:
            state = field_step(state,root,False)
        for key,val in state.items():
            combined[key] += coef*val
    combined = {k:v for k,v in combined.items() if v}
    physical = ((5,5,5,5,5),(0,1,2))
    pairing,hits = field_pair(combined,physical)
    assert len(combined) == 210 and combined[physical] == -18816
    assert str(pairing) == '2352' and hits == field['pairing_hits']
    assert all(not field_step(combined,r,True) for r in range(4))
    from p06_psi_gamma_traceless_highest import source_step
    from p06_curvature_fourform_grade24_selector_weight_preflight import sign as spin_sign
    longitudinal = json.loads(longitudinal_path.read_text())
    cyclic = read(ROOT/longitudinal['payload'],b'P06PSGH1')
    assert len(cyclic) == 57406 and longitudinal['cyclic_phase'] == [-1]
    def reverse32(x):
        return int(f'{x:032b}'[::-1],2)
    theta = {}
    for mask,value in cyclic.items():
        source_mask = reverse32(mask ^ 0xffffffff)
        factor = -1  # cyclic phase times theta22 reversal sign
        factor *= -1 if (22*21//2)&1 else 1
        for i in range(32):
            if source_mask >> i & 1:
                factor *= spin_sign(i)
        theta[source_mask] = factor*value
    initial = read(highest_binary_path,b'P06G10H1')
    paths=[tuple(path) for path in field['final_paths']]
    uses=Counter(path[:depth] for path in paths for depth in range(1,len(path)+1))
    cache={():initial}
    rebuilt_theta=defaultdict(int)
    prefix_count=0
    for path,coefficient in zip(paths,field['integer_path_coefficients']):
        prefix=()
        for root in path:
            nxt=prefix+(root,)
            if nxt not in cache:
                cache[nxt]=source_step(cache[prefix],root,False)
                prefix_count+=1
            prefix=nxt
        for mask,value in cache[prefix].items():
            rebuilt_theta[mask]+=coefficient*value
        for depth in range(len(path),0,-1):
            pre=path[:depth]
            uses[pre]-=1
            if uses[pre]==0:
                cache.pop(pre,None)
    rebuilt_theta={k:v for k,v in rebuilt_theta.items() if v}
    import math
    divisor=math.gcd(*rebuilt_theta.values())
    assert divisor==64 and len(rebuilt_theta)==57406
    assert {k:v//divisor for k,v in rebuilt_theta.items()}==theta
    assert all(not source_step(theta,r,True) for r in range(4))
    for root in (2,1,0):
        theta = source_step(theta,root,False)
    formal_rebuilt = {}
    for mask,value in theta.items():
        factor = -1 if (22*21//2)&1 else 1
        for i in range(32):
            if mask >> i & 1:
                factor *= spin_sign(i)
        formal_mask = mask ^ 0xffffffff
        bridge = -1 if (sum(i for i in range(32) if formal_mask >> i & 1)+55)&1 else 1
        for i in range(32):
            if formal_mask >> i & 1:
                bridge *= spin_sign(i)
        formal_rebuilt[formal_mask] = factor*bridge*value
    formal = read(formal_path, b"P06F14I1")
    assert formal_rebuilt == formal
    split_saved = read(split_path, b"P06H10J1")
    packed = struct.unpack("<128i", options_path.read_bytes())
    inv_options = [((packed[4*i],packed[4*i+1]),(packed[4*i+2],packed[4*i+3])) for i in range(32)]
    numerator = rotor(formal, inv_options, True)
    assert len(numerator) == 34 and all(v % 2 == 0 for v in numerator.values())
    split = {k:v//2 for k,v in numerator.items()}
    assert split == split_saved
    gamma = np.frombuffer(gamma_path.read_bytes(), dtype="<i2", count=11*32*32, offset=72).astype(np.int64).reshape(11,32,32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1]+gamma[6])
    fwd_options = [tuple((j,int(forward[j,i])) for j in range(32) if forward[j,i]) for i in range(32)]
    unit = rotor(split, fwd_options, False)
    assert len(unit) == 34816
    prepared = [term_prepare(m,v) for m,v in unit.items()]
    inp,out = 32389,28566
    right = defaultdict(int)
    for gen,coef in ((0,1),(16,-1)):
        v,s = generator_action(gen,inp)
        if v:right[s] += coef*v
    after = defaultdict(int)
    for state,coeff in right.items():
        for target,value in action(state,prepared).items():
            after[target] += coeff*value
    after = {s:v for s,v in after.items() if v}
    assert len(after) == 48
    # PBW selected output is evaluated from saved sparse rows, not the producer target helper.
    import p06_grade24_h3_f1_probe as pbw_api
    states,starts,sizes,offsets,matrix = pbw_api.load_pbw()
    inverse = {s:i for i,s in enumerate(states)}
    contributions = []
    for state,coeff in after.items():
        idx = inverse[state]
        for j in range(sizes[idx]):
            oi = starts[idx]+j
            if states[oi] != out:
                continue
            raw = matrix[offsets[idx]+j]
            assert raw % 256 == 0
            factor = raw//256 + (660 if oi == idx else 0)
            if factor:
                contributions.append((state, coeff, factor))
    value = sum(c*f for _,c,f in contributions)
    assert value == 473932800 and len(contributions) == 1
    full_image = defaultdict(int)
    for state, coeff in after.items():
        idx = inverse[state]
        for j in range(sizes[idx]):
            oi = starts[idx]+j
            target_state = states[oi]
            if abs(pbw_api.charge(target_state)) != 6:
                continue
            raw = matrix[offsets[idx]+j]
            assert raw % 256 == 0
            factor = raw//256 + (660 if oi == idx else 0)
            full_image[target_state] += coeff*factor
    full_image = {k:v for k,v in full_image.items() if v}
    assert len(full_image) == 2 and full_image[out] == value
    m = gate["one_coefficient_mutation"]["split_mask"]
    one_unit = rotor({m:1},fwd_options,False)
    one_prepared = [term_prepare(k,v) for k,v in one_unit.items()]
    mutation_after = defaultdict(int)
    for state,coeff in right.items():
        for target,val in action(state,one_prepared).items():
            mutation_after[target] += coeff*val
    delta = 0
    for state,coeff in mutation_after.items():
        if not coeff:continue
        idx = inverse[state]
        for j in range(sizes[idx]):
            oi = starts[idx]+j
            if states[oi] == out:
                raw = matrix[offsets[idx]+j]
                delta += coeff*(raw//256+(660 if oi == idx else 0))
    assert delta == 21120
    receipt = {"schema":"p06-grade10-h0-independent-audit-v1", "passed":True,
               "producer_sha256":sha(gate_path),"hom_dimension":38,"hom_full_character_rows_equal":True,
               "unique_h0":hom["unique_possible_h0_channel"],
               "field_descendant_support":len(combined),"field_physical_coordinate":combined[physical],
               "field_opposite_pairing":str(pairing),
               "highest_to_cyclic_all_mask_equal":True,"highest_path_prefixes_computed":prefix_count,
               "highest_divisor":divisor,"cyclic_support":len(cyclic),"cyclic_d5_highest":True,
               "formal_all_mask_equal":True,"formal_support":len(formal),
               "independent_n0_numerator_support":len(numerator),
               "split_support":len(split),"split_all_mask_equal":True,"unit_support":len(unit),
               "right_q":dict(right),"after_t_support":len(after),"selected_pbw_contributions":contributions,
               "selected_value":value,"full_fhat_image_support":len(full_image),
               "one_split_coefficient_delta":delta,
               "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (hom_path,highest_path,highest_binary_path,field_path,longitudinal_path,ROOT/longitudinal['payload'],gate_path,jet_path,formal_path,split_path,options_path,gamma_path,pbw_path)},
               "scope":"Independent 38-channel character/Hom/height enumeration, field-path pairing, full 182-path theta22 descendant and cyclic source, all-mask formal adapter, both exterior rotors, selected full PBW row and one-cell mutation. Necessary first-height coefficient gate only; other37 channels/C_sigma/off-shell remain open."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),value,delta)

if __name__ == "__main__":
    main()
