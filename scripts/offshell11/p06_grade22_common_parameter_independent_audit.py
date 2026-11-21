#!/usr/bin/env python3
"""Independent exact common-parameter and Fock-column replay for grade22."""
import hashlib
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

import p06_grade20_q1_h3_selector_independent_audit as independent
import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
TARGET = P06 / "actual-image-curvature-fourform-grade22-common-parameter-selector-preflight.json"
NOLD = P06 / "actual-image-curvature-fourform-grade22-h1-type768-nold-independent-audit.json"
CHAR = P06 / "actual-image-curvature-fourform-grade24-radical-constraint-character.json"
OUT = P06 / "actual-image-curvature-fourform-grade22-common-parameter-independent-audit.json"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def add(*parts):
    result = defaultdict(int)
    for factor, source in parts:
        for mask, value in source.items():
            result[mask] += factor * value
    return {mask: value for mask, value in result.items() if value}

def matrix_source(gamma, charge, axes, factor):
    word = np.eye(32, dtype=np.int64)
    for axis in axes:
        word = word @ gamma[axis]
    word = -factor * word @ charge
    assert np.array_equal(word, -word.T)
    return {(1 << i) | (1 << j): int(word[i,j])
            for i in range(32) for j in range(i+1,32) if word[i,j]}

def tensor_multiplicities():
    """Independent B4 Racah-Speiser count for 16 times exterior-three(9)."""
    vector = [(0,0,0,0)] + [tuple(2*sign*(i == j) for i in range(4))
                              for j in range(4) for sign in (1,-1)]
    exterior = Counter(tuple(sum(vector[k][i] for k in choice)
                             for i in range(4)) for choice in combinations(range(9),3))
    rho = (7,5,3,1)
    shifted_spin = [8,6,4,2]
    highest = {"16":(1,1,1,1),"128":(3,1,1,1),
               "432":(3,3,1,1),"768":(3,3,3,1)}
    result = {}
    for name,weight in highest.items():
        count = 0
        for nu,multiplicity in exterior.items():
            shifted = tuple(weight[i]+rho[i]-nu[i] for i in range(4))
            if sorted(map(abs,shifted),reverse=True) != shifted_spin:
                continue
            permutation = [shifted_spin.index(abs(x)) for x in shifted]
            inversion = sum(permutation[i] > permutation[j]
                            for i in range(4) for j in range(i+1,4))
            negative = sum(x < 0 for x in shifted)
            count += multiplicity * (-1 if (inversion+negative)&1 else 1)
        result[name] = count
    assert result == {"16":1,"128":1,"432":1,"768":1}
    assert sum(int(name)*count for name,count in result.items()) == 84*16
    return result

def main():
    target = json.loads(TARGET.read_text())
    assert target["passed"]
    assert json.loads(NOLD.read_text())["passed"]
    char = json.loads(CHAR.read_text())
    assert char["radical_target_decomposition"] == "84 tensor16 =16+128+432+768, each once"
    assert char["doubled_highest_weights"]["768"] == [3,3,3,1]
    multiplicities = tensor_multiplicities()
    # This is the regular common parameter, not the old invalid A=p wedge B.
    # g(v1,w1)=1/2 and B is transverse, hence i_p A'=B/2,
    # P_G A'=p wedge B/2 for every s, including the null fiber.
    gamma = np.frombuffer(fock.GAMMA.read_bytes(), dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11,32,32)
    charge = np.zeros((32,32), dtype=np.int64)
    for a in range(32):
        charge[a,31-a] = -1 if (a & 21).bit_count() & 1 else 1
    z_v = matrix_source(gamma,charge,(6,7,8,9),16)
    z_w = matrix_source(gamma,charge,(1,7,8,9),16)
    z_b = matrix_source(gamma,charge,(7,8,9),8)
    assert z_v == {(1<<30)|(1<<31):-16}
    assert z_w == {(1<<14)|(1<<15):-16}
    assert len(z_b) == 2
    l2v = independent.lefschetz(independent.lefschetz(z_v,1),2)
    l2w = independent.lefschetz(independent.lefschetz(z_w,1),2)
    lb = independent.lefschetz(z_b,1)
    l3b = independent.lefschetz(independent.lefschetz(independent.lefschetz(z_b,1),2),3)
    # The factor 2 removes the denominator in P_G A'=p wedge B/2.
    jets = [add((10,l2v),(3,l3b)),
            add((10,l2w),(-24,lb),(-154,z_v)),
            add((-154,z_w))]
    assert [len(x) for x in jets] == target["source_jet_supports"] == [819,120,1]
    blocks = {}
    for s_order,jet in enumerate(jets):
        for mask,value in jet.items():
            h = 2*s_order + (mask & 65535).bit_count()
            blocks.setdefault(h,defaultdict(int))[mask] += value
    blocks = {h:{k:v for k,v in data.items() if v} for h,data in blocks.items()}
    assert {str(h):len(blocks[h]) for h in sorted(blocks)} == target["h_block_supports"]
    assert {h:len(blocks[h]) for h in blocks} == {2:92,4:756,6:92}
    rotor = np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    unit = independent.rotor_expand(blocks[2],rotor)
    assert len(unit) == target["h2_unit_source_terms"] == 368
    pbw = fock.load_pbw()
    outputs = {str(state):independent.run(sorted(unit.items()),state,pbw)[1]
               for state in (54817,5864)}
    for state,output in outputs.items():
        assert sorted(output.items()) == [tuple(pair) for pair in target["h2_F_T_right_r"][state]]
    assert outputs["54817"][26898] == 93265920
    assert outputs["5864"][27070] == -41902080
    # Mutation changes one actual q0 coefficient, not only a stored result.
    mutant = add((11,l2v),(-154,z_v))
    mutant_unit = independent.rotor_expand(mutant,rotor)
    mutant_output = independent.run(sorted(mutant_unit.items()),54817,pbw)[1]
    delta = mutant_output[26898]-outputs["54817"][26898]
    assert delta == target["h2_source_mutation_first_target_delta"] == 14530560
    receipt = {
        "schema":"p06-grade22-common-parameter-independent-audit-v1",
        "passed":True,
        "valid_selector_inference":False,
        "status":"UNDER_REVIEW",
        "regular_parameter":"A'=w1 wedge B; P_G A'=p wedge B/2 for all s",
        "source_scale":"2*T(A')",
        "source_jet_supports":[len(x) for x in jets],
        "h_block_supports":{str(h):len(blocks[h]) for h in sorted(blocks)},
        "h2_unit_source_terms":len(unit),
        "h2_F_T_right_r":{key:sorted(value.items()) for key,value in outputs.items()},
        "mutation_delta":delta,
        "independent_84_tensor_16_multiplicities":multiplicities,
        "type768_correction":"The one reduced-left 84 tensor16 type768 copy has nonzero N_old. Reduced-left type16 tensor right-active spectator84 also contains total768 and is omitted from this test.",
        "scope":"Exact h2 right-Q target arithmetic for the grade22 constrained-source line. Full selector exclusion is withdrawn pending complete three-factor Morita correction analysis; no statement about other grades or off-shell completion.",
        "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in
                         (TARGET,NOLD,CHAR,fock.GAMMA,fock.PBW)},
    }
    OUT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+"\n")
    print(OUT,sha(OUT))

if __name__ == "__main__":
    main()
