#!/usr/bin/env python3
"""Direct native-word N2 positive control on the new h5 selector row."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_strict_source_b8_probe as native
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h5-post-h13-n2-row4.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h5-post-h13-n2-row4-positive-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    expected = primary["entries"][-1]["unrestricted_physical_tensor_positive_control"]
    assert expected == {"left_physical":0,"right_physical":172,
                        "radical_pair":[0,3],"exact_row":["0","165/2"]}
    _, join = join_api.read_join()
    rotor = rotor_api.load_h()
    inverse = inverse_api.inverse_phys(4, rotor)
    identity = [(i,1) for i in range(32)]
    pair = (0,3)
    for radial in range(256):
        direct = native.act_word((1<<pair[0])|(1<<pair[1]), radial, identity)
        a, r1 = join_api.prime_act(pair[1], radial)
        b, r2 = join_api.prime_act(pair[0], r1)
        c, t1 = join_api.prime_act(pair[0], radial)
        d, t2 = join_api.prime_act(pair[1], t1)
        assert r2 == t2 or not (a*b and c*d)
        assert direct[1] == a*b
        if direct[1]:
            assert direct[0] == r2 == t2
        assert a*b == -(c*d)
    total = [Fraction(0),Fraction(0)]
    contributing = 0
    for (active,radial), coefficient in inverse.items():
        right = join[172].get(active^255)
        if right is None:
            continue
        transformed, step = native.act_word((1<<0)|(1<<3),
                                            (active<<8)|radial, identity)
        if not step:
            continue
        assert transformed>>8 == active
        sign = -1 if (active&0xaa).bit_count()&1 else 1
        for left_active,left in join[0].items():
            basis = physical.physical_basis(left_active,transformed&255,rotor)
            fhat = 660*(basis.get(1641,0)-basis.get(2454,0))
            if not fhat:
                continue
            real = right[0]*left[0]-right[1]*left[1]
            imag = right[0]*left[1]+right[1]*left[0]
            total[0] += coefficient*sign*step*fhat*real
            total[1] += coefficient*sign*step*fhat*imag
            contributing += 1
    assert total == [0,Fraction(165,2)]
    assert contributing == 1
    report = {
        "schema": "p06-grade12-h5-n2-row4-positive-independent-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "all_256_radial_states_native_word_vs_antisym_w2_checked": True,
        "unit_input_output": [4,1641],
        "pbw_partner": [2454,-660],
        "unrestricted_left_right_pair": [0,172,[0,3]],
        "exact_row": [str(x) for x in total],
        "coefficient_one_to_two_mutation_delta": [str(x) for x in total],
        "contributing_morita_terms": contributing,
        "scope": "One unrestricted N2 physical-tensor positive control and mutation on h5 row4. It is outside the raw target-weight basis and does not imply an admissible correction.",
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
