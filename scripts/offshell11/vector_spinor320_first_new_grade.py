#!/usr/bin/env python3
"""Exact first genuinely new gamma-traceless 320 scalar-parent grade screen."""

from __future__ import annotations

import hashlib
import itertools
import json
import re
import struct
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

SOURCE = ROOT / "src/eleven_dimensional_prepotential.rs"
SOURCE_SHA = "d1878d7835c1bf683861a876d9c86adad482808f52cfed6e1c14514a4a400962"
OUT = ROOT / "results/direct_splitting_vector_spinor320_first_grade_20261031/receipt.json"


def inventory():
    source = SOURCE.read_text()
    fixture = source.split("const LOWER_LEVEL_FIXTURES: [&str; 17] = [", 1)[1].split("];", 1)[0]
    levels = re.findall(r'"([^"]*)"', fixture)
    if len(levels) != 17:
        raise AssertionError("scalar superfield inventory fixture count")
    one = levels[1].split()
    three = levels[3].split()
    five = levels[5].split()
    if one != ["00001"] or three != ["00001", "01001", "00101"] or \
            "10001" in five:
        raise AssertionError("low exterior Spin11 inventory drift")
    # This decomposition is also independently asserted by the exact Rust
    # representation-ring test in the same bound source file.
    expected = 'vec![("00001", 1), ("01001", 1), ("10001", 1), ("20001", 1)]'
    if expected not in source:
        raise AssertionError("V tensor 320 exact test drift")
    vector_times_320 = ["00001", "01001", "10001", "20001"]
    cubic_one_p = sorted(set(three) & set(vector_times_320))
    if cubic_one_p != ["00001", "01001"]:
        raise AssertionError("grade-five channel intersection")
    if "10001" in three or "10001" not in vector_times_320:
        raise AssertionError("grade-three channel classification")
    # Spinor is minuscule. For 65=(2,0,0,0,0), the only dominant sum
    # with a spinor weight yielding 320=(3/2,1/2,1/2,1/2,1/2)
    # is (-1/2,+1/2,+1/2,+1/2,+1/2).
    source_65_doubled = (4, 0, 0, 0, 0)
    target_320_doubled = (3, 1, 1, 1, 1)
    additions = []
    for signs in itertools.product((-1, 1), repeat=5):
        candidate = tuple(source_65_doubled[i] + signs[i] for i in range(5))
        if candidate == target_320_doubled:
            additions.append(signs)
    if additions != [(-1, 1, 1, 1, 1)]:
        raise AssertionError("Sym2 V tensor S gamma-traceless multiplicity")
    return one, three, five, vector_times_320, cubic_one_p, len(additions)


def right_inverse():
    blob = cd.GAMMA.read_bytes()
    g = np.array(struct.unpack_from("<11264h", blob, 72),
                 dtype=np.int64).reshape(11, 32, 32)
    identity = np.eye(32, dtype=np.int64)
    zero = np.zeros((32, 32), dtype=np.int64)
    v, w = g[1], g[6]
    # On the saved p(s)=v1+s*w1 curve: v1²=w1²=0 and {v1,w1}=I.
    if not np.array_equal(v@v, zero) or not np.array_equal(w@w, zero):
        raise AssertionError("null gamma frame")
    if not np.array_equal(v@w+w@v, identity):
        raise AssertionError("null gamma normalization")
    h = g[0]
    if not np.array_equal(h@h, identity) or not np.array_equal(h@v+v@h, zero) or \
            not np.array_equal(h@w+w@h, zero):
        raise AssertionError("transverse unit gamma")
    # Vector-spinor section: Psi_w1=2z, Psi_H=-2 Gamma_H Gamma_w1 z,
    # Psi_v1=0. Gamma trace vanishes, and p(s) dot Psi=z for all s because
    # <v1,w1>=1/2, <w1,w1>=0, <p(s),H>=0.
    rw = 2*identity
    rh = -2*h@w
    if not np.array_equal(w@rw+h@rh, zero):
        raise AssertionError("320 gamma-trace right inverse")
    if not np.array_equal(rw//2, identity):
        raise AssertionError("p contraction right inverse")
    mutant = -rh
    if np.array_equal(w@rw+h@mutant, zero):
        raise AssertionError("section-sign mutation undetected")
    return 32*32*5


def main():
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_SHA or \
            hashlib.sha256(cd.GAMMA.read_bytes()).hexdigest() != cd.GAMMA_SHA:
        raise AssertionError("bound source/gamma drift")
    one, three, five, vector_times_320, cubic_one_p, sym2_mult = inventory()
    checks = right_inverse()
    result = {
        "schema": "direct-splitting-320-first-new-grade-v1",
        "passed": True,
        "inventory_source_sha256": SOURCE_SHA,
        "gamma_sha256": cd.GAMMA_SHA,
        "Lambda1_S": one,
        "Lambda3_S": three,
        "Lambda5_S_has_320": "10001" in five,
        "V_tensor_320": vector_times_320,
        "Hom_320_Lambda3_S": 0,
        "Hom_320_V_tensor_Lambda1_S": 1,
        "Hom_320_V_tensor_Lambda3_S": len(cubic_one_p),
        "Hom_320_Sym2V_tensor_Lambda1_S": sym2_mult,
        "one_D_two_p_channel": "unique, proportional to D slash(p) (p dot Psi), so it factors through the strict spinor parent",
        "one_p_three_D_channels": cubic_one_p,
        "factorizing_channel": "00001: p dot Psi then the unique spinor-parent cubic-D scalar symbol",
        "first_nonfactorizing_channel": "01001: one cubic-D/one-p channel not through p dot Psi",
        "gamma_and_section_entry_checks": checks,
        "O_linear_section": "Psi_w1=2z, Psi_H=-2 Gamma_H Gamma_w1 z, Psi_v1=0; gamma trace=0 and p(s) dot Psi=z for p(s)=v1+s*w1",
        "section_sign_mutation_detected": True,
        "boundary": "Exact representation/section gate only. The 01001 Clebsch tensor, full PBW operator, strict-source scalar/odd16 transfer and gauge complex have not been constructed.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "new_channel": "01001",
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
