#!/usr/bin/env python3
"""Retype the exact transverse 10100 Clebsch at grade12 q2 theta16."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

from p06_grade14_q1_theta16_two_copies import source_to_cuda
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge/level16_10100_highest_weight_kernel.i16le"
RECIPE = BASE / "actual-image-a3-q1-hook-transverse-pbw.json"
PAYLOAD = BASE / "actual-image-curvature-fourform-grade12-q2-theta16-10100-longitudinal.bin"
OUT = BASE / "actual-image-curvature-fourform-grade12-q2-theta16-10100-hook.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    basis = weight_basis(16, highest("10100"), half_groups(0), half_groups(16))
    raw = ARCHIVE.read_bytes()
    assert len(raw) == 2*len(basis)
    coeff = struct.unpack("<" + "h"*len(basis), raw)
    seed = {m:v for m,v in zip(basis, coeff) if v}
    assert seed and all(not source_step(seed, root, True) for root in range(5))
    recipe = json.loads(RECIPE.read_text())
    assert recipe['target_weight_doubled'] == [2,2,2,0,0]
    paths = [(tuple(word), numerator, denominator)
             for word,numerator,denominator in recipe['pbw_expression']]
    denominator = math.lcm(*(d for _,_,d in paths))
    remaining = Counter(prefix for path,_,_ in paths
                        for depth in range(1,len(path)+1)
                        for prefix in [path[:depth]])
    cache = {():seed}
    image = defaultdict(int)
    for path,numerator,divisor in paths:
        for depth in range(1,len(path)+1):
            prefix = path[:depth]
            if prefix not in cache:
                cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1], False)
                assert cache[prefix]
        scale = numerator*(denominator//divisor)
        for mask,value in cache[path].items():
            image[mask] += scale*value
        for depth in range(len(path),0,-1):
            prefix = path[:depth]
            remaining[prefix] -= 1
            if not remaining[prefix]:
                del cache[prefix]
    image = {m:v for m,v in image.items() if v}
    assert image and all(m.bit_count()==16 for m in image)
    assert all(tuple(sum(WEIGHTS[i][a] for i in range(32) if m>>i&1)
                     for a in range(5)) == (2,2,2,0,0) for m in image)
    assert all(not source_step(image, root, True) for root in range(4))
    assert not fifth(image)
    divisor = math.gcd(*image.values())
    state = {m:v//divisor for m,v in image.items()}
    payload,phases = source_to_cuda(state)
    PAYLOAD.write_bytes(b"P06PSGH1" + struct.pack("<I", len(payload)) +
                        b"".join(struct.pack("<Iq",m,v) for m,v in sorted(payload.items())))
    report = {"schema":"p06-grade12-q2-theta16-10100-hook-v1", "passed":True,
              "archive":str(ARCHIVE.relative_to(ROOT)), "archive_sha256":sha(ARCHIVE),
              "pbw_recipe_sha256":sha(RECIPE), "source_weight_basis_columns":len(basis),
              "source_highest_support":len(seed), "pbw_expression":recipe['pbw_expression'],
              "pbw_denominator":denominator, "D5_support":len(state),
              "D5_integer_divisor":divisor, "five_D5_raising_checks":True,
              "cyclic_phase":phases, "formal_degree":16,
              "payload":str(PAYLOAD.relative_to(ROOT)), "payload_sha256":sha(PAYLOAD),
              "payload_first":list(min(payload.items())),
              "physical_field_projection":"The regular U i_p source at p=z, A=z wedge B has i_p A=B; this is the same nonzero abstract 10100 transverse hook Clebsch represented by the archived PBW expression. Overall Hom scale remains free.",
              "scope":"One exact grade12 q2 theta16 10100 longitudinal GPU source. No C_sigma, Fhat, selector or other grade12 channels claimed."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),len(seed),len(state),divisor,phases)


if __name__ == '__main__':
    main()
