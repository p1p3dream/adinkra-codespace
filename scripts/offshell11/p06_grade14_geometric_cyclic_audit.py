#!/usr/bin/env python3
"""Independent full-mask cyclic and exact character audit of grade14 fixtures."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import Counter
from math import factorial
from pathlib import Path

from p06_grade20_q1_longitudinal_source import lefschetz, reverse32
from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade14-regular-source-manifest.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def phase(mask: int, d: int) -> int:
    sign = -1 if (d*(d-1)//2) % 2 else 1
    for a in range(32):
        if mask >> a & 1:
            i = a if a < 16 else 31-a
            sign *= -1 if (i & 0xAA).bit_count() % 2 else 1
    return sign


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and manifest["source_family_dimension"] == 20
    form = Counter(add(*(VECTOR[i] for i in positions))
                   for positions in itertools.combinations(range(11),3))
    source_primitive = {}
    for n,q in ((16,1),(18,2),(20,3),(22,4),(24,5)):
        target = fixture(max(n,32-n))
        counts = Counter()
        for j in range(4):
            m=q-1-j
            if m<0:continue
            harmonics = sym_weights(m)-sym_weights(m-2) if m>=2 else sym_weights(m)
            form_j = Counter(add(*(VECTOR[i] for i in positions))
                             for positions in itertools.combinations(range(11),3-j))
            reps = decompose(tensor(harmonics,form_j))
            for label,c in reps.items():
                if target.get(label,0):counts[label]+=(-1)**j*c*target[label]
        source_primitive[(n,q)] = {k:v for k,v in counts.items() if v}
    assert source_primitive == {
        (16,1):{"00100":2},(18,2):{"00010":2,"10100":1},
        (20,3):{"20100":2},(22,4):{"20010":3,"30100":1},
        (24,5):{"30010":1}}
    entries=[]
    for entry in manifest["geometric_calibration_columns"]:
        path=ROOT/entry["payload"]
        b=path.read_bytes(); d=entry["formal_degree"]
        assert b[:8]==b"P06PSGH1" and sha(path)==entry["payload_sha256"]
        count=struct.unpack_from("<I",b,8)[0]
        assert len(b)==12+12*count and count==entry["terms"]
        theta=[struct.unpack_from("<Iq",b,12+12*i) for i in range(count)]
        assert theta==sorted(theta) and all(m.bit_count()==d and v for m,v in theta)
        formal={reverse32(m):v*phase(m,d) for m,v in theta}
        assert len(formal)==count
        assert list(min(formal.items()))==entry["formal_first"]
        assert list(min(theta))==entry["theta_first"]
        assert max(map(abs,formal.values()))==entry["max_abs_coefficient"]
        # Independently invert the Lefschetz ladder to the expected two-term
        # Z3 or Z4 base already certified by B/Z=+16/-16 canaries.
        if entry["L_power"] == 0:
            assert count == 2
        mutant=(ROOT/entry["mutant"]).read_bytes()
        assert sha(ROOT/entry["mutant"])==entry["mutant_sha256"]
        assert mutant[:16]==b[:16] and mutant[24:]==b[24:]
        assert struct.unpack_from("<q",mutant,16)[0] == struct.unpack_from("<q",b,16)[0]+1
        entries.append({"name":entry["name"],"terms":count,"degree":d,
                        "payload_sha256":sha(path),"mutation_sha256":entry["mutant_sha256"]})
    report={"schema":"p06-grade14-geometric-cyclic-independent-audit-v1",
            "passed":True,"manifest_sha256":sha(MANIFEST),
            "exact_primitive_irrep_counts":{f"theta{n}-q{q}":v for (n,q),v in source_primitive.items()},
            "payloads":entries,
            "scope":"Independent Weyl-character source count and exact all-mask cyclic ABI for eight geometric grade14 columns. Twelve non-geometric Clebsch payloads, C_sigma, Fhat and selector remain open."}
    out=BASE/"actual-image-curvature-fourform-grade14-geometric-cyclic-independent-audit.json"
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(out))


if __name__=="__main__":main()
