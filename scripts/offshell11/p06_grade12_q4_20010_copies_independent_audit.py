#!/usr/bin/env python3
"""Independent L1/PBW/cyclic audit of three q4 theta20 20010 copies."""
from __future__ import annotations
import json
import math
import struct
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_psi_gamma_traceless_highest import source_step
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_grade12_q5_30010_copies_independent_audit import lefschetz, read_positive
from p06_grade12_q1_q2_cyclic_independent_audit import read_payload, sha, transport

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCH = ROOT / "data/eleven_dimensional_spinor_bridge"
PRIMARY = BASE / "actual-image-curvature-fourform-grade12-q4-theta20-20010-copies.json"
PATHS = BASE / "actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-q4-theta20-20010-independent-audit.json"


def main():
    receipt = json.loads(PRIMARY.read_text())
    reference = json.loads(PATHS.read_text())
    assert receipt["passed"] and reference["passed"]
    paths = [tuple(x) for x in reference["final_paths"]]
    coefficients = reference["integer_path_coefficients"]
    assert len(paths) == len(coefficients) == receipt["D5_path_count"] == 29
    low = weight_basis(18, highest("20010"), half_groups(0), half_groups(16))
    high = weight_basis(20, highest("20010"), half_groups(0), half_groups(16))
    assert len(low) == receipt["source_weight_basis_columns"] == 47096
    assert len(high) == receipt["target_weight_basis_columns"] == 22150
    seeds, states, summaries = [], [], []
    for copy in range(1, 5):
        archive = ARCH / f"level18_20010_highest_weight_kernel_{copy}.i32le"
        blob = archive.read_bytes()
        assert len(blob) == 4*len(low)
        values = struct.unpack("<" + "i"*len(low), blob)
        source = {m: int(v) for m, v in zip(low, values) if v}
        assert all(not source_step(source, r, True) for r in range(5))
        seed = {m: v for m in high if (v := lefschetz(m, source, 1))}
        assert seed and all(not source_step(seed, r, True) for r in range(5))
        saved = receipt["entries"][copy-1]
        assert len(seed) == saved["theta20_seed_support"]
        seeds.append(seed)
        if copy == 4:
            assert set(seed) == set(seeds[2])
            first = min(seed)
            ratio = Fraction(seed[first], seeds[2][first])
            assert all(Fraction(seed[m], seeds[2][m]) == ratio for m in seed)
            assert str(ratio) == saved["proportional_to_copy3"]
            break
        seed_divisor = math.gcd(*seed.values())
        seed = {m: v//seed_divisor for m, v in seed.items()}
        remaining = Counter(path[:depth] for path in paths
                            for depth in range(1, len(path)+1))
        cache = {(): seed}
        out = defaultdict(int)
        for path, scale in zip(paths, coefficients):
            for depth in range(1, len(path)+1):
                prefix = path[:depth]
                if prefix not in cache:
                    cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1], False)
            if scale:
                for mask, value in cache[path].items():
                    out[mask] += scale*value
            for depth in range(len(path), 0, -1):
                prefix = path[:depth]
                remaining[prefix] -= 1
                if not remaining[prefix]:
                    del cache[prefix]
        out = {m: v for m, v in out.items() if v}
        assert out and all(not source_step(out, r, True) for r in range(4))
        assert not fifth(out, source_step)
        divisor = math.gcd(*out.values())
        state = {m: v//divisor for m, v in out.items()}
        payload, phases = transport(state, 20)
        positive = ROOT / saved["positive_D5"]
        binary = ROOT / saved["payload"]
        assert state == read_positive(positive)
        assert payload == read_payload(binary)
        assert sha(positive) == saved["positive_D5_sha256"]
        assert sha(binary) == saved["payload_sha256"]
        assert len(state) == saved["D5_support"]
        assert seed_divisor == saved["seed_divisor"]
        assert divisor == saved["D5_divisor"]
        assert phases == saved["cyclic_phase"] == [-1]
        states.append(state)
        summaries.append({"copy":copy,"D5_support":len(state),
                          "D5_divisor":divisor,"payload_sha256":sha(binary)})
        print(copy,len(state),flush=True)
    a,b,c = states
    m1,m2,m3,expected = receipt["independence_minor"]
    rows = [[x.get(m,0) for x in states] for m in (m1,m2,m3)]
    determinant = (rows[0][0]*(rows[1][1]*rows[2][2]-rows[1][2]*rows[2][1])
                   -rows[0][1]*(rows[1][0]*rows[2][2]-rows[1][2]*rows[2][0])
                   +rows[0][2]*(rows[1][0]*rows[2][1]-rows[1][1]*rows[2][0]))
    assert determinant == expected != 0
    result = {"schema":"p06-grade12-q4-20010-independent-audit-v1","passed":True,
              "primary_sha256":sha(PRIMARY),"path_reference_sha256":sha(PATHS),
              "copies":summaries,"copy4_to_copy3_seed_ratio":str(ratio),
              "formal_degree":12,"cyclic_phase":[-1],
              "independence_minor":receipt["independence_minor"],
              "scope":"All four archived seeds, separate L1, three emitted 29-path D5 descendants, exact all-mask positive/CUDA payloads and independence. Free Hom scale, C_sigma, Fhat and selector remain open."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
