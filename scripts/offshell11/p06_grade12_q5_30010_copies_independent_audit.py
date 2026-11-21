#!/usr/bin/env python3
"""Independent L5/PBW/cyclic audit of two q5 theta22 30010 copies."""
from __future__ import annotations
import itertools
import json
import math
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_psi_gamma_traceless_highest import source_step
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_grade12_q1_q2_cyclic_independent_audit import read_payload, sha, transport

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCH = ROOT / "data/eleven_dimensional_spinor_bridge"
PRIMARY = BASE / "actual-image-curvature-fourform-grade12-q5-theta22-30010-copies.json"
FIELD = BASE / "actual-image-curvature-fourform-grade14-q5-theta24-30010-source.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-q5-theta22-30010-independent-audit.json"


def lefschetz(mask, source, power):
    paired = [i for i in range(16) if mask >> i & 1 and mask >> (31-i) & 1]
    total = 0
    for subset in itertools.combinations(paired, power):
        lift = sum((1 << i) | (1 << (31-i)) for i in subset)
        base = mask ^ lift
        value = source.get(base, 0)
        if not value:
            continue
        metric = -1 if sum((i & 21).bit_count() for i in subset) & 1 else 1
        crossings = sum((base & ((1 << a)-1)).bit_count()
                        for a in range(32) if lift >> a & 1)
        total += value * metric * (-1 if crossings & 1 else 1)
    return total


def read_positive(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06G12L1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12*i) for i in range(n))


def main():
    receipt = json.loads(PRIMARY.read_text())
    reference = json.loads(FIELD.read_text())
    assert receipt["passed"] and reference["passed"]
    assert receipt["physical_E3_opposite_pairing"] == reference["opposite_invariant_pairing"] == "84"
    paths = [tuple(x) for x in reference["D5_paths"]]
    coeffs = reference["integer_path_coefficients"]
    assert len(paths) == len(coeffs) == receipt["D5_path_count"] == 103
    low_basis = weight_basis(12, highest("30010"), half_groups(0), half_groups(16))
    high_basis = weight_basis(22, highest("30010"), half_groups(0), half_groups(16))
    assert len(low_basis) == receipt["source_weight_basis_columns"] == 3918
    assert len(high_basis) == receipt["target_weight_basis_columns"] == 842
    summaries = []
    states = []
    for copy in (1, 2):
        archive = ARCH / f"level12_30010_highest_weight_kernel_{copy}.i16le"
        blob = archive.read_bytes()
        assert len(blob) == 2 * len(low_basis)
        values = struct.unpack("<" + "h" * len(low_basis), blob)
        source = {m: v for m, v in zip(low_basis, values) if v}
        assert source and all(not source_step(source, r, True) for r in range(5))
        seed = {m: v for m in high_basis if (v := lefschetz(m, source, 5))}
        assert seed and all(not source_step(seed, r, True) for r in range(5))
        seed_divisor = math.gcd(*seed.values())
        seed = {m: v // seed_divisor for m, v in seed.items()}
        remaining = Counter(path[:depth] for path in paths
                            for depth in range(1, len(path)+1))
        cache = {(): seed}
        out = defaultdict(int)
        for path, scale in zip(paths, coeffs):
            for depth in range(1, len(path)+1):
                prefix = path[:depth]
                if prefix not in cache:
                    cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1], False)
            if scale:
                for m, v in cache[path].items():
                    out[m] += scale*v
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
        saved = receipt["entries"][copy-1]
        positive = ROOT / saved["positive_D5"]
        payload_path = ROOT / saved["payload"]
        payload, phases = transport(state, 22)
        assert state == read_positive(positive)
        assert payload == read_payload(payload_path)
        assert sha(positive) == saved["positive_D5_sha256"]
        assert sha(payload_path) == saved["payload_sha256"]
        assert len(seed) == saved["theta22_seed_support"]
        assert seed_divisor == saved["seed_divisor"]
        assert len(state) == saved["D5_support"]
        assert divisor == saved["D5_divisor"]
        assert phases == saved["cyclic_phase"] == [-1]
        states.append(state)
        summaries.append({"copy":copy,"theta22_seed_support":len(seed),
                          "D5_support":len(state),"D5_divisor":divisor,
                          "payload_sha256":sha(payload_path)})
        print(copy,len(state),flush=True)
    witness = next((m, states[0][m]) for m in sorted(states[0]) if m not in states[1])
    assert list(witness) == receipt["independence_witness_positive_D5"]
    result = {"schema":"p06-grade12-q5-30010-independent-audit-v1","passed":True,
              "primary_sha256":sha(PRIMARY),"field_reference_sha256":sha(FIELD),
              "copies":summaries,"formal_degree":10,"cyclic_phase":[-1],
              "independence_witness_positive_D5":list(witness),
              "scope":"Both archived highest copies, independently computed L5, 103-path D5 descendants, positive/CUDA all-mask equality. Free Hom scale, C_sigma, Fhat and selector remain open."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
