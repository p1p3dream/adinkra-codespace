#!/usr/bin/env python3
"""Independent overflow and fold controls for the native output experiment."""
import json
import random
import sys

U64 = (1 << 64) - 1
U32 = (1 << 32) - 1
mask = (1 << 30) - 1
safe_ctas = (U64 - U32) // mask
assert U32 + safe_ctas * mask <= U64 < U32 + (safe_ctas + 1) * mask
assert safe_ctas > U32

seed = json.load(open(sys.argv[1]))["cases"]["snapshot"]
primes = sorted({entry["prime"] for entry in seed["p3_files"]})

def fold(value, p):
    c = (1 << 30) - p
    assert 0 < c <= 128
    v1 = (value & mask) + (value >> 30) * c
    v2 = (v1 & mask) + (v1 >> 30) * c
    return v2 - p if v2 >= p else v2


rng = random.Random(20261119)
count = 0
for p in primes:
    assert p < 2**30
    for v in ([0, 1, U32, U64, U64 - 1, U32 + safe_ctas * mask]
              + [m * p + d for m in (0, 1, 2, p, U64 // p - 1) for d in (-1, 0, 1)
                 if m * p + d >= 0]
              + [rng.getrandbits(64) for _ in range(65536)]):
        assert fold(v, p) == v % p
        count += 1
    # Integer order-independent accumulation, checkpoint fold and resume.
    seed_residue = rng.randrange(p)
    residues = [rng.randrange(p) for _ in range(4096)]
    accum = seed_residue
    for v in residues:
        accum = (accum + v) % p
    wide = seed_residue + sum(residues[:2119])
    resumed = fold(wide, p) + sum(residues[2119:])
    assert fold(resumed, p) == accum
print(json.dumps(dict(primes=primes, maximum_safe_blocks_between_folds=safe_ctas,
                      uint64_cases=count, direct_integer_oracle_match=True,
                      reconstructed_resume_match=True), indent=2))
