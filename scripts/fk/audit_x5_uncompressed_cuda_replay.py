#!/usr/bin/env python3
"""Bind the exact CUDA replay to the independently authenticated six source streams."""
import argparse
from hashlib import sha256
import json
from math import gcd, prod
from pathlib import Path
from statistics import median
from struct import pack

SCHEMA = b"adynkra-11d-second-momentum-gpu-fx-v3-one-seed"
LAYOUT = ((1, b"00100", 8), (2, b"00010", -4), (15, b"00100", -1),
          (16, b"00100", 1), (17, b"00010", 1), (18, b"00010", -1))


def check(ok, why):
    if not ok:
        raise ValueError(why)


def read_replay(path, mutated, expected, terms):
    *fields, timing = [json.loads(s) for s in path.read_text().splitlines()]
    check(len(fields) == 3, f"{path}: missing fields")
    check(len({f["prime"] for f in fields}) == 3, "repeated prime")
    for f in fields:
        e = expected[f["prime"]]
        check(f["raw_terms"] == terms and f["mutated"] == mutated and f["errors"] == 0,
              "field scope or errors")
        check(f["used_multiplier_slots"] <= timing["multiplier_capacity"]
              and f["used_residual_slots"] <= timing["residual_capacity"], "invalid map counts")
        if not mutated:
            for k in ("multiplier_support", "leading_residual", "cubic_residual"):
                check(f[k] == e[k], f"independent result mismatch for {f['prime']}/{k}")
        else:
            check(f["leading_residual"] and f["cubic_residual"], "mutation failed")
    return {"fields": fields, "timing": timing, "sha256": sha256(path.read_bytes()).hexdigest()}


def seal(root, reference):
    exact = json.loads(reference.read_bytes())
    check(exact["schema"] == "11d-corrected-scalar-gauge-candidate-uncompressed-exact-v1",
          "wrong independent proof")
    expected = {f["prime"]: f for f in exact["fields"]}
    check(exact["characteristic_zero_factorization"] and len(expected) == 3
          and all(f["multiplier_support"] and not f["leading_residual"] and not f["cubic_residual"]
                  for f in expected.values()), "reference is not a nonzero factorization")
    modulus = prod(expected)
    check(modulus == int(exact["prime_product"]) and modulus > int(exact["signed_numerator_bound"])
          and gcd(modulus, exact["common_denominator"]) == 1, "invalid exactness bound")
    samples = {f["column"]: f for f in exact["source_checks"]}
    sources = []
    for j, label, weight in LAYOUT:
        q = samples[j]
        p = root / f"exact-source-column-{j:02}.bin"
        n = q["terms"]
        check(p.stat().st_size == n*23 and q["coefficient"] == weight,
              f"source scope mismatch for column {j}")
        transcript = sha256(SCHEMA + b"\0streamed-source-terms-v1\0")
        raw = sha256()
        with p.open("rb") as inp:
            for chunk in iter(lambda: inp.read(1 << 20), b""):
                transcript.update(chunk)
                raw.update(chunk)
        identity = sha256(SCHEMA + b"\0bounded-streamed-source-v1\0" +
                          pack("<Q", j) + label + pack("<QQ", 1, n) + transcript.digest()).hexdigest()
        check(identity == q["source_sha256"], f"ordered source transcript mismatch for column {j}")
        sources.append({**q, "source_label": label.decode(), "raw_sha256": raw.hexdigest()})
    n = sum(f["terms"] for f in sources)
    names = ("normal.jsonl", "mutate.jsonl", "tuned-19-23.jsonl", "tuned-19-24.jsonl",
             "matched-mutation.jsonl")
    runs = {name: read_replay(root/name, "mutat" in name, expected, n) for name in names}
    matched = {
        backend: [read_replay(root/f"matched-{backend}-{i}.jsonl", False, expected, n)
                  for i in range(1, 4)]
        for backend in ("cpu", "gpu")
    }
    for pair in zip(matched["cpu"], matched["gpu"]):
        for field in ("multiplier_capacity", "residual_capacity"):
            check(pair[0]["timing"][field] == pair[1]["timing"][field], "unequal benchmark capacities")
    medians = {b: median(r["timing"]["wall_ms"] for r in matched[b]) for b in matched}
    return {
        "schema": "11d-x5-uncompressed-cuda-replay-sealed-v1",
        "raw_terms": n, "sources": sources,
        "independent_audit_sha256": sha256(reference.read_bytes()).hexdigest(),
        "normalized_tables_sha256": sha256((root/"tables.bin").read_bytes()).hexdigest(),
        "signed_numerator_bound": exact["signed_numerator_bound"],
        "common_denominator": exact["common_denominator"],
        "prime_product": exact["prime_product"],
        "runs": runs,
        "matched_input_benchmark": {
            "hardware_sha256": sha256((root/"benchmark-hardware.txt").read_bytes()).hexdigest(),
            "trials": matched, "median_wall_ms": medians,
            "cpu_to_gpu_wall_ratio": medians["cpu"] / medians["gpu"],
            "scope": "Three trials per backend starting from identical exported 23-byte term streams. CPU uses one native thread per prime. Source generation is not included.",
        },
        "scope": "Actual highest X5 row, both uncompressed PBW bands; no ordinary physical Euler claim.",
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("independent", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    v = seal(a.source, a.independent)
    with a.output.open("x") as out:
        json.dump(v, out, indent=2, sort_keys=True)
        out.write("\n")
