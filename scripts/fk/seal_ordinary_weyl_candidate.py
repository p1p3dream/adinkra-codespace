#!/usr/bin/env python3
"""Authenticate the full ordinary Weyl replay and its integer coefficient bound."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import gcd, prod
import json
from pathlib import Path


def check(yes, message):
    if not yes:
        raise ValueError(message)


def digest(f):
    h = sha256()
    with f.open("rb") as inp:
        for chunk in iter(lambda: inp.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def route_lines(route):
    for r in route["adjoint_reciprocal_route"]:
        y, d, z, e = r["coefficient"]
        a, b = r["added_momentum"]
        c = 8*Fraction(y, d)
        w = r["target_PBW"]
        check(not z and e == 1 and c in [-1, 1] and len(w) <= 12
              and (a, b) in [(0, 0), (0, 2), (2, 2)] and 0 <= r["D"] < 32
              and all(1 <= x <= 5 for x in w), "unrecognized ordinary Weyl route")
        yield w, " ".join(map(str, [len(w), *w, a, b, r["D"], int(c)]))


def seal(path, source, route_json, exact_json, reference):
    route = json.loads(route_json.read_bytes())
    exact = json.loads(exact_json.read_bytes())
    bound_source = int(exact["signed_numerator_bound"])
    modulus = int(exact["prime_product"])
    denominator = exact["common_denominator"]
    primes = [f["prime"] for f in exact["fields"]]
    check(route["schema"] == "11d-ordinary-weyl-b5-highest-route-v1"
          and route["doubled_weight"] == [4, 4, 0, 0, 0]
          and route["scale_compensator_cancels"]
          and exact["characteristic_zero_factorization"]
          and prod(primes) == modulus and gcd(modulus, denominator) == 1, "bad linked exact inputs")
    check(reference["independent_audit_sha256"] == digest(exact_json), "unmatched exact source arithmetic")
    readout_paths, packed = zip(*route_lines(route))
    packed = "\n".join(packed) + "\n"
    check(len(readout_paths) == 56 and packed == (path/"route.txt").read_text(), "route manifest mismatch")
    prefixes = {tuple(w[:j]) for w in readout_paths for j in range(len(w)+1)}
    # Long root: each of the two momentum slots contributes at most one,
    # one free spinor slot contributes one, and at most eight disjoint
    # exterior spinor moves can contribute. Short root: 2+2+1+12.
    route_norm = sum(prod(17 if r == 5 else 11 for r in w) for w in readout_paths)
    # Reference numerator bound already contains the charge and Clifford
    # absolute sums with denominator clearing. It bounds the ordinary
    # observation as well as either possible scalar-factorization residual.
    bound = bound_source * route_norm
    check(bound < modulus, "three-prime product is too small for the bound")
    verified_sources = []
    for s in reference["sources"]:
        j = s["column"]
        f = source/f"exact-source-column-{j:02}.bin"
        check(f.stat().st_size == 23*s["terms"] and digest(f) == s["raw_sha256"], f"source {j} changed")
        verified_sources.append(s)
    check(digest(source/"tables.bin") == reference["normalized_tables_sha256"], "Clifford table changed")
    modes = {}
    for name in ("normal", "source-mutation", "route-mutation"):
        f = path/(name+".jsonl")
        q = [json.loads(x) for x in f.read_text().splitlines()]
        check([x["prime"] for x in q] == primes, f"{name} missing or repeated field")
        for x in q:
            check(x["errors"] == 0 and x["nodes"] == len(prefixes), f"{name} invalid coverage")
            if name == "normal":
                check(x["source_terms"] == exact["combined_terms"] and not any(x["root_residuals"])
                      and not any(x[k] for k in ("ordinary_leading","ordinary_cubic","scalar_multiplier",
                                                 "leading_residual","cubic_residual")), "nonzero ordinary Weyl")
            elif name == "source-mutation":
                check(any(x["root_residuals"]) and x["ordinary_leading"] and x["ordinary_cubic"],
                      "source mutation not detected")
            else:
                check(not any(x["root_residuals"]) and x["ordinary_leading"] and x["ordinary_cubic"],
                      "route mutation not detected")
        modes[name] = {"fields": q, "sha256": digest(f)}
    return {
        "schema":"11d-corrected-X5-survivor-ordinary-Weyl-exact-v1",
        "ordinary_highest_Weyl_zero_in_characteristic_zero":True,
        "normalization":"Rows scaled by 8; all five momentum polynomial labels and both PBW degrees retained.",
        "source_terms_raw":sum(x["terms"] for x in verified_sources),
        "verified_sources":verified_sources,
        "certified_route_sha256":digest(route_json),
        "generated_route_sha256":digest(path/"route.txt"),
        "normalized_clifford_table_sha256":reference["normalized_tables_sha256"],
        "independent_source_and_bound_sha256":digest(exact_json),
        "common_denominator_for_scaled_rows":denominator,
        "route_absolute_sum_bound":str(route_norm),
        "numerator_bound":str(bound),
        "prime_product":str(modulus),
        "tests":modes,
    }


def main():
    p = ArgumentParser(description=__doc__)
    for k in ("run", "source", "route", "exact", "reference", "out"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    ref = json.loads(a.reference.read_bytes())
    check(ref["schema"] == "11d-x5-uncompressed-cuda-replay-sealed-v1", "wrong source seal")
    q = seal(a.run, a.source, a.route, a.exact, ref)
    q["source_seal_sha256"] = digest(a.reference)
    with a.out.open("x") as f:
        json.dump(q, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
