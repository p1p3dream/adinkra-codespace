#!/usr/bin/env python3
"""Necessary coupled j7-complement and j8 selected test for two sources."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as projected
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
JOIN = ROOT / "scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j6_j7_fixed2_joint_exact_v1.py"
spec = importlib.util.spec_from_file_location("joint", JOIN)
joint = importlib.util.module_from_spec(spec)
spec.loader.exec_module(joint)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def modular_rank(columns, modulus):
    """Ordered-pivot row elimination, independent of column insertion order."""
    pivots = {}
    for column in columns:
        vec = [int(value.numerator % modulus) *
               pow(int(value.denominator % modulus), -1, modulus) % modulus
               for value in column]
        for pivot in sorted(pivots):
            if vec[pivot]:
                factor = vec[pivot]
                row = pivots[pivot]
                vec = [(a - factor*b) % modulus for a, b in zip(vec, row)]
        while any(vec):
            pivot = next(i for i, value in enumerate(vec) if value)
            if pivot not in pivots:
                inverse = pow(vec[pivot], -1, modulus)
                pivots[pivot] = [value*inverse % modulus for value in vec]
                break
            factor = vec[pivot]
            vec = [(a - factor*b) % modulus
                   for a, b in zip(vec, pivots[pivot])]
    return len(pivots)


def main():
    assert __import__("shutil").disk_usage(ROOT).free > 15*2**30
    paths = [JOIN]

    def read(name):
        path = BASE/name
        paths.append(path)
        value = json.loads(path.read_text())
        assert value["passed"], name
        return value

    spinor, inverse_spinor = old.source_maps()
    _, inverse_action = batch.probe.actions()
    preflight = read("theta12_lift_preflight.json")
    paction = {rho: (beta, sign) for beta, rho, sign
               in preflight["momentum_active_spinor_entries"]}

    def targets(degree):
        result = []
        if degree == 7:
            specs = (("16", (1, 3)), ("128", (0,)))
            pivot_grade = 4
        else:
            specs = (("16", ((0, 1), (2, -1))),)
            pivot_grade = 3
        for typ, copies in specs:
            pivot = read(f"theta11_pair_j{pivot_grade}_{typ}.json")
            for item in pivot["exterior_pivot_rows"]:
                radical = tuple(item["active"])
                active = tuple(item["radical"])
                mask, phase = batch.pair.mapped_mask(radical, active, spinor)
                if degree == 7:
                    for copy in copies:
                        result.append({"physical_mask": mask,
                                       "physical_phase": list(phase),
                                       "target_type": typ,
                                       "w_covectors": ((copy, 1),),
                                       "radical": list(radical),
                                       "active": list(active)})
                else:
                    result.append({"physical_mask": mask,
                                   "physical_phase": list(phase),
                                   "target_type": typ,
                                   "w_covectors": copies,
                                   "radical": list(radical),
                                   "active": list(active)})
        assert len(result) == (89 if degree == 7 else 12)
        return result

    target7, target8 = targets(7), targets(8)
    queries = {}

    def response(kind, source_degree, branch, target_degree):
        external = "84" if branch.startswith("84") else branch
        key = (kind, source_degree, branch, target_degree)
        if key in queries:
            return queries[key]
        target = target7 if target_degree == 7 else target8
        q = projected.query(target, external, branch, kind, source_degree,
                            inverse_action, spinor, inverse_spinor, paction)
        support = sum(len(entries) for by in q.values()
                      for entries in by.values())
        queries[key] = (q, support)
        return queries[key]

    def basis(name, correction=False):
        value = read(name)
        if correction:
            return [[[active, radical, joint.rational(coefficient)
                      if isinstance(coefficient, list) else Fraction(coefficient)]
                     for radical, active, coefficient in vector]
                    for vector in value["basis"]]
        return value["basis"]

    source_basis = {
        (7, "36"): basis("theta10_source_highest_k7_36.json"),
        (7, "126"): basis("theta10_source_highest_k7_126.json"),
        (8, "84n"): basis("theta10_source_highest_k8_84.json"),
    }
    correction_basis = {
        (7, "36"): basis("theta12_source_highest_fast_k5_36.json", True),
        (7, "126"): basis("theta12_source_highest_fast_k5_126.json", True),
        (8, "84p"): basis("theta12_source_highest_fast_k4_84.json", True),
        (8, "84n"): basis("theta12_source_highest_fast_k4_84.json", True),
    }
    assert [len(source_basis[k]) for k in source_basis] == [15, 23, 13]
    assert [len(correction_basis[k]) for k in correction_basis] == [34, 55, 32, 32]

    def block(kind, degree, branch, target_degree, vectors):
        q, support = response(kind, degree, branch, target_degree)
        values = old.evaluate(q, "84" if branch.startswith("84") else branch,
                              vectors, 89 if target_degree == 7 else 12)
        flat = [[value for row in column for value in row]
                for column in values]
        assert len(flat) == len(vectors)
        return flat, support

    blocks = {}
    support = {}
    for category, grade, branch, target_grade, vectors in [
        ("momentum", 7, "36", 7, source_basis[(7, "36")]),
        ("momentum", 7, "126", 7, source_basis[(7, "126")]),
        ("momentum", 8, "84n", 8, source_basis[(8, "84n")]),
        ("d0", 7, "36", 7, correction_basis[(7, "36")]),
        ("d0", 7, "126", 7, correction_basis[(7, "126")]),
        ("d0", 8, "84p", 7, correction_basis[(8, "84p")]),
        ("d0", 8, "84n", 7, correction_basis[(8, "84n")]),
        ("d0", 8, "84n", 8, correction_basis[(8, "84n")]),
    ]:
        key = (category, grade, branch, target_grade)
        blocks[key], support["/".join(map(str, key))] = block(
            category, grade, branch, target_grade, vectors)
        print("BLOCK", key, "support", support["/".join(map(str, key))],
              flush=True)

    relation = read("theta10_j0123_lift_relation_basis.json")
    labels = [tuple(label) for label in relation["source_labels"]]
    source = []
    for free in (37, 38):
        weights = defaultdict(Fraction)
        for index, relation_weight in relation["fifty_joint_relations"][free]:
            if index < 249:
                continue
            for source_index, source_weight in relation["p0_kernel_vectors"][index-249]:
                degree, external, branch, copy = labels[source_index]
                if degree in (7, 8):
                    weights[(degree, branch, copy)] += (
                        joint.rational(relation_weight)*
                        joint.rational(source_weight))
        result = [Fraction(0)]*202
        for (degree, branch, copy), weight in weights.items():
            if not weight:
                continue
            key = ("momentum", degree, branch, degree)
            if key not in blocks:
                # These channels vanish on the selected target rows by the
                # separately checked preadjoint support inventory.
                assert (degree, branch) in ((7, "84p"), (7, "84n"),
                                            (8, "84p"))
                continue
            column = blocks[key][copy]
            offset = 0 if degree == 7 else 178
            for i, value in enumerate(column):
                result[offset+i] += weight*value
        source.append(result)

    nuisance = []
    for branch in ("36", "126"):
        nuisance += [column+[Fraction(0)]*24
                     for column in blocks[("d0", 7, branch, 7)]]
    for branch in ("84p", "84n"):
        j7 = blocks[("d0", 8, branch, 7)]
        j8 = (blocks[("d0", 8, branch, 8)] if branch == "84n"
              else [[Fraction(0)]*24 for _ in j7])
        nuisance += [a+b for a, b in zip(j7, j8)]
    assert len(nuisance) == 153
    ranks = {}
    for prime in (65521, 65537, 65539):
        ranks[str(prime)] = [modular_rank(nuisance, prime),
                             modular_rank(nuisance+source[:1], prime),
                             modular_rank(nuisance+source, prime)]
        print("RANK", prime, ranks[str(prime)], flush=True)
    out = {
        "schema": "strict330-theta12-j7-j8-fixed2-coupled-mod-v1",
        "passed": True,
        "scope": "Necessary 89 complementary j7 invariant channels plus 12 selected j8 W16 channels, two displayed j6-scalar leading sources and 163 corrections. Modular triage only: no rational lift or full target claim.",
        "real_imag_rows": 202,
        "correction_columns": len(nuisance),
        "source_labels": [37, 38],
        "source_nonzero_counts": [sum(bool(x) for x in col) for col in source],
        "support": support,
        "modular_ranks": ranks,
        "bindings": {str(path.relative_to(ROOT)): digest(path)
                     for path in dict.fromkeys(paths+[batch.W, batch.PHASE])},
    }
    output = BASE/"theta12_j7_j8_fixed2_joint_mod_v1.json"
    output.write_text(json.dumps(out, indent=2, sort_keys=True)+"\n")
    print("RECEIPT", output.relative_to(ROOT), digest(output), flush=True)


if __name__ == "__main__":
    main()
