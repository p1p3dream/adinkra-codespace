#!/usr/bin/env python3
"""Versioned exact-response binder for a necessary coupled j7+j8 test."""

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
    """Ordered-pivot elimination with exact pivot row/column provenance."""
    pivots = {}
    selected_columns = []
    for column_index, column in enumerate(columns):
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
                selected_columns.append(column_index)
                break
            factor = vec[pivot]
            vec = [(a - factor*b) % modulus
                   for a, b in zip(vec, pivots[pivot])]
    return len(pivots), sorted(pivots), selected_columns


def modular_determinant(columns, row_indices, column_indices, modulus):
    matrix = [[int(columns[j][i].numerator % modulus) *
               pow(int(columns[j][i].denominator % modulus), -1, modulus)
               % modulus for j in column_indices] for i in row_indices]
    determinant = 1
    n = len(matrix)
    for j in range(n):
        pivot = next((i for i in range(j,n) if matrix[i][j]),None)
        assert pivot is not None
        if pivot != j:
            matrix[j],matrix[pivot]=matrix[pivot],matrix[j]
            determinant = -determinant
        head = matrix[j][j]
        determinant = determinant*head % modulus
        inverse = pow(head,-1,modulus)
        for i in range(j+1,n):
            factor = matrix[i][j]*inverse % modulus
            if factor:
                for k in range(j,n):
                    matrix[i][k]=(matrix[i][k]-factor*matrix[j][k])%modulus
    return determinant%modulus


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
    character = read("theta10_full_character_independent_audit.json")
    assert (character["theta10_source_by_radical_degree"]["7"]["36"],
            character["theta10_source_by_radical_degree"]["7"]["126"],
            character["theta10_source_by_radical_degree"]["8"]["84"]) == (15,23,13)
    assert (preflight["theta12_source_by_radical_degree"][7]["36"],
            preflight["theta12_source_by_radical_degree"][7]["126"],
            preflight["theta12_source_by_radical_degree"][8]["84"]) == (34,55,32)
    # Cheap manifest gate before multi-GB basis JSON parsing or physical action.
    names = ("theta10_source_highest_k7_36.json",
             "theta10_source_highest_k7_126.json",
             "theta10_source_highest_k8_84.json",
             "theta12_source_highest_fast_k5_36.json",
             "theta12_source_highest_fast_k5_126.json",
             "theta12_source_highest_fast_k4_84.json")
    assert all((BASE/name).is_file() and
               (BASE/name).open("rb").read(64).lstrip().startswith(b'{\n  "basis": [')
               for name in names)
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
        assert isinstance(value["basis"],list)
        assert all(isinstance(entry,list) and len(entry)==3 and
                   (isinstance(entry[2],int) or
                    (isinstance(entry[2],list) and len(entry[2])==2 and
                     all(isinstance(v,int) for v in entry[2]) and entry[2][1]))
                   for vector in value["basis"] for entry in vector)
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
    print("PREFLIGHT character, six basis counts and all coefficient formats passed",
          flush=True)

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
    checkpoints = []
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
        checkpoint = BASE / (f"theta12_j7_j8_fixed2_block_{category}_{grade}_"
                             f"{branch}_j{target_grade}_v2.json")
        checkpoint.write_text(json.dumps({
            "schema":"strict330-j7-j8-fixed2-physical-block-v2",
            "passed":True,
            "key":list(key),
            "nonzero_preadjoint_coefficient_cells":support["/".join(map(str,key))],
            "responses":[[[v.numerator,v.denominator] for v in col]
                         for col in blocks[key]],
        },sort_keys=True,separators=(",",":"))+"\n")
        checkpoints.append(checkpoint)
        print("BLOCK", key, "support", support["/".join(map(str, key))],
              "checkpoint",digest(checkpoint),flush=True)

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
    matrix_path=BASE/"theta12_j7_j8_fixed2_coupled_matrix_v2.json"
    matrix_path.write_text(json.dumps({
        "schema":"strict330-j7-j8-fixed2-coupled-rational-matrix-v2",
        "passed":True,
        "target_complex_channels":{"j7_complement":89,"j8_selected":12},
        "nuisance_columns":[[[v.numerator,v.denominator] for v in col]
                            for col in nuisance],
        "source_columns":[[[v.numerator,v.denominator] for v in col]
                          for col in source],
        "checkpoint_sha256":{str(p.relative_to(ROOT)):digest(p)
                             for p in checkpoints},
    },sort_keys=True,separators=(",",":"))+"\n")
    ranks = {}
    for prime in (65521, 65537, 65539):
        b,pivots,selected=modular_rank(nuisance, prime)
        a=modular_rank(nuisance+source[:1], prime)[0]
        c=modular_rank(nuisance+source, prime)[0]
        determinant=modular_determinant(nuisance,pivots,selected,prime)
        assert determinant
        ranks[str(prime)]={"nuisance":b,"plus_first":a,"plus_both":c,
                           "pivot_rows":pivots,"pivot_columns":selected,
                           "pivot_minor_det_mod_prime":determinant}
        print("RANK", prime, ranks[str(prime)], flush=True)
    active_rows=[i for i in range(202)
                 if any(column[i] for column in nuisance+source)]
    out = {
        "schema": "strict330-theta12-j7-j8-fixed2-coupled-exact-response-v2",
        "passed": True,
        "scope": "Necessary 89 complementary j7 invariant channels plus 12 selected j8 W16 channels, two displayed j6-scalar leading sources and 153 corrections. Exact rational response matrix with modular rank/minor certificates; no full target lift claim.",
        "real_imag_rows": 202,
        "correction_columns": len(nuisance),
        "source_labels": [37, 38],
        "source_nonzero_counts": [sum(bool(x) for x in col) for col in source],
        "support": support,
        "modular_ranks": ranks,
        "active_target_real_imag_rows":active_rows,
        "matrix_sha256":digest(matrix_path),
        "checkpoint_sha256":{str(p.relative_to(ROOT)):digest(p)
                             for p in checkpoints},
        "bindings": {str(path.relative_to(ROOT)): digest(path)
                     for path in dict.fromkeys(paths+[batch.W,batch.PHASE,
                                                    Path(__file__)])},
    }
    output = BASE/"theta12_j7_j8_fixed2_joint_exact_response_v2.json"
    output.write_text(json.dumps(out, indent=2, sort_keys=True)+"\n")
    print("RECEIPT", output.relative_to(ROOT), digest(output), flush=True)


if __name__ == "__main__":
    main()
