#!/usr/bin/env python3
"""Extract exact source/correction relations from the corrected j6+j7 gate."""

from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from math import gcd, lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
JOIN = ROOT / "scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j6_j7_fixed2_joint_exact_v1.py"
spec = importlib.util.spec_from_file_location("joint", JOIN)
joint = importlib.util.module_from_spec(spec)
spec.loader.exec_module(joint)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def scalar_duals(columns, right_sides, target_dimension):
    """Solve exact target-side linear equations with free coordinates zero."""
    rows = [list(column)+[side[i] for side in right_sides]
            for i,column in enumerate(columns)]
    pivots = []
    current = 0
    for col in range(target_dimension):
        candidate = next((row for row in range(current,len(rows))
                          if rows[row][col]),None)
        if candidate is None:
            continue
        rows[current],rows[candidate]=rows[candidate],rows[current]
        head=rows[current][col]
        for j in range(col,len(rows[current])):
            rows[current][j]/=head
        for row in range(len(rows)):
            if row==current:
                continue
            factor=rows[row][col]
            if factor:
                for j in range(col,len(rows[row])):
                    rows[row][j]-=factor*rows[current][j]
        pivots.append(col)
        current+=1
        if current==len(rows):
            break
    assert all(not any(row[target_dimension:]) for row in rows[current:])
    result=[]
    for side in range(len(right_sides)):
        vector=[Fraction(0)]*target_dimension
        for row,pivot in enumerate(pivots):
            vector[pivot]=rows[row][target_dimension+side]
        common=lcm(*(value.denominator for value in vector))
        integers=[int(value*common) for value in vector]
        divisor=gcd(*integers)
        integers=[value//divisor for value in integers]
        scale=Fraction(common,divisor)
        assert all(sum(value*column[i] for i,value in enumerate(integers) if value)
                   ==scale*right_sides[side][j]
                   for j,column in enumerate(columns))
        result.append((integers,scale))
    return result


def right_kernel(columns):
    """RREF on physical target rows, then exact right-null vectors."""
    rows=[list(row) for row in zip(*columns)]
    width=len(columns)
    pivots=[]
    current=0
    for col in range(width):
        candidate=next((i for i in range(current,len(rows))
                        if rows[i][col]),None)
        if candidate is None:continue
        rows[current],rows[candidate]=rows[candidate],rows[current]
        head=rows[current][col]
        for j in range(col,width):rows[current][j]/=head
        for i in range(len(rows)):
            if i==current:continue
            factor=rows[i][col]
            if factor:
                for j in range(col,width):rows[i][j]-=factor*rows[current][j]
        pivots.append(col)
        current+=1
        if current==len(rows):break
    kernel=[]
    for free in range(width):
        if free in pivots:continue
        vector=[Fraction(0)]*width
        vector[free]=1
        for i,pivot in enumerate(pivots):vector[pivot]=-rows[i][free]
        kernel.append((free,vector))
    return pivots,kernel


def main():
    paths = [JOIN]

    def read(name):
        path = BASE / name
        paths.append(path)
        item = json.loads(path.read_text())
        assert item["passed"], name
        return item

    def load(prefix, kind, branch, total, dimension):
        files = sorted(BASE.glob(prefix.format(kind=kind, branch=branch)))
        assert files
        items = []
        for path in files:
            paths.append(path)
            item = json.loads(path.read_text())
            assert item["passed"]
            items.append(item)
        items.sort(key=lambda item: item["start"])
        assert items[0]["start"] == 0
        position = 0
        for item in items:
            assert item["start"] == position
            position += item["count"]
        assert position == total
        columns = [[joint.rational(value) for row in column for value in row]
                   for item in items for column in item["responses"]]
        assert len(columns) == total and all(len(column) == dimension
                                              for column in columns)
        return columns, items

    j6_prefix = "theta12_j6_full89_{kind}_{branch}_copy*_v1.json"
    j7_prefix = "theta12_j7_full42_{kind}_{branch}_copy*_v1.json"
    source6 = {branch: load(j6_prefix, "source", branch, total, 178)[0]
               for branch, total in (("36",24),("84p",32),("84n",32),("126",30))}
    assert all(not any(column) for branch in ("84p","84n")
               for column in source6[branch])
    correction6 = {branch: load(j6_prefix, "correction", branch, total, 178)[0]
                   for branch, total in (("36",34),("126",65),("84n",47))}
    source7 = {branch: load(j7_prefix, "source", branch, total, 88)[0]
               for branch, total in (("36",15),("84p",20),("84n",20),("126",23))}
    assert all(not any(column) for branch in ("36","84p","126")
               for column in source7[branch])
    correction7, _ = load("theta12_j7_j5scalar_12p_{kind}_copy*_v1.json",
                          "correction", "84n", 47, 88)
    pfiles = sorted(BASE.glob("theta12_k7_84p_j6_j7_copy*_v1.json"))
    pitems = []
    for path in pfiles:
        paths.append(path)
        item = json.loads(path.read_text())
        assert item["passed"] and item["branch"] == "84p"
        pitems.append(item)
    pitems.sort(key=lambda item:item["start"])
    position = 0
    for item in pitems:
        assert item["start"] == position
        position += item["count"]
    assert position == 47
    correction_p6 = [[joint.rational(value) for row in column for value in row]
                     for item in pitems for column in item["j6_responses"]]
    correction_p7 = [[joint.rational(value) for row in column for value in row]
                     for item in pitems for column in item["j7_responses"]]
    assert len(correction_p6) == len(correction_p7) == 47
    assert all(len(column)==178 for column in correction_p6)
    assert all(len(column)==88 for column in correction_p7)
    assert all(item["j6_query_support"] == 3734 and
               item["j7_query_support"] == 2800 for item in pitems)
    assert all(not any(column) for column in correction_p6+correction_p7)
    highest = "results/direct_splitting_fourform330_d1_20261031/theta12_source_highest_fast_k5_84.json"
    assert all(item["bindings"][highest] == pitems[0]["bindings"][highest]
               for item in pitems)
    nitems = [json.loads(path.read_text()) for path in sorted(
        BASE.glob("theta12_j6_full89_correction_84n_copy*_v1.json"))]
    nitems.sort(key=lambda item:item["start"])
    assert [value for item in pitems for value in item["basis_supports"]] == [
        value for item in nitems for value in item["basis_supports"]]
    assert all(item["bindings"][highest] == pitems[0]["bindings"][highest]
               for item in nitems)
    assert all(item["j6_target_rows"] == pitems[0]["j6_target_rows"] and
               item["j7_target_masks"] == pitems[0]["j7_target_masks"]
               for item in pitems)
    fixed7 = read("theta12_j7_j5scalar_12p_source_copy00_02_v1.json")
    fixed7_columns = [[joint.rational(value) for row in column for value in row]
                      for column in fixed7["responses"]]
    fixed6 = read("theta12_j6_full89_fixed2_join_v1.json")
    invalidation_path = BASE / "theta12_j6_j7_k7_84p_omission_invalidation_v1.json"
    paths.append(invalidation_path)
    assert not json.loads(invalidation_path.read_text())["passed"]
    support_path = BASE / "theta12_j6_j7_k7_branch_support_v2.json"
    paths.append(support_path)
    support = json.loads(support_path.read_text())
    assert support["passed"] and all(
        support["support"][branch]["j6_nonzero_coefficient_cells"] == 0 and
        support["support"][branch]["j7_nonzero_coefficient_cells"] == 0
        for branch in ("36","84p","126"))
    relations = read("theta10_j0123_lift_relation_basis.json")
    scalar = read("theta12_full_j5_exact_survivor_scalar_v1.json")
    labels = [tuple(value) for value in relations["source_labels"]]
    correction_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.corrections"
    null_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.correction_null"
    paths.extend((correction_path,null_path))
    corrections = joint.parse_weights(correction_path)
    null = joint.parse_weights(null_path)

    def add(out, vector, coefficient):
        for i, value in enumerate(vector):
            out[i] += coefficient*value

    frees = scalar["source_kernel_free_relation_indices"]
    assert len(frees) == 42 and 30 in frees and 31 in frees
    sources = []
    for free in frees:
        j6 = [Fraction(0)]*178
        j7 = [Fraction(0)]*88
        for index, relation_weight in relations["fifty_joint_relations"][free]:
            if index < 249:
                continue
            for source_index, source_weight in relations["p0_kernel_vectors"][index-249]:
                degree, typ, branch, copy = labels[source_index]
                coefficient = joint.rational(relation_weight)*joint.rational(source_weight)
                if degree == 6:
                    assert branch in source6
                    add(j6, source6[branch][copy], coefficient)
                elif degree == 7:
                    assert branch in source7
                    add(j7, source7[branch][copy], coefficient)
        for column, weight in corrections[free].items():
            if 432 <= column <= 465:
                add(j6, correction6["36"][column-432], weight)
            elif 568 <= column <= 632:
                add(j6, correction6["126"][column-568], weight)
        sources.append(j6+j7)

    for index, free in enumerate((30,31)):
        column = sources[frees.index(free)]
        assert column[:178] == [joint.rational(value)
                                for value in fixed6["source_residuals"][index]]
        assert column[178:] == fixed7_columns[index]

    prior = []
    for free, vector in null.items():
        out = [Fraction(0)]*178
        active = False
        for column, weight in vector.items():
            if 432 <= column <= 465:
                add(out, correction6["36"][column-432], weight)
                active = True
            elif 568 <= column <= 632:
                add(out, correction6["126"][column-568], weight)
                active = True
        if active:
            prior.append(out)
    assert len(prior) == 39
    nuisance = [column+[Fraction(0)]*88 for column in prior]
    nuisance.extend(j6+j7 for j6,j7 in zip(correction_p6,correction_p7))
    nuisance.extend(j6+j7 for j6,j7 in zip(correction6["84n"],correction7))
    assert len(nuisance) == 133
    nuisance_rank = joint.rank(nuisance)
    joined_rank = joint.rank(nuisance+sources)
    fixed_two_rank = joint.rank(nuisance+[sources[frees.index(30)],sources[frees.index(31)]])

    j5_rows = [[joint.rational(scalar["scalar_rows"][row][i])
                for i in range(42)] for row in (14,16)]
    all_j5_rows = [[joint.rational(scalar["scalar_rows"][row][i])
                    for i in range(42)] for row in range(14,18)]
    assert scalar["grade_labels"][14:18] == [5,5,5,5]
    assert joint.rank(j5_rows) == joint.rank(all_j5_rows) == 2
    scalar_augmented = [column+[Fraction(0),Fraction(0)] for column in nuisance]
    scalar_augmented += [column+[j5_rows[0][i],j5_rows[1][i]]
                         for i,column in enumerate(sources)]
    augmented_rank = joint.rank(scalar_augmented)
    scalar_on_kernel_rank = augmented_rank-joined_rank
    assert 0 <= scalar_on_kernel_rank <= 2
    duals = []
    mutation_row = None
    if scalar_on_kernel_rank == 0:
        targets = nuisance+sources
        right_sides = [[Fraction(0)]*len(nuisance)+row for row in j5_rows]
        duals = scalar_duals(targets,right_sides,266)
        mutation_row = next(i for i,value in enumerate(duals[0][0]) if value)
        assert duals[0][0][mutation_row]
    prior_result=BASE/"theta12_j6_j7_full42_joint_v2.json"
    paths.append(prior_result)
    audited=json.loads(prior_result.read_text())
    assert audited["passed"] and audited["nuisance_rank"]==nuisance_rank
    pivots,kernel=right_kernel(nuisance+sources)
    assert len(pivots)==joined_rank and len(kernel)==175-joined_rank
    source_kernel=[(free,vector) for free,vector in kernel if free>=133]
    assert len(source_kernel)==38
    for free,vector in source_kernel:
        assert any(vector[133:])
        assert all(sum(vector[j]*column[row] for j,column in enumerate(nuisance+sources)
                       if vector[j])==0 for row in range(266))
        assert all(sum(vector[133+j]*all_j5_rows[k][j] for j in range(42)
                       if vector[133+j])==0 for k in range(4))
    j6_indices=[i for i,grade in enumerate(scalar["grade_labels"])
                if grade==6]
    j6_rows=[[joint.rational(scalar["scalar_rows"][row][j])
              for j in range(42)] for row in j6_indices]
    assert len(j6_rows)==4
    j6_responses=[[sum(vector[133+j]*row[j] for j in range(42)
                       if vector[133+j]) for row in j6_rows]
                  for free,vector in source_kernel]
    assert joint.rank(j6_responses)==2
    selected=None
    for i in range(38):
        for j in range(i+1,38):
            if joint.rank((j6_responses[i],j6_responses[j]))==2:
                selected=(i,j)
                break
        if selected is not None:break
    assert selected is not None
    report = {
        "schema": "direct-splitting-fourform330-theta12-j6-j7-full42-kernel-basis-v1",
        "passed": True,
        "target_real_imag_rows": 266,
        "j6_invariant_channels": 89,
        "j7_selected_masks": 44,
        "source_relations": 42,
        "prior_null_columns": 39,
        "k7_84p_correction_columns": 47,
        "k7_84p_allocated_source_keys": [3734,2800],
        "k7_84p_nonzero_preadjoint_coefficient_cells": [0,0],
        "k7_84p_all47_projected_columns_zero": True,
        "k7_84n_correction_columns": 47,
        "nuisance_rank": nuisance_rank,
        "nuisance_plus_source_rank": joined_rank,
        "nuisance_plus_fixed_two_rank": fixed_two_rank,
        "compatible_source_dimension": 42-(joined_rank-nuisance_rank),
        "scalar_augmented_rank": augmented_rank,
        "j5_scalar_rank_on_compatible_source_kernel": scalar_on_kernel_rank,
        "joint_pivot_columns":pivots,
        "joint_right_kernel_dimension":len(kernel),
        "source_free_kernel_dimension":len(source_kernel),
        "source_free_kernel_labels":[frees[free-133] for free,vector in source_kernel],
        "source_free_kernel_sparse_vectors":[
            [[i,[value.numerator,value.denominator]]
             for i,value in enumerate(vector) if value]
            for free,vector in source_kernel],
        "j6_scalar_target_row_indices":j6_indices,
        "j6_scalar_responses_on_source_free_kernel":[
            [[value.numerator,value.denominator] for value in row]
            for row in j6_responses],
        "j6_scalar_rank_on_source_free_kernel":2,
        "selected_j6_scalar_positive_kernel_vector_indices":list(selected),
        "all_four_j5_scalar_rows_rank": 2,
        "detector_rows": [14,16],
        "j5_scalar_target_dual_sparse_integer_rows": [
            [[i,value] for i,value in enumerate(vector) if value]
            for vector,scale in duals],
        "j5_scalar_target_dual_scales": [[scale.numerator,scale.denominator]
                                          for vector,scale in duals],
        "j5_scalar_target_dual_supports": [sum(bool(value) for value in vector)
                                           for vector,scale in duals],
        "dual_exact_nuisance_zero_checks": 2*len(nuisance) if duals else 0,
        "dual_exact_source_pullback_checks": 2*len(sources) if duals else 0,
        "one_entry_mutation": ({"target_row":mutation_row,
                                "first_dual_response":duals[0][0][mutation_row]}
                               if duals else None),
        "fixed_free30_31_response_replay": True,
        "source_free_indices": frees,
        "bindings": {str(path.relative_to(ROOT)):digest(path)
                     for path in dict.fromkeys(paths)},
        "boundary": "Exact 38 source-free null vectors and their paired correction choices on the audited 266 selected j6+j7 rows, with j6 scalar rank2. These are necessary selected-row solutions only, not full first-lift or physical quotient witnesses. Other target sectors and later grades remain open.",
    }
    output = BASE / "theta12_j6_j7_full42_kernel_basis_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),"sha256":digest(output),
                      "ranks":[nuisance_rank,joined_rank,augmented_rank],
                      "compatible_dimension":report["compatible_source_dimension"],
                      "j5_scalar_rank":scalar_on_kernel_rank,
                      "j6_scalar_rank":2,
                      "selected_j6_witness_indices":selected,
                      "dual_supports":report["j5_scalar_target_dual_supports"]}))


if __name__ == "__main__":
    main()
