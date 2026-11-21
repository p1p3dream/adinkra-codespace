#!/usr/bin/env python3
"""Bind the literal evidence and replay the central null-extension obstructions."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path


def add(out, key, value):
    if x := out.get(key, 0) + value:
        out[key] = x
    else:
        out.pop(key, None)


def form_insert(a, word):
    if a in word:
        return None
    return tuple(sorted((a, *word))), (-1)**sum(x < a for x in word)


def form_contract(a, word):
    if a not in word:
        return None
    return tuple(x for x in word if x != a), (-1)**word.index(a)


def form_translate(i, word):
    out = {}
    for j, a in enumerate(word):
        if a == i:
            image, coeff = 0, 1       # N_i e_i = p
        elif a == 1:
            image, coeff = i, -1      # N_i n = -e_i
        else:
            continue
        new = form_insert(image, word[:j]+word[j+1:])
        if new:
            add(out, new[0], new[1]*coeff*(-1)**j)
    return out


def tensor_translate(i, tensor):
    out = {}
    for (a, b), z in tensor.items():
        if a == i:
            add(out, (0, b), z)
        elif a == 1:
            add(out, (i, b), -z)
        if b == i:
            add(out, (a, 0), z)
        elif b == 1:
            add(out, (a, i), -z)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    paths = {
        "torsion_extension": "physical-fk-frozen-selected-equation-torsion-extension-20261120/sealed.json",
        "normal_layers": "physical-fk-frozen-global-normal-torsion-filtration-20261120/sealed.json",
        "ordinary_little_group": "physical-component-curvature-quotient-20261119/ordinary-null-little-translation-extensions.json",
        "top_volume": "physical-dual-typed-first-local-gauge-20261119/frozen-null-top-volume-readout-20261119/sealed.json",
    }
    data = {k: (a.results / v).read_bytes() for k, v in paths.items()}
    accepted = {k: json.loads(v) for k, v in data.items()}
    torsion = accepted["torsion_extension"]
    assert torsion["smooth_fibre_selected_rank"] == 256
    parents = torsion["bound_inputs"]
    for x in parents.values():
        assert sha256((a.results / x["path"]).read_bytes()).hexdigest() == x["sha256"]
    sectors = accepted["ordinary_little_group"]["sectors"]
    assert [s["physical_quotient_dimension"] for s in sectors] == [44, 84, 128]
    assert [s["physical_classes_with_invariant_representatives_dimension"] for s in sectors] == [0, 0, 0]
    assert [s["successive_translation_image_dimensions"] for s in sectors] == [[10, 1, 0], [36, 0], [16, 0]]
    assert accepted["normal_layers"]["physical_reduction_transition"] == "zero"

    e = range(2, 11)
    forms = list(combinations(e, 3))
    assert len(forms) == 84
    form_rows = 0
    for form in forms:
        assert all(not form_translate(i, (0, *form)) for i in e)
        for i in e:
            m = form_translate(i, form)
            assert bool(m) == (i in form)
            for slot in m:
                assert 0 in slot and i not in slot
            for j in e:
                n = form_translate(i, (0, 1, j))
                assert all(0 in slot and i in slot for slot in n)
                assert m.keys().isdisjoint(n)
                form_rows += 1

    # Every tracefree metric basis vector gives a nonzero second
    # null-translation coefficient. This is the obstruction to lifting all
    # the linear momentum multiples, not just the unmultiplied extension.
    metrics = [{(i, j): 1, (j, i): 1} for i, j in combinations(e, 2)]
    metrics += [{(i, i): 1, (10, 10): -1} for i in range(2, 10)]
    assert len(metrics) == 44
    second_checks, nonzero_cells = 0, 0
    for H in metrics:
        seen = False
        for i in e:
            for j in e:
                actual = tensor_translate(j, tensor_translate(i, H))
                want = H.get((i, j), 0)
                assert actual == ({(0, 0): 2*want} if want else {})
                second_checks += 1
                if actual:
                    seen = True
                    nonzero_cells += 1
        assert seen

    exterior_homotopy_cells = 0
    for degree in (2, 4):  # Rarita and Maxwell curvature
        for word in combinations(range(11), degree):
            for i in range(11):
                for j in range(11):
                    out = {}
                    if first := form_insert(j, word):
                        if second := form_contract(i, first[0]):
                            add(out, second[0], first[1]*second[1])
                    if first := form_contract(i, word):
                        if second := form_insert(j, first[0]):
                            add(out, second[0], first[1]*second[1])
                    assert out == ({word: 1} if i == j else {})
                    exterior_homotopy_cells += 1

    result = {
        "schema": "11d-frozen-selected-central-nonsplitting-and-ordinary-annihilators-v1",
        "input_sha256": {k: sha256(v).hexdigest() for k, v in data.items()},
        "independent_Maxwell_little_translation_support_checks": form_rows,
        "independent_Einstein_double_translation_checks": second_checks,
        "independent_Einstein_nonzero_double_translation_cells": nonzero_cells,
        "exterior_homotopy_coefficient_checks": exterior_homotopy_cells,
        "ordinary_vertex_extension_annihilator_ideal": {
            "Einstein": "m^2", "Maxwell-three-form": "m", "Rarita-Schwinger": "m",
        },
        "selected_frozen_extension": {
            "central_split_over_polynomial_shell": False,
            "central_split_at_vertex_local_ring": False,
            "central_split_at_completed_vertex": False,
            "central_split_on_whole_punctured_cone": False,
            "central_split_locally_on_punctured_cone": True,
            "detected_pushouts": ["Maxwell-three-form", "Rarita-Schwinger"],
            "global_annihilator_of_selected_class_computed": False,
        },
        "scope": "Literal shell and torsion receipts, local little translations and exterior homotopies "
                 "bound to the central-module proof. No generic independent gauge K is constructed.",
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print("Bound the central nonsplitting proof and the exact m^2, m, m ordinary annihilators.")


if __name__ == "__main__":
    main()
