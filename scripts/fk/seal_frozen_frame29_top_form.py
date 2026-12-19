#!/usr/bin/env python3
"""Find and replay a metric-zero degree-29 frame with a top three-form."""

import argparse
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import struct

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import ALL, exact_kernel, literal_source, raw_h_bases, scaled_add


def insert(a, word):
    bit = 1 << a
    return (word | bit, (-1) ** (word >> (a + 1)).bit_count()) if not word & bit else (word, 0)


def staged_form(magnetic, frame, complement):
    _, _, gc, inverse, plan = magnetic
    comp = set(complement)
    rest = ALL ^ sum(1 << a for a in comp)
    raw = [[{} for _ in range(32)] for _ in range(11)]

    @lru_cache(None)
    def routes(k, l):
        answer = []
        for e in complement:
            d, ue = gc(k, e)
            if d == e or d not in comp:
                continue
            f, = comp - {d, e}
            s, uf = inverse(l)[f]
            fword, sf = insert(f, rest)
            eword, se = insert(e, fword)
            full, sd = insert(d, eword)
            assert full == ALL and sf * se * sd != 0
            answer.append((s, 2 * ue * uf * sf * se * sd))
        return answer

    for m, kind, k, l, v, axis, c in plan:
        assert kind == 0 and axis == 11
        for s, weight in routes(k, l):
            add(raw[v][s], m, weight * c)
    columns = []
    for h in frame:
        out = {}
        for v, s, coeff in h:
            scaled_add(out, raw[v][s], coeff)
        columns.append(out)
    return rest, columns


def literal_check(wire, cl, frame, metric, coefficients, rest, expected):
    gamma = cl["gamma_columns"]
    c_inverse = cl["C_inverse_columns"]
    h, readout = {}, [{} for _ in range(11)]
    for j, c in coefficients.items():
        for v, s, fac in frame[j]:
            add(readout[v], s, c * fac)
        for (d, label), fac in metric[j].items():
            new, sign = insert(d, rest)
            add(h, (label, new), c * fac * sign)
    assert not h

    def gamma_c(mask, s):
        i, z = c_inverse[s]
        z = -z
        for a in reversed(range(11)):
            if mask >> a & 1:
                i, g = gamma[a][i]
                z *= g * (-1 if a == 0 else 1)
        return i, z

    out = {}
    for m, kind, k, l, v, axis, literal in struct.iter_unpack("<7i", wire[12:]):
        if kind != 0 or not readout[v]:
            continue
        for s, weight in readout[v].items():
            f, u = gamma_c(l, s)
            w1, c1 = insert(f, rest)
            if not c1:
                continue
            for e in range(32):
                w2, c2 = insert(e, w1)
                if not c2:
                    continue
                d, z = gamma_c(k, e)
                w3, c3 = insert(d, w2)
                if c3:
                    assert w3 == ALL
                    add(out, m, 2 * literal * weight * u * z * c1 * c2 * c3)
    assert out and out == expected
    assert all(not insert(d, ALL)[1] for d in range(32))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    base = a.results / "physical-fk-pure-primitive-source-20261119"
    names = ["null-clifford-section-complete-fixture.json", "null-metric-clifford-fixture.json", "strict-A3-formal-plan.bin"]
    data = [(base / name).read_bytes() for name in names]
    cl, met = map(json.loads, data[:2])
    wire = data[2]
    frame = raw_h_bases(cl)
    metric = list(exact_raw_metric_columns(cl, met))
    magnetic = literal_source(cl, wire)
    tried = []
    witness = None
    for comp in list(combinations(range(6), 3)) + [(0, 8, 16), (0, 12, 25), (7, 19, 26), (3, 17, 31)]:
        rest, form = staged_form(magnetic, frame, comp)
        columns = []
        for col in metric:
            one = {}
            for (d, label), c in col.items():
                new, sign = insert(d, rest)
                if sign:
                    add(one, (label, new), c * sign)
            columns.append(one)
        rank, kernel = exact_kernel(columns)
        tried.append({"complement": list(comp), "metric_rank": rank, "metric_nullity": len(kernel)})
        for coeff in kernel:
            out = {}
            for j, value in coeff.items():
                scaled_add(out, form[j], value)
            if not out:
                continue
            literal_check(wire, cl, frame, metric, coeff, rest, out)
            witness = {"missing_charge_labels": list(comp), "PBW_word": rest,
                       "frame_columns": sorted(coeff.items()), "top_matter_rows": sorted(out.items()),
                       "normalization": "literal A3 cubic integer plan scale; common nonzero factor omitted"}
            break
        if witness:
            break
    assert witness is not None, tried
    result = {
        "schema": "11d-frozen-H29-metric-zero-top-A3-v1",
        "input_sha256": {name: sha256(body).hexdigest() for name, body in zip(names, data)},
        "rank_controls": tried, "literal_characteristic_zero_witness": witness,
        "zero_order_metric_and_gravitino_vanish_on_witness": True,
        "scope": "Exact zeroth-order potential witness, and nonzero coefficient in Spin(11)-irreducible "
                 "165 image. Does not verify either uncurled gravity law at positive momentum order.",
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(witness))


if __name__ == "__main__":
    main()
