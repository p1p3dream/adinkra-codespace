#!/usr/bin/env python3
"""Stage exact metric-zero frame packets for high origin PBW three-forms."""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache, reduce
from hashlib import sha256
from itertools import combinations, permutations
import json
from operator import xor
from pathlib import Path
from random import Random
import struct

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from seal_corrected_77_vertex_parity import add
from seal_frozen_frame29_top_form import staged_form
from stage_frozen_frame28_top_rarita import ALL, exact_kernel, literal_source, raw_h_bases, scaled_add


def stage(root, sector, budget, prime, directory, holes=5):
    base = root / "physical-fk-pure-primitive-source-20261119"
    paths = {k: base / v for k, v in {
        "charge": "null-clifford-section-complete-fixture.json",
        "metric": "null-metric-clifford-fixture.json", "plan": "strict-A3-formal-plan.bin",
    }.items()}
    payload = {k: p.read_bytes() for k, p in paths.items()}
    cl, mt = (json.loads(payload[k]) for k in ("charge", "metric"))
    mag = literal_source(cl, payload["plan"])
    gamma, _, gc, _, plan = mag
    frame = raw_h_bases(cl)
    metric = list(exact_raw_metric_columns(cl, mt))
    labels = mt["h_component_labels"]
    shifts = [b[0][0] for b in gamma]
    c_shift, = {a ^ s for a, (s, _) in enumerate(cl["C_inverse_columns"])}
    forms = [sum(1 << i for i in seq) for seq in combinations(range(11), 3)]
    form_shift = {m: reduce(xor, (s for i, s in enumerate(shifts) if m >> i & 1), 0) for m in forms}
    out_holes = holes - 3
    row_labels = [(*comp, m) for comp in combinations(range(32), out_holes)
                  for m in forms if reduce(xor, comp) ^ form_shift[m] == sector]
    row_no = {r: i for i, r in enumerate(row_labels)}
    bank = defaultdict(list)
    for m, kind, k, l, v, axis, c in plan:
        assert kind == 0 and axis == 11
        x, _ = gc(k, 0)
        y, _ = gc(l, 0)
        bank[v, x, y].append((m, k, l, 2*c))

    @lru_cache(maxsize=65536)
    def triple_response(t, v, s):
        out = {}
        # Insert f, then e, then d. Only these three charge labels disappear
        # from the complement. This sign is relative to the original word.
        for d, e, f in permutations(t):
            for m, k, l, c in bank.get((v, d ^ e, f ^ s), ()):
                x, a = gc(k, e)
                y, b = gc(l, s)
                assert (x, y) == (d, f)
                add(out, m, c*a*b*(-1)**(int(e > d) + int(f > d) + int(f > e)))
        return out

    def response(rest, t, column):
        sign = (-1)**sum((rest >> (i+1)).bit_count() for i in t)
        out = {}
        for v, s, c in frame[column]:
            scaled_add(out, triple_response(t, v, s), c*sign)
        return out

    # Compare against the independent older raw-plan traversal at degree 29
    # in every one of its 320 typed source coordinates.
    for t in ((0, 1, 2), (10, 16, 23)):
        rest, control = staged_form(mag, frame, t)
        assert all(response(rest, t, c) == oracle for c, oracle in enumerate(control))

    rng = Random(271130)
    # Start with every hole-pair present. The same complement schedule makes
    # field or sector replays comparable and does not choose pivots by prime.
    marked = {tuple(sorted((*ij, *rng.sample([s for s in range(32) if s not in ij], 3))))
              for ij in combinations(range(32), out_holes)}
    while len(marked) < budget:
        marked.add(tuple(sorted(rng.sample(range(32), holes))))
    assert len(marked) <= budget
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"sector-{sector:02}-p{prime}.coo"
    source = []
    covered = set()
    n = 0
    nullities = Counter()
    scale_index = 320
    with path.open("wb") as out:
        out.write(struct.pack("<8sQ", b"FKRCOO01", 0))
        for comp in sorted(marked):
            mask = sum(1 << i for i in comp)
            rest = ALL ^ mask
            tags = reduce(xor, comp)
            cols = [(v-1)*32+(sector ^ tags ^ shifts[v]) for v in range(1, 11)]
            metric_columns = []
            for c in cols:
                one = {}
                for (d, h), z in metric[c].items():
                    if not mask >> d & 1:
                        continue
                    a, b = labels[h]
                    assert tags ^ d ^ shifts[a] ^ shifts[b] == sector ^ c_shift
                    add(one, (d, a, b), z*(-1)**((rest >> (d+1)).bit_count()))
                metric_columns.append(one)
            # The independent raw scale at momentum zero supplies the metric
            # trace. Its normalization here is the ordinary diagonal eta.
            for d in comp:
                if tags ^ d == sector ^ c_shift:
                    cols.append(scale_index + d)
                    metric_columns.append({(d, a, a): -1 if a == 0 else 1 for a in range(11)})
            _, kernel = exact_kernel(metric_columns)
            nullities[len(kernel)] += 1
            if not kernel:
                continue
            a_columns = [defaultdict(int) for _ in cols]
            for target_holes in combinations(comp, out_holes):
                t = tuple(s for s in comp if s not in target_holes)
                assert len(t) == 3
                for k, col in enumerate(cols):
                    if col >= scale_index:
                        continue
                    for m, v in response(rest, t, col).items():
                        a_columns[k][row_no[*target_holes, m]] = v
            for coefficients in kernel:
                # The frame metric is tracefree. In particular on this packet
                # a literal metric-null direction never uses the scale (whose
                # own three-form symbol is NOT zero). Fail closed if that changes.
                assert all(cols[c] < scale_index for c in coefficients)
                form = {}
                for c, v in coefficients.items():
                    scaled_add(form, a_columns[c], v)
                column = [(r, v % prime) for r, v in sorted(form.items()) if v % prime]
                if not column:
                    continue
                covered.update(r for r, _ in column)
                out.write(b"".join(struct.pack("<Q", ((len(source)*len(row_no) + r) << 16) | v)
                                   for r, v in column))
                source.append([rest, [[cols[c], v] for c, v in sorted(coefficients.items())]])
                n += len(column)
        out.seek(8)
        out.write(struct.pack("<Q", n))
    data = {
        "schema": f"11d-frozen-origin-H{32-holes}-metric-zero-packets-v1", "prime": prime,
        "sector": sector, "rows": len(row_no), "columns": len(source), "nnz": n,
        "touched_rows": len(covered), "tested_complements": len(marked),
        "metric_kernel_dimensions": dict(sorted(nullities.items())),
        "matrix_sha256": sha256(path.read_bytes()).hexdigest(),
        "input_sha256": {k: sha256(b).hexdigest() for k, b in payload.items()},
        "scale_codes": "320+d means an eta-diagonal scale at exterior word rest with d inserted",
        "source_columns": source, "row_labels": row_labels,
    }
    path.with_suffix(".json").write_text(json.dumps(data, separators=(",", ":"), sort_keys=True) + "\n")
    print({k: data[k] for k in ("sector", "rows", "columns", "nnz", "touched_rows", "metric_kernel_dimensions")},
          flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("directory", type=Path)
    p.add_argument("--sector", type=int, choices=range(32), required=True)
    p.add_argument("--budget", type=int, default=2800)
    p.add_argument("--prime", type=int, default=257)
    p.add_argument("--holes", type=int, choices=(4, 5), default=5)
    a = p.parse_args()
    assert (32 if a.holes == 4 else 496) <= a.budget <= 20000 and 3 <= a.prime < 32750
    stage(a.results, a.sector, a.budget, a.prime, a.directory, a.holes)


if __name__ == "__main__":
    main()
