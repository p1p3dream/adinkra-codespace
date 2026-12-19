#!/usr/bin/env python3
"""Independent modular-rank and all-root transport audit of 84p/N3 copies."""

from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as rep
import p06_selector_n1_128_live_total768_couplings as down

DIR = ROOT / "results/direct_splitting_fourform330_d1_20261031"
HIGHEST = DIR / "84p_n3_highest.json"
LOWERING = DIR / "84p_n3_lowering.json"
PAYLOAD = DIR / "84p_n3_intertwiners.json.gz"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = DIR / "84p_n3_independent_audit.json"
TARGET = (2, 2, 2, 0)
EXTERNAL = list(itertools.combinations(range(9), 3))
EINDEX = {x: i for i, x in enumerate(EXTERNAL)}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def oriented(x: tuple[int, ...]) -> tuple[tuple[int, ...], int]:
    if len(set(x)) != len(x):
        return (), 0
    return tuple(sorted(x)), (-1 if sum(x[i] > x[j] for i in range(len(x))
                                  for j in range(i + 1, len(x))) & 1 else 1)


def rank_mod(rows: list[dict[int, int]], prime: int) -> int:
    pivots = {}
    for row in rows:
        v = {i: c % prime for i, c in row.items() if c % prime}
        while v:
            i = min(v)
            if i not in pivots:
                scale = pow(v[i], -1, prime)
                pivots[i] = {j: c * scale % prime for j, c in v.items()}
                break
            factor = v[i]
            for j, c in pivots[i].items():
                x = (v.get(j, 0) - factor * c) % prime
                if x:
                    v[j] = x
                else:
                    v.pop(j, None)
    return len(pivots)


def abstract_rows():
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    gamma = rep.read_gamma()
    columns = [(v, a, r) for v in range(9) for a in range(16)
               for r in itertools.combinations(range(16), 3)
               if tuple(rep.vw(v)[i] + rep.sw(a)[i] + sum(rep.sw(x)[i] for x in r)
                        for i in range(4)) == TARGET]
    assert len(columns) == 426
    rows = defaultdict(dict)
    for index, (vector, spinor, radical) in enumerate(columns):
        def add(key, coefficient):
            if coefficient:
                rows[key][index] = rows[key].get(index, 0) + coefficient
        for root in range(4):
            moved = rep.vector_raise(vector, root)
            if moved is not None:
                add(("r", root, moved[0], spinor, radical), moved[1])
            moved = rep.spin_raise(spinor, root)
            if moved is not None:
                add(("r", root, vector, moved, radical), 1)
            for slot, old in enumerate(radical):
                moved = rep.spin_raise(old, root)
                if moved is None:
                    continue
                changed, sign = oriented(radical[:slot] + (moved,) + radical[slot + 1:])
                if sign:
                    add(("r", root, vector, spinor, changed), sign)
        for out in range(16):
            value = gamma[rep.PHYSICAL_GAMMA_INDEX[vector]][out][spinor]
            add(("g", out, radical), value * phase[spinor] * phase[out])
    rows = [dict(v) for v in rows.values()]
    assert len(rows) == 808
    return columns, rows


def ext_lower(ext: tuple[int, ...], root: int):
    out = {}
    for slot, old in enumerate(ext):
        moved = down.vector_lower(old, root)
        if moved is None:
            continue
        target, sign = oriented(ext[:slot] + (moved[0],) + ext[slot + 1:])
        if sign:
            out[target] = out.get(target, 0) + moved[1] * sign
    return {k: v for k, v in out.items() if v}


SPIN_DOWN = [{rep.spin_raise(a, root): a for a in range(16)
              if rep.spin_raise(a, root) is not None} for root in range(4)]


def source_lower(source: dict, root: int):
    out = defaultdict(Fraction)
    for (vector, physical, radical), coeff in source.items():
        moved = down.vector_lower(vector, root)
        if moved is not None:
            out[moved[0], physical, radical] += coeff * moved[1]
        lowered = SPIN_DOWN[root].get(physical)
        if lowered is not None:
            out[vector, lowered, radical] += coeff
        for slot, old in enumerate(radical):
            lowered = SPIN_DOWN[root].get(old)
            if lowered is None:
                continue
            target, sign = oriented(radical[:slot] + (lowered,) + radical[slot + 1:])
            if sign:
                out[vector, physical, target] += coeff * sign
    return {k: v for k, v in out.items() if v}


def main():
    h = json.loads(HIGHEST.read_text())
    l = json.loads(LOWERING.read_text())
    payload = json.load(gzip.open(PAYLOAD, "rt"))
    assert sha(PAYLOAD) == l["payload_sha256"]
    assert sha(HIGHEST) == l["highest_receipt_sha256"]
    columns, rows = abstract_rows()
    ranks = {str(p): rank_mod(rows, p) for p in (65521, 65537)}
    assert ranks == {"65521": 422, "65537": 422}
    index = {column: i for i, column in enumerate(columns)}
    seeds = []
    for basis in h["basis"]:
        vector = [0] * len(columns)
        for v, a, radical, coeff in basis:
            vector[index[v, a, tuple(radical)]] = coeff
        assert all(sum(v * vector[i] for i, v in row.items()) == 0 for row in rows)
        seeds.append({i: v for i, v in enumerate(vector) if v})
    assert rank_mod(seeds, 65521) == 4
    maps = [[{(v, a, tuple(radical)): Fraction(num, den)
              for v, a, radical, num, den in records}
             for records in external] for external in payload["intertwiners"]]
    assert len(maps) == 84 and all(len(x) == 4 for x in maps)
    support = [sum(len(maps[e][j]) for e in range(84)) for j in range(4)]
    assert support == l["standard_intertwiner_support"]
    checks = 0
    for ext in EXTERNAL:
        for root in range(4):
            image = ext_lower(ext, root)
            for copy in range(4):
                lhs = source_lower(maps[EINDEX[ext]][copy], root)
                rhs = defaultdict(Fraction)
                for target, factor in image.items():
                    for key, coeff in maps[EINDEX[target]][copy].items():
                        rhs[key] += factor * coeff
                rhs = {k: v for k, v in rhs.items() if v}
                assert lhs == rhs, (ext, root, copy)
                checks += 1
    report = {
        "schema": "strict-fourform330-84p-n3-abstract-independent-audit-v1",
        "passed": True,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (HIGHEST, LOWERING, PAYLOAD, PHASE)},
        "independent_modular_ranks": ranks,
        "exact_basis_annihilation": 4,
        "independent_basis_rank": 4,
        "external_dim": 84,
        "all_root_copy_transport_checks": checks,
        "payload_support_by_copy": support,
        "scope": "Abstract Spin9 84p/N3 highest nullity four and all 84 exterior basis vectors times four roots times four copies intertwine exactly. This does not perform physical/Morita join, C_sigma membership, Gamma4D action, Fhat image, or full constrained kernel.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "ranks": ranks, "checks": checks}))


if __name__ == "__main__":
    main()
