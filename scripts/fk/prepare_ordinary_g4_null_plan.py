#!/usr/bin/env python3
"""Prune the strict ordinary G4 PBW row to the highest null momentum chart."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


def main():
    p = ArgumentParser(description=__doc__)
    for k in ("input", "plan", "receipt"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    raw = a.input.read_bytes()
    q = json.loads(raw)
    assert q["schema"] == "11d-literal-ordinary-G4-highest-primal-route-v1"
    assert q["doubled_weight"] == [2,2,2,2,0]
    assert q["strict_A3_plan_sha256"] == "39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80"
    totals = Counter()
    rows = defaultdict(lambda: (Fraction(0),Fraction(0)))
    for ordinal, p, mask, coefficient, word in q["frame_routes"]:
        degree = mask.bit_count()
        assert 0 <= ordinal < 320 and (len(p),degree) in ((1,3),(2,1))
        assert 0 <= mask < 1<<32 and len(word) <= 24 and all(1 <= r <= 5 for r in word)
        totals[(len(p),degree)] += 1
        if any(p):
            continue
        x, y = Fraction(*coefficient[:2]), Fraction(*coefficient[2:])
        key = (tuple(word),mask)
        u,v = rows[key]
        rows[key] = u+x,v+y
    rows = {k:z for k,z in rows.items() if any(z)}
    lines = [f"{len(w)} {' '.join(map(str,w))} {m} {x.numerator} {x.denominator} {y.numerator} {y.denominator}"
             for (w,m),(x,y) in sorted(rows.items())]
    assert lines
    wire = ('\n'.join(lines)+'\n').encode()
    a.plan.write_bytes(wire)
    result = {
        "schema":"11d-literal-ordinary-G4-p0-null-probe-plan-v1",
        "full_route_sha256":sha256(raw).hexdigest(),
        "pruned_plan_sha256":sha256(wire).hexdigest(),
        "full_frame_routes_by_p_degree_exterior_degree":[[p,d,n] for (p,d),n in sorted(totals.items())],
        "active_readout_routes":len(rows),
        "active_scale_routes_not_included":sum(not any(x[0]) for x in q["independent_scale_routes"]),
        "distinct_words":len({w for w,_ in rows}),
        "max_PBW_depth":max(len(w) for w,_ in rows),
        "scope":"Frame only, highest ordinary G4 at p0=1 with other momenta zero. No independent scale map or gauge closure claimed.",
    }
    a.receipt.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')


if __name__ == "__main__":
    main()
