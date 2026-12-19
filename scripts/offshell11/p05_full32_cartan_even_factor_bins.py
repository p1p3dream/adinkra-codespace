"""Recompute eligible even-Fock diagram orbits and quadratic test denominators."""
import hashlib
import json
from pathlib import Path
from collections import defaultdict
from math import prod

base = Path(__file__).resolve().parents[2] / "docs/11d-offshell-work/P05"
src = base / "p05_full32_cartan_plus_factor_filter-20261204.json"
assert hashlib.sha256(src.read_bytes()).hexdigest().startswith("87a981f2")
even, = [p for p in json.loads(src.read_bytes())['parity_packets'] if p['fock_parity']==0]
bins = defaultdict(list)
for r in even['isotypes']:
    if not r['wave_restrictions']:
        continue
    w = r['doubled_highest']
    c = sum(x*(x+2*h) for x,h in zip(w,(8,6,4,2,0)))
    assert c == r['four_times_casimir']
    bins[c].append(tuple(w))
assert sorted(bins) == [85,117,133,165,189,221,253,285,357]
for t, ws in sorted(bins.items()):
    a,b = sorted(ws)
    assert a[:4] == b[:4] and a[4] == -b[4] < 0
    den = prod(t-u for u in bins if u!=t)
    assert all(prod(x-u for u in bins if u!=t)==(den if x==t else 0) for x in bins)
    print(t, b, 'denominator', den)
