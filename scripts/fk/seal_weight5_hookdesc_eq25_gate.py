#!/usr/bin/env python3
"""Bind the full hook-descendant span and the independent Eq. (25) gauge obstruction."""
import contextlib
import hashlib
import io
import json
import struct
import tempfile
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

from eq25_vector_gravitino_leading_canary import row as independent_row
from seal_vector_hook_fourform_gate import (
    ROOT, multiplicity, packed_gamma, wedge_weights, weight_product,
)
from seal_weight5_fourform_gate import choose_columns
from weight5_hook_descendant_templates import generate

BASE = ROOT / "results/fk_eq40_20261031"
OUT = BASE / "weight5-hookdesc-and-eq25-gravlead.json"
H = BASE / "weight5-hookdesc-gpu"
G = BASE / "eq25-gravlead-gpu"
PREV = BASE / "weight5-fourform-vector-gauge-kernel.json"
GSRC = ROOT / "cuda/fk_eq25_vector_gravitino_leading_v1.cu"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    found = [list(map(int, line.split())) for line in path.read_text().splitlines()]
    assert len(found) == 56 and all(len(r) == 65 and r[0] == i for i, r in enumerate(found))
    return found


def verify_modes(folder, original):
    raw = (folder / original).read_bytes()
    for mode in ("replay","memcheck","racecheck","synccheck"):
        assert (folder / f"{mode}.txt").read_bytes() == raw
        if mode != "replay":
            log = (folder / f"{mode}.log").read_text()
            if mode == "racecheck":
                assert "(0 errors, 0 warnings)" in log
            else:
                assert "ERROR SUMMARY: 0 errors" in log
    return raw


def gravitino_inventory():
    v = [(0,) * 5] + [tuple(2 * sign * (i == j) for i in range(5))
                       for j in range(5) for sign in (-1, 1)]
    spin = list(product((-1, 1), repeat=5))
    h = weight_product(Counter(v), Counter(spin)) - Counter(spin)
    chars = (weight_product(h,wedge_weights(spin,2)),
             weight_product(h,Counter(v)), Counter(spin))
    counts = [[multiplicity(c, w) for w in ((1,1,1,1,1),(3,1,1,1,1))]
              for c in chars]
    assert counts == [[2,5],[1,1],[1,0]]
    lorentz = [multiplicity(weight_product(Counter(v), f), (2,2,0,0,0))
               for f in (wedge_weights(spin,2),Counter(v))]
    assert lorentz == [1,1]
    return counts


def main():
    previous = json.loads(PREV.read_text())
    assert previous["closed_curvature_kernel_dimension_in_trial"] == 4
    assert previous["hook_potential_descendant_dimensions_p_then_D2"] == {"2":[0,1],"5":[0,2]}
    assert sha(GSRC) == "8210c9fb9d59e8d63b8cc4f89255e5c90e29c3a094faa9b298ba2e0f8ed4dabc"
    assert sha(H/"desc.txt") == "898fc9136f74ea42dac7e65fda21267f2924dddf55769dfeb32de3a1ba5195d5"
    assert sha(H/"mut.txt") == "e50bcdeb336b049e1d2990d71964e2a1fb4642b2e42572a80297e11492592b4e"
    assert sha(G/"normal.txt") == "389d98e364bb702d5837125d85a723e265f844b3d233659c4b2559ae0770c5b7"
    verify_modes(H,"desc.txt")
    verify_modes(G,"normal.txt")
    hashes = []
    bounds = []
    for name, mutate in (("desc", False), ("mut", True)):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "i.bin"
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                generate(dest, mutate)
            assert buf.getvalue() == (H / f"{name}-index.json").read_text()
            b = dest.read_bytes()
            hashes.append(sha(dest))
        cases = list(struct.iter_unpack("<6i", b[392:392+57*24]))
        terms = list(struct.iter_unpack("<5i", b[392+57*24:]))
        bound = max(sum(abs(r[-1]) for r in terms[start:end]) * 1024 * 22
                    for kind,start,end,*_ in cases)
        assert bound < 2**31
        bounds.append(bound)
    assert hashes == [
        "5bdcda5361cf8a439b71cbf5eba4e3d30a66c214c3815c12093bb366db4aa76a",
        "219dcf6b0e379bbcade1f05a7ccb1832479805844ee5bcdbaf5453d55eeee49b",
    ]
    desc, mut = table(H/"desc.txt"), table(H/"mut.txt")
    assert not any(desc[0][1:]) and any(mut[0][1:])
    assert desc[1:] == mut[1:]
    ids = [9,14,25]
    for p in (65521,65537):
        assert choose_columns(desc,p) == ids
    sketch = table(BASE/"weight5-fourform-gpu/sketch.txt")
    lead = [[sum(x * sketch[c][j] for x,c in zip(v[:4],previous["column_ids"]))
             for v in previous["primitive_independent_curvature_representatives"][:3]]
            for j in range(1,65)]
    a = [list(map(Fraction,v+[desc[k][i+1] for k in ids])) for i,v in enumerate(lead)]
    for c in range(3):
        pivot = next(i for i in range(c,64) if a[i][c])
        a[c],a[pivot] = a[pivot],a[c]
        a[c] = [x/a[c][c] for x in a[c]]
        for i in range(64):
            if i != c:
                a[i] = [x-a[i][c]*y for x,y in zip(a[i],a[c])]
    assert not any(x for r in a[3:] for x in r)
    change = [[str(x) for x in r[3:]] for r in a[:3]]
    assert change == [["81/2","7/2","-13"],["63/10","-1/10","-3/5"],["-612/5","39/5","-31/5"]]

    count, *lines = (G/"normal.txt").read_text().splitlines()
    assert int(count) == 11*32*4960
    g = [list(map(int,l.split())) for l in lines[:3]]
    assert g == list(map(list,zip(*g)))
    a,b,c = g[0]
    _,d,e = g[1]
    _,_,f = g[2]
    det = a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d)
    assert det == 733181271736379793997824
    samples = [(8,7,(23,3,0)),(10,30,(18,17,12)),(4,31,(24,21,11))]
    observed = []
    for sample,line in zip(samples,lines[3:],strict=True):
        _,i,j,k,*val = line.split()
        x,y,z = reversed(sample[2])
        assert (int(i),int(j),int(k)) == (*sample[:2],x+y*(y-1)//2+z*(z-1)*(z-2)//6)
        decoded = list(map(int,val))
        assert decoded == independent_row(*sample)
        observed.append({"xi":sample[0],"spinor":sample[1],"D_descending":sample[2],"values":decoded})
    assert observed[0]["values"] == [0,-1912,0]
    assert Fraction(1912,16*32*11) == Fraction(239,704)

    output = {
        "schema": "fk-weight5-hookdesc-and-eq25-gravlead-v1",
        "passed": True,
        "weight5": {
            "packed_input_sha256_normal_then_mutant": hashes,
            "sketch_atomic_sum_conservative_bounds": bounds,
            "x_hook_span_curvature_dimension": 3,
            "hook_ids": ids,
            "exact_change_of_basis_rows_H_only_kernel_then_columns_hook_descendants": change,
            "remaining_curvature_dimension_modulo_hook_descendants": 1,
            "remaining_representative": previous["primitive_independent_curvature_representatives"][3],
        },
        "eq25": {
            "binary_sha256": "866bb62db0c350cc9d654efa0cf06dd60cd215247f045005f7d7a2edd6469a91",
            "literal_gamma_sha256": hashlib.sha256(packed_gamma()).hexdigest(),
            "coefficient": "p_0 exterior D^3 in p_0 psi_1 - p_1 psi_0",
            "formal_row_count": int(count),
            "raw_columns": ["Re(16 Delta from 11K)","Im(16 Delta from 11K)","unique D^2 Lorentz compensator"],
            "exact_gram": g,
            "determinant": det,
            "independent_raw_projection_canaries": observed,
            "uncancelable_physical_normalization_coefficient": "239/704 on Xi^8, spinor 7, D23 D3 D0",
            "complete_homogeneous_Lorentz_compensator_counts_D2_then_p": [1,1],
            "ordinary_Eq25_weight2_gravitino_descent_exists_with_this_vector_trial_and_these_compensators": False,
            "weight2_alternative_gravitino_hom_dimensions_to_spinor_then_H": dict(
                zip(("H_D2","H_p","Psi_D"),gravitino_inventory())),
        },
        "boundary":"The hook result identifies the entire H-only subspace in the higher-band vector trial. The Eq. (25) obstruction is for the same matched trial with fixed Eq. (39)-(40) holonomy and arbitrary homogeneous equivariant two-form compensator. It is not an obstruction to other gravitino extractions or source gauge maps. No physical F, K or physical 77-column calculation is completed.",
        "inputs_sha256": {str(path.relative_to(ROOT)):sha(path) for path in (
            PREV, GSRC, Path(__file__), BASE/"weight5-fourform-gpu/sketch.txt",
            Path(__file__).with_name("eq25_vector_gravitino_leading_canary.py"),
            Path(__file__).with_name("weight5_hook_descendant_templates.py"),
            *sorted(H.iterdir()),*sorted(G.iterdir()),
        )},
    }
    OUT.write_text(json.dumps(output,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
