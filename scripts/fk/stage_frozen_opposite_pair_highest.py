#!/usr/bin/env python3
"""Compile the polynomial complementary-pair source on its highest coefficient slot."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import struct

from count_frozen_Maxwell_top_packet import plus
from count_frozen_physical_anchor_packets import minus
from seal_frozen_universal_pair_kernels import solve
from stage_frozen_Maxwell_top_intertwiners import columns
from stage_frozen_universal_opposite_pair import accumulate
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN, PIN, operators
from stage_frozen_universal_pair_einstein import half_masks, rarita_fibre, weyl_fibre


HIGHEST = {"Einstein": (4, 0, 0, 0), "Rarita": (3, 1, 1, 1)}
PRIMES = (257, 509)


def replay_original(stage, grade, addresses, rows, expected, p):
    """Independent old tensor-coordinate basis after projection to the lowest fibre slot."""
    raw = json.loads((stage / "manifest.json").read_bytes())["bands"][str(grade)]
    assert raw["mandatory_covariant_dimension"] == expected
    old_cols = raw["rank_results"][str(p)]["kernel_sparse_columns"]
    tab = json.loads((stage / f"g{grade}.labels.json").read_bytes())
    slot = tab["word_frame_fibre_addresses"]
    lookup = {pair: j for j, pair in enumerate(addresses)}
    projected = [{lookup[m, h]: v for k, v in c for m, h, b in (slot[k],) if b == 16}
                 for c in old_cols]
    assert all(sum(v * c.get(i, 0) for i, v in row.items()) % p == 0
               for c in projected for row in rows)
    # Transpose only the occupied projected coordinates. Rank is the count of test basis vectors.
    dual = defaultdict(dict)
    for j, c in enumerate(projected):
        for i, v in c.items():
            dual[i][j] = v
    assert solve(dual.values(), expected, p)["nullity"] == 0
    return {"original_columns": raw["columns"], "projected_independent_vectors": expected,
            "all_compact_rows_vanish": True}


def stage(fixture, inventory, dest, sector, exponent, kind, grades, normal_slots, compare=None,
          stage_only=False):
    sw, vw, hw, gram, roots = operators(fixture, "opposite", normal_slots)
    bw, fibre_ops, _ = (weyl_fibre(vw, gram, roots) if sector == "Einstein"
                        else rarita_fibre(fixture, sw, vw, roots))
    mu = HIGHEST[sector]
    assert [i for i, b in enumerate(bw) if b == (0, *(-v for v in mu))] == [16]
    assert all(not a[16] for a in fibre_ops[4:])
    carrier = kind == "H"
    if not carrier:
        hw = ((0,)*5,)
    # Only the source factor is acted on, because null rotations are trivial on the passive fibre.
    ops = [(columns(S), columns(H) if carrier else ({},), ({},)) for _, S, _, H in roots]
    dest.mkdir(exist_ok=False, parents=True)
    mask = half_masks(sw)
    out = {}
    for band in inventory:
        r = band["PBW_degree"]
        if r not in grades:
            continue
        required = band["exact_polynomial_covariant_dimension"]
        ungated = band["Spin9_intertwiners_before_polynomial_extension"]
        weight = ((29 if carrier else 30) - r, *mu)
        addresses = sorted((m, h) for h, w in enumerate(hw) for m in mask(r, minus(weight, w)))
        idx = {}
        rows = []
        raw = bytearray()
        by_root_columns = [0]*len(roots)
        for j, (m, h) in enumerate(addresses):
            for i, op in enumerate(ops):
                if i >= 4 and ungated == required:
                    break
                v = {(m, h, 0): 1}
                for _ in range(1 if i < 4 else exponent+1):
                    v = accumulate(v, op)
                    if not v:
                        break
                by_root_columns[i] += bool(v)
                for (q, a, passive), s in sorted(v.items()):
                    assert passive == 0 and s and abs(s) < (1 << 31)
                    key = (i, q, a)
                    k = idx.get(key)
                    if k is None:
                        idx[key] = k = len(idx)
                        if not stage_only:
                            rows.append({})
                    if not stage_only:
                        rows[k][j] = s
                    raw.extend(struct.pack("<IIi", k, j, s))
        n = len(addresses)
        data = dest / f"g{r}"
        data.with_suffix(".coo").write_bytes(raw)
        label = dict(word_frame_addresses=addresses, rows=list(idx))
        data.with_suffix(".labels.json").write_text(json.dumps(label, separators=(",", ":"))+"\n")
        out[str(r)] = item = {
            "doubled_highest_weight": weight, "columns": n, "rows": len(idx),
            "signed_entries": len(raw)//12, "matrix_sha256": sha256(raw).hexdigest(),
            "ungated_dimension": ungated, "polynomial_dimension": required,
            "by_root_nonzero_columns": by_root_columns,
        }
        if not stage_only:
            raised = [row for (i, _, _), row in zip(idx, rows, strict=True) if i < 4]
            item["fields"] = {}
            for p in PRIMES:
                got = solve(rows, n, p)
                base = solve(raised, n, p) if ungated != required else got
                assert base["nullity"] == ungated
                assert got["nullity"] >= required
                got["normal_rank"] = base["nullity"] - got["nullity"]
                got["exact_rank_from_characteristic_zero_ceiling"] = got["nullity"] == required
                if compare is not None:
                    got["original_projection_replay"] = replay_original(
                        compare, r, addresses, rows, required, p)
                item["fields"][str(p)] = got
            print(sector, kind, r, n, len(rows), ungated, required,
                  [a["nullity"] for a in item["fields"].values()], flush=True)
        else:
            print(sector, kind, r, n, len(idx), ungated, required, "staged", flush=True)
    assert set(map(int,out)) == set(grades)
    return {"schema": "11d-frozen-opposite-pair-highest-coefficient-source-v1",
            "sector": sector, "exponent": exponent, "carrier": kind,
            "passive_lowest_weight_slot": 16, "normal_vector_slots": normal_slots,
            "root_weights": [z[0] for z in roots], "bands": out,
            "rational_basis_reconstructed": False, "literal_frozen_curvature_applied": False}


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for name in ("clifford", "inventory", "covariants", "out"):
        p.add_argument(name,type=Path)
    p.add_argument("--sector",choices=tuple(HIGHEST),required=True)
    p.add_argument("--exponent",type=int,choices=(2,3),default=2)
    p.add_argument("--carrier",choices=("H","scale"),default="H")
    p.add_argument("--grades",type=int,nargs="+",required=True)
    p.add_argument("--normals",type=int,nargs="+",default=tuple(range(3,11)))
    p.add_argument("--compare-original",type=Path)
    p.add_argument("--stage-only",action="store_true")
    a = p.parse_args()
    f, source, env = (path.read_bytes() for path in (a.clifford,a.covariants,a.inventory))
    assert sha256(f).hexdigest() == GAMMA_PIN and sha256(source).hexdigest() == PIN
    es = json.loads(env)
    assert es["covariant_sha256"] == PIN
    sec = next(z for z in json.loads(source)["cases"]
               if (z["sector"],z["multiplier_momentum_degree"]) == (a.sector,a.exponent))
    packet = next(z for z in es["packets"] if (z["sector"],z["exponent"]) == (a.sector,a.exponent))
    inv = packet["carriers"][a.carrier]
    expected = {z["PBW_degree"]:z["covariant_inputs"]
                for z in sec["packets"][a.carrier]["matter"]["bands"] if z["covariant_inputs"]}
    assert {z["PBW_degree"]:z["exact_polynomial_covariant_dimension"] for z in inv} == expected
    result = stage(json.loads(f), inv, a.out, a.sector, a.exponent, a.carrier, a.grades,
                   tuple(a.normals), a.compare_original, a.stage_only)
    result.update(fixture_sha256=GAMMA_PIN, inventory_sha256=sha256(env).hexdigest(),
                  covariants_sha256=PIN)
    (a.out/"manifest.json").write_text(json.dumps(result,separators=(",",":"))+"\n")
