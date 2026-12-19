#!/usr/bin/env python3
"""Signed 54+1 ordinary metric rest-frame test using archived exact W65 couplings."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
import json
from pathlib import Path

from p05_full32_rest_character import add, dim, half, rho, zero
from p05_full32_rest_forward import sha


TYPES = {
    "trace": zero, "traceless_metric": (4,0,0,0,0), "three_form": (2,2,2,0,0),
    "spinor_plus": (1,1,1,1,1), "spinor_minus": (1,1,1,1,-1),
    "RS_plus": (3,1,1,1,1), "RS_minus": (3,1,1,1,-1),
}


def exterior_levels():
    levels = [Counter({zero: 1})]+[Counter() for _ in range(16)]
    for i,w in enumerate(half):
        for j in range(i,-1,-1):
            levels[j+1].update({add(k,w):m for k,m in levels[j].items()})
    res = {}
    for h in (zero,TYPES["traceless_metric"]):
        hr = add(h,rho)
        shifts = []
        for p in permutations(range(5)):
            sign = (-1)**sum(p[i] > p[j] for i in range(5) for j in range(i+1,5))
            for flips in half:  # even signs in the D5 Weyl group
                shifts.append((tuple(hr[p[i]]*flips[i]-rho[i] for i in range(5)),sign))
        res[str(dim(h))] = {}
        for label,k in TYPES.items():
            vals = [sum(s*a[tuple(x-y for x,y in zip(k,d))] for d,s in shifts)
                    for a in levels]
            assert all(v in (0,1) for v in vals)
            assert all(j % 2 == k[0] % 2 for j,v in enumerate(vals) if v)
            res[str(dim(h))][label] = [j for j,v in enumerate(vals) if v]
    return res


def build(root):
    p05 = root / "docs/11d-offshell-work/P05"
    w = root / "results/component_euler_action_signature_20261129"
    inputs = {
        "w65": w / "full32-spin10-w65-gram-exact.json",
        "w65_all_even_supports": w / "full32-w65-all-even-supports-rs-exact.json",
        "reverse": p05 / "p05_full32_rest_reverse-20261202.json",
    }
    hashes = {k:sha(v) for k,v in inputs.items()}
    low, full, reverse = (json.loads(p.read_text()) for p in inputs.values())
    assert hashes["w65"] == full["source_sha256"]["w65"]
    assert hashes["w65_all_even_supports"] == "7854eb241b38ab669347b7cbae4d35ff4a4ce7a91cb700015d3b34fd19a76a91"
    assert all(low["input_sha256"][k] == reverse["input_sha256"][v] for k,v in
               [("gamma","H1760MJ1"),("Euler","EQSUSYP1"),("BF_FB6","QGAUGEP1")])
    levels = exterior_levels()
    support = levels["54"]
    assert [support[k] for k in ("traceless_metric","three_form","RS_plus","RS_minus")
            ] == low["positive_W54_old_type_degrees"]
    s = levels["1"]
    assert s["trace"] == [0,16] and s["spinor_plus"] == [1] and s["spinor_minus"] == [15]
    assert s["RS_plus"] == s["RS_minus"] == []
    assert support["trace"] == support["spinor_plus"] == support["spinor_minus"] == []

    g = {k:Q(v) for k,v in reverse["ordinary_rest_pairing_weights"].items()}
    trace_coeff = Q(1,2)
    old_b = 10*g["metric_trace"]  # unit amplitude h=I
    old_f = 10*g["embedded_spinor_trace"]*trace_coeff**2  # unit real charge
    assert old_b == old_f == -Q(45,2)

    # The old map on a unit metric times a unit highest polarized charge
    # has squared norm 2. The invariant contraction T T^dagger is 6I_144:
    # trace = 16*54 for G_B=Frobenius/4 and G_F=identity on RS.
    schur = Q(16*54,144)
    old_metric = Q(low["physical_normalized_RS_target_magnitudes_squared_metric_120create_120annihilate"][0])
    assert schur == 6 and old_metric == 2
    proj = old_metric/schur
    assert proj == Q(1,3)
    vacuum = Q(low["squared_unit_positive_rows_metric_overlap_separate"][0]) / proj
    wrows = {"0/16_to_1":vacuum}
    for row in full["new_metric_rows"]:
        k = row["input_degree"]
        factor = (1 if k==4 else 2) / proj
        z = (factor*Q(row["highest_overlap"])**2 /
             (Q(row["source_highest_norm_squared"])*Q(row["target_highest_norm_squared"])))
        assert z == Q(row["unit_channel_norm_squared"])
        wrows[f"{'4/12' if k==4 else '8'}_to_{row['paired_output_degree']}"] = z
    totals = [vacuum,wrows["4/12_to_5"]+wrows["4/12_to_13"],wrows["8_to_9"]]
    assert list(map(str,totals)) == full["metric_channel_total_mode_norm_coefficients"]
    reduced_max = max(totals)
    product_max = reduced_max*proj
    assert reduced_max == 4 and product_max == Q(4,3) < old_metric
    return {
        "schema":"p05-full32-signed54-scalar-ordinary-metric-gate-v1",
        "scope":"Standard timelike oscillator with 54 positive, scalar negative, constant real Spin(10) frames and same signed kinetic isometric compression; no Lorentz/null or arbitrary-readout claim.",
        "source_sha256":hashes,
        "fock_levels":levels,
        "trace_metric_and_trace_output_signed_norm_squared":str(old_b),
        "trace_pairing":"compatible by isometry from the real vacuum pair to the real degree 1/15 pair",
        "traceless_metric_positive_RS_output_degrees":[1,5,9,13],
        "traceless_metric_row_squared_norm_coefficients":{k:str(v) for k,v in wrows.items()},
        "traceless_metric_total_squared_norm_coefficients":[str(t) for t in totals],
        "unit_product_projection_squared":str(proj),
        "traceless_metric_reduced_target_squared":str(schur),
        "traceless_metric_reduced_ceiling_squared":str(reduced_max),
        "traceless_metric_literal_target_squared":str(old_metric),
        "traceless_metric_literal_ceiling_squared":str(product_max),
        "negative_RS_multiplicity":[len(s["RS_plus"]),len(s["RS_minus"])],
        "required_positive_RS_embedding_squared_norm_floor":str(schur/reduced_max),
        "paired_54_plus_1_minus_compatible":False,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    args = parser.parse_args()
    print(json.dumps(build(args.root), indent=2, sort_keys=True))
