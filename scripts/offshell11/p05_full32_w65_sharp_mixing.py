#!/usr/bin/env python3
"""Certify the sharp signed W65 mixing optimum by a four-row exact pencil."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path

from p05_full32_rest_forward import sha


class Interval:
    def __init__(self, a, b=None):
        self.a, self.b = Q(a), Q(a if b is None else b)
        assert self.a <= self.b

    @staticmethod
    def lift(x):
        return x if isinstance(x, Interval) else Interval(x)

    def __add__(self, other):
        o = self.lift(other)
        return Interval(self.a+o.a, self.b+o.b)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.b,-self.a)

    def __sub__(self, other):
        return self + (-self.lift(other))

    def __rsub__(self, other):
        return self.lift(other) + (-self)

    def __mul__(self, other):
        o = self.lift(other)
        pts = [a*b for a in (self.a,self.b) for b in (o.a,o.b)]
        return Interval(min(pts),max(pts))

    __rmul__ = __mul__


def data(root):
    w65 = root / "results/component_euler_action_signature_20261129"
    assets = {
        "base_gram":w65 / "full32-spin10-w65-gram-exact.json",
        "branching":w65 / "full32-spin10-branching-exact.json",
        "metric_supports":w65 / "full32-w65-all-even-supports-rs-exact.json",
        "inner_form":w65 / "full32-w65-inner-threeform-rs-exact.json",
        "outer_form":w65 / "full32-w65-mixed-rs-leakage-exact.json",
        "ordinary_reverse":root / "docs/11d-offshell-work/P05/p05_full32_rest_reverse-20261202.json",
    }
    hashes = {k:sha(p) for k,p in assets.items()}
    base, branch, metric, inner, outer, old = (json.loads(p.read_text()) for p in assets.values())
    assert base["input_sha256"]["branching"] == hashes["branching"]
    assert metric["source_sha256"] == {"w65":hashes["base_gram"],"inner_threeform":hashes["inner_form"]}
    assert inner["source_sha256"]["mixed_RS"] == hashes["outer_form"]
    assert base["input_sha256"]["BF_FB6"] == old["input_sha256"]["QGAUGEP1"]
    assert hashes["metric_supports"] == "7854eb241b38ab669347b7cbae4d35ff4a4ce7a91cb700015d3b34fd19a76a91"
    assert hashes["ordinary_reverse"] == "4f5c97b48164a1650f7c14d0a99c0cd5711682c562fedcae04af21987be6cd4a"
    reps = branch["old_type_multiplicities_unreversed_even_odd"]
    assert [reps["vector10"][k] for k in ("scalar","metric54","three_form120")] == [[0,0]]*3
    assert [reps["vector10"][k] for k in ("trace16_plus","trace16_minus")] == [[0,1]]*2
    assert [reps["vector10"][k] for k in ("traceless144_plus","traceless144_minus")] == [[0,2]]*2
    assert Q(branch["old_three_form_sum_negative_trace_norm"]) == Q(4,5)
    assert branch["W65_negative_scalar_and_vector_branch_three_form_pullback"]["W1_signed_Gram_multiplier"] == "-1/5"
    assert branch["W65_negative_scalar_and_vector_branch_three_form_pullback"]["W54_signed_Gram_multiplier"] == "7/10"
    assert Q(outer["normalized_old_threeform_RS_Gram_scalar"]) == 14

    metric_rows = [3*Q(base["squared_unit_positive_rows_metric_overlap_separate"][0])]
    m = {r["paired_output_degree"]:Q(r["unit_channel_norm_squared"]) for r in metric["new_metric_rows"]}
    metric_rows += [m[k] for k in (5,9,13)]
    form_inner = {r["reduced_output_degree"]:Q(r["unit_channel_norm_squared"])
                  for r in inner["inner_threeform_unit_channel_rows"]}
    form_rows = [Q(outer["ambient_same_RS_row_threeform_amplitude_squared"])]
    form_rows += [form_inner[5],form_inner[9],Q(outer["ambient_separate_RS_row_threeform_amplitude_squared"])]
    assert metric_rows == [1,Q(15,8),4,Q(11,8)]
    assert form_rows == [Q(7,3),Q(14,3),5,Q(10,3)]
    return hashes,metric_rows,form_rows


def certify(m,a):
    # 1,13,5,9 is the tridiagonal order. All computations use the
    # rational squares of the three off-diagonal entries.
    order = (0,3,1,2)
    def params(t):
        diagonal = [m[i]*t+a[i] for i in order]
        slope = [m[i] for i in order]
        edges2 = [a[0]*a[3], m[1]*m[3]*t*t, a[1]*a[2]]
        edge_slopes = [0,2*m[1]*m[3]*t,0]
        return diagonal,slope,edges2,edge_slopes

    def pd_at(t,x):
        diag,_,edges,_ = params(t)
        d0,d1 = 1,x-diag[0]
        if d1<=0:
            return False
        for i in range(1,4):
            d0,d1 = d1,(x-diag[i])*d1-edges[i-1]*d0
            if d1<=0:
                return False
        return True

    def endpoint(t):
        l,h = Q(0),Q(64)
        assert not pd_at(t,l) and pd_at(t,h)
        for _ in range(72):
            x = (l+h)/2
            if pd_at(t,x):
                h=x
            else:
                l=x
        x = Interval(l,h)
        diag,slope,edges,eslope = params(t)
        p0,p1 = Interval(1),x-diag[0]
        x0,x1 = Interval(0),Interval(1)
        t0,t1 = Interval(0),Interval(-slope[0])
        for i in range(1,4):
            z = x-diag[i]
            p0,p1,x0,x1,t0,t1 = (p1,z*p1-edges[i-1]*p0,
                                x1,p1+z*x1-edges[i-1]*x0,
                                t1,-slope[i]*p1+z*t1-eslope[i-1]*p0-edges[i-1]*t0)
        assert x1.a>0 and p1.a<=0<=p1.b
        sign = 6*x*x1+(6*t+14)*t1
        assert sign.a>0 or sign.b<0
        return l,h,1 if sign.a>0 else -1

    lo,hi = Q("4.38558495"),Q("4.38558497")
    L,R = endpoint(lo),endpoint(hi)
    assert (L[2],R[2]) == (1,-1)
    n_low = (6*lo+14)/R[1]-1
    n_high = (6*hi+14)/L[0]-1
    assert Q("0.604084") < n_low < n_high < Q("0.604085")
    # t=0: unique top eigenvector is the inner form's unit vector in
    # degree 5/9. As t tends to infinity the metric eigenvector is degree 9.
    a_zero = a[1]+a[2]
    m_zero = (m[1]*a[1]+m[2]*a[2])/a_zero
    assert a_zero > a[0]+a[3]
    assert a_zero/m_zero > Q(7,3) > a[2]/m[2]
    return {
        "pencil_order":[1,13,5,9],
        "pencil_off_diagonal_squares":["70/9","(165/64)*t^2","70/3"],
        "pencil_weight_parameter_bracket":[str(lo),str(hi)],
        "endpoint_largest_eigenvalue_brackets":[list(map(str,L[:2])),list(map(str,R[:2]))],
        "endpoint_ratio_test_signs":[L[2],R[2]],
        "negative_norm_sharp_minimum_bracket":["0.604084","0.604085"],
        "unoptimized_metric_only_floor":"1/2",
        "endpoint_ratio_zero":str(a_zero/m_zero),
        "endpoint_ratio_infinity":str(a[2]/m[2]),
        "exact_minimum_formula":"(6t+14)/lambda_max(t M+A)-1 at the unique t>0 with (6t+14)lambda_max'(t)=6lambda_max(t)",
    }


def build(root):
    hashes,m,a = data(root)
    return {
        "schema":"p05-full32-w65-sharp-signed-mixing-v1",
        "scope":"W65 standard same-sign timelike pairing, constant real frames, all allowed ordinary exterior modes. No Lorentz or null claim.",
        "input_sha256":hashes,
        "output_degrees_in_channel_order":[1,5,9,13],
        "reduced_old_target_squared":[6,14],
        "metric_row_squares":list(map(str,m)),
        "three_form_row_squares":list(map(str,a)),
        "three_form_signed_branch_pullbacks_in_ordered_coordinates":["-1/5","7/10"],
        "sharp_optimum_certificate":certify(m,a),
    }


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(ap.parse_args().root),indent=2,sort_keys=True))
