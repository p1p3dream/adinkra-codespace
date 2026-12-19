#!/usr/bin/env python3
"""Exact rank arithmetic and controls for spectator and old trace-coupled gauges."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import Matrix, diag, eye, symbols

from seal_component_euler_action_signature import sha


def trace_control():
    metric=diag(-1,*([1]*10))
    p=Matrix(symbols("p0:11"))
    pp=metric*p
    q=(p.T*pp)[0]
    sy=Matrix(symbols("xi0:11"))
    h=p*sy.T+sy*p.T

    def R(x):
        return ((pp.T*x*pp)[0]-q*(metric*x).trace()).expand()

    assert R(h)==0
    assert R(metric)==-10*q
    n={p[i]:int(i in (0,1)) for i in range(11)}
    null_readout=Matrix.zeros(11)
    null_readout[0,0]=1
    assert R(null_readout).subs(n)==1
    # A full rank insertion cannot be a rank-at-most-two metric gauge.
    assert metric.rank()==11
    a,b,c,z=symbols("a b c z")
    N=Matrix(((b,a),(0,0)))  # A in coordinates adapted to its image
    assert N*N==b*N
    P=b*c*eye(2)+(z-c)*N
    assert (P*N-b*z*N).applyfunc(lambda s:s.expand())==Matrix.zeros(2)
    return {
        "readout_annihilates_symbolic_symmetric_gradient":True,
        "trace_readout_on_insertion_multiplier":-10,
        "null_readout_nonzero_control":True,"nilpotent_rank_one_at_null":True,
        "cofactor_gauge_null_identity_on_rank_one_quadratic":True
    }


def seal(exterior,flat,crossing,quad,last):
    e,f,r,s,l=(json.loads(p.read_bytes()) for p in (exterior,flat,crossing,quad,last))
    assert s["source_sha256"]["exterior"]==sha(exterior)
    assert r["source_sha256"]["exterior"]==sha(exterior)
    assert r["source_sha256"]["flat_even_simple"]==sha(flat)
    assert l["source_sha256"]["scalar_L"]==sha(quad)
    assert e["analytic_old_gauge_ranks_at_nonzero_p"]==[56,32]
    assert e["exact_null_charge_rank"]==16
    assert f["ordinary_regular_old_readout_torsion_case_excluded"]
    targets=[66-11,165-45,352-32]
    assert targets==[55,120,320]
    assert sum(targets)==495
    active=128
    strict_nonnull=32768
    assert strict_nonnull%active==0
    null_quantum=active*sum(targets)
    split_quantum=active*min(targets)
    gcd_quantum=active*5
    assert (null_quantum,split_quantum,gcd_quantum)==(63360,7040,640)
    slot=2**16//256
    k=s["boolean_residual_hilbert_dimensions"][-1]
    added=s["generic_and_null_actual_extra_gauge_rank_each_parity"]//sum(targets)
    d=e["generic_quotient_even_odd_each"]
    top=sum(targets)*slot
    socle=(sum(targets)-1+k)*slot
    floor=active*(socle-top)
    assert (slot,k,added,floor)==(256,1430,1725759488,46825472)
    return {
        "schema":"11d-exterior-spectator-gauge-rank-quantum-and-trace-coupled-test-v1",
        "source_sha256":{k:sha(p) for k,p in (("exterior",exterior),("flat",flat),("crossing",crossing),
                        ("symplectic_quadratic",quad),("scalar_matrix",last))},
        "old_constant_nonzero_momentum_quotient_dimensions_metric_A3_psi":targets,
        "common_spectator_gauge_rank_drop_quantum_each_parity":null_quantum,
        "separate_old_sector_factor_gauge_rank_drop_multiple_each_parity":gcd_quantum,
        "separate_old_sector_factor_minimum_positive_drop_each_parity":split_quantum,
        "even_simple_excludes_zero_drop_for_finite_strict_paired_class":True,
        "rank_one_metric_trace_coupling":{
            "added_actual_gauge_rank_each_generic_and_null":added,
            "remaining_quotient_rank_each_generic_and_null":d-added,
            "null_active_corner_top":top,
            "null_active_corner_socle_lower_bound":socle,
            "any_paired_Ward_null_Euler_floor_each_parity":floor,
            "controls":trace_control()},
        "scope":"arbitrary strict exterior-only spectator gauge or separately factorized old-sector gauges; explicit trace-coupled L test is outside that factorized class; no Lorentz off-shell solution"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("exterior","flat","crossing","quad","last","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.exterior,a.flat,a.crossing,a.quad,a.last)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
