"""Certified finite parameter block from the saved g4 slice, with no new slices."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import permutations
import json
from time import monotonic

from flint import nmod_poly

from p05_doublet_carrier_rank4_left_projection import ROOT
from p05_doublet_carrier_rank4_axis_t0_affine_line import norm,field,evaluate_t
from p05_doublet_carrier_rank4_axis_t0_fraction_free import LOC,load

SLICE=("p05_doublet_carrier_rank4_axis_t0_affine_line-20261202.json",
       "a25068f033d98f97c7b9f3c103ff5885ab5676426fbfb3bb9af7ee55820ec77a")
FRAC=("p05_doublet_carrier_rank4_axis_t0_fraction_free-20261202.json",
      "41f6542b98be6e95d0c8ab79ff40936a560360b7a138371f93da12ccbccea8dc")
P=13


def classify(F,Z,zf,new,old):
    """The rank/scale open of the two-test algebra, not yet g5 or its Jacobian."""
    q=F.gen()
    if zf.degree()==1:
        z=-zf[0]
        xs=[q+12,F(9),z]
        coerce,reduce,inv=F,lambda v:v,lambda v:v.inverse()
    else:
        u=Z([0,1])%zf
        xs=[Z(q)+12,Z(9),u]
        coerce,reduce,inv=Z,lambda v:v%zf,lambda v:v.inverse_mod(zf)
    ge=evaluate_t(old,xs,coerce,reduce,inv)
    out=old["outputs"]
    if ge(out["quartic_leading_coefficient"]).is_zero():
        return "leading_coefficient_zero",{}
    if ge(out["lambda_norm"]).is_zero():
        return "lambda_norm_zero",{}
    ne=evaluate_t(new,xs,coerce,reduce,inv)
    if ne(new["outputs"]["pivot"]).is_zero():
        return "scaled_rank_pivot_zero",{}
    assert ne(new["outputs"]["g4"]).is_zero()
    assert not ge(out["pivot"]).is_zero() and ge(out["g4"]).is_zero()
    names=("x3","hL4","hR4","detT","w1","w2","w3","w4")
    u=[ge(i)for i in out["sheet_regularity_tests"]]
    if any(v.is_zero() for v in u):
        return "recovered_sheet_units_zero",{"zero":[k for k,v in zip(names,u)if v.is_zero()]}
    return "rank_scale_open", {}


def norm_field(F,Z,f,val):
    """Norm of val in F[z]/(f) and then from F to F13."""
    if f.degree()==1:
        v=val[0]
    else:
        m=f.degree()
        cols=[(val*(Z.gen()**i))%f for i in range(m)]
        A=[[g[j]for g in cols]for j in range(m)]
        v=F(0)
        for seq in permutations(range(m)):
            term=F((-1)**sum(seq[i]>seq[j]for i in range(m)for j in range(i+1,m)))
            for i,j in enumerate(seq):
                term*=A[i][j]
            v+=term
    if v.is_zero():
        return 0
    q=v**((P**F.degree()-1)//(P-1))
    return int(q.polynomial()[0])%P


def local():
    ss=load(SLICE)
    t=ss["exact_coefficients_results"]
    polys=[[nmod_poly(c,P)for c in q]for q in
           (t["monic_R_z_coefficients"],t["completed_equations"]["g4"],t["completed_equations"]["g5"])]
    R,D,Q=polys
    dnorm=norm(R,D)
    assert dnorm.degree()==14732
    nf=dnorm.factor()[1]
    old=load(LOC)
    new=load(("p05_doublet_carrier_rank4_axis_t0_fraction_free-20261202.circuit.json",
              t["input_sha256"]))
    by_status=Counter()
    multiplicities_by_status=Counter()
    count_local=0
    good=[]
    norm_units=1
    zero_q_degree=0
    j0=load(FRAC)["marked_control"]["scaled_left_jacobian_mod13"]
    supplied_marker=ss["marked_transversality_and_length"]
    assert supplied_marker["localized_geometric_slice_length"]==1
    # This derivative is from the archived full left Jacobian; the marked pin is not rerun.
    a,b,c=j0[0];d,e,f=j0[1]
    det=(a*f-c*d)%P
    dx1=((-b*f+c*e)*pow(det,-1,P))%P
    dx3=((-a*e+d*b)*pow(det,-1,P))%P
    slope=(j0[2][0]*dx1+j0[2][1]+j0[2][2]*dx3)%P
    assert det and slope
    for Pf,m in nf:
        pf=[int(q)for q in Pf]
        F,Z=field(pf)
        def conv(row):
            return Z([F([int(c)for c in q%Pf])for q in row])
        r,d,q=[conv(row)for row in polys]
        j=r.gcd(d)
        for zf,ez in j.factor()[1]:
            degree=Pf.degree()*zf.degree()
            status,data=classify(F,Z,zf,new,old)
            by_status[status]+=degree
            multiplicities_by_status[status]+=1
            if status!="rank_scale_open":
                continue
            zv=Z.gen()%zf
            rt=conv([s.derivative()for s in R])%zf
            rz=r.derivative()%zf
            dt=conv([s.derivative()for s in D])%zf
            dz=d.derivative()%zf
            dd=(rt*dz-rz*dt)%zf
            # The needed Henselian block is finite etale over b on every retained
            # simple special-fibre point. Singular retained factors stay separate.
            ret=dict(t_factor_degree=Pf.degree(),z_factor_degree=zf.degree(),
                     norm_g4_multiplicity=m,common_z_gcd_multiplicity=ez,
                     simple_on_R_g4_fibre=bool(dd),z_factor=[str(h)for h in zf],
                     t_factor=pf)
            q0=q%zf
            value=norm_field(F,Z,zf,q0)
            ret["norm_g5_in_residue_fields"]=value
            if dd:
                count_local+=degree
                if value:
                    norm_units=norm_units*value%P
                else:
                    zero_q_degree+=degree
                    assert pf==[0,1] and zf.degree()==1 and zf[0]==F(11)
            good.append(ret)
    assert zero_q_degree==1
    return dict(
        source_sha256=SLICE[1],base="F13(b), b=x2",special_parameter=9,
        raw_norm_rank_at_b9=dnorm.degree(),
        raw_generic_rank_bounds=[dnorm.degree(),8*t["checked_symbolic_total_degree_bounds"]["g4"]],
        good_special_geometric_support_degree=by_status["rank_scale_open"],
        retained_simple_etale_rank_over_F13_power_series_b_minus_9=count_local,
        good_factor_records=good,all_geometric_support_degrees=by_status,
        all_closed_point_counts=multiplicities_by_status,
        archived_marked_b_derivatives_x1_x3=[dx1,dx3],
        archived_marked_scaled_g5_derivative=slope,
        product_of_nonzero_g5_residue_norms=norm_units,
        local_block_g5_norm_mod_s2=[0,slope*norm_units%P],
        scope="Finite etale formal block supported above b=9 on the tested rank/scale open; not the entire F13(b) algebra or a global eliminant.",
    )


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out")
    a=p.parse_args()
    start=monotonic()
    j=local()
    if a.out:
        with open(a.out,"w")as f:json.dump(j,f,indent=2);f.write("\n")
        print({k:v for k,v in j.items()if k!="good_factor_records"})
        print("elapsed",round(monotonic()-start,3))
    else:
        print(json.dumps(j,indent=2))


if __name__=="__main__":
    main()
