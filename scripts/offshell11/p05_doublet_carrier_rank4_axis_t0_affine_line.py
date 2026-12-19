"""Exact univariate coefficient computation on one affine line in the axis chart."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

from flint import nmod_poly
import sympy as s

from p05_doublet_carrier_rank4_left_projection import ROOT
from p05_doublet_carrier_rank4_axis_t0_fraction_free import AXIS,LOC,load
from p05_doublet_carrier_rank4_axis_t0_three_equations import deps,prune

FRACTION_FREE=("p05_doublet_carrier_rank4_axis_t0_fraction_free-20261202.circuit.json",
               "5eaf6e7cf1122abbfb2616687deab6b081b49986cbcfe6bd2ad53864db491df3")
P=13
Z0=nmod_poly([],P)
ONE=nmod_poly([1],P)
TT=nmod_poly([0,1],P)


def source():
    return load(FRACTION_FREE)


def rt():
    X=s.symbols("x1 x2 x3")
    R=s.Poly(s.sympify(load(AXIS)["monic_resultant_mod_13"].replace("^","**")),*X,modulus=P)
    tt,z=s.symbols("t z")
    rr=s.Poly(R.as_expr().subs({X[0]:tt+12,X[1]:9,X[2]:z}),z,tt,modulus=P)
    pol=[]
    for k in range(9):
        r=s.Poly(rr.as_expr().coeff(z,k),tt,modulus=P)
        pol.append(nmod_poly([int(r.nth(i)) for i in range(max(-1,r.degree())+1)],P)
                   if not r.is_zero else Z0)
    assert pol[8].degree()==0 and pol[8]
    v=pow(int(pol[8][0]),-1,P)
    return [p*v for p in pol]


class Alg:
    def __init__(self, R):
        self.R=R[:8]
        assert R[8]==ONE
        self.zero=()
        self.one=(ONE,)

    @staticmethod
    def trim(a):
        while a and not a[-1]:
            a.pop()
        return tuple(a)

    def frompoly(self,p):
        return (p,) if p else ()

    def fromconst(self,x):
        return self.frompoly(nmod_poly([x],P))

    def add(self,a,b):
        n=min(len(a),len(b))
        return self.trim([a[i]+b[i]for i in range(n)]+list(a[n:])+list(b[n:]))

    @staticmethod
    def neg(a):
        return tuple(-p for p in a)

    def mul(self,a,b):
        if not a or not b:
            return ()
        if len(a)==1:
            return self.trim([a[0]*h for h in b])
        if len(b)==1:
            return self.trim([b[0]*h for h in a])
        c=[Z0]*(len(a)+len(b)-1)
        for i,u in enumerate(a):
            if u:
                for j,v in enumerate(b):
                    if v:
                        c[i+j]=c[i+j]+u*v
        for k in range(len(c)-1,7,-1):
            q=c.pop()
            if q:
                for j in range(8):
                    if self.R[j]:
                        c[k-8+j]=c[k-8+j]-q*self.R[j]
        return self.trim(c)


def residue_constant(n):
    def rat(s0):
        a,b=map(int,s0.split("/"))if "/" in s0 else (int(s0),1)
        return a*pow(b,-1,P)%P
    return (rat(n[1])+5*rat(n[2]))%P


def bound(tape):
    w=[]
    for op,*q in tape["nodes"]:
        w.append(0 if op=="const" else 1 if op=="var" else w[q[0]] if op=="neg"
                 else max(w[q[0]],w[q[1]])if op=="add" else w[q[0]]+w[q[1]])
    return {k:w[tape["outputs"][k]]for k in ("R","g4","g5")}


def compute(seconds=120):
    allnodes=source()
    b=bound(allnodes)
    assert b=={"R":8,"g4":2932,"g5":3276}
    nodes,out,original=prune(allnodes,("R","g4","g5"))
    c=Counter(i for n in nodes for i in deps(n))
    for i in out.values():c[i]+=1
    ring=Alg(rt())
    tab={}
    tv=(ring.frompoly(TT+12),ring.fromconst(9),(Z0,ONE))
    start=monotonic()
    peak_t=-1
    for j,n in enumerate(nodes):
        op,*q=n
        if op=="const":v=ring.fromconst(residue_constant(n))
        elif op=="var":v=tv[q[0]]
        elif op=="neg":v=ring.neg(tab[q[0]])
        elif op=="add":v=ring.add(tab[q[0]],tab[q[1]])
        else:
            assert op=="mul"
            v=ring.mul(tab[q[0]],tab[q[1]])
        deg=max((p.degree()for p in v),default=-1)
        peak_t=max(deg,peak_t)
        tab[j]=v
        for k in deps(n):
            c[k]-=1
            if not c[k]:
                del tab[k]
        if monotonic()-start>seconds:
            break
    def polys(a):
        return [[int(x)for x in f]for f in a]
    data={k:polys(tab[i])for k,i in out.items() if i in tab}
    if "R" in data:
        assert not data["R"]
    for k,a in data.items():
        for d,coeff in enumerate(a):
            assert len(coeff)-1+d <= b[k]
    return dict(
        input_sha256=FRACTION_FREE[1],
        polynomial_line=["12+t","9","z"],
        monic_R_z_coefficients=polys(rt()),
        R_degree_in_z=8,right_coefficients_retained=8,
        checked_symbolic_total_degree_bounds=b,
        coefficient_arithmetic="exact F13[t] polynomials in all eight z slots, reduced by monic R(t,z)",
        total_nodes=len(nodes),completed_nodes=j+1,peak_t_degree=peak_t,
        last_original_node=original[j],completed_equations=data,
        elapsed_seconds=round(monotonic()-start,3),
        time_cap_seconds=seconds,
    )


def bareiss(M):
    prev=ONE
    sign=1
    n=len(M)
    for k in range(n-1):
        row=next((i for i in range(k,n)if M[i][k]),None)
        if row is None:return Z0
        if row!=k:
            M[k],M[row]=M[row],M[k]
            sign=-sign
        p=M[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                q,r=divmod(p*M[i][j]-M[i][k]*M[k][j],prev)
                assert not r
                M[i][j]=q
        prev=p
    return sign*M[-1][-1]


def norm(r,g):
    alg=Alg(r)
    cols=[alg.mul(g,(Z0,)*j+(ONE,))for j in range(8)]
    return bareiss([[col[i]if i<len(col)else Z0 for col in cols]for i in range(8)])


def field(pf):
    from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx
    k=fq_default_ctx(modulus=fmpz_mod_poly_ctx(P)(pf),var="t",fq_type="FQ_NMOD")
    return k,fq_default_poly_ctx(k)


def evaluate_t(tape,variables,coerce,reduce,inv):
    """Demand-driven evaluation, so unneeded poles are not inverted."""
    values={}
    def get(i):
        if i in values:return values[i]
        todo=[(i,False)]
        nodes=tape["nodes"]
        while todo:
            j,seen=todo.pop()
            if j in values:continue
            op,*q=nodes[j]
            if not seen and op not in ("const","var"):
                todo.append((j,True))
                todo.extend((a,False)for a in reversed(q)if a not in values)
                continue
            if op=="const":v=coerce(residue_constant(nodes[j]))
            elif op=="var":v=variables[q[0]]
            elif op=="neg":v=-values[q[0]]
            elif op=="inv":v=inv(values[q[0]])
            elif op=="add":v=values[q[0]]+values[q[1]]
            else:
                assert op=="mul"
                v=values[q[0]]*values[q[1]]
            values[j]=reduce(v)
        return values[i]
    return get


def check_at(root,fac_h,F,Z,old,new):
    z=Z([0,1])%fac_h
    args=[Z(root)+12,Z(9),z]
    def ev(t):
        return evaluate_t(t,args,Z,lambda u:u%fac_h,lambda u:u.inverse_mod(fac_h))
    old_get=ev(old)
    no=old["outputs"]
    a0=old_get(no["quartic_leading_coefficient"])
    if not a0:
        return "leading_coefficient_zero",{}
    if not old_get(no["lambda_norm"]):
        return "lambda_norm_zero",{}
    new_get=ev(new)
    nn=new["outputs"]
    if not new_get(nn["pivot"]):
        return "scaled_rank_pivot_zero",{}
    assert not new_get(nn["g4"]) and not new_get(nn["g5"])
    assert old_get(no["pivot"]), "old and new rank opens disagree on rank locus"
    assert not old_get(no["g4"]) and not old_get(no["g5"])
    labels=("x3","hL4","hR4","detT","w1","w2","w3","w4")
    good=[old_get(i) for i in no["sheet_regularity_tests"]]
    if not all(good):
        return "recovered_sheet_units_zero",{"zero":[k for k,v in zip(labels,good)if not v]}
    jac=old_get(no["left_jacobian_determinant"])
    if not jac:
        return "left_jacobian_zero",{}
    return "regular",dict(old_pivot=str(old_get(no["pivot"])),scaled_pivot=str(new_get(nn["pivot"])),
           units=[str(u)for u in good],left_jacobian=str(jac),
           ell=str(old_get(no["recovered_ell"])),
           right_y1=str(old_get(no["recovered_y1"])),right_y2=str(old_get(no["recovered_y2"])))


def solve_slice(data):
    R=[nmod_poly(c,P)for c in data["monic_R_z_coefficients"]]
    g4,g5=[[nmod_poly(c,P)for c in data["completed_equations"][m]]for m in ("g4","g5")]
    ns=[norm(R,f)for f in (g4,g5)]
    assert all(ns)
    h=ns[0].gcd(ns[1])
    factors=h.factor()[1]
    old=load(("p05_doublet_carrier_rank4_axis_t0_three_equations-20261202.circuit.json",
              "3106886d6aacf2fc4e9dc257e9f508173c0bbaaca4f34160d054e54d6ffbc916"))
    new=source()
    info=[]
    statuses=Counter()
    degrees=Counter()
    t_parameter_separates=True
    for p0,exponent in factors:
        p0_data=[int(c)for c in p0]
        F,Z=field(p0_data)
        root=F.gen()
        pols=[Z([F([int(c)for c in f%p0])for f in v])for v in (R,g4,g5)]
        joint=pols[0].gcd(pols[1]).gcd(pols[2])
        factors_z=joint.factor()[1]
        accepted_total=0
        rows=[]
        for f,m in factors_z:
            assert not pols[0]%f and not pols[1]%f and not pols[2]%f
            status,test=check_at(root,f,F,Z,old,new)
            statuses[status]+=1
            degree=p0.degree()*f.degree()
            degrees[status]+=degree
            entry=dict(z_factor=[str(c)for c in f],multiplicity_in_joint_gcd=m,
                       closed_point_degree=degree,status=status,tests=test)
            if p0.degree()==f.degree()==1:
                entry["F13_point"]=[int(root.polynomial()[0])%P if root else 0,
                                    int((-f[0]).polynomial()[0])%P if f[0] else 0]
            rows.append(entry)
            if status=="regular":
                accepted_total+=f.degree()
        if accepted_total>1:
            t_parameter_separates=False
        info.append(dict(t_factor=p0_data,norm_gcd_exponent=exponent,joint_z_degree=joint.degree(),z_tests=rows))
    good=[(d["t_factor"],x)for d in info for x in d["z_tests"]if x["status"]=="regular"]
    assert any(t==[0,1] and a.get("F13_point")==[0,2] for t,a in good)
    return dict(norm_degrees=[v.degree()for v in ns],norm_gcd_degree=h.degree(),
                norm_gcd_distinct_factors=len(factors),status_closed_points=dict(statuses),
                status_geometric_support_degrees=dict(degrees),
                t_separates_accepted_slice=t_parameter_separates,
                regular_points=good,full_triangular_support=info)


def held_out(data):
    # Independently evaluate the raw circuit at a held-out extension value of t,
    # using FLINT's tower quotient, not the univariate-in-t coefficient code.
    # t^2+2 is irreducible over F13.
    pf=[2,0,1]
    p0=nmod_poly(pf,P)
    F,Z=field(pf)
    u=F.gen()
    reports=[]
    for base in (u,u+1):
        def toZ(a):
            def horner(coefficients):
                w=F(0)
                for c in reversed(coefficients):
                    w=w*base+int(c)
                return w
            return Z([horner(f)for f in a])
        R0=toZ(data["monic_R_z_coefficients"])
        assert R0.degree()==8
        raw=source()
        gen=evaluate_t(raw,[Z(base)+12,Z(9),Z([0,1])],Z,lambda x:x%R0,lambda x:x.inverse_mod(R0))
        checks={}
        for k,a in data["completed_equations"].items():
            checks[k]=gen(raw["outputs"][k])==toZ(a)
        assert all(checks.values())
        reports.append(dict(t=str(base),all_eight_slots_checked=checks))
    return reports



def marker_derivatives(data):
    vals={"R":data["monic_R_z_coefficients"],**{
          k:data["completed_equations"][k]for k in ("g4","g5")}}
    z=2
    j=[]
    for k in ("R","g4","g5"):
        row=vals[k]
        g=[nmod_poly(c,P)for c in row]
        dt=sum(int(f[1])*pow(z,i,P)for i,f in enumerate(g))%P
        dz=sum(i*int(f[0])*pow(z,i-1,P)for i,f in enumerate(g)if i)%P
        j.append([dt,dz])
    r,g,h=j
    assert r[1]
    tangent=(-r[0]*pow(r[1],-1,P))%P
    deriv=(g[0]+g[1]*tangent)%P
    assert deriv
    return dict(rows=["monic_R","scaled_g4","scaled_g5"],jacobian_in_t_z=j,
                R_z_derivative=r[1],dz_dt_on_R=tangent,
                g4_derivative_on_R=deriv,transverse_minor=(r[0]*g[1]-r[1]*g[0])%P,
                localized_geometric_slice_length=1,separator_eliminant_low_to_high=[0,1])


def exact_line_padic_marker():
    """Check the unique two-equation Hensel lift on x2=9 against the third test."""
    from p05_doublet_carrier_rank4_axis_t0_joint_quartic import build,evaluate,iroot
    T,o=build()
    x=[12,9,2]
    eq=[o["R"],*o["rank3_left_residuals"][:2]]
    J=evaluate(T,x,P,5,jet=True)
    b0,b1,c0,c1=[J[k][j]for k in eq[:2]for j in (0,2)]
    d=(b0*c1-b1*c0)%P
    assert d
    m=P**2
    root=iroot(P,2)
    vals=evaluate(T,x,m,root)
    res=[vals[k]for k in eq]
    assert all(not a%P for a in res)
    a,b=[v//P for v in res[:2]]
    x[0]+=P*(-pow(d,-1,P)*(c1*a-b1*b)%P)
    x[2]+=P*(-pow(d,-1,P)*(-c0*a+b0*b)%P)
    vals=evaluate(T,x,m,root)
    out=[vals[k]for k in eq]
    assert not any(out[:2]) and out[2]
    return dict(restricted_first_two_rows=["raw_R","old_g4"],
                restricted_jacobian_mod13=[[b0,b1],[c0,c1]],
                restricted_unit_minor_mod13=d,
                mod169_unique_pair_lift_x1_x2_x3=x,
                raw_R_g4_g5_mod169=out,
                exact_line_marked_residue_has_no_lift=True,
                scope="Exact line x2=9, integral points with the specified split good reduction only.")


def receipt(a):
    start=monotonic()
    c=compute(a.seconds)
    ans=solve_slice(c)
    ret=dict(
        input_sha256=FRACTION_FREE[1],
        line="x1=12+t, x2=9, x3=z",
        term_parameter_not_old_y3_shift=True,
        affine_t0_fixed_parameter="y3=4",
        scope="One complete split-prime affine line slice, not the full t=0 fibre or its characteristic-zero length.",
        exact_coefficients_results=c,
        exact_closed_point_support=ans,
        marked_transversality_and_length=marker_derivatives(c),
        recovery_at_two_held_out_extension_values=held_out(c),
        exact_line_padic_lifting_obstruction=exact_line_padic_marker(),
    )
    return ret



def main():
    p=ArgumentParser()
    p.add_argument("--seconds",type=int,default=120)
    p.add_argument("--out",type=Path)
    p.add_argument("--solve",type=Path)
    p.add_argument("--held-out",type=Path)
    p.add_argument("--receipt",type=Path)
    a=p.parse_args()
    if a.receipt:
        result=receipt(a)
        a.receipt.write_text(json.dumps(result,indent=2)+"\n")
        print(result["exact_closed_point_support"]["status_geometric_support_degrees"])
        return
    if a.solve or a.held_out:
        d=json.loads((a.solve or a.held_out).read_text())
        ans=solve_slice(d) if a.solve else held_out(d)
        print(json.dumps(ans,indent=2))
        return
    r=compute(a.seconds)
    text=json.dumps(r,separators=(",",":"))
    if a.out:
        a.out.write_text(text+"\n")
        print(json.dumps({k:v for k,v in r.items()if k not in ("completed_equations","monic_R_z_coefficients")},indent=2))
        print({k:[len(f)-1 for f in p]for k,p in r["completed_equations"].items()})
    else:
        print(text)


if __name__=="__main__":
    main()
