"""Bounded fraction-free degree-four normal arithmetic over the right-axis divisor."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from time import monotonic

import sympy as s

from p05_doublet_carrier_rank4_axis_curve_branch import raw,det,mm,adj,cols,sub
from p05_doublet_carrier_rank4_axis_t0_joint_quartic import build,Poly,Expr,evaluate,pick
from p05_doublet_carrier_rank4_axis_t0_three_equations import prune
from p05_doublet_carrier_rank4_left_projection import ROOT

AXIS=("p05_doublet_carrier_rank4_projection_axis_divisor-20261202.json",
      "87029d669cd219359da3fff4e27ee6d93e589f9d849da60030409ade4d3a848d")
THREE=("p05_doublet_carrier_rank4_axis_t0_three_equations-20261202.json",
       "6eba0ee3d365832ea68a6ee6375537ee5e5439cdd981ba6349e54c95239a9079")
LOC=("p05_doublet_carrier_rank4_axis_t0_three_equations-20261202.circuit.json",
     "3106886d6aacf2fc4e9dc257e9f508173c0bbaaca4f34160d054e54d6ffbc916")


def load(item):
    name,sha=item
    data=(ROOT/"docs/11d-offshell-work/P05"/name).read_bytes()
    assert sha256(data).hexdigest()==sha
    return json.loads(data)


def small_build():
    T,x,E,lam,mu,base=build(profile_only=True)
    a=E.coeff(4)
    G=[E.coeff(0)*a*a*a,E.coeff(1)*a*a,E.coeff(2)*a,E.coeff(3)]
    u=Poly(T,[0,1],G)
    L=Poly(T,[a*lam.coeff(0),lam.coeff(1)],G)
    M=Poly(T,[a*a*mu.coeff(0),a*mu.coeff(1),mu.coeff(2)],G)
    A=x[0]+2*x[1]+3*x[2]
    Y=[4*a*L,(u-a*A)*L+5*M,-4*M,16*a*L]
    eq,reg=raw(base,x+[T.zero,T.zero],0,
     regularity_data=True,right_normal=Y)
    _,_,D,Q,R=eq
    d=D.mulmat()
    q=Q.mulmat()
    C=cols(d,q)
    U=sub(C,(1,2,3),(0,1,2))
    delta=det(U)
    b=sub(C,(0,),(0,1,2))
    w=mm(b,adj(U))[0]
    g4=delta*C[0][3]-sum(w[i]*C[i+1][3]for i in range(3))
    g5=delta*C[0][4]-sum(w[i]*C[i+1][4]for i in range(3))
    def ex(v):
        if isinstance(v,Expr):return v.i
        if isinstance(v,Poly):return [v.coeff(k).i for k in range(4)]
        return [ex(a)for a in v]
    out=dict(a=a,scaled_quartic=G,right_homogeneous=Y,
             R=R,response_h4=reg[:2],graph_det=reg[2],scale_cofactors=reg[3:],
             DH=D,QH=Q,M_D=d,M_Q=q,pivot=delta,g4=g4,g5=g5)
    return T,dict(nodes=T.nodes,outputs={k:ex(v)for k,v in out.items()})


def audit(T,tape):
    x=(12,9,2)
    v=evaluate(T,x,13,5)
    new={k:pick(o,v)for k,o in tape["outputs"].items()}
    load(LOC)
    assert new["a"]==7
    # Numerical control against the known normalized H multiplication matrices.
    from p05_doublet_carrier_rank4_axis_t0_joint_quartic import build as old_build
    OT,OO=old_build()
    V=evaluate(OT,x,13,5)
    old_rec={k:pick(o,V)for k,o in OO.items()}
    from flint import nmod_mat
    def arr(m):return nmod_mat(m,13)
    a=new["a"]
    S=arr([[pow(a,i,13)*int(i==j)for j in range(4)]for i in range(4)])
    I=S.inv()
    e=old_rec["monic_quartic_coefficients_0_to_3"]
    L=arr([[int(i==j+1)if j<3 else -e[i]for j in range(4)]for i in range(4)])
    scale=4*(a*a)*(6*L+arr([[6*int(i==j)for j in range(4)]for i in range(4)]))
    # nmod_mat lacks exponentiation in some supported flint builds.
    def power(A,k):
        if k==1:return A
        B=power(A,k//2)
        return B*B*A if k%2 else B*B
    M=old_rec["joint_map"]
    for slot,key,n in ((0,"M_D",21),(4,"M_Q",32)):
        B=arr([row[slot:slot+4]for row in M])
        assert I*power(scale,n)*B*S==arr(new[key])
    d=old_rec["pivot"]
    eig=[4*a*a*(6*ell+6)%13 for ell in (3,1,11)]
    multiplier=pow(a,-3,13)
    for s0 in eig:
        multiplier=multiplier*pow(s0,21,13)%13
    assert new["pivot"]==d*multiplier%13 and multiplier
    assert new["g4"]==new["g5"]==new["R"]==0
    so=new["right_homogeneous"][0][0]
    scaled=[2,*[b[0]for b in new["response_h4"]],new["graph_det"][0],
            *[b[0]for b in new["scale_cofactors"]]]
    exponents=[0,1,1,4,15,17,15,16]
    original=old_rec["sheet_regularity_tests"]
    assert scaled==[u*pow(so,k,13)%13 for k,u in zip(exponents,original)]
    assert all(scaled)
    vv=evaluate(T,x,13,5,jet=True)
    jac=[vv[tape["outputs"][k]]for k in ("R","g4","g5")]
    jacdet=int(arr(jac).det())
    assert jacdet
    return dict(marked_left=x,leading_coefficient=a,basis_change_checked=True,
                homogeneity_exponents_DH_QH=[21,32],scale_operator_determinant_mod13=int(scale.det()),
                old_pivot=d,new_pivot=new["pivot"],pivot_frame_factor=multiplier,
                old_recovered_units=original,scaled_recovered_units=scaled,
                recovered_unit_scaling_exponents=exponents,
                scaled_left_jacobian_mod13=jac,scaled_left_jacobian_determinant_mod13=jacdet,
                scaled_residuals_at_marker=[new[k]for k in ("R","g4","g5")])


def bench(tape,seconds,cap,stage):
    from collections import Counter
    from flint import fmpz_mod_mpoly_ctx
    p=13
    ctx=fmpz_mod_mpoly_ctx.get(("x3","x2","x1"),p,"lex")
    syms=s.symbols("x3 x2 x1")
    rs=s.Poly(s.sympify(load(AXIS)["monic_resultant_mod_13"].replace("^","**")),*syms,modulus=13)
    div=ctx.from_dict({e:int(c)%p for e,c in rs.terms()})
    assert div.degrees()[0]==8
    seed=ctx.gens()[::-1]
    if stage=="left":
        keys=("scaled_quartic","right_homogeneous","response_h4","graph_det","scale_cofactors",
              "DH","QH","g4","g5")
    else:
        keys=("scaled_quartic","right_homogeneous","response_h4","graph_det")
    nodes,out,indices=prune(tape,keys)
    def dep(n):return () if n[0] in ("const","var") else n[1:]
    def flat(v):
        if isinstance(v,int):
            yield v
        else:
            for a in v:yield from flat(a)
    groups={k:set(flat(v)) for k,v in out.items()}
    counts=Counter(j for n in nodes for j in dep(n))
    for g in groups.values():
        for j in g:
            counts[j]+=1
    tab={}
    last=None
    max_size=0
    max_degree=0
    hardest=None
    start=monotonic()
    for j,n in enumerate(nodes):
        step=monotonic()
        op,*w=n
        if op=="const":
            def rat(z):
                a,b=map(int,z.split("/")) if "/" in z else (int(z),1)
                return a*pow(b,-1,13)%13
            v=ctx.constant((rat(w[0])+5*rat(w[1]))%p)
        elif op=="var":
            v=seed[w[0]]
        elif op=="neg":
            v=-tab[w[0]]
        else:
            assert op in ("add","mul"),(j,n)
            b,c=[tab[k]for k in w]
            v=b+c if op=="add" else b*c
        pre=len(v)
        if v and v.degrees()[0]>=8:
            v=divmod(v,div)[1]
        dt=monotonic()-step
        tab[j]=v
        max_size=max(max_size,len(v))
        max_degree=max(max_degree,int(v.total_degree()))
        for k in dep(n):
            counts[k]-=1
            if counts[k]==0:
                del tab[k]
        last=dict(pruned_node=j,source_node=indices[j],operation=op,
                  input_product_terms=pre,reduced_terms=len(v),reduced_degree=int(v.total_degree()))
        if hardest is None or dt>hardest["step_seconds"]:
            hardest=dict(**last,step_seconds=round(dt,3))
        if pre>cap or len(v)>cap or monotonic()-start>seconds:
            break
    done={}
    for name,idx in groups.items():
        if max(idx)<=j:
            done[name]=[dict(terms=len(tab[k]),degree=int(tab[k].total_degree()))for k in flat(out[name])]
    return dict(stage=stage,arithmetic="F13[x]/(R), reduce in x3 after every multiply/add",
                term_cap=cap,time_cap_seconds=seconds,target_nodes=len(nodes),completed_nodes=j+1,
                peak_reduced_terms=max_size,peak_reduced_degree=max_degree,
                last=last,most_expensive_step=hardest,completed_outputs=done,
                left_tests_materialized=[q for q in ("g4","g5")if q in done],
                stopped_early=j+1!=len(nodes),elapsed_seconds=round(monotonic()-start,3))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--emit",action="store_true")
    p.add_argument("--bench",action="store_true")
    p.add_argument("--stage",choices=("prefix","left"),default="left")
    p.add_argument("--seconds",type=int,default=45)
    p.add_argument("--term-cap",type=int,default=15000)
    args=p.parse_args()
    load(THREE)
    t,tape=small_build()
    if args.emit:
        print(json.dumps(tape,separators=(",",":")))
        return
    if args.bench:
        print(json.dumps(bench(tape,args.seconds,args.term_cap,args.stage),indent=2))
    else:
        from collections import Counter
        subset=prune(tape,("g4","g5"))[0]
        ops=Counter(n[0]for n in subset)
        assert "inv" not in ops
        print(json.dumps(dict(source_sha256=THREE[1],axis_sha256=AXIS[1],
            fraction_free_dependency_nodes=len(subset),operations=ops,
            circuit_sha256=sha256(json.dumps(tape,separators=(",",":")).encode()).hexdigest(),
            marked_control=audit(t,tape)),indent=2))


if __name__=="__main__":
    main()
