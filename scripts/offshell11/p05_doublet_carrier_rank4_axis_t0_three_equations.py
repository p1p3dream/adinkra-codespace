"""Prune the rank-three left ideal and probe its coefficient expansion."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from time import monotonic

from p05_doublet_carrier_rank4_left_projection import ROOT

SOURCE = ("p05_doublet_carrier_rank4_axis_t0_joint_quartic-20261202.circuit.json",
          "7eb3b0d2d52ec2516f07c60e7068b6c2d646fcf4901c17a6f578bcbe53fed073")

REGULAR = ("x3","hL4","hR4","detT","w1","w2","w3","w4")


def load():
    name,digest=SOURCE
    data=(ROOT/"docs/11d-offshell-work/P05"/name).read_bytes()
    assert sha256(data).hexdigest()==digest
    return json.loads(data)


def deps(node):
    op=node[0]
    return () if op in ("var","const") else node[1:]


def prune(tape,keys):
    nodes=tape["nodes"]
    def flat(u):
        if isinstance(u,int):
            yield u
        else:
            for v in u:
                yield from flat(v)
    target={k:tape["outputs"][k] for k in keys}
    pending=list(flat(list(target.values())))
    seen=set()
    while pending:
        j=pending.pop()
        if j not in seen:
            seen.add(j)
            pending.extend(deps(nodes[j]))
    original=sorted(seen)
    idx={j:k for k,j in enumerate(original)}
    def change(u):
        return idx[u] if isinstance(u,int) else [change(v)for v in u]
    new=[nodes[j] if not deps(nodes[j]) else [nodes[j][0],*change(nodes[j][1:])]for j in original]
    return new,{k:change(v)for k,v in target.items()},original


def small():
    t=load()
    keys=("R","quartic_leading_coefficient","lambda_norm","pivot","recovered_ell",
          "recovered_y1","recovered_y2","sheet_regularity_tests")
    out={k:t["outputs"][k] for k in keys}
    out["g4"],out["g5"]=t["outputs"]["rank3_left_residuals"][:2]
    t["outputs"]=out
    outnodes,t["outputs"],_=prune(t,out)
    t["nodes"]=outnodes
    return t


def static(t):
    nodes,outputs,original=prune(t,("R","g4","g5"))
    return dict(
        input_joint_circuit_sha256=SOURCE[1],
        complete_chart_nodes=len(t["nodes"]),
        three_equation_nodes=len(nodes),
        three_equation_denominator_gate_count=sum(v[0]=="inv"for v in nodes),
        equations=["R","g4","g5"],chart_units=["lc(E)","Norm(lambda1)","delta"],
        remaining_recovered_sheet_units=list(REGULAR),
        jacobian_unit="det d(R,g4,g5)/d(x1,x2,x3)",
        last_original_equation_nodes=[original[outputs[k]]for k in ("R","g4","g5")],
    )


def localized():
    """Add the equations' exact left Jacobian and an explicit inverse witness."""
    from itertools import permutations
    t=small()
    nodes=[tuple(n)for n in t["nodes"]]
    loc={n:i for i,n in enumerate(nodes)}
    seen={}
    o=t["outputs"]

    def node(*n):
        j=loc.get(n)
        if j is None:
            j=len(nodes)
            loc[n]=j
            nodes.append(n)
        return j

    zero=node("const","0","0")
    one=node("const","1","0")

    def add(a,b):
        if a==zero:return b
        if b==zero:return a
        return node("add",min(a,b),max(a,b))

    def mul(a,b):
        if a==zero or b==zero:return zero
        if a==one:return b
        if b==one:return a
        return node("mul",min(a,b),max(a,b))

    def neg(a):
        return a if a==zero else node("neg",a)

    def diff(i,j):
        k=(i,j)
        if k in seen:
            return seen[k]
        op,*a=nodes[i]
        if op=="const":
            ans=zero
        elif op=="var":
            ans=one if a[0]==j else zero
        elif op=="neg":
            ans=neg(diff(a[0],j))
        elif op=="inv":
            ans=neg(mul(mul(i,i),diff(a[0],j)))
        elif op=="add":
            ans=add(diff(a[0],j),diff(a[1],j))
        else:
            assert op=="mul"
            ans=add(mul(diff(a[0],j),a[1]),mul(a[0],diff(a[1],j)))
        seen[k]=ans
        return ans

    # In topological order avoids excessive recursion depth.
    m=len(nodes)
    for i in range(m):
        for j in range(3):
            diff(i,j)
    jac=[[diff(o[k],j)for j in range(3)]for k in ("R","g4","g5")]
    jd=zero
    for p in permutations(range(3)):
        term=one
        for j in range(3):
            term=mul(term,jac[j][p[j]])
        if sum(p[i]>p[j] for i in range(3)for j in range(i+1,3))%2:
            term=neg(term)
        jd=add(jd,term)
    W=jd
    for i in [o["quartic_leading_coefficient"],o["lambda_norm"],o["pivot"],
              *o["sheet_regularity_tests"]]:
        W=mul(W,i)
    o["left_jacobian"]=jac
    o["left_jacobian_determinant"]=jd
    o["open_product"]=W
    # Fourth coordinate is an inverse witness, not another left geometry coordinate.
    t["input_variables"].append("inverse_open_product")
    o["unit_equation"]=add(mul(node("var",3),W),neg(one))
    t["nodes"]=nodes
    t["ideal_output_order"]=["R","g4","g5","unit_equation"]
    t["regularity_output_order"]=list(REGULAR)
    return t


def verify(t):
    p=13
    tab=[]
    base=[12,9,2,None]
    def rat(q):
        a,b=map(int,q.split("/")) if "/" in q else (int(q),1)
        return a*pow(b,-1,p)%p
    for op,*a in t["nodes"]:
        if op=="var":
            if a[0]==3:
                v=pow(tab[t["outputs"]["open_product"]],-1,p)
            else:
                v=base[a[0]]
        elif op=="const":
            v=rat(a[0])+5*rat(a[1])
        elif op=="neg":
            v=-tab[a[0]]
        elif op=="inv":
            v=pow(tab[a[0]],-1,p)
        elif op=="add":
            v=tab[a[0]]+tab[a[1]]
        else:
            assert op=="mul"
            v=tab[a[0]]*tab[a[1]]
        tab.append(v%p)
    o=t["outputs"]
    assert [tab[o[n]] for n in t["ideal_output_order"]]==[0]*4
    d=tab[o["left_jacobian_determinant"]]
    W=tab[o["open_product"]]
    assert d==11 and W
    return dict(marked_left_jacobian_mod13=d,marked_open_product_mod13=W,
                localized_ideal_nodes=len(t["nodes"]),
                explicit_equation_outputs=t["ideal_output_order"])

def measure(mod,term_cap,time_cap):
    from flint import fmpz_mod_mpoly_ctx
    P=mod
    c=fmpz_mod_mpoly_ctx.get(("x3","x2","x1"),P,"degrevlex")
    seed=list(c.gens())[::-1]
    unit=c.constant(1)
    tape=small()
    nodes,out,indices=prune(tape,("R","g4","g5"))
    counts=Counter(j for n in nodes for j in deps(n))
    for t in out.values():
        counts[t]+=1
    factors=[]
    power={}

    def frozen_power(k,a):
        if (k,a) not in power:
            power[k,a]=factors[k]**a
        return power[k,a]

    def vector_add(a,b):
        return tuple((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
                     for i in range(max(len(a),len(b))))

    def apply(f,a):
        for i,v in enumerate(a):
            if v:
                f=f*frozen_power(i,v)
        return f

    def normalize(f,a):
        if not f:
            return f,()
        a=list(a)
        for j,n in enumerate(a):
            while a[j]>0 and f.total_degree()>=factors[j].total_degree():
                q,r=divmod(f,factors[j])
                if r:
                    break
                f=q
                a[j]-=1
        while a and not a[-1]:
            a.pop()
        return f,tuple(a)

    def i_root(q):
        assert q==13
        return 5

    def rat(s0):
        a,b=map(int,s0.split("/"))if "/" in s0 else (int(s0),1)
        return a*pow(b,-1,P)%P

    tab={}
    peak=0
    deg=0
    start=monotonic()
    last=None
    stop=None
    for j,n in enumerate(nodes):
        op=n[0]
        if op=="var":
            v0=seed[n[1]],()
        elif op=="const":
            v0=c.constant((rat(n[1])+i_root(P)*rat(n[2]))%P),()
        elif op=="neg":
            f,a=tab[n[1]]
            v0=-f,a
        elif op=="inv":
            f,a=tab[n[1]]
            assert f and f.total_degree()>0
            factors.append(f)
            v0=normalize(apply(unit,a),(0,)*(len(factors)-1)+(1,))
        else:
            f,a=tab[n[1]]
            g,b=tab[n[2]]
            if op=="mul":
                v0=normalize(f*g,vector_add(a,b))
            else:
                assert op=="add"
                size=max(len(a),len(b))
                a=a+(0,)*(size-len(a))
                b=b+(0,)*(size-len(b))
                upto=tuple(max(x,y)for x,y in zip(a,b))
                v0=normalize(apply(f,tuple(x-y for x,y in zip(upto,a)))+
                             apply(g,tuple(x-y for x,y in zip(upto,b))),upto)
        tab[j]=v0
        peak=max(peak,len(v0[0]))
        deg=max(deg,int(v0[0].total_degree()))
        for tar in deps(n):
            counts[tar]-=1
            if counts[tar]==0:
                del tab[tar]
        last=dict(pruned_index=j,original_reduced_index=indices[j],op=op,
                  numerator_terms=len(v0[0]),numerator_degree=int(v0[0].total_degree()),
                  denominator_exponents=v0[1])
        if peak>term_cap or monotonic()-start>time_cap:
            stop="coefficient arithmetic term/time cap before all three outputs" if j+1<len(nodes) else None
            break
    completed={key:dict(numerator_terms=len(tab[val][0]),degree=int(tab[val][0].total_degree()))
               for key,val in out.items() if val in tab}
    return dict(split_prime=P,target_nodes=len(nodes),completed_nodes=last["pruned_index"]+1,
                last=last,peak_numerator_terms=peak,peak_numerator_degree=deg,
                completed_outputs=completed,
                denominator_degrees=[int(p.total_degree())for p in factors],
                denominator_terms=[len(p) for p in factors],term_cap=term_cap,time_cap=time_cap,
                status=stop or "coefficient outputs materialized",
                one_hard_step_finished_before_check=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--emit",action="store_true")
    p.add_argument("--materialize-mod13",action="store_true")
    p.add_argument("--term-cap",type=int,default=20000)
    p.add_argument("--time-cap",type=int,default=30)
    a=p.parse_args()
    if a.emit:
        print(json.dumps(localized(),separators=(",",":")))
    elif a.materialize_mod13:
        print(json.dumps(measure(13,a.term_cap,a.time_cap),indent=2))
    else:
        print(json.dumps(dict(**static(small()),**verify(localized())),indent=2))


if __name__=="__main__":
    main()
