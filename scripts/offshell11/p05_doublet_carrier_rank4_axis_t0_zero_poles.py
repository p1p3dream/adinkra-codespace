"""Certified leading Laurent terms on the Z=0 sheet; b is an indeterminate."""
import argparse
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from flint import nmod_poly
from p05_doublet_carrier_rank4_axis_t0_infinity_zero_branch import run as lift

FOLDER=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05"
CIRCUIT="p05_doublet_carrier_rank4_axis_t0_fraction_free-20261202.circuit.json"
SHA="5eaf6e7cf1122abbfb2616687deab6b081b49986cbcfe6bd2ad53864db491df3"
# A series is (lower exponent, coefficient tuple, first unknown exponent).
# None means no unknown coefficients. An empty finite-precision series is O(w^e).
zero=nmod_poly([],13)
one=nmod_poly([1],13)
def finite_min(*a):return min((i for i in a if i is not None),default=None)
def norm(l,cs,e,cap):
    while cs and not cs[-1]:cs.pop()
    i=next((i for i,q in enumerate(cs) if q),len(cs))
    cs=cs[i:];l+=i
    if not cs:return (e or 0,(),e)
    if len(cs)>cap:
        cs=cs[:cap];e=finite_min(e,l+cap)
    return (l,tuple(cs),e)
def at(v,i):
    l,c,e=v
    assert e is None or i<e
    return c[i-l] if l<=i<l+len(c) else zero
def add(a,b,cap):
    l=min(a[0],b[0]);e=finite_min(a[2],b[2])
    end=max(a[0]+len(a[1]),b[0]+len(b[1]))
    if e is not None:end=min(e,end)
    return norm(l,[at(a,i)+at(b,i) for i in range(l,end)],e,cap)
def mul(a,b,cap):
    if (not a[1] and a[2] is None) or (not b[1] and b[2] is None):return (0,(),None)
    l=a[0]+b[0]
    e=finite_min(None if a[2] is None else a[2]+b[0],None if b[2] is None else b[2]+a[0])
    m=min(cap,len(a[1])+len(b[1])-1)
    if e is not None:m=min(m,e-l)
    if m < len(a[1])+len(b[1])-1:e=finite_min(e,l+m)
    if not a[1] or not b[1]:return (l,(),l)
    out=[zero]*m
    for i,v in enumerate(a[1][:m]):
        for j,q in enumerate(b[1][:m-i]):out[i+j]=out[i+j]+v*q
    return norm(l,out,e,cap)
def cn(s):
    q=Fraction(s)
    return q.numerator*pow(q.denominator,-1,13)%13
def run(cap):
    raw=(FOLDER/CIRCUIT).read_bytes()
    assert sha256(raw).hexdigest()==SHA
    data=json.loads(raw)
    zz=lift(max(8,cap+1))["Z_coefficients_low_to_high_in_w_each_low_to_high_in_b"]
    xs=[(-1,(one,nmod_poly([12],13)),None),(0,(nmod_poly([0,1],13),),None),
        norm(0,[nmod_poly(q,13) for q in zz[1:]],len(zz)-1,cap)]
    keys=['g4','g5']; wanted={data['outputs'][k] for k in keys}
    for i in reversed(range(len(data['nodes']))):
        op,*args=data['nodes'][i]
        if i in wanted and op not in ('const','var'):wanted.update(args)
    vs={}
    from collections import Counter
    uses=Counter(j for i in wanted for j in (data['nodes'][i][1:] if data['nodes'][i][0] not in ('var','const') else ()))
    for i,node in enumerate(data['nodes']):
        if i not in wanted:continue
        op,*a=node
        if op=='const':v=norm(0,[one*((cn(a[0])+5*cn(a[1]))%13)],None,cap)
        elif op=='var':v=xs[a[0]]
        elif op=='neg':
            l,c,e=vs[a[0]];v=l,tuple(-h for h in c),e
        elif op=='add':v=add(vs[a[0]],vs[a[1]],cap)
        else:
            assert op=='mul';v=mul(vs[a[0]],vs[a[1]],cap)
        vs[i]=v
        if op not in ('var','const'):
            for j in a:
                uses[j]-=1
                if uses[j]==0 and j not in [data['outputs'][k] for k in keys]:del vs[j]
    records={}
    for k in keys:
        l,c,e=vs[data['outputs'][k]]
        records[k]=dict(first_unknown=e,first_exponent=l if c else None,
            leading_polynomial_in_b=[int(i) for i in c[0]] if c else None,
            leading_at_b9=int(c[0](9)) if c else None)
    # Independent control using the saved univariate coefficients, not the circuit.
    src=FOLDER/"p05_doublet_carrier_rank4_axis_t0_affine_line-20261202.json"
    saved=src.read_bytes()
    assert sha256(saved).hexdigest()=="a25068f033d98f97c7b9f3c103ff5885ab5676426fbfb3bb9af7ee55820ec77a"
    line=json.loads(saved)["exact_coefficients_results"]["completed_equations"]
    zw=nmod_poly([int(nmod_poly(q,13)(9)) for q in zz[1:]],13)
    for k,r in records.items():
        if r["first_exponent"] is None: continue
        D=max(len(row)-1 for row in line[k])
        prec=D+r["first_exponent"]+1
        assert 0 < prec <= len(zz)-1
        ans=zero
        for row in reversed(line[k]):
            coeff=nmod_poly([row[D-j] if D-j<len(row) else 0 for j in range(prec)],13)
            ans=(ans*zw+coeff).truncate(prec)
        assert all(not int(ans[i]) for i in range(prec-1))
        assert int(ans[prec-1])==r["leading_at_b9"]!=0
        r["independent_affine_line_check"]=True
        lc=nmod_poly(r["leading_polynomial_in_b"],13)
        unit,fac=lc.factor()
        r["unit_and_monic_factors"]=[int(unit),[[[int(j) for j in f],e] for f,e in fac]]
    return dict(circuit_sha256=SHA,relative_cap=cap,parameter="b indeterminate over F13",records=records)

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--cap',type=int,default=48);args=a.parse_args()
    print(json.dumps(run(args.cap),indent=2))
