"""Count-five r=0 source bank: impose literal Cartan restriction before orbit equations."""
from fractions import Fraction
from hashlib import sha256
import json

import p05_full32_cartan_85_joint_low_augmentation as A

def main():
    S,B,L,C,cl,ct = A.S,A.B,A.L,A.C,A.cl,A.ct
    meter=S.Meter()
    meter.stage='trace-first r0 source'
    assert A.dim(3,5,0)==(16,5)
    weights={cl.sum_weight(x) for x in A.combinations_with_replacement((24,31),3)}
    words=cl.radical_masks(11)
    raw=sorted({(u,m) for u in range(256) if u.bit_count()%2==0 for w in weights
                for m in words.get(tuple(a+b for a,b in zip(w,L.weights[u])),())})
    def power(u,m):
        return ct.dot(ct.ETA,tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u])))+6
    assert min(power(u,m) for u,m in raw)==0
    keys=[(u,m) for u,m in raw if power(u,m)>0]
    rows=A.defaultdict(dict)
    for s,(rr,ss,sa,sr) in enumerate(L.acts):
        ext={m:B.exterior(m,rr) for m in {m for u,m in keys}}
        for i,(u,m) in enumerate(keys):
            meter.inc(len(ss[u])+len(ext[m])+bool(sa))
            for v,c in ss[u].items(): A.put(rows[s,v,m],i,int(c))
            for v,c in ext[m].items(): A.put(rows[s,u,v],i,2*c)
            if sa:A.put(rows[s,u,m],i,int(6*sa))
    rows={k:v for k,v in rows.items() if v}
    free,mod=B.modular_kernel(len(keys),rows)
    xx=[{i:B.small_lift(c) for i,c in z.items()} for z in mod]
    for x in xx:
        assert all(sum(c*x.get(i,0) for i,c in row.items())==0 for row in rows.values())
    expr=[{keys[i]:v for i,v in x.items() if v} for x in xx]
    assert len(expr)>=11
    for g,op in L.products:
        if len(expr)==11: break
        if not any(sum(g.get((i,j),0) for j in (8,15)) for i in range(16)): continue
        out=[]
        for x in expr:
            for _ in range(4):
                z={}
                for (u,m),v in x.items():
                    step=list(L.ac(op,u,m,None)); meter.inc(len(step))
                    for (uu,mm,_),a in step: A.put(z,(uu,mm),a*v)
                x=z
            out.append(x)
        _,ker=cl.exact_kernel(B.matrix(out),len(expr))
        expr=[L.lin(c,expr) for c in ker]
    assert len(expr)==11
    bank=[{(0,u,m):v for (u,m),v in x.items()} for x in expr]
    assert not any(L.spec(3,x) for x in bank)
    checked=json.loads(next(A.P.glob('*85_one_row_genuine-20261204.json')).read_bytes())
    saved={(r,u,tuple(m)):Fraction(v) for (r,u,m),v in checked['witness_source_value']}
    rk,rel=cl.exact_kernel(B.matrix([*bank,saved]),12)
    assert rk==11 and len(rel)==1 and rel[0][-1]
    rep=[-Fraction(c,rel[0][-1]) for c in rel[0][:-1]]
    assert L.lin(rep,bank)==saved
    path=A.P/'p05_full32_cartan_85_trace_first_r0-20261204-source-r0.json.gz'
    bind=dict(ghost=3,count=5,r=0,ideal=11,basis_work=meter.work,
              full_weight_coordinates=len(raw),trace_zero_input_coordinates=len(keys),
              exact_stabilizer_nullity=len(free),saved_source_expansion=list(map(str,rep)),
              archived_basis_control=sha256(next(A.P.glob('*85_one_row_genuine-20261204.json')).read_bytes()).hexdigest())
    print(A.pstore(path,bank,bind),bind,flush=True)
if __name__=='__main__': main()
