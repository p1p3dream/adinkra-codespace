#!/usr/bin/env python3
"""Screen additional m=2 contraction channels at one common input only."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
import json
import sys

import certify_quartic_pure_spinor_raw_n8_m2_channel_screen as ch

j,p,cl=ch.j,ch.p,ch.cl
DOCS=p.g.ROOT/'docs'
PREFIX='scalar-superfield-pure-spinor-raw-n8-'
DETECTOR='78bcd40a0420273ced6295d08047c258960ec071b5eb787d4417154425162c99'
RELAXED='665c4756cbe34b57af4246360c55eadcc0d65d462734031f6f388b6fca394ece'
ORDER=('T-DD3-DD4-triangle','T-three-DD3-triangle-double','T-two-DD3-metric-edge',
       'S-four-DD3-cycle','S-four-DD3-cycle-mixed')


def extensions():
    """Replace an archived m=3 momentum leg by a new DD3 or DD4 channel."""
    _,old=p.g.proj.pm.products()
    routes=((6,3,(0,1)),(8,3,(0,0)),(5,3,(0,0,0)),(7,3,(0,1,2)),
            (6,4,(2,2)),(7,2,(0,1)),(8,2,(0,0,0)),(5,2,(1,1)))
    for symbol,leg,rest in routes:
        _,kind,ranks,legs,edge=old[symbol-1]
        assert leg in legs
        ty=cl.gram.CONFIGS[kind][0]+((1,1),)
        ranks=list(ranks)+[len(rest)+1]
        ed=defaultdict(int)
        for (a,b),n in zip(gram.EDGES,edge):
            if n:ed[a,b]=n
        ed[leg,5]+=1
        for k in rest:
            ranks[k]+=1
            ed[k,5]+=1
        assert all(r in gram.CONFIGS[kind][1][i] for i,r in enumerate(ranks[:-1]))
        name=f'X{symbol}-DD{len(rest)+1}-leg{leg}-'+"".join(map(str,rest))
        yield name,(ty,tuple(ranks),tuple(i for i in legs if i!=leg),
                    tuple((a,b,n) for (a,b),n in sorted(ed.items())))


gram=j.gram


def sparse_graph(graph,lam,tbl):
    """Hash join on crossing vector-form keys with a bounded-width order."""
    ty,ranks,legs,edges=graph
    probe=gram.Probe(lam,(),tbl)
    ix=[j.incidence(v,edges) for v in range(6)]
    jobs=[]
    for v,t in enumerate(ty):
        store=defaultdict(lambda:defaultdict(int))
        ell=int(v in legs)
        assert ranks[v]==ell+sum(n for _,_,n in ix[v])
        for D in combinations(range(32),sum(t)):
            m=sum(1<<d for d in D)
            for k,c in gram.factor(probe.form(t,D,ranks[v]),v,ix[v],ell):
                store[k][m]+=c
        jobs.append({k:gram.clean(z) for k,z in store.items() if any(z.values())})
    if not all(jobs):return {}

    def cost(order):
        seen=set()
        widths=[]
        for v in order:
            seen.add(v)
            widths.append(sum(n for a,b,n in edges if (a in seen)!=(b in seen)))
        return max(widths),sum(widths),tuple(len(jobs[v]) for v in order)
    order=min(permutations(range(6)),key=cost)
    bins={():{0:1}}
    open_edges=set()
    for v in order:
        adj={k for k,_,_ in ix[v]}
        shared=adj&open_edges
        lookup=defaultdict(list)
        for y,B in jobs[v].items():
            key=tuple(pair for pair in y if pair[0] in shared)
            tail=tuple(pair for pair in y if pair[0] not in shared)
            lookup[key].append((tail,B))
        out=defaultdict(lambda:defaultdict(int))
        for x,A in bins.items():
            key=tuple(pair for pair in x if pair[0] in shared)
            tail=tuple(pair for pair in x if pair[0] not in shared)
            for y,B in lookup.get(key,()):
                j.pmadd(out[tuple(sorted(tail+y))],A,B,1)
        bins={k:gram.clean(z) for k,z in out.items() if any(z.values())}
        if not bins:return {}
        open_edges^=adj
    assert not open_edges and set(bins)=={()}
    sign=gram.sg([v for v in order if sum(ty[v])%2])
    return {j.canonical_word(k):sign*c for k,c in bins[()].items()}


def read(label,expected):
    path=DOCS/(PREFIX+label+'-20261201.json')
    assert cl.rows_digest(path)==expected
    return json.loads(path.read_text())


def frozen():
    im,up=ch.load()
    D,A,B=ch.base_rows(im,up)
    det=read('m2-fixed-detector',DETECTOR)
    old=read('m2-channel-screen',RELAXED)
    y=list(map(F,old['relaxed_hit']['nonexact_witness']['field']))
    old_field=old['checked'][0]['field_products']
    old_closure=old['relaxed_hit']['closure_products']
    for g,data in ((3,old_field),(4,old_closure)):
        for a,b,(c,d) in zip(A[g],B[g],data):
            a.append(F(c));b.append(F(d))
    L={g:[[a+b for a,b in zip(x,z)] for x,z in zip(A[g],B[g])] for g in (3,4)}
    H=[d+z for d,z in zip(D,L[3])]
    assert j.rank(H)==23 and j.rank(L[4])==11
    rows=det['zero_based_field_rows']
    proj=[list(map(F,row)) for row in det['detector_rows']]
    assert len(rows)==26 and all(len(row)==len(rows) for row in proj)
    def apply(vec):
        return tuple(sum(coeff*vec[k] for coeff,k in zip(r,rows)) for r in proj)
    assert apply(y)==(1,0,0)
    assert all(apply(vec)==(0,0,0) for vec in zip(*H))
    assert j.rank([d+[v] for d,v in zip(D,y)])==13
    return up,D,L,y,rows,apply


def rank3(cols):
    return j.rank(list(zip(*cols))) if cols else 0


def main():
    up,D,L,y,rows,apply=frozen()
    # Reuse only the source contractions and canonical target probes, not
    # the old paired solve. Test additional symbols exclusively on u44+u84.
    J=ch.Reduced(up)
    cat=dict(ch.clean_channels())
    added=dict(extensions())
    cat.update(added)
    seen=[];cols=[];kept=[];hit=False
    for name in (*ORDER,*added):
        graph=cat[name]
        print('contracting',name,flush=True,file=sys.stderr)
        poly=sparse_graph(graph,p.LAM,J.tbl)
        val=J.field(poly)
        part={i:sum(val(*J.panel[3][i])) for i in rows}
        residual=apply(part)
        prev=rank3(cols)
        independent=rank3(cols+[residual])>prev
        if independent:
            cols.append(residual)
            kept.append((name,graph,poly,val))
        hit=bool(cols and rank3(cols+[(1,0,0)])==len(cols))
        seen.append(dict(label=name,symbol_support=len(poly),residual=list(map(str,residual)),
                         selected=independent,residual_rank=len(cols),hit=hit))
        print(seen[-1],flush=True,file=sys.stderr)
        if hit:break
    data=dict(schema='raw-n8-m2-fixed-input-residual-span-v1',input_ratio=[1,1],
              detector_sha256=DETECTOR,relaxed_reference_sha256=RELAXED,
              tested=seen,physical_axis_reached=hit,reconstruction=None)
    if hit:
        new=[];columns3=[];columns4=[]
        for name,graph,poly,val in kept:
            # Independent derivative partitions check the graph before a
            # selected residual column enters the full reconstruction.
            w=sorted(poly)
            checked=[(k,poly[k]) for k in (w[0],w[len(w)//2],w[-1])]
            assert all(j.reference(graph,p.LAM,k,J.tbl)==c for k,c in checked)
            v=[sum(val(*k)) for k in J.panel[3]]
            c=[sum(j.d_functional(val,*k)) for k in J.panel[4]]
            assert apply(v)==cols[len(new)]
            new.append(dict(label=name,graph=graph,gamma_coefficient_checks=checked,
                            field=list(map(str,v)),closure=list(map(str,c))))
            columns3.append(v);columns4.append(c)
        E=[u+list(v) for u,v in zip(L[3],zip(*columns3))]
        C=[u+list(v) for u,v in zip(L[4],zip(*columns4))]
        # Solve D*gamma + E*coefficients = y, using the actual gauge basis
        # in the degree-two receipt. Recover one common-input operator.
        H=[d+e for d,e in zip(D,E)]
        aug=[d+[v] for d,v in zip(H,y)]
        r,ns=ch.kernel(aug)
        assert r==j.rank(H)
        sol=next(w for w in ns if w[-1])
        al=[-F(v,sol[-1]) for v in sol[:-1]]
        gamma,coeff=al[:16],al[16:]
        corr=[sum(a*b for a,b in zip(gamma,col)) for col in D]
        field=[sum(a*b for a,b in zip(coeff,col)) for col in E]
        assert [u+v for u,v in zip(corr,field)]==y
        assert all(sum(a*b for a,b in zip(coeff,col))==0 for col in C)
        assert any(coeff[15:])
        assert j.rank([d+[v] for d,v in zip(D,field)])==13
        assert apply(field)==(1,0,0)
        # Independent matrix check ensures the full closure block factors
        # through all recovered field columns.
        assert j.rank(H+[[F(0)]*16+c for c in C])==r
        physical=(r-12-j.rank(C))
        assert physical==1
        labels=[*up['joined_column_labels'],'m2.triangle',*(x['label'] for x in new)]
        assert len(labels)==len(coeff)
        data['reconstruction']=dict(
            all_symbol_labels=labels, selected_columns=new,
            complete_field_closure_ranks=[r,j.rank(C)],
            operator_coefficients=list(map(str,coeff)),
            degree_two_primitive_coefficients=list(map(str,gamma)),
            extracted_field=list(map(str,field)),
            exact_correction=list(map(str,corr)),
            reference_field=list(map(str,y)),
            exact_incoming_rank=12,augmented_exact_incoming_rank=13,
            verified_field_rows=len(H),verified_closure_rows=len(C))
    print(json.dumps(data,separators=(',',':')))


if __name__=='__main__':main()
