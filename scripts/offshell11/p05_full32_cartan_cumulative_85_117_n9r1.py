#!/usr/bin/env python3
"""Build the ordered self-reflected (9,1) plus bank, then attempt site 104."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import resource
import subprocess

import p05_full32_cartan_cumulative_85_117_n9r2_final as T

X,H,K,V,LC,P,E,S,C,W,L,J,M,B,cl,A,FB=(T.X,T.H,T.K,T.V,T.LC,T.P,T.E,T.S,T.C,T.W,T.L,T.J,T.M,T.B,T.cl,T.A,T.FB)
put,accum=M.put,M.accum
mpack,gzwrite=T.mpack,T.gzwrite
CARRY='a9cea2764bbe315a9c7936e8143f936ec394b02d0ca8d5fa3ae0814d2bbf6665'
NC=125


def reconstruct(exe,meter,doc,out):
    meter.part='trace_first_reconstruction'
    r,g,n=1,3,9
    a=g-r
    keys,meta=A.chart(g,n,r,meter)
    assert (len(keys),meta['ambient'],meta['Cartan'],meta['ideal'])==(23669,62,22,40)
    rows=defaultdict(dict)
    for k,(rr,ss,sa,sr) in enumerate(L.acts):
        cc=int(2*(a*sa+r*sr))
        ext={m:B.exterior(m,rr) for m in {m for u,m in keys}}
        meter.inc(sum(len(ss[u])+len(ext[m])+bool(cc) for u,m in keys))
        for i,(u,m) in enumerate(keys):
            for v,c in ss[u].items():
                put(rows[k,v,m],i,int(c))
            for v,c in ext[m].items():
                put(rows[k,u,v],i,2*c)
            if cc:
                put(rows[k,u,m],i,cc)
    rows=sorted((q for q in rows.values() if q),key=len)
    mod=65521
    free,values=K.modker(rows,len(keys),exe,mod)
    assert len(free)>=40
    meta.update(literal_rows=len(rows),literal_stabilizer_nnz=sum(map(len,rows)),
                modular_stabilizer_nullity=len(free),normalized_free_coordinates=list(free))
    doc['stabilizer_preflight']=meta
    doc['cost_by_stage']=dict(meter.buckets)
    K.commit(out,doc)
    for p in (65537,65497,65479,None):
        meter.stage=('exact stabilizer reconstruction',mod,len(free))
        try:
            bank=[]
            for v in values:
                q={i:K.small_recon(x,mod) for i,x in v.items()}
                h=lcm(*(a.denominator for a in q.values()))
                cols={i:int(c*h) for i,c in q.items()}
                if any(sum(c*cols.get(i,0) for i,c in r.items()) for r in rows):
                    raise ValueError
                bank.append({keys[i]:v for i,v in cols.items() if v})
            break
        except ValueError:
            if p is None:
                raise S.Bound(('exact stabilizer reconstruction',len(bank),mod))
            ff,vv=K.modker(rows,len(keys),exe,p)
            assert ff==free
            inv=pow(mod,-1,p)
            values=[{i:x.get(i,0)+mod*((y.get(i,0)-x.get(i,0))*inv%p)
                     for i in x.keys()|y.keys()} for x,y in zip(values,vv)]
            mod*=p
    meta.update(exact_stabilizer_vectors=len(bank),literal_rows=len(rows),
                literal_stabilizer_nnz=sum(map(len,rows)),exact_stabilizer_verification_term_upper=len(free)*sum(map(len,rows)),
                stabilizer_modulus=mod,normalized_free_coordinates=list(free),
                trace_first_reconstruction=True,
                fixed_basis_column_supports=list(map(len,bank)))
    assert len(bank)==len(free) and all(bank)
    bp=out.with_name(out.stem+'-stabilizer.json.gz')
    # Do not start any transpose work until the literal fixed bank is durable.
    bp_hash=K.pstore(bp,[{(1,*k):v for k,v in col.items()} for col in bank],meta)
    doc.update(fixed_stabilizer_bank=dict(file=bp.name,sha256=bp_hash,**meta),
               stage='fixed_stabilizer_bank_bound')
    K.commit(out,doc)
    if sum(map(len,bank))>=FB.LIVE:
        raise S.Bound(('saved fixed-bank live incidence limit',sum(map(len,bank)),FB.LIVE))
    return bank,[keys[j] for j in free]

def contraction(bank,rootrows,rootker,meter,doc,out):
    # Read the coefficient contraction through the fixed bank. On its
    # 40-dimensional exact root kernel every value is genuinely global.
    meter.part='contraction_rows_on_fixed_root_kernel'
    meter.stage='six coefficient contraction rows'
    f=M.Coefficients()
    cw,nodes,orb=W.orbit(f)
    con=W.target_rows(f,cw,orb)[1]
    fixed=[{(1,*k):c for k,c in v.items()} for v in bank]
    R=A.CheckedReader(nodes,fixed,meter)
    exact_rows=[]
    p=M.Echelon()
    lit=[]
    ker=[{i:v for i,v in enumerate(z) if v} for z in rootker]
    for k,u,m,r,ev in J.rows(con,9,1):
        a=R.ev(ev,u,m,r)
        r0={}
        for i,z in enumerate(ker):
            meter.inc(len(z))
            x=sum(a[j]*q for j,q in z.items())
            if x:
                r0[i]=x
        if p.insert(r0,len(lit)) is not None:
            continue
        exact_rows.append({i:c for i,c in enumerate(a) if c})
        lit.append(dict(coordinate=(k,u,m),fixed_bank_row=M.packed(exact_rows[-1]),
                        on_root_kernel=M.packed(r0)))
        doc.update(coefficient_contraction_rows=lit,coefficient_contraction_rank=len(lit),
                   cost_by_stage=dict(meter.buckets))
        K.commit(out,doc)
        if len(lit)==6:
            break
    assert len(lit)==6
    rank,N=cl.exact_kernel(dict(enumerate(rootrows+exact_rows)),len(bank))
    assert (rank,len(N))==(len(bank)-34,34)
    doc['final_coordinate_kernel']=N
    K.commit(out,doc)
    return N

def plus(fixed,free,Q,roots,doc,mt,checkpoint,out):
    """Read the literal signed volume in the free-coordinate chart."""
    E.hash_check('p05_full32_cartan_pinned_theta_eigenlifts-20261204.json',E.EIGEN)
    assert len(free)==len(fixed) and len(Q)==34
    width=len(fixed)
    mt.part='literal_self_reflected_volume'
    mt.stage='verify free-coordinate pivots and signed complement'
    def flip(k):
        u,m=k
        assert len(m)==8
        mp,sg=J.EV.signed_complement(sum(1<<j for j in m))
        s=sg*(-1)**u.bit_count()
        return (u,C.mask_word(mp)),s
    keys,meta=A.chart(3,9,1,mt)
    d=set(keys)
    mt.inc(len(d))
    for k in keys:
        kp,s=flip(k)
        assert kp in d and flip(kp)==(k,s)
    mult=[]
    mat=[]
    for i,k in enumerate(free):
        a=fixed[i].get(k,0)
        assert a and all(not b.get(k,0) for j,b in enumerate(fixed) if i!=j)
        v,sg=flip(k)
        z={j:F(sg*x,a) for j,b in enumerate(fixed) if (x:=b.get(v,0))}
        mt.inc(len(z))
        mult.append(z)
        mat.append(a)
    assert len(mat)==width
    mt.stage='literal fixed-volume certification'
    cols=[{} for _ in fixed]
    for i,r in enumerate(mult):
        for j,x in r.items():
            cols[j][i]=x
    # Compare the signed permutation with its proposed reconstruction at
    # every raw support entry, rather than only comparing pivot samples.
    cost=sum(len(fixed[j]) for col in cols for j in col)
    doc['literal_volume_preflight']=dict(fixed_width=width,raw_chart_size=len(keys),
        fixed_volume_matrix_nnz=sum(map(len,cols)),full_raw_volume_dot_work=cost)
    doc['literal_fixed_volume_free_sites']=free
    doc['literal_fixed_volume_free_pivots']=list(map(str,mat))
    doc['literal_fixed_volume_rows']=[M.packed(r) for r in mult]
    checkpoint()
    for i,col in enumerate(cols):
        mt.stage=('certify signed fixed-volume image',i,width)
        actual={}
        for j,c in col.items():
            mt.inc(len(fixed[j]))
            accum(actual,c,fixed[j])
        mt.inc(len(fixed[i]))
        signed={flip(k)[0]:sg*x for k,x in fixed[i].items() for _,sg in [flip(k)]}
        assert actual==signed
        doc['volume_fixed_columns_certified']=i+1
        if (i+1)%16==0:
            checkpoint()
    def act(x):
        mt.inc(sum(len(mult[j]) for j in range(width)))
        return [sum(c*x[j] for j,c in r.items()) for r in mult]

    b=M.Echelon()
    for i,v in enumerate(Q):
        assert b.insert({j:x for j,x in enumerate(v) if x},i) is None
    stack=roots+[{int(j):F(v) for j,v in q['fixed_bank_row']} for q in doc['coefficient_contraction_rows']]
    JT=[]
    for v in Q:
        jv=act(v)
        assert all(not sum(c*jv[i] for i,c in z.items()) for z in stack)
        assert act(jv)==list(v)
        e=b.read({i:c for i,c in enumerate(jv) if c})
        JT.append([e.get(i,F(0)) for i in range(34)])
    eq={i:{j:x for j in range(34) if (x:=JT[j][i]-(i==j))}
        for i in range(34)}
    k,Pplus=cl.exact_kernel(eq,34)
    assert (k,len(Pplus))==(17,17)
    Nk=[[sum(c*v[j] for c,v in zip(x,Q) if c and v[j]) for j in range(width)] for x in Pplus]
    e=M.Echelon()
    for i,v in enumerate(Nk):
        assert act(v)==v and e.insert({j:c for j,c in enumerate(v) if c},i) is None
    doc.update(literal_volume_kernel_matrix=[[str(x) for x in row] for row in JT],plus_rank=17,
        literal_kernel_preserved_and_J2_is_I=True,stacked_ideal_contraction_rank=len(stack),
        exact_contracted_dimension=34,plus_coordinates_in_contracted_basis=[list(map(str,z)) for z in Pplus],
        signed_plus_basis=[[str(c) for c in z] for z in Nk],
        self_reflected_input_normalization='G(w), not (1+J)G(w)')
    checkpoint()
    return Nk


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    tick=monotonic()
    saved=E.hash_check('p05_full32_cartan_cumulative_85_117_n9r2_final-20261204.json',CARRY)
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',saved['pricing_receipt'])
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert len(saved['rows'])==42 and saved['rows'][:30]==carry['rows']
    cmp=saved['linear_comparison']
    ids=list(map(tuple,saved['column_ids']))
    assert len(ids)==len(set(ids))==NC and ids[-2:]==[('pole',0),('pole',1)]
    assert cmp['rank']==cmp['augmented_rank']==41 and len(cmp['homogeneous_kernel_sparse'])==84
    labels9=[k for k in ids if k[0]==9]
    labels91=[k for k in labels9 if k[1]==1]
    labels92=[k for k in labels9 if k[1]==2]
    assert labels91==[(9,1,i) for i in range(17)] and labels92==[(9,2,i) for i in range(17)]
    requested=104
    item=carry['priced_sites'][str(requested)]
    assert item['site']==base['rows'][requested]['target_coordinate'] and item['site'][:2]==[5,0]
    assert set(map(tuple,item['unresolved_count9_ids']))==set(labels9)
    mt=A.LiveMeter()
    active=None
    doc=dict(schema='p05-cumulative-85-117-9r1-self-plus-and-site104-v1',carry_receipt=CARRY,
        pricing_receipt=saved['pricing_receipt'],base_receipt=H.BASE,rows=saved['rows'].copy(),
        column_ids=ids,linear_comparison=cmp,source_basis_checkpoints=saved['source_basis_checkpoints'],
        requested_site=[requested,item['site']],n9r2_existing_bank=saved['ordered_source_bank'],
        expected_uncontracted=[62,22,40],expected_contraction_rank=6,
        expected_ordered_plus_columns=17,stage='fixed_bank',global_root_rank=0,
        gate_decided=False,preflight={},inherited_homogeneous_directions=84,
        no_prefix_or_previous_valuation2_replay=True,no_9r2_rebuild_or_positive_order=True)
    def checkpoint():
        K.commit(a.out,doc | dict(cost_by_stage=dict(mt.buckets),metered_total=mt.work,
                   elapsed=monotonic()-tick,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    checkpoint()
    try:
        mt.stage='fixed (9,1) stabilizer reconstruction'
        with TemporaryDirectory(prefix='p05-9r1-') as td:
            exe=str(Path(td)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_name(
                'p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            fixed,free=reconstruct(exe,mt,doc,a.out)
        index91=FB.index_bank(fixed,mt)
        doc['fixed_width']=len(fixed)
        doc['target_root_rank']=len(fixed)-40
        checkpoint()
        roots,Q0=FB.cut(fixed,index91,mt,doc,a.out,r=1,goal=len(fixed)-40)
        Q=contraction(fixed,roots,Q0,mt,doc,a.out)
        assert len(Q)==34
        doc['stage']='literal_plus_involution'
        checkpoint()
        plus91=plus(fixed,free,Q,roots,doc,mt,checkpoint,a.out)
        op=a.out.with_name(a.out.stem+'-plus-coordinates.json.gz')
        doc['ordered_plus_source_bank']=gzwrite(op,dict(count=9,r=1,columns=doc['signed_plus_basis'],
            column_ids=labels91,fixed_bank_receipt=doc['fixed_stabilizer_bank']['sha256'],
            normalization='G(w)',root_rank=len(roots),contraction_rank=6,signed_plus_dimension=17))
        doc['stage']='ordered_plus_complete'
        checkpoint()

        bank5=LC.bank(r4)
        c5=[v for r,b in sorted(bank5.items()) for v in b]
        labels5=[(5,r,i) for r,b in sorted(bank5.items()) for i in range(len(b))]
        c7=[]
        labels7=[]
        for r,n in enumerate((15,28,12)):
            meta=doc['source_basis_checkpoints'][f'count7_r{r}']
            path=P/meta['file']
            assert K.sha(path)==meta['sha256']
            b=[{(r0,u,tuple(m)):F(x) for (r0,u,m),x in v}
               for v in json.loads(gzip.decompress(path.read_bytes()))['columns']]
            assert len(b)==n
            c7.extend(b)
            labels7.extend((7,r,i) for i in range(n))
        assert len(c5)==34 and len(c7)==55
        mt.part='source_support_index'
        mt.stage='exact saved source incidence'
        def index(cols):
            out=defaultdict(list)
            for i,col in enumerate(cols):
                mt.inc(len(col))
                for k,c in col.items():
                    out[k].append((i,c))
            return out
        i5,i7=index(c5),index(c7)
        doc['preflight']['exact_regular_support_incidence']=[sum(map(len,i5.values())),sum(map(len,i7.values()))]
        doc['preflight']['distinct_regular_support_sites']=[len(i5),len(i7)]
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        _,pp,_=J.poles()
        tail=[L.lin(v,pp) for v in po['exact_negative_parameter_kernel']]
        w,bind=C.stored_wave()
        assert bind==carry['actual_physical_binding']==base['actual_physical_binding']
        doc['actual_physical_binding']=bind
        aux=tail+[w]
        n5=list(map(W.normal,c5))
        na=list(map(W.normal,aux))
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        groups=defaultdict(list)
        for n,b in ((3,aux),(5,c5)):
            for j,col in enumerate(b):
                for r in {r for r,u,m in col if r+16-len(m)==n}:
                    groups[n,r].append(j)
        readers={}
        def geth(n,r):
            k=(n,r)
            if k not in readers:
                b={3:aux,5:c5,7:c7}[n]
                readers[k]=A.CheckedReader(nodes,[b[j] for j in groups[k]],mt)
            return readers[k]

        def section(vec,n):
            # H has coefficient radical degree +2 and theta degree unchanged,
            # so the leaf count is the actual input count, lower by two.
            out=[F(0)]*{3:3,5:34,7:55}[n]
            for (r,u,m),c in vec.items():
                rr=r-2
                assert rr+16-len(m)==n
                ids0=groups[n,rr]
                if not ids0:
                    continue
                wt=tuple(x-y for x,y in zip(cl.sum_weight(m),L.weights[u]))
                h=hh.get((rr,wt),{})
                if h:
                    z=geth(n,rr).ev(h,u,m,rr)
                    mt.inc(len(ids0))
                    for j,x in zip(ids0,z):
                        out[j]+=c*x
            return out

        def normal(vec,bank):
            out=[F(0)]*len(bank)
            for (r,u,m),c in vec.items():
                key=(r,u,C.mask_word(m))
                mt.inc(len(bank))
                for j,v in enumerate(bank):
                    x=v.get(key)
                    if x:
                        out[j]+=c*x
            return out

        def direct(vec,ind,n):
            out=[F(0)]*n
            for k,c in vec.items():
                js=ind.get(k,())
                mt.inc(len(js))
                for j,x in js:
                    out[j]+=c*x
            return out


        def refl_pullback(vec):
            R={}
            for (r,u,m),c in vec.items():
                if r:
                    continue
                assert 16-len(m)==9
                orig,sg=J.EV.signed_complement(sum(1<<j for j in m))
                assert orig.bit_count()==9
                put_key=(0,u,C.mask_word(orig))
                assert 16-len(put_key[2])==7
                X.put(R,put_key,c*sg*(-1)**u.bit_count())
            return R

        def physical(U0,U1,U2,f2,reads):
            p00=V.pre_d(U0,0)
            p10=V.pre_d(U1,0)
            p11=V.pre_d(U1,1)
            p21=V.pre_d(U2,1)
            h0=section(p00,3)
            h1=section(p10,5)
            h2=section(p11,3)
            h21=section(p21,5)
            h20=section(f2,7)
            b0=normal(U0,na)
            b1=normal(U1,n5)
            b2=normal(U2,n7)
            d05=direct(p00,i5,34)
            d07=direct(p10,i7,55)
            refl=direct(refl_pullback(f2),i7,55)
            out={k:v+a-b-c for k,v,a,b,c in zip(labels5,d05,b1,h1,h21)}
            out.update({k:v+a-b+c for k,v,a,b,c in zip(labels7,d07,b2,h20,refl)})
            out.update(reads)
            out.update({('pole',j):h0[j]-b0[j]+h2[j] for j in (0,1)})
            return [out.get(k,F(0)) for k in ids]+[b0[2]-h0[2]-h2[2]]

        n7=list(map(W.normal,c7))
        # Extend the coefficient-section reader to leading count-seven inputs.
        for j,col in enumerate(c7):
            for r in {r for r,u,m in col if r+16-len(m)==7}:
                groups[7,r].append(j)


        def packed(v):
            return dict(nonzero_left=[(k,str(c)) for k,c in zip(ids,v) if c],target=str(v[-1]))
        def unpack(row):
            v={tuple(k):F(c) for k,c in row['nonzero_left']}
            return [v.get(k,F(0)) for k in ids]+[F(row['target'])]
        mat=list(map(unpack,saved['rows']))
        q=X.X.compiler(mt)

        def load(meta):
            b=(P/meta['file']).read_bytes()
            assert sha256(b).hexdigest()==meta['sha256']
            return json.loads(gzip.decompress(b))
        rb=load(saved['ordered_source_bank'])
        rf=load(saved['fixed_stabilizer_bank'])
        assert rb['fixed_bank_receipt']==saved['fixed_stabilizer_bank']['sha256']
        assert rb['column_ids']==list(map(list,labels92))
        old_fixed=[{(u,tuple(m)):F(x) for (r,u,m),x in col} for col in rf['columns']]
        ii=FB.index_bank(old_fixed,mt)
        rbasis=[list(map(F,v)) for v in rb['columns']]
        site=item['site']
        n,r,u,m=site
        v2=load(item['artifact'])
        assert v2['target']==site
        U2={tuple(k):F(x) for k,x in v2['input_valuation2']}
        F2={(r,u,tuple(w)):F(x) for (r,u,w),x in v2['d0_pullback']}
        mt.part='site104_ordered_count9_restrictions'
        mt.stage='saved site104 functional on ordered 9r1 plus and 9r2'
        def restrict(di,sz,basis,d0):
            tmp=[F(0)]*sz
            for (r0,u0,m0),x in F2.items():
                if r0!=d0:
                    continue
                entries=di.get((u0,m0),())
                mt.inc(len(entries))
                for j,y in entries:
                    tmp[j]+=x*y
            vals=[]
            for w in basis:
                mt.inc(sum(bool(x) for x in w))
                vals.append(sum(x*y for x,y in zip(w,tmp) if x and y))
            return tmp,vals
        f91,v91=restrict(index91,len(fixed),plus91,1)
        f92,v92=restrict(ii,113,rbasis,2)
        art=a.out.with_name(a.out.stem+'-site104-ordered-reads.json.gz')
        doc['site104_restrictions']=gzwrite(art,dict(target=site,
             valuation2_receipt=item['artifact']['sha256'],ordered_9r1_read=list(map(str,v91)),
             ordered_9r2_read=list(map(str,v92)),fixed91_read=list(map(str,f91)),
             fixed92_read=list(map(str,f92))))
        checkpoint()
        mt.part='new_valuation01_stencils'
        ma=sum(1<<j for j in m)
        active=dict(site=site,old_id=requested,source_valuation2_receipt=item['artifact']['sha256'],parts={})
        def product(om,im):
            out={}
            z=q(n,r,u,ma,om)
            label=f'{om},{im}'
            obj=[mpack(z),0,out]
            active['parts'][label]=obj
            for (rr,uu,mm),c in z.items():
                mt.stage=('site104 inner factor',label,obj[1],rr,uu,mm)
                wr=q(n+2*om,rr,uu,mm,im)
                mt.inc(len(wr))
                accum(out,c,wr)
                obj[1]+=1
            return out
        U0=product(0,0).copy()
        accum(U0,1,product(1,-1))
        accum(U0,1,product(-1,1))
        U1=product(0,1).copy()
        accum(U1,1,product(1,0))
        art=a.out.with_name(a.out.stem+'-site104-valuation01.json.gz')
        doc['site104_stencils']=gzwrite(art,dict(target=site,input_valuation0=mpack(U0),
                              input_valuation1=mpack(U1),valuation2_receipt=item['artifact']['sha256']))
        checkpoint()
        mt.part='literal_site104_physical_contraction'
        mt.stage=('complete site104 row',site)
        reads=dict(zip(labels91,v91))|dict(zip(labels92,v92))
        sq=physical(U0,U1,U2,F2,reads)
        row=[v-32*x for v,x in zip(sq,unpack(base['rows'][requested]))]
        doc['rows'].append(dict(target_coordinate=site,order=0,linear_row_index=requested,
             a85_square=packed(sq),**packed(row),stencil_support=[len(U0),len(U1),len(U2)]))
        mat.append(row)
        comp=K.kernel_ids(mat,ids)
        doc['linear_comparison']=comp
        if comp['rank']<comp['augmented_rank']:
            left={j:{i:v[j] for i,v in enumerate(mat) if v[j]} for j in range(NC)}
            _,ker=cl.exact_kernel(left,len(mat))
            v=next(q for q in ker if sum(c*w[-1] for c,w in zip(q,mat)))
            y=[sum(c*w[j] for c,w in zip(v,mat)) for j in range(NC+1)]
            assert not any(y[:-1]) and y[-1]
            doc.update(gate_decided=True,separator=dict(coefficients=v,target=str(y[-1]),
                                                        all_125_columns_checked=True))
        active=None
        doc['stage']='complete_site104'
        checkpoint()
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as ex:
        doc['measured_blocker']=list(ex.args)
        if active is not None:
            for z in active['parts'].values():
                z[-1]=mpack(z[-1])
            doc['reusable_partial_stencils']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),active)
    finally:
        checkpoint()

if __name__=='__main__':
    main()
