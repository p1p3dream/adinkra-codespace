#!/usr/bin/env python3
"""Build only the ordered (9,2) source and complete the twelve supported rows."""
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

import p05_full32_cartan_cumulative_85_117_constant as X
import p05_full32_cartan_85_fixed_n7r1 as FB

K,V,LC,P,E,S,C,W,L,J,M,B,cl,A,H=(X.K,X.V,X.LC,X.P,X.E,X.S,X.C,X.W,X.L,X.J,X.M,X.A.B,X.cl,X.A,X.H)
put,accum=M.put,M.accum
mpack,gzwrite=X.mpack,X.gzwrite
CARRY='fbb0cd5df271f59374d63abe01e04ed3e8ac70d4043b89f10406b232c256ddeb'
NC=125


def reconstruct(exe,meter,doc,out):
    meter.part='trace_first_reconstruction'
    r,g,n=2,3,9
    a=g-r
    keys,meta=A.chart(g,n,r,meter)
    assert (len(keys),meta['ambient'],meta['Cartan'],meta['ideal'])==(21380,59,21,38)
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
    assert len(free)>=38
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
    bp_hash=K.pstore(bp,[{(2,*k):v for k,v in col.items()} for col in bank],meta)
    doc.update(fixed_stabilizer_bank=dict(file=bp.name,sha256=bp_hash,**meta),
               stage='fixed_stabilizer_bank_bound')
    K.commit(out,doc)
    if sum(map(len,bank))>=FB.LIVE:
        raise S.Bound(('saved fixed-bank live incidence limit',sum(map(len,bank)),FB.LIVE))
    return bank

def contraction(bank,rootrows,rootker,meter,doc,out):
    # Read the coefficient contraction through the fixed bank. On its
    # 38-dimensional exact root kernel every value is genuinely global.
    meter.part='contraction_rows_on_fixed_root_kernel'
    meter.stage='twenty-one coefficient contraction rows'
    f=M.Coefficients()
    cw,nodes,orb=W.orbit(f)
    con=W.target_rows(f,cw,orb)[1]
    fixed=[{(2,*k):c for k,c in v.items()} for v in bank]
    R=A.CheckedReader(nodes,fixed,meter)
    exact_rows=[]
    p=M.Echelon()
    lit=[]
    ker=[{i:v for i,v in enumerate(z) if v} for z in rootker]
    for k,u,m,r,ev in J.rows(con,9,2):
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
        if len(lit)==21:
            break
    assert len(lit)==21
    rank,N=cl.exact_kernel(dict(enumerate(rootrows+exact_rows)),len(bank))
    assert (rank,len(N))==(len(bank)-17,17)
    doc['final_coordinate_kernel']=N
    K.commit(out,doc)
    return N

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    tick=monotonic()
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',CARRY)
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    rr=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',rr['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert len(carry['rows'])==30 and carry['column_ids']==base['column_ids']
    comp=carry['linear_comparison']
    assert comp['rank']==comp['augmented_rank']==29 and len(comp['homogeneous_kernel_sparse'])==96
    ids=list(map(tuple,carry['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==NC and ids[-2:]==[('pole',0),('pole',1)]
    labels9=[k for k in ids if k[:2]==(9,2)]
    assert labels9==[(9,2,i) for i in range(17)]
    plans=[(int(i),row) for i,row in carry['priced_sites'].items()
           if row['unresolved_count9_ids']==list(map(list,labels9))]
    plans.sort()
    assert [i for i,row in plans]==list(range(26,37))+[48]
    assert not any(set(map(tuple,z['unresolved_count9_ids']))&{(9,1,i) for i in range(17)} for _,z in plans)
    mt=A.LiveMeter()
    doc=dict(schema='p05-cumulative-85-117-9r2-supported-constant-v1',
        carry_receipt=CARRY,base_receipt=H.BASE,column_ids=ids,rows=carry['rows'].copy(),
        linear_comparison=comp,expected_uncontracted=[59,21,38],expected_contraction_rank=21,
        expected_ordered_columns=17,stage='fixed_bank',global_root_rank=0,
        supported_site_order=[i for i,row in plans],new_stencils={},gate_decided=False,
        source_basis_checkpoints=carry['source_basis_checkpoints'],preflight={},
        inherited_directions=96,no_r1_source_build=True,no_negative_or_prefix_replay=True,
        no_old_valuation2_stencil_replay=True,no_constant_site82_or104_restart=True)
    active=None
    def checkpoint():
        doc.update(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                   elapsed=monotonic()-tick,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        K.commit(a.out,doc)
    checkpoint()
    try:
        mt.stage='fixed bank reconstruction'
        with TemporaryDirectory(prefix='p05-9r2-') as tmp:
            exe=str(Path(tmp)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_name(
                'p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            fixed=reconstruct(exe,mt,doc,a.out)
        key=FB.index_bank(fixed,mt)
        doc['fixed_width']=len(fixed)
        doc['target_root_rank']=len(fixed)-38
        checkpoint()
        roots,Q=FB.cut(fixed,key,mt,doc,a.out,r=2,goal=len(fixed)-38)
        assert len(Q)==38 and len(roots)==len(fixed)-38
        Nk=contraction(fixed,roots,Q,mt,doc,a.out)
        assert len(Nk)==17
        zpath=a.out.with_name(a.out.stem+'-ordered-source-coordinates.json.gz')
        doc['ordered_source_bank']=gzwrite(zpath,dict(count=9,r=2,columns=Nk,
            column_ids=labels9,fixed_bank_receipt=doc['fixed_stabilizer_bank']['sha256'],
            root_rank=len(roots),contraction_rank=21))
        doc['stage']='ordered_source_complete_restrict_without_expansion'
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

        def physical(U0,U1,U2,f2,n9):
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
            out.update(zip(labels9,n9))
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
        mat=list(map(unpack,carry['rows']))
        q=X.X.compiler(mt)
        for old_id,item in plans:
            site=item['site']
            assert site==base['rows'][old_id]['target_coordinate']
            n,r,u,m=site
            assert n==5
            mt.stage=('read saved valuation2 stencil',old_id)
            src=item['artifact']
            raw=(P/src['file']).read_bytes()
            assert sha256(raw).hexdigest()==src['sha256']
            src0=json.loads(gzip.decompress(raw))
            assert src0['target']==site
            U2={tuple(k):F(x) for k,x in src0['input_valuation2']}
            F2={(r,u,tuple(w)):F(x) for (r,u,w),x in src0['d0_pullback']}
            assert not any(r==1 for r,u,w in F2)
            mt.part='literal_9r2_row_restrictions'
            n9_fixed=[F(0)]*len(fixed)
            for (r0,u0,m0),x in F2.items():
                if r0!=2:
                    continue
                members=key.get((u0,m0),())
                mt.inc(len(members))
                for j,c in members:
                    n9_fixed[j]+=x*c
            n9=[]
            for row in Nk:
                mt.inc(sum(bool(x) for x in row))
                n9.append(sum(a*v for a,v in zip(row,n9_fixed) if a and v))
            # Only missing valuation-zero and valuation-one stencils are built.
            mt.part='new_valuation01_stencils'
            ma=sum(1<<j for j in m)
            active=dict(site=site,old_id=old_id,valuation2_sha256=src['sha256'],parts={})
            def product(om,im):
                z=q(n,r,u,ma,om)
                ans={}
                obj=[mpack(z),0,ans]
                tag=f'{om},{im}'
                active['parts'][tag]=obj
                for (rr,uu,mm),c in z.items():
                    mt.stage=('inner new valuation01 factor',old_id,tag,obj[1],(rr,uu,mm))
                    wr=q(n+2*om,rr,uu,mm,im)
                    mt.inc(len(wr))
                    accum(ans,c,wr)
                    obj[1]+=1
                return ans
            U0=product(0,0).copy()
            accum(U0,1,product(1,-1))
            accum(U0,1,product(-1,1))
            U1=product(0,1).copy()
            accum(U1,1,product(1,0))
            sp=a.out.with_name(a.out.stem+f'-site{old_id}-valuation01.json.gz')
            doc['new_stencils'][old_id]=gzwrite(sp,dict(target=site,
                    input_valuation0=mpack(U0),input_valuation1=mpack(U1),
                    source_valuation2_receipt=src['sha256'],
                    leaf_9r2_fixed_support=[(j,str(v)) for j,v in enumerate(n9_fixed) if v],
                    ordered_9r2_read=list(map(str,n9))))
            checkpoint()
            mt.part='full_sparse_row_contraction'
            mt.stage=('constant row',old_id,site)
            sq=physical(U0,U1,U2,F2,n9)
            row=[v-32*w for v,w in zip(sq,unpack(base['rows'][old_id]))]
            assert not any(x for k,x in zip(ids,row) if k[:2]==(9,1))
            doc['rows'].append(dict(target_coordinate=site,order=0,linear_row_index=old_id,
                a85_square=packed(sq),**packed(row),stencil_support=[len(U0),len(U1),len(U2)]))
            mat.append(row)
            comp=K.kernel_ids(mat,ids)
            doc['linear_comparison']=comp
            if comp['rank']<comp['augmented_rank']:
                L0={j:{i:v[j] for i,v in enumerate(mat) if v[j]} for j in range(NC)}
                _,ker=cl.exact_kernel(L0,len(mat))
                l=next(z for z in ker if sum(c*b[-1] for c,b in zip(z,mat)))
                y=[sum(c*b[j] for c,b in zip(l,mat)) for j in range(NC+1)]
                assert not any(y[:-1]) and y[-1]
                doc.update(gate_decided=True,separator=dict(coefficients=l,target=str(y[-1]),
                                                            all_125_columns_checked=True))
            active=None
            checkpoint()
            if doc['gate_decided']:
                break
        doc['complete_12_site_sweep']=len(doc['rows'])==42
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as ex:
        doc['measured_blocker']=list(ex.args)
        if active is not None:
            for v in active['parts'].values():
                v[-1]=mpack(v[-1])
            doc['reusable_partial_stencils']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),active)
    finally:
        doc['remaining_supported_sites']=doc['supported_site_order'][len(doc['rows'])-30:]
        checkpoint()

if __name__=='__main__':
    main()
