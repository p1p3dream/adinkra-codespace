#!/usr/bin/env python3
"""Resume the eleven unread negative cumulative Casimir rows, with sparse support."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117 as H

K,V,LC,P,E,S,C,W,L,J,M,B,cl,A=H.K,H.V,H.LC,H.P,H.E,H.S,H.C,H.W,H.L,H.J,H.M,H.B,H.cl,H.A
N=125
CARRY='cf43ef52f45d71feee298306d0c62ee16c65319d050abcc17ec5134d70a8371b'
put,accum=M.put,M.accum


def compiler(meter):
    """Same point-action stencil, factoring transposes independent of the site."""
    p,full,tan=S.tangent()
    gens,_=E.matrix()
    groups=[]
    def pck(v):
        return tuple(sorted(v.items()))
    for a,b,v,ts,n in gens:
        if b!=9:
            continue
        jets=[]
        for s in (0,1):
            mat={(i,j):-x for r,i,j,x in v if r==s}
            j=S.act_vec(mat,p)
            tsj=tan.read(j)
            same=S.combine(full,tsj)
            assert S.act_vec(same,p)==j
            jets.append((mat,j,tsj,same))
        twists={}
        for i,j in ((0,0),(0,1),(1,0),(1,1)):
            d=S.act_vec(jets[j][0],jets[i][1])
            accum(d,-1,S.act_vec(jets[j][3],jets[i][1]))
            c=tan.read(d)
            assert S.act_vec(S.combine(full,c),p)==d
            twists[i,j]=pck(c)
        groups.append((n,[pck(v[2]) for v in jets],twists,tuple(ts.items())))
    assert len(groups)==9

    @lru_cache(None)
    def matrices(rot):
        T=S.combine(L.gs,dict(rot))
        a=[{} for _ in range(16)]
        for (i,j),x in T.items():
            a[j][i]=x
        s=[cl.pc.spinlift(a,v) for v in range(256)]
        meter.inc(sum(map(len,s))+sum(map(len,a)))
        return cl.pc.transpose(s),cl.pc.transpose(a)

    @lru_cache(maxsize=32768)
    def wedge(rot,m):
        out=tuple((sum(1<<j for j in w),x)
                  for w,x in B.exterior(C.mask_word(m),matrices(rot)[1]).items())
        meter.inc(len(out))
        return out

    @lru_cache(maxsize=48000)
    def th(c,u,m,r):
        rot=tuple((i,v) for i,v in c if i<36)
        out={(v,m):x for v,x in matrices(rot)[0][u].items()}
        for n,x in wedge(rot,m):
            put(out,(u,n),x)
        s=dict(c)
        put(out,(u,m),(4-r)*s.get(36,0)+r*s.get(37,0))
        meter.inc(len(out))
        return out

    @lru_cache(maxsize=65536)
    def rpre(i,u,m):
        return tuple(E.r_pre(i,u,m))

    @lru_cache(maxsize=48000)
    def rt(a,order,u,m):
        out={}
        for (r,i,j),v in groups[a][3]:
            d=order-r
            if d<0:
                continue
            for p,x,n,c in rpre(i,u,m):
                if p>d:
                    continue
                for q,y,o,z in rpre(j,x,n):
                    meter.inc()
                    if p+q==d:
                        put(out,(y,o),v*c*z)
        return out

    def square(a,p,q,u,m,r):
        _,ts,cs,_=groups[a]
        out=th(cs[p,q],u,m,r).copy()
        stage=th(ts[q],u,m,r).copy()
        accum(stage,1,rt(a,q,u,m))
        for (v,n),c in stage.items():
            x=th(ts[p],v,n,r)
            y=rt(a,p,v,n)
            meter.inc(len(x)+len(y))
            accum(out,c,x)
            accum(out,c,y)
        return out

    @lru_cache(maxsize=4096)
    def row(n,r,u,m,mode):
        assert mode in (-1,0,1)
        out={(r,u,m):F(-13)} if mode==0 else {}
        if mode==0:
            radii=range(max(0,r-1),min(4,r+1)+1)
            powers=((0,1),(1,0))
        elif mode==1:
            radii=range(r,min(4,r+2)+1)
            powers=((0,0),)
        else:
            radii=range(max(0,r-2),r+1)
            powers=((1,1),)
        for a,(norm,*_) in enumerate(groups):
            sc=F(-4,norm)
            for rr in radii:
                need=16+rr-n-2*mode
                if not 0<=need<=16:
                    continue
                for p,q in powers:
                    for (u0,m0),c in square(a,p,q,u,m,rr).items():
                        if m0.bit_count()==need and u0.bit_count()%2==(4-need)%2:
                            put(out,(rr,u0,m0),sc*c)
        return out
    return row


def mpack(v):
    return [(k,str(x)) for k,x in sorted(v.items())]


def gzwrite(path,data):
    b=gzip.compress(json.dumps(data,sort_keys=True,separators=(',',':')).encode(),mtime=0)
    temp=path.with_suffix('.tmp')
    temp.write_bytes(b)
    temp.replace(path)
    return dict(file=path.name,sha256=sha256(b).hexdigest(),compressed_bytes=len(b))


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    a=parser.parse_args()
    assert not a.out.exists()
    clock=monotonic()
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117-20261204.json',CARRY)
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert len(carry['rows'])==15 and carry['column_ids']==base['column_ids']
    assert len(carry['linear_comparison']['homogeneous_kernel_sparse'])==111
    assert carry['linear_comparison']['rank']==carry['linear_comparison']['augmented_rank']==14
    ids=list(map(tuple,carry['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==N and ids[-2:]==[('pole',0),('pole',1)]
    schedule=carry['ordered_negative_targets']
    assert len(schedule)==26 and all(site[0]==3 for _,site in schedule[15:])
    assert schedule[15]==[15,[3,1,63,[0,1,2,3,5,6,7,8,9,11,12,13,14,15]]]

    def unpack(row):
        z={tuple(k):F(v) for k,v in row['nonzero_left']}
        return [z.get(k,F(0)) for k in ids]+[F(row['target'])]
    panel=list(map(unpack,carry['rows']))
    doc={k:carry[k] for k in ('base_receipt','singleton_pencil','column_ids','roots','product',
        'domain_receipt','pole_receipt','negative_layers','source_basis_checkpoints',
        'singleton_equations_not_replayed','projected_rectangle_not_squared','leading_target_preflight',
        'leading_evaluation_sites','leading_evaluation_matrix','ordered_negative_targets')}
    bound=S.CAP
    assert bound==15_000_000
    oldcost=carry['metered_total']
    doc.update(schema='p05-cartan-cumulative-85-117-suffix-v1',carry_receipt=CARRY,
               rows=carry['rows'].copy(),linear_comparison=carry['linear_comparison'],
               gate_decided=False,independent_full_carry=True,no_prefix_physical_replay=True,
               no_constant_or_positive_order=True,saved_stencils={},
               preflight=dict(unread_targets=schedule[15:],expected_rows=11,
                    expected_by_r={'0':7,'1':4},work_cap=bound,
                    prior_total_including_capped_tail=oldcost,
                    extrapolation_using_prior_nonleading_cost=(oldcost-1579273)*11//13,
                    extrapolation_is_not_a_bound=True,regular_source_upper_counts=[34,55],pole_inputs=2))
    mt=A.LiveMeter()
    state=None
    def checkpoint():
        doc.update(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                   elapsed=monotonic()-clock,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        K.commit(a.out,doc)
    checkpoint()
    try:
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
                b=aux if n==3 else c5
                readers[k]=A.CheckedReader(nodes,[b[j] for j in groups[k]],mt)
            return readers[k]

        def section(vec,n):
            # H has coefficient radical degree +2 and theta degree unchanged,
            # so the leaf count is the actual input count, lower by two.
            out=[F(0)]*(3 if n==3 else 34)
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

        def physical(U0,U1):
            F0=V.pre_d(U0,0)
            F1=V.pre_d(U1,0)
            F2=V.pre_d(U1,1)
            R0=section(F0,3)
            R1=section(F1,5)
            R2=section(F2,3)
            Q0=normal(U0,na)
            Q1=normal(U1,n5)
            d0=direct(F0,i5,34)
            d1=direct(F1,i7,55)
            out={k:v+x-y for k,v,x,y in zip(labels5,d0,Q1,R1)}
            out.update(zip(labels7,d1))
            out.update({('pole',i):R0[i]-Q0[i]+R2[i] for i in (0,1)})
            return [out.get(k,F(0)) for k in ids]+[Q0[2]-R0[2]-R2[2]]

        def packed(v):
            return dict(nonzero_left=[(k,str(c)) for k,c in zip(ids,v) if c],target=str(v[-1]))

        q=compiler(mt)
        mt.part='independent_stencil_control'
        mt.stage='same unread first-site first-factor identity'
        _,(_,r,u,m)=schedule[15]
        control=V.compiler(mt)(u,tuple(m),r,3)
        assert tuple(q(3,r,u,sum(1<<j for j in m),s) for s in (0,1))==control
        doc['control_first_unread_A0_and_Aminus1_literal_equality']=True
        checkpoint()

        for i,(old_id,site) in enumerate(schedule[15:],15):
            nn,r,u,m=site
            assert nn==3 and list(site)==base['rows'][old_id]['target_coordinate']
            mt.part='suffix_product_stencils'
            mt.stage=('outer factors',i,site)
            ma=sum(1<<j for j in m)
            state=dict(row=i,site=site,outer0={},outer_minus={},parts={})
            x0=q(3,r,u,ma,0)
            state['outer0']=x0
            xm=q(3,r,u,ma,1)
            state['outer_minus']=xm
            def compose(name,v,count,mode):
                a0={}
                done=0
                pair=[[k,str(x)] for k,x in v.items()]
                state['parts'][name]=[count,mode,pair,done,a0]
                for (rr,uu,mm),c in v.items():
                    mt.stage=('inner factor',i,site,name,done,(rr,uu,mm))
                    z=q(count,rr,uu,mm,mode)
                    mt.inc(len(z))
                    accum(a0,c,z)
                    done+=1
                    state['parts'][name][3]=done
                return a0
            U0=compose('0_minus',x0,3,1).copy()
            accum(U0,1,compose('minus_0',xm,5,0))
            U1=compose('minus_minus',xm,5,1)
            assert all(rr+16-mm.bit_count()==5 for rr,uu,mm in U0)
            assert all(rr+16-mm.bit_count()==7 for rr,uu,mm in U1)
            mt.part='suffix_product_contractions'
            mt.stage=('sparse product contractions',i,site)
            spath=a.out.with_name(a.out.stem+f'-row{i}-stencils.json.gz')
            doc['saved_stencils'][i]=gzwrite(spath,dict(target=site,input_valuation0=mpack(U0),
                                                      input_valuation1=mpack(U1)))
            checkpoint()
            sq=physical(U0,U1)
            val=[v-32*x for v,x in zip(sq,unpack(base['rows'][old_id]))]
            doc['rows'].append(dict(target_coordinate=site,order=-1,linear_row_index=old_id,
                                    a85_square=packed(sq),**packed(val),stencil_support=[len(U0),len(U1)]))
            panel.append(val)
            comp=K.kernel_ids(panel,ids)
            doc['linear_comparison']=comp
            if comp['rank']<comp['augmented_rank']:
                L0={k:{j:v[k] for j,v in enumerate(panel) if v[k]} for k in range(N)}
                _,ker=cl.exact_kernel(L0,len(panel))
                z=next(v for v in ker if sum(c*b[-1] for c,b in zip(v,panel)))
                y=[sum(c*b[j] for c,b in zip(z,panel)) for j in range(N+1)]
                assert not any(y[:-1]) and y[-1]
                doc.update(gate_decided=True,separator=dict(coefficients=z,target=str(y[-1]),
                                                            all_125_columns_checked=True))
            state=None
            checkpoint()
            if doc['gate_decided']:
                break
        doc['complete_negative_layer']=len(doc['rows'])==26
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        if state is not None:
            state['outer0']=mpack(state['outer0'])
            state['outer_minus']=mpack(state['outer_minus'])
            for part in state['parts'].values():
                part[-1]=mpack(part[-1])
            doc['reusable_partial_stencils']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),state)
    finally:
        doc['unread_target_suffix']=schedule[len(doc['rows']):]
        checkpoint()


if __name__=='__main__':
    main()
