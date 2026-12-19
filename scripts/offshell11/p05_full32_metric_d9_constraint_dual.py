#!/usr/bin/env python3
"""Reduce the final raw adjoints modulo the actual right highest equations."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel100_103_two_functionals import (
    A,DOC,P,Q,J,N,L,context,top_projection,verify_paired_literal,fold,compress,graph,
    measure,projection_form,LiteralWeyl,bivector_weyl,ERRORS,sha,mix,
)
from p05_full32_metric_d9_panel81_weyl_crosses import B,Budget,build_masks,fused,literal_check,make_seeds,right_reverse
from p05_full32_metric_b8_two_form_pilot import TwoFrame,inventory
from p05_full32_metric_b8_traceless_block import ew,ROOTS,push
from p05_full32_metric_b8_traceless_shapovalov import read_highs

H=(3,2,1,1,1)
PRE='c38e4bfc322a0950469fc748b95bf20b1262d0e92c3110196baa03b07d60d5ae'
SEALED='6d4469b82b7ae89b4aed5f41841caca60c6e3043ec4c77d436e307169dd273cf'
RAW101='4d610c5bb9fd689ed560f8563ae74942b4db17cdfff826deed57d9200c58a90b'


def highest_rows(path,f,proof):
    assert sha(path)==proof['input_sha256']
    head,*rec=path.read_text().splitlines()
    n,m,expected=map(int,head.split())
    assert (n,m,expected)==(141,205,6)
    old=[]
    for s in rec:
        q,*r=map(int,s.split())
        row=dict(zip(r[::2],r[1::2],strict=True))
        assert q==len(row)
        old.append(row)
    keys=f.basis(ew(tuple(2*t for t in H)))
    h=defaultdict(dict)
    for j,k in enumerate(keys):
        for i,t in enumerate(ROOTS):
            for q,v in f.act(k,t).items():h[i,q][j]=v
        for q,v in f.trace(k):push(h[q],j,v)
    assert [r for r in h.values() if r]==old and len(keys)==n
    return keys,old


def multadd(a,b,s):
    for j,v in b.items():push(a,j,s*v)


class RowSpace:
    """Eliminate with provenance only on the small 141-column actual slice."""
    def __init__(self,rows):
        self.rows=rows
        self.piv={}
        self.work=0
        for j,row in sorted(enumerate(rows),key=lambda a:len(a[1])):
            rem,u=self.reduce(row)
            if not rem:continue
            k=min(rem)
            t=pow(rem[k],-1,P)
            p={j:t}
            multadd(p,u,-t)
            self.piv[k]=({z:c*t%P for z,c in rem.items()},p)
    def reduce(self,row):
        row=row.copy()
        coef={}
        for j in sorted(self.piv):
            s=row.get(j,0)
            if not s:continue
            a,b=self.piv[j]
            self.work+=len(a)+len(b)
            if self.work>Q.CAP:raise RuntimeError(('literal constraint reduction cap',self.work))
            multadd(row,a,-s)
            multadd(coef,b,s)
        return row,coef
    def verify(self,row,rem,coef):
        r=rem.copy()
        for j,v in coef.items():multadd(r,self.rows[j],v)
        assert r==row


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('previous',type=Path)
    p.add_argument('structural',type=Path)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists() and sha(x.previous)==PRE and sha(x.structural)==SEALED
    now=monotonic()
    q=A.load(x.previous)
    assert q['selected_highest']=='32111' and q['selected_type']=='two_form'
    c101=DOC/'p05_full32_metric_d9_literal_101_substitution-20261204.json'
    assert sha(c101)==RAW101 and A.load(c101)['determinant_101']==4160
    carry=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    words,_,rows,wr,top,piv,raw,R,_,U,_,_,W,C,r=context(carry,100)
    assert (L@r%P).tolist()==[51509,25820]
    lw=L@W%P; lc=L@C%P
    out=dict(schema='p05-d9-literal-constraint-row-space-pilot-v1',previous=PRE,structural=SEALED,
             retained101=RAW101,all_selected_crosses_untouched=400,prime=P,cap=Q.CAP,
             residues_only=True,rows=rows,target=[51509,25820],sealed_validation=[],unread={})
    def save():
        out.update(seconds=monotonic()-now,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        file=x.out.with_suffix('.tmp')
        file.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        file.replace(x.out)
    save()
    stage='actual highest and trace system'
    try:
        ref=DOC/'p05_full32_metric_b8_two_form_promote-20261203.json'
        assert sha(ref)=='b9e17955f5692fd68c5818ae7f712ae9efa8fdb29143a2781d104d6c47450562'
        rec=next(b for b in A.load(ref)['blocks'] if b['weight']=='32111')
        proof={s:rec['highest'][v] for s,v in [('E','left'),('R','right')]}
        dst=next(p.parent for p in Path('/tmp').glob('p05*/32111/R-highest.in')
                 if sha(p)==proof['R']['input_sha256'] and sha(p.with_suffix('.out'))==proof['R']['output_sha256']
                 and sha(p.with_name('E-highest.out'))==proof['E']['output_sha256'])
        f=TwoFrame()
        le,un=read_highs(dst,H,f,proof)
        keys,rowsH=highest_rows(dst/'R-highest.in',f,proof['R'])
        ki={k:i for i,k in enumerate(keys)}
        rc=np.array([[u.get(k,0) for u in un] for k in keys],dtype=np.int64)
        assert rc.shape==(141,6) and len(le)==2
        char=next(z for z in inventory() if z['highest_weight']==H)
        assert char['right_multiplicity']==6 and char['left_multiplicity']==2
        for v in le:
            for g in f.F.up:
                z={}
                for a,c in v.items():
                    for k,n in Q.B.B.ext_act(a,g).items():push(z,k,c*n)
                assert not z
        for h in rowsH:
            assert not (np.array(list(h.values()),dtype=np.int64)@rc[list(h)]%P).any()
        RS=RowSpace(rowsH)
        RS0=RS.work
        assert len(RS.piv)==135
        free=sorted(set(range(141))-RS.piv.keys())
        assert J.determinant(rc[free],P)
        info=dict(dimension=141,rows=205,nnz=sum(map(len,rowsH)),rank=len(RS.piv),kernel_columns=6,
                  char_inventory=char,reference=sha(ref),right_highest_input=proof['R']['input_sha256'],
                  right_highest_output=proof['R']['output_sha256'],unit_minor=proof['R']['minor'],
                  left_highest_unit=proof['E']['minor'],left_highest_count=len(le),free_pivots=free,
                  elimination_moves=RS0,raw_highest_keys=keys,raw_constraint_rows=[sorted(d.items()) for d in rowsH])
        out['constraint_system']=info
        ti,ip,tt,topref=N.top_system()
        assert [ti[j] for j in ip]==top
        wl=[words[j] for j in wr]
        lower_pk=N.E.packets(f,wl)
        plainWeyl=LiteralWeyl(f)
        top_pk,_=plainWeyl.packets(A.load(DOC/'p05_full32_metric_top_chart-20261203.json')['chart_rows'],range(42))
        B.S.weyl=bivector_weyl
        stages=[]
        # Only the sealed validation uses the archived native change matrix.
        ort=np.array(rec['normalization']['normalization'],dtype=np.int64)
        normalized=rc@ort.T%P
        norms=np.array(rec['normalization']['unit_norms'],dtype=np.int64)
        certified=q['read_axes']
        ids0=[('two_form','32111',0,j) for j in range(6)]
        assert list(map(list,ids0))==q['selected_ids']
        for j in range(2):
            pp=fold(lower_pk,lw[j],0)
            z,s=compress(pp,H,emit=True,nrows=1,work_cap=Q.CAP)
            a0=certified[j]
            assert z['compressed_packet_digest']==q['preflights'][1]['axes'][j]['compressed_packet_sha256']
            path=x.previous.with_name(x.previous.stem+f'-L{j+1}-dots.json')
            assert sha(path)==a0['dot_table'] and a0['literal_signed_branch']['compared_nonzero']
            pkt=[(0,k,k,dict(y),dict(e[0]),()) for k,y,e in s]
            stages.append((pkt,z,A.load(path)))
        old_targets=[{z[2] for z in pk} for pk,_,_ in stages]
        def covector(f,plan,pk,gg,dots,cc):
            u,p=make_seeds(f,plan,gg,dots,pk,Q.CAP-cc.used)
            cc.meter('right_seed_assembly',p['moves'])
            a,r=right_reverse(f,plan,u,cc)
            assert set(a)<=set(ki)
            return {ki[k]:z for k,z in a.items()},p,r
        stage='sealed signed dot contraction without old left replay'
        old_plan=Q.FactoredPlan(f,H,old_targets[0])
        for j,(pkt,z,dots) in enumerate(stages):
            saved_plan=old_plan if old_targets[j]==old_targets[0] else Q.FactoredPlan(f,H,old_targets[j])
            gr=graph(saved_plan,pkt)
            cc=Budget(sum(z['arithmetic_work']))
            g,a0,a1=covector(f,saved_plan,pkt,gr[0],{tuple(d[:2]):d[2] for d in dots},cc)
            h=np.array([g.get(i,0) for i in range(141)],dtype=np.int64)
            v=(h@normalized*np.array([pow(int(n),-1,P) for n in norms]))%P
            assert v.tolist()==certified[j]['pairing_raw'] and v.any()
            # The sealed top is supplied as an equivalent representative on
            # ker H, with free-slot extension; it is not used for the new map.
            tr=np.array([(lc[j]@(U@tt[:,ti.index(k)]%P))%P for k in ids0],dtype=np.int64)
            pp0=(tr*norms%P)@Q.T.inverse(ort.T)%P
            cf=pp0@Q.T.inverse(rc[free])%P
            assert np.array_equal(cf@rc[free]%P,pp0)
            w=g.copy()
            multadd(w,{z:int(a) for z,a in zip(free,cf,strict=True) if a},-1)
            rem,lam=RS.reduce(w);RS.verify(w,rem,lam)
            assert not rem
            out['sealed_validation'].append(dict(functional=j+1,raw_matched=v.tolist(),top_raw_expected=tr.tolist(),
                archived_norms=norms.tolist(),dot_receipt=certified[j]['dot_table'],new_right_only_moves=cc.used,
                top_free_slot_representative=sorted(zip(free,cf.tolist())),raw_covector=sorted(w.items()),
                row_span_multipliers=sorted(lam.items()),new_left_work=0))
            save()
        stage='one unread actual left-1 linear map shared over both functionals'
        d=out['unread']
        ids=[('two_form','32111',1,j) for j in range(6)]
        d.update(ids=ids,right_basis_built=False,linear_map_scale='raw unnormalized highest vector',
                 same_detector_target=[51509,25820],freeze_modalities=['direct'])
        pps=[fold(lower_pk,lw[i],i)+fold(top_pk,-lc[i]%P,i) for i in range(2)]
        # Same abstract root dictionary for both axes, one plan, one actual
        # left traverse. No highest Gram matrix is needed for row(H).
        z,src=compress(pps[0]+pps[1],H,emit=True,nrows=2,work_cap=Q.CAP)
        pkt=[];ax=[]
        for w,y,e in src:
            for i,r0 in enumerate(e):
                if r0:
                    pkt.append((0,w,w,dict(y),dict(r0),()))
                    ax.append(i)
        target=[{r[2] for r,a in zip(pkt,ax,strict=True) if a==i} for i in range(2)]
        save()
        same=target[0]==target[1]
        plan=Q.FactoredPlan(f,H,target[0]|target[1])
        initial_plan_work=plan.work
        d.update(abstract_root_plan_work=initial_plan_work,identical_target_weight_sets=same,
                 two_axis_packet_counts=[ax.count(0),ax.count(1)],compressed_packet_sha256=z['compressed_packet_digest'],
                 identical_plan_work_if_unshared=2*initial_plan_work if same else None,
                 target_weight_dimensions=[(int(w),plan.sizes[w]) for w in sorted(plan.targets)])
        gr=graph(plan,pkt)
        c=Budget(sum(z['arithmetic_work']))
        data,masks,mp=build_masks(f,plan,pkt,gr,c,{})
        d['before_left_moves']=c.used
        d['mask_proof']=mp
        save()
        dots,nodes=fused(f,plan,pkt,le[1],gr,data,masks,c,{})
        d['left_once_moves']=c.used-d['before_left_moves']
        d['signed_literal_control']=literal_check(f,plan,pkt,le[1],gr[0],dots,nodes,c)
        assert d['signed_literal_control']['compared_nonzero']
        d['constraint_reductions']=[]
        raw_cov=[]
        for i in range(2):
            rr0={}
            p2=[p for j,p in enumerate(pkt) if ax[j]==i]
            ind={j:i0 for i0,j in enumerate(j for j in range(len(pkt)) if ax[j]==i)}
            for (j,k),v in dots.items():
                if k in ind:rr0[j,ind[k]]=v
            gr2=graph(plan,p2)
            start=c.used
            g,aa,bb=covector(f,plan,p2,gr2[0],rr0,c)
            raw_cov.append(g)
            rem,lam=RS.reduce(g);RS.verify(g,rem,lam)
            Z=np.array([g.get(j,0) for j in range(141)],dtype=np.int64)
            u=(Z@rc%P).tolist()
            assert bool(rem)==any(u)
            d['constraint_reductions'].append(dict(axis=i+1,raw_covector=sorted(g.items()),
                row_span_multipliers=sorted(lam.items()),remainder=sorted(rem.items()),
                restriction_on_raw_free_basis=u,seed=aa,transpose=bb,right_moves=c.used-start))
            save()
        d['charged_total']=c.used
        d['shared_abstract_work_including_packet_solves']=plan.work
        paired=np.array([a['restriction_on_raw_free_basis'] for a in d['constraint_reductions']],dtype=np.int64)
        k=Q.B.minor(paired)['rank']
        d['rank_increase']=k
        d['all_six_unread_rights_annihilated']=k==0
        if k:
            # Preserve an admissible explicit vector and correct native norm.
            # The next read is a bounded, missing-cell literal check of this
            # same generator, not a promotion from the dual projection.
            normalized_now=paired@ort.T%P
            j=next(j for j in range(6) if np.any(normalized_now[:,j]))
            v=mix(un,ort[j])
            n=int(norms[j]); pair=normalized_now[:,j]*pow(n,-1,P)%P
            assert n==projection_form(f,v,bivector_weyl(f,v))
            d['candidate']=dict(id=ids[j],highest_coefficients=[[list(k),x] for k,x in sorted(v.items())],
                                norm=n,pair=pair.tolist(),binary_unit_minor=proof['R']['minor'])
            save()
            g0=defaultdict(list)
            for k,*t in lower_pk:g0[k].append((0,*t))
            known=(raw.get(ids[j],[])+[None]*len(wr))[:len(wr)]
            rs0=[]
            d['literal_materialization']=rs0
            for k,i in enumerate(wr):
                if known[k] is not None:continue
                p0=g0[k]
                z,s=compress(fold(p0,[1],0),H,emit=True,nrows=1,work_cap=Q.CAP)
                a=dict(row=i,ids=[ids[j]])
                rs0.append(a)
                if not s:a['values']=[0]
                else:
                    pk0=[(0,k,k,dict(y),dict(e[0]),()) for k,y,e in s]
                    pl=Q.FactoredPlan(f,H,{x0[2] for x0 in pk0})
                    g1=graph(pl,pk0)
                    measure(f,p0,[1],H,le[1],[v],[n],[ids[j]],a,save,
                            x.out.with_name(x.out.stem+f'-row{i}-dots.json'),prepared=(z,pk0,pl,g1),
                            weyl_form=bivector_weyl)
                    if 'values' not in a:raise RuntimeError((i,a.get('blocker')))
                known[k],=a['values']
            co=tt[:,ti.index(ids[j])]
            full=verify_paired_literal(L,W,C,np.asarray(known,dtype=np.int64),U@co%P,pair)
            d['literal_verified_gain']=dict(id=ids[j],four_vector=full.tolist(),pair=pair.tolist())
        save()
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
        save()


if __name__=='__main__':
    main()
