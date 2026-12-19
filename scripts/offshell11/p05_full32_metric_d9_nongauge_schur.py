#!/usr/bin/env python3
"""Final Schur read on sealed direct B8 nonpivots with sparse top correction."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from time import monotonic
import hashlib
import json

import numpy as np

import p05_full32_metric_d9_compact_panel_gauge_join as R
import p05_full32_metric_d9_compact_eval_basis as E
import p05_full32_metric_b8_curvature_pilot as O
import p05_full32_metric_d9_momentum_orbit_join as J
import p05_full32_metric_d9_momentum_orbit_schur as Z
import p05_full32_metric_d9_momentum_transpose_d2 as X
import p05_full32_metric_b8_two_form_continue as K
from p05_full32_metric_b8_traceless_shapovalov import read_highs, weyl

Q,S,A,W=R.Q,R.S,R.A,R.W
P=Q.P

ORBIT_SHA='354a1617834cd66385f8e22d96041f730e476e9a6450185c95d55ae2531a3ce4'
COMPACT_GAUGE_SHA='862520d33af3f6e2abf714f70c6189b922bba94681a0dd162287ffb9bddfaee0'
PANEL_SHA='059a9a6be65696d13d3f05e32d9ae1ffab180394e7a9013cb7e374b5003f2e00'


def row_system(orbit,gauge):
    assert W.digest(orbit)==ORBIT_SHA and W.digest(gauge)==COMPACT_GAUGE_SHA
    u=A.load(orbit)
    v=A.load(gauge)
    assert u['coupled_unit']==v['old_unit']==47199
    prior_q1,prior_q2=v['new_columns'][0][3]
    assert [prior_q1,prior_q2]==[10797,21773]
    ratio=prior_q2*pow(prior_q1,-1,P)%P
    assert ratio==3813 and 47199*prior_q1%P==50786
    YB=np.array(u['baseline_row_coefficients'],dtype=np.int64)
    YC=np.array(v['yc'],dtype=np.int64)
    S0=np.array(v['z'],dtype=np.int64)
    Bhat=np.array([u['schur_columns'][i][3] for i in u['schur_minor']['cols']],dtype=np.int64).T
    CH=np.array(v['ch'],dtype=np.int64)
    assert J.determinant(Bhat,P)==18556
    assert np.array_equal(CH,S0@Bhat%P)
    pair=np.column_stack((-YC+S0@YB,-S0,np.eye(2,dtype=np.int64)))%P
    final=np.array([-ratio,1],dtype=np.int64)@pair%P
    words=[Q.ROWS[i] for i in J.ROW_IDS]+J.WORDS+R.OUTER
    assert len(words)==len(final)==10 and len(set(words))==10
    return words,final,dict(old_unit=50786,last_gain=[prior_q1,prior_q2],ratio=ratio,
          older_schur=Bhat.tolist(),new_eight_corrected_pair=pair.tolist())


def top_system():
    d=Q.DOC
    f=d/'p05_full32_metric_b8_curvature_pilot-20261203.json'
    seal=A.load(f)
    col,r,_,ids=O.genuine_join(d)
    ids.append(('weyl','40000',0,0))
    Z0=np.column_stack((col,seal['full_column']))
    piv=[ids.index(tuple(j)) for j in seal['selected_genuine_id_certificate']['selected_genuine_ids']]
    T0=Z0[:,piv]
    assert np.array_equal(T0,seal['genuine_chart_square_in_natural_row_order'])
    assert J.determinant(T0,P)==8949
    choices=Q.T.inverse(T0)@Z0%P
    assert np.array_equal(T0@choices%P,Z0)
    return ids,piv,choices,W.digest(f)


class Reader:
    def __init__(self,words,row):
        self.words,self.row=words,row
        self.f=Q.B.Frame()
        self.tf=None
        self.pp=Z.fold(E.packets(self.f,words),row,0)
        self.top=Q.DATA['modular_top']['scalar_top_blocks']
        d=Q.DOC/'p05_full32_metric_b8_traceless_block-20261203.json'
        self.s2={r['weight']:r['proof'] for r in A.load(d)['blocks']}
        self.slices={r['weight']:r for r in A.load(Q.DOC/'p05_full32_metric_b8_traceless_slices-20261203.json')['blocks']}
        self.twos={r['weight']:r for r in A.load(Q.DOC/'p05_full32_metric_b8_two_form_continue-20261203.json')['blocks']}
        self.data={}
        self.plans={}
        self.right={}
        self.left={}
        self.family_used=Counter()

    def frame(self,typ):
        if typ=='two_form':
            if self.tf is None:self.tf=K.P0.TwoFrame()
            return self.tf
        return self.f

    def highest(self,typ,name):
        key=typ,name
        if key in self.data:
            return self.data[key]
        h=tuple(map(int,name))
        if typ=='scalar':
            s=next(g['stats'] for g in self.top if tuple(g['highest_weight'])==h)
            e,eh=Q.high(self.f,h,'E',s['highest_exterior'])
            r,rh=Q.high(self.f,h,'R',s['highest_polynomial_spectator'])
            proof=dict(left=eh,right=rh,copy_normalization='archived_scalar')
        elif typ in ('symmetric_traceless','two_form'):
            f=self.frame(typ)
            if typ=='two_form':
                r0=self.twos[name]
                s={'E':r0['highest']['left'],'R':r0['highest']['right']}
                norm=r0['normalization']
            elif name in self.s2:
                s=self.s2[name]
                norm=s['R_copy_normalization']
            else:
                r0=self.slices[name]
                s=r0['highest']
                norm=r0['right_copy_normalization']
            opts=[a for a in Path('/tmp').glob(f'p05*/{name}/E-highest.out')
                  if W.digest(a)==s['E']['output_sha256'] and
                  a.with_name('R-highest.out').is_file() and
                  W.digest(a.with_name('R-highest.out'))==s['R']['output_sha256']]
            assert opts,(name,'missing archived highest files',s['E']['output_sha256'],s['R']['output_sha256'])
            e,raw=read_highs(opts[0].parent,h,f,s)
            r,change=(K.orthogonal if typ=='two_form' else Q.B.orthogonal_highs)(f,raw)
            assert change==norm
            proof=dict(left=s['E']['output_sha256'],right=s['R']['output_sha256'],
                       copy_normalization=change)
        self.data[key]=e,r,proof
        return e,r,proof

    def plan(self,typ,name):
        key=typ,name
        if key not in self.plans:
            self.plans[key]=Q.FactoredPlan(self.frame(typ),tuple(map(int,name)),{p[2] for p in self.pp})
        return self.plans[key]

    def preflight(self,typ,name):
        plan=self.plan(typ,name)
        e,r,pr=self.highest(typ,name)
        # Word-node counts are predictions of reachability, not move
        # measurements. Record actual sparse moves separately below.
        return dict(type=typ,highest=name,packet_count=len(self.pp),
                    matching_packets=sum(q[2] in plan.targets for q in self.pp),
                    weights=len(plan.targets),nodes=len(plan.path),
                    left_highest_supports=[len(v) for v in e],right_highest_supports=[len(v) for v in r],
                    abstract_moves=plan.work,normalization=pr)

    def read(self,key):
        typ,name,li,ri=key
        if typ=='scalar':
            li,ri = li//len(self.highest(typ,name)[1]), li%len(self.highest(typ,name)[1])
        skey=typ,name,li,ri
        if skey in self.left:
            out=self.left[skey]
            return dict(out,cache_hit=True)
        e,r,pr=self.highest(typ,name)
        pl=self.plan(typ,name)
        f=self.frame(typ)
        fkey=typ,name
        qkey=typ,name,ri
        if qkey not in self.right:
            right=Q.scalar_right if typ=='scalar' else S.full_right
            S.weyl=K.P0.bivector_weyl if typ=='two_form' else weyl
            rr,pf=right(f,pl,r[ri],self.pp,Q.CAP-self.family_used[fkey])
            self.family_used[fkey]+=pf['moves']
            self.right[qkey]=rr,pf
        else:
            rr,pf=self.right[qkey]
        vals,lf=X.left_transpose(f,pl,[e[li]],self.pp,rr,Q.CAP-self.family_used[fkey])
        self.family_used[fkey]+=lf['moves']
        out=dict(id=key,normalized_pair=[li,ri],value=int(vals[0]),
                 right=pf,left=lf,cumulative_for_type=self.family_used[fkey],
                 E_and_R=pr,cache_hit=False)
        self.left[skey]=out
        return out


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('orbit',type=Path)
    ap.add_argument('gauge',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--branch',choices=('symmetric','two_form'),default='symmetric')
    args=ap.parse_args()
    start=monotonic()
    assert W.digest(Q.DOC/'p05_full32_metric_d9_compact_normal_form-20261203.json')==PANEL_SHA
    words,row,c0=row_system(args.orbit,args.gauge)
    ids,piv,tc,ts=top_system()
    todo=[ids.index(('symmetric_traceless',n,l,r)) for n,l,r in
          [('22100',0,0),('22100',0,1),('22200',0,0),('22200',1,0),
           ('22200',0,1),('22200',1,1),('22210',0,0),('21111',0,0),
           ('22111',0,0),('22111',1,0),('22100',0,2),('22100',0,3)]]
    if args.branch=='two_form':
        todo=[ids.index(('two_form',name,l,r)) for name,l,r in
              [('31100',0,0),('31100',0,1),('31100',0,2),
               ('31110',0,0),('31110',0,1),('31110',1,0),
               ('32100',0,0),('32100',0,1),('32100',0,2)]]
    assert not set(todo)&set(piv)
    reader=Reader(words,row)
    comp=reader.preflight(*ids[todo[0]][:2])
    # Alternative q0 h+ on a low-width scalar gauge. It is not contracted;
    # quote only the literal, source-independent packet/weight preflight.
    q=Z.fold(Q.packets(reader.f,True,words=words),row,0)
    h=(2,2,0,0,0)
    plan=Q.FactoredPlan(reader.f,h,{p[2] for p in q})
    alternative=dict(type='q0 h_active scalar 22000',packet_count=len(q),
      matching_packets=sum(p[2] in plan.targets for p in q),matching_weights=len(plan.targets),
      nodes=len(plan.path),abstract_moves=plan.work,read_executed=False)
    out=dict(schema='p05-genuine-B8-direct-nonpivot-final-Schur-v1',panel=PANEL_SHA,
             old_inputs=c0,old_top_sha256=ts,top_pivot_unit=8949,
             words=words,final_coefficients=row.tolist(),old_allowed_count=len(ids),
             nonpivot_top_support_histogram=dict(Counter(int(np.count_nonzero(tc[:,i]))
                   for i in range(len(ids)) if i not in piv)),first_direct_preflight=comp,
             untested_top_kernel_alternative=alternative,attempts=[],source_replayed=False,
             old_top_replayed=False)
    def save():
        out['seconds']=monotonic()-start
        args.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    save()
    print('plans',comp['matching_packets'],comp['nodes'],alternative,flush=True)
    for i in todo:
        key=ids[i]
        nz=[(piv[j],int(tc[j,i])) for j in np.flatnonzero(tc[:,i])]
        item=dict(id=key,top_support=[(ids[k],c) for k,c in nz])
        out['attempts'].append(item)
        try:
            rec=reader.read(key)
            item['direct']=rec
            corrections=[(reader.read(ids[k] if ids[k][0]!='scalar' else (*ids[k],0)),c) for k,c in nz]
            item['pivot_reads']=corrections
            val=(rec['value']-sum(r['value']*c for r,c in corrections))%P
            item['final_schur']=val
            print(key,len(nz),val,rec['cumulative_for_type'],flush=True)
            if val:
                out['joint_unit']=50786*val%P
                out['rank_lower']=52
                save()
                return
        except (RuntimeError,AssertionError) as e:
            item['blocker']=repr(e)
            print(key,'blocked',repr(e),flush=True)
        save()


if __name__=='__main__':
    main()
