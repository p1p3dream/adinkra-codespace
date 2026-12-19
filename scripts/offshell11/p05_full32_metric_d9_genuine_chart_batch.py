#!/usr/bin/env python3
"""Bounded genuine off-block reads on the immutable compact coordinate chart."""
from argparse import ArgumentParser
from collections import defaultdict
import gzip
import json
from pathlib import Path
import resource
from time import monotonic

import numpy as np

import p05_full32_metric_d9_compact_full_chart as C
import p05_full32_metric_d9_nongauge_schur as N
import p05_full32_metric_d9_momentum_scalar_gauges as Q
import p05_full32_metric_d9_momentum_tensor_gauges as S
from p05_full32_metric_b8_curvature_pilot import WeylFrame
from p05_full32_metric_b8_traceless_factor import factored_read_right
from p05_full32_metric_b8_traceless_shapovalov import read_highs, weyl

A,E,J,K,P=N.A,N.E,N.J,N.K,N.P
CHART='1782d31e0be0ddd070aea634272bc17b0107340740739f2196b5ad658d22cb7f'
GAUGES=[
    ('explicit','K3RRS',0,0,'q0dv'),
    ('scalar','22222',0,0,'active'),
    ('scalar','22222',0,0,'radical'),
    ('scalar','22211',0,0,'active'),
    ('scalar','22111',0,0,'active'),
    ('scalar','22111',1,0,'active'),
    ('symmetric_traceless','22100',0,0,'full'),
    ('symmetric_traceless','22200',0,0,'full'),
    ('symmetric_traceless','22100',0,1,'full'),
    ('weyl','40000',0,0,'full'),
]
CANDIDATES=[
    ('scalar','22000',0,0,'active'),
    ('scalar','22000',0,0,'radical'),
    ('scalar','22100',0,0,'active'),
    ('scalar','22100',0,0,'radical'),
    ('scalar','22111',0,0,'radical'),
    ('scalar','22111',1,0,'radical'),
    ('scalar','22211',0,0,'radical'),
    ('symmetric_traceless','22100',0,2,'full'),
    ('symmetric_traceless','22100',0,3,'full'),
    ('symmetric_traceless','22200',1,0,'full'),
]


class Batch:
    def __init__(self,words):
        self.reader=N.Reader([],[])
        self.frames={}
        self.packet_cache={}
        self.words=words

    def highest(self,typ,name):
        if typ=='scalar':
            return self.reader.f,*self.reader.highest(typ,name)
        if typ!='weyl':
            f=self.reader.frame(typ)
            if typ=='symmetric_traceless':
                if name in self.reader.s2:
                    proof=self.reader.s2[name]
                    norm=proof.get('R_copy_normalization')
                else:
                    if name in self.reader.slices:
                        rec=self.reader.slices[name]
                        norm=rec['right_copy_normalization']
                    else:
                        src=A.load(Q.DOC/'p05_full32_metric_b8_traceless_shared-20261203.json')
                        rec=next(r for r in src['blocks'] if r['weight']==name)
                        norm=rec['normalization']
                    proof=rec['highest']
                orth=Q.B.orthogonal_highs
            else:
                if name=='33100':
                    rec=A.load(Q.DOC/'p05_full32_metric_b8_two_form_pilot-20261203.json')['highest']
                    proof={'E':rec['left'],'R':rec['right']}
                    norm=None
                else:
                    if name in self.reader.twos:
                        rec=self.reader.twos[name]
                    else:
                        src=A.load(Q.DOC/'p05_full32_metric_b8_two_form_promote-20261203.json')
                        rec=next(r for r in src['blocks'] if r['weight']==name)
                    proof={'E':rec['highest']['left'],'R':rec['highest']['right']}
                    norm=rec['normalization']
                orth=K.orthogonal
            d = next(p.parent for p in Path('/tmp').glob(f'p05*/{name}/E-highest.out')
                     if N.W.digest(p)==proof['E']['output_sha256']
                     and p.with_name('R-highest.out').exists()
                     and N.W.digest(p.with_name('R-highest.out'))==proof['R']['output_sha256'])
            e,raw=read_highs(d,tuple(map(int,name)),f,proof)
            r,change=orth(f,raw)
            if norm is None:
                a=change.get('change_matrix',change.get('normalization'))
                assert len(r)==1 and a==[[1]]
            else:
                assert change==norm
            return f,e,r,dict(E=proof['E']['output_sha256'],R=proof['R']['output_sha256'],
                              copy_normalization=change)
        if typ not in self.frames:
            self.frames[typ]=WeylFrame()
        f=self.frames[typ]
        d=Q.DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json'
        b=A.load(d)['highest']
        l,r=read_highs(Path('/tmp/p05_curvature_pilot_20261203/40000'),(4,0,0,0),f,b)
        return f,l,r,{k:b[k]['output_sha256'] for k in ('E','R')}

    def group(self,typ,name,pairs,progress):
        f,e,r,norm=self.highest(typ,name)
        h=tuple(map(int,name))
        used=0
        which=defaultdict(list)
        for key in pairs:
            if len(key)==3:
                assert typ=='scalar'
                li,ri=divmod(key[2],len(r))
                t=[]
            else:
                _,_,li,ri,*t=key
            mode=t[0] if t else 'direct'
            which[mode].append((li,ri,key))
        for mode,targets in which.items():
            ix=(typ,mode)
            if ix not in self.packet_cache:
                if mode=='direct':
                    pp=E.packets(f,self.words)
                else:
                    pp=[]
                    for sign in (True,False):
                        if mode=='full' or (mode=='active')==sign:
                            pp+=Q.packets(f,sign,words=self.words)
                assert sum(len(t[3])+len(t[4]) for t in pp)<=2_000_000
                self.packet_cache[ix]=pp
            pp=self.packet_cache[ix]
            if mode=='direct' and typ!='scalar' and h[0]>2:
                read=factored_read_right
            elif typ=='scalar':
                read=Q.scalar_right
            else:
                read=S.full_right
                S.weyl=K.P0.bivector_weyl if typ=='two_form' else weyl
            plan=Q.FactoredPlan(f,h,{x[2] for x in pp})
            lefts=defaultdict(dict)
            try:
                for j in sorted({x[1] for x in targets}):
                    assert j<len(r)
                    rhs,cost=read(f,plan,r[j],pp,Q.CAP-used)
                    used+=cost['moves']
                    for i,k,key in targets:
                        if k==j:lefts[i][key]=(rhs,cost)
                for i,v in lefts.items():
                    vv,stats=C.compact_columns(f,plan,e[i],pp,[x[0] for x in v.values()],
                                              len(self.words),Q.CAP-used)
                    used+=stats['moves']
                    for key,val in zip(v,vv,strict=True):
                        progress(key,values=val,right=v[key][1],forward=stats,combined_moves=used,
                                 packets=len(pp),normalization=norm)
            except RuntimeError as exc:
                progress((typ,name,mode),blocker=repr(exc),combined_moves_completed=used,
                         packets=len(pp),normalization=norm)
                return


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--tail',type=int,default=4)
    p.add_argument('--which',choices=('gauge','direct'),required=True)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    assert 1<=a.tail<=52 and (a.output.exists()==a.resume)
    start=monotonic()
    g=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert N.W.digest(g)==CHART
    ledger=json.loads(gzip.decompress(g.read_bytes()))
    words=[tuple(c['word']) for c in ledger['coordinate_rows'][42:52+a.tail]]
    ids,ix,_,sha=N.top_system()
    chosen=[ids[j] for j in ix]
    matrices={}
    out=dict(schema='p05-genuine-104-off-block-batch-v1',chart_sha256=CHART,top_sha256=sha,
             prime=P,rows=list(range(42,52+a.tail)),word_labels=words,top_pivots=chosen,
             gauge_pivots=GAUGES,mode=a.which,reads=[],no_source_or_top_replayed=True)
    old_groups=set()
    if a.resume:
        old=json.loads(a.output.read_bytes())
        assert all(old[k]==out[k] for k in ('schema','chart_sha256','top_sha256','rows','mode'))
        out=old
        old_groups={tuple(t['id'][:2]) for t in out['reads']}
        matrices.update((tuple(r['id']),r['values']) for r in out['reads'] if 'values' in r)
    def checkpoint(key,**kw):
        out['reads'].append(dict(id=key,**kw))
        if 'values' in kw:
            matrices[key]=kw['values']
        if a.which=='gauge' and matrices:
            b=np.asarray(list(matrices.values()),dtype=np.int64).T
            lower=52+Q.B.minor(b)['rank']-Q.B.minor(b[:10])['rank']
            out['genuine_rank_lower']=lower
        if a.which=='gauge' and all(x in matrices for x in GAUGES):
            gc=np.array([matrices[x] for x in GAUGES],dtype=np.int64).T
            assert J.determinant(gc[:10],P)==50998*pow(8949,-1,P)%P
            inv=Q.T.inverse(gc[:10])
            y=gc[10:]@inv%P
            cids=[x for x in CANDIDATES if x in matrices]
            cc=np.array([matrices[x] for x in cids],dtype=np.int64).reshape((-1,len(words))).T
            ss=(cc[10:]-y@cc[:10])%P
            out.update(gauge_square=gc[:10].tolist(),new_old_gauge=gc[10:].tolist(),
                       gauge_inverse=inv.tolist(),gauge_row_reduction=y.tolist(),
                       candidate_ids=cids,schur=ss.tolist())
            if cids:
                rank=Q.B.minor(ss)
                ids1=rank['cols'];ii=rank['rows']
                unit=J.determinant(ss[np.ix_(ii,ids1)],P) if ids1 else 1
                out.update(genuine_rank_lower=52+rank['rank'],schur_certificate=rank,
                           coupled_unit=50998*unit%P)
        out['seconds']=monotonic()-start
        out['rss_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        t=a.output.with_suffix('.tmp')
        t.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
        t.replace(a.output)
        print(key,kw.get('combined_moves'),kw.get('blocker'),out.get('genuine_rank_lower'),flush=True)

    batch=Batch(words)
    if a.which=='gauge':
        if GAUGES[0] not in matrices:
            checkpoint(GAUGES[0],values=[A.residue(c) for c in J.promoted_column(words)],combined_moves=0)
        keys=GAUGES[1:]+CANDIDATES
    else:
        keys=chosen
    groups=defaultdict(list)
    for key in keys:groups[key[:2]].append(key)
    for (typ,name),pairs in groups.items():
        if (typ,name) in old_groups:continue
        batch.group(typ,name,pairs,checkpoint)
        if a.which=='gauge' and out.get('genuine_rank_lower',52)>52:
            break


if __name__=='__main__':
    main()
