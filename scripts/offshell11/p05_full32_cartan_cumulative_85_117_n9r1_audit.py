#!/usr/bin/env python3
"""Audit the literal (9,1) signed source and site-104 continuation."""
from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

from p05_full32_cartan_85_joint_low_augmentation_audit import rank
from p05_full32_cartan_pinned_theta_eigenlifts import signed_complement


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('base','pricing','carry','new'):
        p.add_argument(k,type=Path)
    p.add_argument('--partial-out',type=Path)
    p.add_argument('--resume-cap',type=Path)
    p.add_argument('--resume-partial',type=Path)
    p.add_argument('--interrupted',type=Path)
    a=p.parse_args()
    raw0,raw1,raw2,raw3=[x.read_bytes() for x in (a.base,a.pricing,a.carry,a.new)]
    b,p0,c,d=map(json.loads,(raw0,raw1,raw2,raw3))
    assert d['base_receipt']==sha256(raw0).hexdigest()
    assert d['pricing_receipt']==sha256(raw1).hexdigest()
    assert d['carry_receipt']==sha256(raw2).hexdigest()
    assert len(c['rows'])==42 and d['rows'][:42]==c['rows']
    assert d['column_ids']==c['column_ids']==p0['column_ids']==b['column_ids']
    if a.interrupted is not None:
        prior=a.interrupted.read_bytes()
        assert sha256(prior).hexdigest()==d['continued_site104_checkpoint']
        before=json.loads(prior)
        assert before['rows']==c['rows']
        for f in ('ordered_plus_source_bank','site104_restrictions','site104_stencils','signed_plus_basis'):
            assert before[f]==d[f]
        assert d['charged_inherited_work']==before['metered_total']
        assert d['metered_total']==d['charged_inherited_work']+d['recovery_work']<=15_000_000
    ids=list(map(tuple,d['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==125 and ids[-2:]==[('pole',0),('pole',1)]
    def unpack(row):
        v={tuple(k):F(x) for k,x in row['nonzero_left']}
        assert len(v)==len(row['nonzero_left']) and v.keys()<=ix.keys()
        return [v.get(k,F(0)) for k in ids]+[F(row['target'])]
    def load(cfg):
        raw=a.new.with_name(cfg['file']).read_bytes()
        assert sha256(raw).hexdigest()==cfg['sha256']
        return json.loads(gzip.decompress(raw))
    def row(data,w):
        v={int(j):F(x) for j,x in data}
        assert len(v)==len(data) and all(0<=j<w for j in v)
        return [v.get(j,F(0)) for j in range(w)]
    def flip(k):
        r,u,m=k
        v,s= signed_complement(sum(1<<j for j in m))
        return (r,u,tuple(j for j in range(16) if v>>j&1)),s*(-1)**u.bit_count()

    roots=[]
    con=[]
    fixed=[]
    Jcert=0
    kernel0=[]
    eig=[]
    partial_cert=None
    resume_checks={}
    if 'fixed_stabilizer_bank' in d:
        m=d['fixed_stabilizer_bank']
        assert [m[k] for k in ('ambient','Cartan','ideal')]==[62,22,40]
        fixed=[{(r,u,tuple(w)):F(x) for (r,u,w),x in v} for v in load(m)['columns']]
        w=len(fixed)
        assert w==m['exact_stabilizer_vectors']==m['modular_stabilizer_nullity']
        assert all(r==1 and len(mask)==8 for v in fixed for r,u,mask in v)
        roots=[row(t['fixed_bank_row'],w) for t in d.get('root_pivot_rows',[])]
        con=[row(t['fixed_bank_row'],w) for t in d.get('coefficient_contraction_rows',[])]
        if roots:
            assert len(roots)==rank(roots)==d['global_root_rank']
        if con:
            assert len(roots)==w-40
            assert rank(roots+con)==len(roots)+len(con) and len(con)==d['coefficient_contraction_rank']
        if 'final_coordinate_kernel' in d:
            kernel0=[list(map(F,v)) for v in d['final_coordinate_kernel']]
            assert len(kernel0)==rank(kernel0)==34 and len(con)==6
            assert all(len(v)==w and not any(dot(v,s) for s in roots+con) for v in kernel0)
        elif a.partial_out is not None:
            from p05_full32_cartan_cumulative_85_117_n9r1 import cl
            assert not a.partial_out.exists() and len(roots)==w-40
            A={i:{j:x for j,x in enumerate(v) if x} for i,v in enumerate(roots+con)}
            rk,Q=cl.exact_kernel(A,w)
            assert rk==rank(roots+con) and len(Q)==rank(Q)==w-rk
            assert not any(dot(v,r) for v in Q for r in roots+con)
            info=dict(schema='p05-cumulative-85-117-9r1-partial-coordinate-kernel-v1',
                      capped_receipt=sha256(raw3).hexdigest(),exact_fixed_bank_receipt=m['sha256'],
                      fixed_width=w,root_rank=len(roots),stacked_rank=rk,contraction_rank=len(con),
                      partial_nullity=len(Q),expected_full_contraction_nullity=34,
                      contraction_rank_still_needed=6-len(con),
                      coordinate_vectors=[[str(x) for x in v] for v in Q],
                      last_saved_contraction_site=d['coefficient_contraction_rows'][-1]['coordinate'],
                      no_volume_or_physical_read=True)
            content=(json.dumps(info,sort_keys=True,indent=2)+'\n').encode()
            a.partial_out.write_bytes(content)
            partial_cert=dict(file=a.partial_out.name,sha256=sha256(content).hexdigest(),
                              dimension=len(Q),contraction_rank_still_needed=6-len(con))
        if 'literal_fixed_volume_rows' in d:
            jf=[row(r,w) for r in d['literal_fixed_volume_rows']]
            fs=[(1,u,tuple(m)) for u,m in d['literal_fixed_volume_free_sites']]
            fp=list(map(F,d['literal_fixed_volume_free_pivots']))
            assert len(fs)==len(fp)==len(jf)==w
            for i,(key,den) in enumerate(zip(fs,fp)):
                assert den and all(v.get(key,0)==(den if i==j else 0) for j,v in enumerate(fixed))
                k,sg=flip(key)
                assert jf[i]==[sg*v.get(k,0)/den for v in fixed]
            Jcert=d.get('volume_fixed_columns_certified',0)
            for i in range(Jcert):
                T={}
                for j,x in enumerate(jf):
                    if not x[i]:
                        continue
                    for k,v in fixed[j].items():
                        T[k]=T.get(k,0)+x[i]*v
                raw={flip(k)[0]:x*flip(k)[1] for k,x in fixed[i].items()}
                assert {k:x for k,x in T.items() if x}==raw
            if 'literal_volume_kernel_matrix' in d:
                assert Jcert==w and len(kernel0)==34
                g=[list(map(F,v)) for v in d['literal_volume_kernel_matrix']]
                assert len(g)==34 and all(len(v)==34 for v in g)
                for i,v in enumerate(kernel0):
                    actual=[dot(ri,v) for ri in jf]
                    assert actual==[sum(c*x[j] for c,x in zip(g[i],kernel0)) for j in range(w)]
                    assert [dot(ri,actual) for ri in jf]==v
                eq=[[x-(i==j) for j,x in enumerate(v)] for i,v in enumerate(g)]
                assert rank(eq)==17
                eig=[list(map(F,v)) for v in d['signed_plus_basis']]
                ep=[list(map(F,v)) for v in d['plus_coordinates_in_contracted_basis']]
                assert len(eig)==rank(eig)==17 and len(ep)==rank(ep)==17
                assert eig==[[sum(c*v[j] for c,v in zip(x,kernel0)) for j in range(w)] for x in ep]
                assert all([dot(ri,v) for ri in jf]==v for v in eig)
                bank=load(d['ordered_plus_source_bank'])
                assert bank['normalization']=='G(w)' and bank['columns']==d['signed_plus_basis']
                assert bank['column_ids']==[[9,1,j] for j in range(17)]
        if a.resume_cap is not None:
            assert a.resume_partial is not None
            rawc,rawp=a.resume_cap.read_bytes(),a.resume_partial.read_bytes()
            assert sha256(rawc).hexdigest()==d['cap_receipt']
            assert sha256(rawp).hexdigest()==d['inherited_partial_receipt']
            z,p0basis=json.loads(rawc),json.loads(rawp)
            assert z['root_pivot_rows']==d['root_pivot_rows']
            assert z['coefficient_contraction_rows']==d['coefficient_contraction_rows'][:5]
            assert p0basis['exact_fixed_bank_receipt']==m['sha256']
            inherited=[list(map(F,v)) for v in p0basis['coordinate_vectors']]
            assert len(inherited)==rank(inherited)==35 and all(len(v)==119 for v in inherited)
            assert all(not any(dot(v,r) for r in roots+con[:5]) for v in inherited)
            gains=d.get('new_contraction_rows',[])
            assert gains==d['coefficient_contraction_rows'][5:] and len(gains)<=1
            for q in gains:
                z={(1,u,tuple(m)):F(x) for (u,m),x in q['literal_leaf_dual']}
                assert len(z)==len(q['literal_leaf_dual'])
                qf=[sum(x*v.get(k,0) for k,x in z.items()) for v in fixed]
                assert qf==con[-1]
                rr=row(q['on_partial_kernel'],35)
                assert rr==[dot(v,qf) for v in inherited] and any(rr)
                if kernel0:
                    ctx=[list(map(F,v)) for v in d['thirty_five_coordinate_kernel']]
                    assert len(ctx)==rank(ctx)==34 and all(not dot(v,rr) for v in ctx)
                    assert kernel0==[[sum(c*x[j] for c,x in zip(v,inherited)) for j in range(119)] for v in ctx]
                    assert d['stacked_exact_rank']==85
            resume_checks=dict(preserved_contraction_and_root_rows=84,
                               inherited_partial_directions_checked=35,new_literal_duals_checked=len(gains))

    checked_site=False
    if 'site104_restrictions' in d:
        sr=load(d['site104_restrictions'])
        ap=load(p0['priced_sites']['104']['artifact'])
        assert sr['target']==ap['target']==b['rows'][104]['target_coordinate']
        assert sr['valuation2_receipt']==p0['priced_sites']['104']['artifact']['sha256']
        rb=load(c['ordered_source_bank'])
        rf=[{(r,u,tuple(w)):F(x) for (r,u,w),x in v}
            for v in load(c['fixed_stabilizer_bank'])['columns']]
        for r,cols,vs in ((1,fixed,eig),(2,rf,[list(map(F,v)) for v in rb['columns']])):
            raw={(r0,u,tuple(w)):F(x) for (r0,u,w),x in ap['d0_pullback'] if r0==r}
            p1=[sum(x*v.get(k,0) for k,x in raw.items()) for v in cols]
            assert p1==list(map(F,sr[f'fixed9{r}_read']))
            assert [dot(v,p1) for v in vs]==list(map(F,sr[f'ordered_9r{r}_read']))
        checked_site=True
    prefix=list(map(unpack,c['rows']))
    old=c['linear_comparison']
    assert old['rank']==old['augmented_rank']==41
    x=list(map(F,old['particular']))
    assert len(x)==125 and all(dot(x,r)==r[-1] for r in prefix)
    def check_kernel(cmp,mat):
        ker=[]
        for vec in cmp['homogeneous_kernel_sparse']:
            v=[F(0)]*125
            for k,x in vec:
                v[ix[tuple(k)]]=F(x)
            assert not any(dot(v,r) for r in mat)
            ker.append(v)
        assert len(ker)==rank(ker)==125-cmp['rank']
        return ker
    Q=check_kernel(old,prefix)
    assert len(Q)==84
    new=[]
    for r in d['rows'][42:]:
        assert checked_site and r['linear_row_index']==104 and r['order']==0
        v=unpack(r)
        assert v==[x-32*y for x,y in zip(unpack(r['a85_square']),unpack(b['rows'][104]))]
        for j in (1,2):
            assert [v[ix[(9,j,k)]] for k in range(17)]==list(map(F,sr[f'ordered_9r{j}_read']))
        if a.interrupted is not None:
            q={k:list(map(F,v['values'])) for k,v in d['site104_component_vectors'].items()}
            sq=unpack(r['a85_square'])
            for n,part in ((5,'count5_direct'),(7,'count7_direct_including_signed_reflection')):
                l=[ix[k] for k in ids if k[0]==n]
                assert [sq[i] for i in l]==[x-y for x,y in zip(q[part],q[f'count{n}_section'])]
            s,h=q['auxiliary_normal'],q['auxiliary_section']
            assert [sq[ix[('pole',j)]] for j in (0,1)]==[h[j]-s[j] for j in (0,1)]
            assert sq[-1]==s[2]-h[2]
        new.append(v)
    assert len(new)<=1
    mat=prefix+new
    comp=d['linear_comparison']
    rk,ar=rank([r[:-1] for r in mat]),rank(mat)
    assert (rk,ar)==(comp['rank'],comp['augmented_rank'])
    if new:
        j=new[0]
        ra=int(any(dot(v,j) for v in Q))
        aa=int(bool(ra or j[-1]-dot(x,j)))
        assert (rk,ar)==(41+ra,41+aa)
    if d['gate_decided']:
        sep=list(map(F,d['separator']['coefficients']))
        assert len(sep)==len(mat) and not any(dot(sep,[r[j] for r in mat]) for j in range(125))
        assert dot(sep,[r[-1] for r in mat])==F(d['separator']['target'])!=0
    else:
        v=list(map(F,comp['particular']))
        assert len(v)==125 and all(dot(v,r)==r[-1] for r in mat)
    check_kernel(comp,mat)
    print(json.dumps(dict(schema='p05-cumulative-85-117-9r1-plus-independent-audit-v1',
        receipt=sha256(raw3).hexdigest(),fixed_width=len(fixed),root_rank=len(roots),
        contraction_rank=len(con),exact_contracted_dimension=len(kernel0),
        raw_signed_columns_verified=Jcert,exact_plus_dimension=len(eig),
        both_ordered_restrictions_checked=checked_site,rows=len(mat),preserved_prefix_rows=42,
        carry_directions_checked=84,rank=rk,augmented_rank=ar,homogeneous_directions=125-rk,
        exact_separator=d['gate_decided'],common_substitution=not d['gate_decided'],
        reusable_partial_coordinates=partial_cert,no_physical_replay=True,
        **resume_checks),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
