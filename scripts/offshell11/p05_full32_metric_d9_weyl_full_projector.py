#!/usr/bin/env python3
"""Price one transposed B5 extremal-projector coordinate, without pairing."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import factorial, prod
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_weyl_sl2_projector import (
    DOC, P, Q, LIVE, PILOT, SEED, CARRY101, WeylFrame, VK, unpack, sha, push,
)

SITE = (8298496, (21, 23, 23, 16, 1))
RHO = (9, 7, 5, 3, 1)
SPIN_W = list(map(unpack, Q.WW))
BIVECTORS = list(combinations(range(11), 2))
BI_ID = {t: j for j, t in enumerate(BIVECTORS)}
SB = Q.B.B


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def comm(a, b):
    return (a @ b - b @ a) % P


def coroot(root, weight):
    length = sum(w*w for w in root)
    n = 2*sum(a*b for a, b in zip(root, weight))
    assert n % length == 0
    return n//length


def normal_order():
    unit = [tuple(2*int(j == i) for j in range(5)) for i in range(5)]
    simple = [add(unit[i], neg(unit[i+1])) for i in range(4)] + [unit[4]]
    word = [j for i in range(5) for j in [*range(i, 5), *range(3, i-1, -1)]]
    images = unit.copy()
    roots = []
    for i in word:
        if i == 4:
            roots.append(images[i])
            images[i] = neg(images[i])
        else:
            roots.append(add(images[i], neg(images[i+1])))
            images[i], images[i+1] = images[i+1], images[i]
    positives = set(unit)
    for a,b in combinations(unit,2):
        positives.update([add(a,b),add(a,neg(b))])
    assert len(roots) == 25 and set(roots) == positives
    assert images == list(map(neg,unit))
    pos = {r:i for i,r in enumerate(roots)}
    for i,a in enumerate(roots):
        for j,b in enumerate(roots[i+1:],i+1):
            s = add(a,b)
            assert s not in pos or i < pos[s] < j
    return simple, roots, word


def root_matrices(f, simple, roots):
    base = {
        unpack(r): f.F.roots[r] for r in list(Q.ROOTS)+[-x for x in Q.ROOTS]
    }
    ge = Q.B.S.Source().G
    g = ge.reshape(11,1024)
    y = f.geo['Y']
    yi = Q.T.inverse(y)

    def vec(a):
        u = (f.F.X @ a % P) @ f.F.Xi % P
        b = (u @ ge - ge @ u).reshape(11,1024) % P
        v = (g @ b.T % P)*pow(32,-1,P) % P
        assert np.array_equal(v.T @ g % P,b)
        return (yi @ v % P) @ y % P

    @lru_cache(None)
    def make(a, sign):
        r = a if sign == 1 else neg(a)
        if r in base:
            return base[r]
        b, c = next((b,add(a,neg(b))) for b in simple if add(a,neg(b)) in roots)
        z = comm(make(b,sign),make(c,sign))
        assert np.any(z)
        return z

    ans = []
    for a in roots:
        b,c = make(a,1), make(a,-1)
        hs = np.diag([coroot(a,w) for w in SPIN_W]) % P
        j = next(j for j in range(32) if hs[j,j])
        pivot = int(comm(b,c)[j,j])
        assert pivot
        c = c*pow(pivot,-1,P)*int(hs[j,j]) % P
        vb,vc = vec(b),vec(c)
        hv = np.diag([coroot(a,w) for w in VK]) % P
        for E,F,H,ws in [(b,c,hs,SPIN_W),(vb,vc,hv,VK)]:
            assert np.array_equal(comm(E,F),H)
            assert np.array_equal(comm(H,E),2*E%P)
            assert np.array_equal(comm(H,F),-2*F%P)
            for M,d in [(E,a),(F,neg(a))]:
                assert all(add(ws[int(j)],d)==ws[int(i)] for i,j in zip(*np.nonzero(M)))
        metric = f.geo['gv']
        for M in (vb,vc):
            assert not np.any((M.T@metric+metric@M)%P)
        hsw=sorted(coroot(a,w) for w in SPIN_W)
        hvw=sorted(coroot(a,w) for w in VK)
        bound=(sum(hsw[:8]),sum(hsw[-8:]),
               4*hsw[0]+2*sum(hvw[:2]),4*hsw[-1]+2*sum(hvw[-2:]))
        assert bound == (-8,8,-8,8)
        shift=coroot(a,RHO)
        den = [factorial(k)*prod(shift+j for j in range(1,k+1)) for k in range(9)]
        assert all(d%P for d in den)
        ans.append(dict(root=a, spin=(b,c), vector=(vb,vc), shift=shift,
                        normalizing_commutator_pivot=pivot, coroot_bounds=bound,
                        denominators=den, coeff=[(-1)**k*pow(d,-1,P)%P for k,d in enumerate(den)]))
    return ans


def small_control(data):
    # Forward product on End(V), applied rightmost first. All eleven literal
    # diagonal units span its zero-weight space; there are no other such units.
    def project(z):
        for d in reversed(data):
            E,F = d['vector']
            q=z.copy()
            for k in (1,2):
                z=comm(E,z)
                t=z
                for _ in range(k):
                    t=comm(F,t)
                q=(q+d['coeff'][k]*t)%P
            assert not np.any(comm(E,z))  # End(V) coroot bound <= 4.
            z=q
        return z

    I=np.eye(11,dtype=np.int64)
    for j in range(11):
        x=np.zeros((11,11),dtype=np.int64)
        x[j,j]=1
        assert np.array_equal(project(x),pow(11,-1,P)*I%P)
    assert np.array_equal(project(I),I)
    assert not np.any(project(np.diag([1,-1]+[0]*9)))
    # Compare transpose against the forward product on all zero-weight units.
    def dual(a,K):
        return comm(a.T,K)
    for j in range(11):
        z=np.zeros((11,11),dtype=np.int64)
        z[j,j]=1
        for d in data:
            E,F=d['vector']
            q=z.copy()
            for k in (1,2):
                z=dual(F,z)
                t=z
                for _ in range(k):
                    t=dual(E,t)
                q=(q+d['coeff'][k]*t)%P
            z=q
        assert np.array_equal(z,pow(11,-1,P)*I%P)
    return dict(diagonal_basis_size=11, forward_equals_trace_projection=True,
                transpose_equals_trace_projection=True, fixed_identity=True,
                kills_nonzero_traceless_weight_zero=True)


def lists(a):
    return [tuple((int(i),int(a[i,j])) for i in np.flatnonzero(a[:,j]))
            for j in range(len(a))]


def symmetric_pre(b,L):
    w=Counter(b)
    for i in w:
        j=b.index(i)
        for k,c in L[i]:
            yield tuple(sorted((*b[:j],k,*b[j+1:]))), c*(w[i] if k==i else w[k]+1)


def transition(S,V,pairs,pair_id):
    sf,sp=lists(S),lists(S.T)
    vf=lists(V)
    bp=[{} for a in BIVECTORS]
    for j,a in enumerate(BIVECTORS):
        for i,d in enumerate(a):
            for k,c in vf[d]:
                t=(*a[:i],k,*a[i+1:])
                if t[0]!=t[1]:
                    push(bp[BI_ID[tuple(sorted(t))]],j,c if t[0]<t[1] else -c)
    bpre=[list(d.items()) for d in bp]
    cp=[]
    for j,pair in enumerate(pairs):
        acc={}
        for t,c in symmetric_pre(pair,bpre):
            push(acc,pair_id[t],c)
        cp.append(tuple(acc.items()))

    @lru_cache(maxsize=16000)
    def core(q):
        return tuple(symmetric_pre(q[:3],sp)),sp[q[3]]

    @lru_cache(maxsize=16000)
    def ext(m):
        return tuple(SB.ext_act(m,sf).items())

    return core,ext,cp


class Stop(Exception):
    pass


class Meter:
    def __init__(self):
        self.used=0
        self.live=0
        self.step={}

    def charge(self,n,phase):
        if self.used+n > Q.CAP:
            raise Stop(dict(guard='arithmetic',phase=phase,requested_entries=n,
                            charged_before_rejected_batch=self.used,cap=Q.CAP))
        self.used+=n

    def memory(self,n):
        self.live=max(self.live,n)
        if n>LIVE:
            raise Stop(dict(guard='tensor live entries',estimated_live_after_batch=n,cap=LIVE))


def lift_act(v, trans, meter, other):
    core,ext,curv=trans
    w={}
    for (m,q),c in v.items():
        bc,sc=core(q[:4])
        ex=ext(m)
        j=q[4]
        cu=curv[j]
        meter.charge(len(bc)+len(sc)+len(ex)+len(cu),'transition')
        for b,a in bc:
            push(w,(m,(*b,q[3],j)),c*a)
        for s,a in sc:
            push(w,(m,(*q[:3],s,j)),c*a)
        for n,a in ex:
            push(w,(n,q),-c*a)
        for k,a in cu:
            push(w,(m,(*q[:4],k)),c*a)
        meter.memory(other+len(v)+len(w))
    return w


def preflight(data,f,meter,doc):
    w={SITE:1}
    pairs,pair_id=f.geo['V2'],f.geo['w2n']
    for idx,d in enumerate(data,1):
        meter.step=dict(root_index=idx,root=d['root'],shift=d['shift'],
                        factor_input_support=len(w), factor_start_charge=meter.used)
        te,tf=[transition(s,v,pairs,pair_id) for s,v in zip(d['spin'],d['vector'])]
        terms=[len(w)]
        acc=w.copy()
        power=w
        for k in range(1,9):
            meter.step.update(k=k,operator='transpose_F',step_input_support=len(power),
                              completed_term_supports=terms.copy())
            power=lift_act(power,tf,meter,len(acc)+len(w))
            if not power:
                break
            a=power
            for j in range(1,k+1):
                meter.step.update(operator='transpose_E',E_substep=j,step_input_support=len(a))
                a=lift_act(a,te,meter,len(acc)+len(power)+len(w))
            meter.step.update(operator='accumulate',step_input_support=len(a))
            meter.charge(len(a),'term accumulation')
            for z,c in a.items():
                push(acc,z,c*d['coeff'][k])
            meter.memory(len(acc)+len(a)+len(power)+len(w))
            terms.append(len(a))
        w=acc
        doc['completed_factors'].append(dict(index=idx,root=d['root'],
                                     term_supports=terms, output=len(w), charged=meter.used))
    return w


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('output',type=Path)
    args=ap.parse_args()
    assert not args.output.exists()
    t=monotonic()
    meter=Meter()
    par=DOC/'p05_full32_metric_d9_genuine_global_weyl_dual-20261204.json'
    source=par.with_name(par.stem+'-seed.json.gz')
    base=DOC/'p05_full32_metric_d9_literal_101_substitution-20261204.json'
    assert sha(par)==PILOT and sha(source)==SEED and sha(base)==CARRY101
    f=WeylFrame()
    s,roots,word=normal_order()
    z=root_matrices(f,s,roots)
    ctl=small_control(z)
    m,k=SITE
    assert sum(Q.WW[j] for j in Q.T.subsets(m))==sum(Q.WW[j] for j in k[:4])+f.geo['vweights'][k[4]]
    doc=dict(schema='p05-d9-full-b5-transposed-site-preflight-v1',prime=P,
             site=SITE, simple_roots=s, reduced_longest_word_zero_based=word,
             roots=[{k:v for k,v in a.items() if k not in ('spin','vector','coeff')} for a in z],
             small_control=ctl, seed=SEED, parent=PILOT, carry101=CARRY101,
             preserved_crosses=400, used_signed_fold=False, contracted_seed=False,
             budget=Q.CAP, live_cap=LIVE, completed_factors=[])
    try:
        w=preflight(z,f,meter,doc)
        doc['complete_transpose_support']=len(w)
        # This script is the dry preflight. It never evaluates the seed.
    except Stop as e:
        doc['first_unaffordable_step']=dict(e.args[0], **meter.step)
    doc.update(charged=meter.used, peak_live_bound_during_actions=meter.live,
               elapsed_seconds=monotonic()-t, ru_maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')


if __name__ == '__main__':
    main()
