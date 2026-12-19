#!/usr/bin/env python3
"""Independent compact theta4 W320 correction versus cubic-defect rank replay."""

from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
DIR=ROOT/"results/direct_splitting_fourform330_d1_20261031"
PRIMARY=DIR/"theta4_image.json"
LOW=DIR/"null320_lowtype.json"
PAYLOAD=DIR/"theta4_intertwiners.json.gz"
HIGHEST=DIR/"theta4_highest.json"
HIGHEST_AUDIT=DIR/"theta4_highest_independent_audit.json"
LOWERING=DIR/"theta4_lowering.json"
GAMMA=ROOT/"results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
SCREEN=ROOT/"results/direct_splitting_grade14_h_screen_join_20261031/receipt.json"
PHASE=ROOT/"docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT=DIR/"theta4_image_independent_audit.json"
V=(1,2,3,4,0,-4,-3,-2,-1)


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def parity(seq):
    if len(set(seq))<len(seq):return 0
    return -1 if sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))&1 else 1


def ext_action(ex,root,raising):
    out=defaultdict(int)
    for pos,i in enumerate(ex):
        v=V[i];k=root+1;move=None
        if root<3:
            if raising:
                if v==k+1:move=(k,1)
                if v==-k:move=(-(k+1),-1)
            else:
                if v==k:move=(k+1,1)
                if v==-(k+1):move=(-k,-1)
        elif raising:
            if v==0:move=(4,2)
            if v==-4:move=(0,-1)
        else:
            if v==4:move=(0,1)
            if v==0:move=(-4,-2)
        if move:
            y=list(ex);y[pos]=V.index(move[0]);s=parity(y)
            if s:out[tuple(sorted(y))]+=move[1]*s
    return {k:v for k,v in out.items() if v}


def coeval(k):
    out={}
    for ex in itertools.combinations(range(9),k):
        paired=tuple(sorted(8-i for i in ex))
        gram=(-1 if (k*(k-1)//2)&1 else 1)
        for i in ex:gram*=4 if i==4 else 2
        assert 32%gram==0
        out[(ex,paired)]=32//gram
    for root in range(4):
        for raising in (False,True):
            check=defaultdict(int)
            for (a,b),v in out.items():
                for x,c in ext_action(a,root,raising).items():check[(x,b)]+=v*c
                for x,c in ext_action(b,root,raising).items():check[(a,x)]+=v*c
            assert all(v==0 for v in check.values())
    return {a:(b,v) for (a,b),v in out.items()}


def ext_physical(ex,branch):
    parts=[]
    for i in ex:
        value=V[i]
        if value==0:parts.append(((8,-2),))
        else:
            a=abs(value)-1
            parts.append(((2*a,-1),(2*a+1,-1j if value>0 else 1j)))
    out=defaultdict(complex)
    for choices in itertools.product(*parts):
        axes=[2+x[0] for x in choices]
        value=1
        for _,z in choices:value*=z
        if branch=="36":options=[((0,1)+tuple(axes),-1)]
        elif branch=="84p":options=[((0,)+tuple(axes),1),((1,)+tuple(axes),1)]
        elif branch=="84n":options=[((0,)+tuple(axes),1),((1,)+tuple(axes),-1)]
        else:options=[(tuple(axes),2)]
        for indices,c in options:
            s=parity(indices)
            if s:out[tuple(sorted(indices))]+=s*c*value
    return {k:v for k,v in out.items() if v}


def frame():
    raw=GAMMA.read_bytes();assert raw[:8]==b"SQPGATE1"
    g=np.array(struct.unpack_from("<11264h",raw,72),dtype=np.int64).reshape(11,32,32)
    c=np.zeros((32,32),dtype=np.int64)
    for i in range(32):c[i,31-i]=-1 if (i&21).bit_count()&1 else 1
    screen=json.loads(SCREEN.read_text())["physical_to_canonical_screen"]
    h=[sum(complex(*phase)*g[int(axis)] for axis,phase in row.items()) for row in screen]
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    eta=[1,-1]+[1]*9
    dual=[c@x@(-c) for x in gamma]
    assert np.array_equal(c@c,-np.eye(32,dtype=np.int64))
    return g,c,gamma,eta,dual


def spinor_transport(g,c):
    phase=json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    T=c@(g[1]+g[6]);assert np.array_equal(T.T,T)
    assert np.array_equal(T@T,np.eye(32,dtype=np.int64))
    assert all(np.count_nonzero(T[:,i])==1 for i in range(32))
    radical=[];active=[]
    bridge=g[6][16:,:16]
    for i in range(16):
        nz=np.flatnonzero(T[:,i]);assert len(nz)==1
        j=int(nz[0]);z=int(T[j,i])*phase[i]
        assert j<16 and abs(z)==1
        radical.append((j,z))
        v=bridge[:,j]*z
        hits=np.flatnonzero(v);assert len(hits)==1
        active.append((16+int(hits[0]),int(v[hits[0]])))
    return radical,active


def make_source(records,exts,pairings,physical,spinor):
    index={ext:i for i,ext in enumerate(exts)}
    out=defaultdict(complex)
    for ex in exts:
        paired,metric=pairings[ex]
        for radical,active,num,den in records[index[paired]]:
            labels=[spinor[0][i][0] for i in radical]+[spinor[1][i][0] for i in active]
            sign=parity(labels);assert sign
            mask=sum(1<<i for i in labels)
            coeff=metric*num/den*sign
            for i in radical:coeff*=spinor[0][i][1]
            for i in active:coeff*=spinor[1][i][1]
            for form,value in physical[ex].items():out[(form,mask)]+=coeff*value
    return {k:v for k,v in out.items() if v}


def u_matrices(gamma,c,eta):
    out={}
    for form in itertools.combinations(range(11),4):
        U=[np.zeros((32,32),dtype=complex) for _ in range(11)]
        for pos,a in enumerate(form):
            word=c.copy()
            for b in form[:pos]+form[pos+1:]:word=word@gamma[b]
            U[a]=eta[a]*((-1)**pos)*word
        out[form]=U
    return out


def selected_rows(source,rows,U,dual,eta):
    by_mask=defaultdict(list)
    for (form,mask),value in source.items():by_mask[mask].append((form,value))
    triples={tuple(x[2]) for x in rows}
    vectors={}
    for triple in triples:
        tri=sum(1<<i for i in triple)
        vec=[np.zeros(32,dtype=complex) for _ in range(11)]
        for beta in range(32):
            if tri>>beta&1:continue
            mask=tri|(1<<beta)
            sign=-1 if (mask&((1<<beta)-1)).bit_count()&1 else 1
            for form,value in by_mask.get(mask,()):
                for a in form:vec[a]+=value*sign*U[form][a][:,beta]
        trace=sum((eta[a]*dual[a]@vec[a] for a in range(11)),np.zeros(32,dtype=complex))
        vectors[triple]=[11*vec[a]-dual[a]@trace for a in range(11)]
    result=[]
    for a,alpha,triple,component in rows:
        value=vectors[tuple(triple)][a][alpha]
        assert abs(value.real-round(value.real))<1e-9 and abs(value.imag-round(value.imag))<1e-9
        result.append(int(round(value.real if component==0 else value.imag)))
    return result


def defect_rows(rows,g,c,gamma,eta,dual,U):
    # Rebuild the two quadratic kernel sources directly from their four
    # channel species, then evaluate D_p on only the compact witness rows.
    H=gamma[2:]
    eye=np.eye(32,dtype=np.int64)
    kind=[defaultdict(lambda:np.zeros((32,32),dtype=complex)) for _ in range(4)]
    for i,j in itertools.combinations(range(9),2):
        ext=(0,1,2+i,2+j)
        kind[0][ext]+=-(-c)@(c@(2*g[1]@g[6]-eye)@H[i]@H[j])@c
    for i,j,k in itertools.combinations(range(9),3):
        a=(0,2+i,2+j,2+k);b=(1,2+i,2+j,2+k)
        word=H[i]@H[j]@H[k]
        Jr=(-c)@(c@g[6]@word)@c;Ja=(-c)@(c@g[1]@word)@c
        kind[1][a]+=Jr;kind[1][b]+=Jr
        kind[2][a]+=Ja;kind[2][b]-=Ja
    for q in itertools.combinations(range(9),4):
        form=tuple(2+i for i in q);word=eye.copy()
        for i in q:word=word@H[i]
        kind[3][form]+=2*(-c)@(c@word)@c
    G=c@g[1]
    answer=[]
    for coeffs in ((1,1,1,0),(-4,0,0,1)):
        source=defaultdict(lambda:np.zeros((32,32),dtype=complex))
        for scale,channel in zip(coeffs,kind):
            for form,J in channel.items():source[form]+=scale*J
        source={k:v for k,v in source.items() if np.any(v)}
        rowvals=[]
        for aout,alphaout,triple,component in rows:
            vec=[np.zeros(32,dtype=complex) for _ in range(11)]
            for form,J in source.items():
                for pos,rho in enumerate(triple):
                    other=triple[:pos]+triple[pos+1:]
                    left,right=sorted(other)
                    s=parity((rho,left,right))
                    if not s or not J[left,right]:continue
                    factor=J[left,right]*s
                    for a in form:vec[a]+=factor*(U[form][a]@G[:,rho])
            trace=sum((eta[a]*dual[a]@vec[a] for a in range(11)),np.zeros(32,dtype=complex))
            z=(11*vec[aout]-dual[aout]@trace)[alphaout]
            assert abs(z.real-round(z.real))<1e-9 and abs(z.imag-round(z.imag))<1e-9
            rowvals.append(int(round(z.real if component==0 else z.imag)))
        answer.append(rowvals)
    return answer


def determinant_mod(matrix,p):
    a=[[x%p for x in row] for row in matrix]
    d=1
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        assert j is not None
        if j!=i:a[i],a[j]=a[j],a[i];d=-d
        pivot=a[i][i];d=d*pivot%p
        inv=pow(pivot,-1,p)
        for j in range(i+1,len(a)):
            z=a[j][i]*inv%p
            if z:
                for k in range(i,len(a)):a[j][k]=(a[j][k]-z*a[i][k])%p
    return d%p


def bareiss(matrix):
    a=[row[:] for row in matrix]
    n=len(a);sign=1;prior=1
    for k in range(n-1):
        pivot=next((j for j in range(k,n) if a[j][k]),None)
        assert pivot is not None
        if pivot!=k:a[k],a[pivot]=a[pivot],a[k];sign=-sign
        value=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                z=a[i][j]*value-a[i][k]*a[k][j]
                assert z%prior==0
                a[i][j]=z//prior
        for i in range(k+1,n):a[i][k]=0
        prior=value
    return sign*a[-1][-1]


def main():
    p=json.loads(PRIMARY.read_text());highest=json.loads(HIGHEST.read_text())
    highest_audit=json.loads(HIGHEST_AUDIT.read_text())
    assert highest_audit["passed"] and highest_audit["primary_sha256"]==sha(HIGHEST)
    lower=json.loads(LOWERING.read_text())
    assert highest["multiplicities"]=={"36":6,"84":7,"126":10}
    assert sum((6,7,7,10))==30
    for label,length in (("36",2),("84",3),("126",4)):
        assert lower["modules"][label]["dimension"]=={2:36,3:84,4:126}[length]
        assert lower["modules"][label]["copies"]==highest["multiplicities"][label]
    with gzip.open(PAYLOAD,"rt") as fh:payload=json.load(fh)["modules"]
    g,c,gamma,eta,dual=frame()
    spinor=spinor_transport(g,c)
    bridge=g[6][16:,:16]
    for a,b in itertools.combinations(range(9),2):
        K=-(gamma[2+a]@gamma[2+b]).T
        assert not np.any(K[16:,16:]@bridge-bridge@K[:16,:16])
    U=u_matrices(gamma,c,eta)
    rows=p["compact_32_row_witness"]["rows"]
    columns=[];supports=[];coeval_counts={}
    for branch in ("36","84p","84n","126"):
        label="84" if branch.startswith("84") else branch
        k={"36":2,"84":3,"126":4}[label]
        exts=list(itertools.combinations(range(9),k))
        pairings=coeval(k);coeval_counts[label]=len(pairings)
        transformed={ex:ext_physical(ex,branch) for ex in exts}
        for j in range(highest["multiplicities"][label]):
            records=[x[j] for x in payload[label]]
            source=make_source(records,exts,pairings,transformed,spinor)
            supports.append(len(source))
            columns.append(selected_rows(source,rows,U,dual,eta))
    if supports!=p["source_support"]:
        print("support_drift",[(i,a,b) for i,(a,b) in enumerate(zip(supports,p["source_support"])) if a!=b][:12])
    assert supports==p["source_support"] and len(columns)==30
    defects=defect_rows(rows,g,c,gamma,eta,dual,U)
    matrix=[[col[i] for col in columns+defects] for i in range(32)]
    det=determinant_mod(matrix,65521)
    assert det==p["compact_32_row_witness"]["determinant_mod_65521"]==5185
    exact=bareiss(matrix)
    assert str(exact)==p["compact_32_row_exact_determinant"]
    # The determinant is nonzero and there are exactly 32 columns, hence
    # all 30 corrections and both defect classes are independent over Q.
    report={"schema":"strict-fourform330-w320-theta4-independent-audit-v1",
            "passed":False,
            "raw_compact_arithmetic_replayed":True,
            "valid_equivariant_injectivity_inference":False,
            "status":"UNDER_REVIEW",
            "blocking_issue":"Spin9 target invariant capacity is reported as 28, below the 30 claimed source columns. The physical source or projected-derivative adapter must fail equivariance; the compact determinant is only frame arithmetic until resolved.",
            "bindings":{str(x.relative_to(ROOT)):sha(x) for x in
                        (PRIMARY,HIGHEST,HIGHEST_AUDIT,LOWERING,PAYLOAD,GAMMA,SCREEN,PHASE,LOW)},
            "Spin9_external_36_84_84_126_source_count":30,
            "coevaluation_k2_k3_k4_dimensions":coeval_counts,
            "coevaluation_all_simple_raise_lower_checks":24,
            "typed_source_supports":supports,
            "compact_32_row_determinant_mod_65521":det,
            "compact_32_row_exact_determinant":str(exact),
            "correction_rank_at_least":30,"augmented_rank_at_least":32,
            "scope":"Historical compact 32-row arithmetic replay only. The reported Spin9 target invariant capacity 28 contradicts a covariant rank30 image. No theta4 no-lift or injectivity inference is valid pending an exact equivariance repair."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),
                      "determinant_mod_65521":det,"source_support_sum":sum(supports)}))


if __name__=="__main__":main()
