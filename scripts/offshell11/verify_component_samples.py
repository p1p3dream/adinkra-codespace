#!/usr/bin/env python3
"""Read-only sampled reconstruction of legacy BF and six_FB arrays."""
import hashlib, json, random
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[2]
manifest=json.loads((root/'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())
def fingerprint(path):
    before=path.stat();digest=hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):
            digest.update(block)
    after=path.stat()
    assert (before.st_size,before.st_mtime_ns,before.st_ino)==(after.st_size,after.st_mtime_ns,after.st_ino),path
    return after.st_size,digest.hexdigest()
for family,layout in manifest['formats'].items():
    assert fingerprint(root/layout['path'])==(layout['expected_bytes'],layout['sha256']),family
base=(root/'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin').read_bytes()
off=8+2*1024*8
g=np.frombuffer(base,dtype=np.int8,count=11*1024,offset=off).reshape(11,32,32)
c=np.frombuffer(base,dtype=np.int8,count=1024,offset=off+11*1024).reshape(32,32)
gi=g.astype(np.int64);ci=c.astype(np.int64);identity=np.eye(32,dtype=np.int64)
assert all(np.all(np.sum(np.abs(x),axis=0)==1) and
           np.all(np.sum(np.abs(x),axis=1)==1) for x in gi)
assert np.array_equal(ci.T,-ci) and np.array_equal(ci.T@ci,identity)
for a in range(11):
    assert np.array_equal(ci@gi[a],(ci@gi[a]).T)
    for b in range(11):
        expected=(2*(-1 if a==0 else 1)*identity) if a==b else np.zeros((32,32),dtype=np.int64)
        assert np.array_equal(gi[a]@gi[b]+gi[b]@gi[a],expected),(a,b)
def rank_mod(matrix,prime):
    a=[[int(v)%prime for v in row] for row in matrix]
    rank=0
    for col in range(len(a[0])):
        pivot=next((r for r in range(rank,len(a)) if a[r][col]),None)
        if pivot is None:continue
        a[rank],a[pivot]=a[pivot],a[rank]
        scale=pow(a[rank][col],-1,prime)
        a[rank]=[(v*scale)%prime for v in a[rank]]
        for r in range(rank+1,len(a)):
            if a[r][col]:
                factor=a[r][col]
                a[r]=[(u-factor*v)%prime for u,v in zip(a[r],a[rank])]
        rank+=1
    return rank
timelike=ci@gi[0]
null=ci@(gi[0]+gi[1])
assert rank_mod(timelike,101)==32
assert np.array_equal((gi[0]+gi[1])@(gi[0]+gi[1]),np.zeros((32,32),dtype=np.int64))
assert rank_mod(null,101)==16  # Square-zero proves the matching upper bound.
steps=[]
for axis in range(11):
    axis_steps=[]
    for spin in range(32):
        hits=np.flatnonzero(g[axis,:,spin])
        assert len(hits)==1
        axis_steps.append((int(hits[0]),int(g[axis,hits[0],spin])))
    steps.append(axis_steps)
sym=[(a,b) for a in range(11) for b in range(a,11)]
tri=[(a,b,d) for a in range(11) for b in range(a+1,11) for d in range(b+1,11)]
assert len(sym)==66 and len(tri)==165

def word(axes,spin):
    sign=1
    for axis in reversed(axes):
        spin,v=steps[axis][spin]; sign*=v
    return spin,sign

def bilinear(axes,alpha,spin):
    out,sign=word(axes,spin)
    if 0 in axes: sign*=(-1)**axes.count(0)
    return sign*int(c[alpha,out])

def bf(alpha,row,col):
    v,spin=divmod(col,32)
    if row<66:
        a,b=sym[row]
        return (bilinear([b],alpha,spin) if v==a else 0)+(bilinear([a],alpha,spin) if v==b else 0)
    a,b,d=tri[row-66]
    return (-(bilinear([a,b],alpha,spin) if v==d else 0)
            +(bilinear([a,d],alpha,spin) if v==b else 0)
            -(bilinear([b,d],alpha,spin) if v==a else 0))

def fb(p,alpha,row,col):
    v,t=divmod(row,32);z=0
    if col<66:
        pair=sym[col]
        for j in range(11):
            if j!=p and tuple(sorted((v,j)))==pair:
                to,sign=word([p,j],alpha)
                if to==t:z-=3*sign
        return z
    a,b,d=tri[col-66]
    if p in (a,b,d):return 0
    to,sign=word([v,p,a,b,d],alpha)
    if to==t:z+=(1 if v else -1)*sign
    quad=[p,a,b,d]
    if v in quad:
        pos=quad.index(v)
        to,sign=word([x for i,x in enumerate(quad) if i!=pos],alpha)
        if to==t:z+=(3 if pos%2 else -3)*sign
    return z

def eta(axis):
    return -1 if axis==0 else 1

def mon(u,v,a,b):
    return int((u==a and v==b) or (u==b and v==a))

def form(i,j,l,a,b,d):
    if len({a,b,d})!=3:
        return 0
    seq=[a,b,d]; sign=1
    for x in range(3):
        for y in range(x+1,3):
            if seq[x]>seq[y]:
                seq[x],seq[y]=seq[y],seq[x];sign=-sign
    return sign if tuple(seq)==(i,j,l) else 0

def kb(m,row,col):
    u,v=sym[m];p2=eta(u) if u==v else 0
    if row<66 and col<66:
        a,b=sym[row];i,j=sym[col]
        h=lambda x,y:int(sym[col]==tuple(sorted((x,y))))
        tr=eta(i) if i==j else 0
        z=p2*h(a,b)+mon(u,v,a,b)*tr
        for d in range(11):
            z-=eta(d)*(mon(u,v,a,d)*h(d,b)+mon(u,v,b,d)*h(d,a))
        if a==b:
            z-=eta(a)*(p2*tr-(1 if i==j else 2)*eta(i)*eta(j)*mon(u,v,i,j))
        return z*eta(a)*eta(b)*(1 if a==b else 2)
    if 66<=row<231 and 66<=col<231:
        a,b,d=tri[row-66];i,j,l=tri[col-66]
        z=p2*int(row==col)
        for t in range(11):
            z-=eta(t)*(mon(u,v,a,t)*form(i,j,l,t,b,d)
                       -mon(u,v,b,t)*form(i,j,l,t,a,d)
                       +mon(u,v,d,t)*form(i,j,l,t,a,b))
        return z*eta(a)*eta(b)*eta(d)
    return 0

def kf(p,row,col):
    a,spin=divmod(row,32);b,input_spin=divmod(col,32)
    if a==p or b==p or a==b:
        return 0
    to,sign=word([a,p,b],input_spin)
    return sign*int(c[spin,to])

q=manifest['formats']['QGAUGEP1'];path=root/q['path']
BF=np.memmap(path,dtype='<i4',mode='r',offset=q['arrays'][0]['offset'],shape=(32,231,352))
FB=np.memmap(path,dtype='<i4',mode='r',offset=q['arrays'][1]['offset'],shape=(11,32,352,231))
rng=random.Random(110327)
checks={'BF':{'random':0,'structured':0,'nonzero':0},'six_FB':{'random':0,'structured':0,'nonzero':0}}
for _ in range(5000):
    alpha=rng.randrange(32);row=rng.randrange(231);col=rng.randrange(352)
    got=int(BF[alpha,row,col]);expected=bf(alpha,row,col)
    assert got==expected,('BF',alpha,row,col,got,expected)
    checks['BF']['random']+=1;checks['BF']['nonzero']+=bool(expected)
for _ in range(5000):
    p=rng.randrange(11);alpha=rng.randrange(32);row=rng.randrange(352);col=rng.randrange(231)
    got=int(FB[p,alpha,row,col]);expected=fb(p,alpha,row,col)
    assert got==expected,('FB',p,alpha,row,col,got,expected)
    checks['six_FB']['random']+=1;checks['six_FB']['nonzero']+=bool(expected)
# Structured samples force the metric incidence and output spinors to land on nonzero charge cells.
for alpha in range(32):
 for v in range(11):
  row=next(i for i,x in enumerate(sym) if x==(v,v))
  for spin in (0,7,15,31):
   col=v*32+spin;got=int(BF[alpha,row,col]);expected=bf(alpha,row,col)
   assert got==expected,('BF structured',alpha,row,col,got,expected)
   checks['BF']['structured']+=1;checks['BF']['nonzero']+=bool(expected)
for p in range(11):
 for alpha in range(32):
  for col in (0,11,65,66,67,100,230):
   # The finite gamma/form expressions have at most a few output spinors for each vector slot.
   for v in (0,p,10):
    for t in range(32):
     row=v*32+t;expected=fb(p,alpha,row,col)
     if not expected:continue
     got=int(FB[p,alpha,row,col]);assert got==expected,('FB structured',p,alpha,row,col,got,expected)
     checks['six_FB']['structured']+=1;checks['six_FB']['nonzero']+=1
assert checks['BF']['nonzero']>0 and checks['six_FB']['nonzero']>0
e=manifest['formats']['EQSUSYP1'];epath=root/e['path']
KB=np.memmap(epath,dtype='<i2',mode='r',offset=e['arrays'][0]['offset'],shape=(66,232,232))
KF=np.memmap(epath,dtype='<i2',mode='r',offset=e['arrays'][1]['offset'],shape=(11,352,352))
for kind in ('KB','KF'):
    checks[kind]={'random':0,'structured':0,'nonzero':0}
for _ in range(5000):
    m=rng.randrange(66);row=rng.randrange(232);col=rng.randrange(232)
    expected=kb(m,row,col);got=int(KB[m,row,col])
    assert got==expected,('KB',m,row,col,got,expected)
    checks['KB']['random']+=1;checks['KB']['nonzero']+=bool(expected)
for _ in range(5000):
    p=rng.randrange(11);row=rng.randrange(352);col=rng.randrange(352)
    expected=kf(p,row,col);got=int(KF[p,row,col])
    assert got==expected,('KF',p,row,col,got,expected)
    checks['KF']['random']+=1;checks['KF']['nonzero']+=bool(expected)
for m in range(66):
    for row in range(0,231,5):
        col=row;expected=kb(m,row,col);got=int(KB[m,row,col])
        assert got==expected,('KB structured',m,row,col,got,expected)
        checks['KB']['structured']+=1;checks['KB']['nonzero']+=bool(expected)
for p in range(11):
    for a in range(11):
        for b in range(11):
            if a==p or b==p or a==b:continue
            col=b*32
            to,sign=word([a,p,b],0)
            for spin in range(32):
                if not c[spin,to]:continue
                row=a*32+spin;expected=kf(p,row,col);got=int(KF[p,row,col])
                assert got==expected,('KF structured',p,row,col,got,expected)
                checks['KF']['structured']+=1;checks['KF']['nonzero']+=1
assert checks['KF']['nonzero']>0 and checks['KB']['nonzero']>0
pair32=[(a,b) for a in range(32) for b in range(a,32)]
pair11=[(a,b) for a in range(11) for b in range(a+1,11)]
assert len(pair32)==528 and len(pair11)==55
bo=manifest['formats']['BOSGAUH1'];bp=root/bo['path']
H=np.memmap(bp,dtype='<i8',mode='r',offset=bo['arrays'][0]['offset'],shape=(528,66,231))
TR=np.memmap(bp,dtype='<i4',mode='r',offset=bo['arrays'][1]['offset'],shape=(11,528))
for p in range(11):
    for pair,(a,b) in enumerate(pair32):
        to,sign=word([p],b)
        assert int(TR[p,pair])==sign*int(c[a,to]),('translation',p,pair)
checks['translation']={'complete':11*528}

def gauge_rhs(pair,p,row,col):
    if row<66:
        a,b=sym[row]
        return 12, (int(H[pair,b,col]) if p==a else 0)+(int(H[pair,a,col]) if p==b else 0)
    a,b,d=tri[row-66]
    rhs=0
    if p==a:rhs+=int(H[pair,11+pair11.index((b,d)),col])
    if p==b:rhs-=int(H[pair,11+pair11.index((a,d)),col])
    if p==d:rhs+=int(H[pair,11+pair11.index((a,b)),col])
    return 9,rhs

checks['boson_gauge_closure']={'random':0,'structured':0,'forced_nonzero':0,'nonzero_lhs':0,'flip_lift_detected':0}
for kind in ('random','structured'):
    for _ in range(1000):
        p=rng.randrange(11);pair=rng.randrange(528);a,b=pair32[pair]
        if kind=='random':row=rng.randrange(231)
        else:
            row=rng.choice([i for i,(x,y) in enumerate(sym) if p in (x,y)] +
                           [66+i for i,t in enumerate(tri) if p in t])
        col=rng.randrange(231)
        lhs=(np.dot(BF[a,row,:].astype(np.int64),FB[p,b,:,col].astype(np.int64))+
             np.dot(BF[b,row,:].astype(np.int64),FB[p,a,:,col].astype(np.int64))-
             12*int(TR[p,pair])*int(row==col))
        den,rhs=gauge_rhs(pair,p,row,col)
        assert den*int(lhs)==rhs,('boson gauge closure',kind,p,pair,row,col,int(lhs),rhs)
        checks['boson_gauge_closure'][kind]+=1
        checks['boson_gauge_closure']['nonzero_lhs']+=bool(lhs)
        checks['boson_gauge_closure']['flip_lift_detected']+=bool(rhs)

for pair in range(528):
    if checks['boson_gauge_closure']['forced_nonzero']>=100:break
    for param in range(66):
        if checks['boson_gauge_closure']['forced_nonzero']>=100:break
        cols=np.flatnonzero(H[pair,param,:])
        for col in cols[:5]:
            if param<11:
                p=0;row=sym.index(tuple(sorted((p,param))))
            else:
                a,b=pair11[param-11];p=next(x for x in range(11) if x not in (a,b))
                row=66+tri.index(tuple(sorted((p,a,b))))
            den,rhs=gauge_rhs(pair,p,row,int(col))
            if not rhs:continue
            a,b=pair32[pair]
            lhs=(np.dot(BF[a,row,:].astype(np.int64),FB[p,b,:,col].astype(np.int64))+
                 np.dot(BF[b,row,:].astype(np.int64),FB[p,a,:,col].astype(np.int64))-
                 12*int(TR[p,pair])*int(row==col))
            assert den*int(lhs)==rhs,('forced nonzero gauge',pair,param,p,row,int(col),int(lhs),rhs)
            checks['boson_gauge_closure']['forced_nonzero']+=1
            checks['boson_gauge_closure']['nonzero_lhs']+=bool(lhs)
            checks['boson_gauge_closure']['flip_lift_detected']+=1
            if checks['boson_gauge_closure']['forced_nonzero']>=100:break
assert checks['boson_gauge_closure']['forced_nonzero']==100
assert checks['boson_gauge_closure']['flip_lift_detected']>=100

gh=manifest['formats']['GHSTHOM1'];gp=root/gh['path']
H3=np.memmap(gp,dtype='<i8',mode='r',offset=gh['arrays'][1]['offset'],shape=(528,11))
assert np.array_equal(H3,-47520*TR.T.astype(np.int64))
checks['reducibility_h3_translation']={'complete':528*11}
fe=manifest['formats']['FERMEUH1'];fp=root/fe['path']
R=np.memmap(fp,dtype='<i2',mode='r',offset=fe['arrays'][0]['offset'],shape=(11,352,352))
J=np.memmap(fp,dtype='<i2',mode='r',offset=fe['arrays'][1]['offset'],shape=(528,352,352))
HF=np.memmap(fp,dtype='<i4',mode='r',offset=fe['arrays'][2]['offset'],shape=(528,32,352))
checks['fermion_inverse']={'sampled_entries':0}
for _ in range(500):
    p=rng.randrange(11);row=rng.randrange(352);col=rng.randrange(352)
    want=9*int(row==col and row//32!=p)
    re=np.dot(R[p,row,:].astype(np.int64),KF[p,:,col].astype(np.int64))
    er=np.dot(KF[p,row,:].astype(np.int64),R[p,:,col].astype(np.int64))
    assert int(re)==want and int(er)==want,('fermion inverse',p,row,col,int(re),int(er),want)
    checks['fermion_inverse']['sampled_entries']+=1

checks['fermion_gauge_euler_closure']={'random':0,'forced_nonzero':0,'nonzero_lhs':0,'omit_euler_detected':0,'flip_gauge_detected':0}
def check_fermion(p,pair,row,col,kind):
    a,b=pair32[pair]
    closure=(np.dot(FB[p,a,row,:].astype(np.int64),BF[b,:,col].astype(np.int64))+
             np.dot(FB[p,b,row,:].astype(np.int64),BF[a,:,col].astype(np.int64))-
             12*int(TR[p,pair])*int(row==col))
    euler=np.dot(J[pair,row,:].astype(np.int64),KF[p,:,col].astype(np.int64))
    gauge=int(HF[pair,row%32,col]) if row//32==p else 0
    assert 9*int(closure)==int(euler)+gauge,('fermion closure',kind,p,pair,row,col,int(closure),int(euler),gauge)
    checks['fermion_gauge_euler_closure'][kind]+=1
    checks['fermion_gauge_euler_closure']['nonzero_lhs']+=bool(closure)
    checks['fermion_gauge_euler_closure']['omit_euler_detected']+=bool(euler)
    checks['fermion_gauge_euler_closure']['flip_gauge_detected']+=bool(gauge)
for _ in range(1000):
    check_fermion(rng.randrange(11),rng.randrange(528),rng.randrange(352),rng.randrange(352),'random')
for pair in range(528):
    if checks['fermion_gauge_euler_closure']['forced_nonzero']>=100:break
    for spin in range(32):
        if checks['fermion_gauge_euler_closure']['forced_nonzero']>=100:break
        cols=np.flatnonzero(HF[pair,spin,:])
        for col in cols[:5]:
            check_fermion(0,pair,spin,int(col),'forced_nonzero')
            if checks['fermion_gauge_euler_closure']['forced_nonzero']>=100:break
assert checks['fermion_gauge_euler_closure']['forced_nonzero']==100
assert checks['fermion_gauge_euler_closure']['omit_euler_detected']>0
assert checks['fermion_gauge_euler_closure']['flip_gauge_detected']==100
print(json.dumps({'status':'passed_sampled_only','seed':110327,'inputs_rehashed_and_size_checked':len(manifest['formats']),'checks':checks,'majorana_checks':{'signed_permutation_gamma':11,'clifford_ordered_pairs':121,'charge_antisymmetric':True,'charge_orthogonal':True,'C_gamma_symmetric':11,'timelike_translation_rank_exact':32,'null_translation_rank_exact':16,'null_rank_upper_bound':'(gamma0+gamma1)^2=0'},'source_payload':q['path'],'source_payload_sha256':q['sha256'],'euler_payload':e['path'],'euler_payload_sha256':e['sha256'],'boson_homotopy_payload_sha256':bo['sha256'],'fermion_homotopy_payload_sha256':fe['sha256'],'reducibility_payload_sha256':gh['sha256'],'majorana_payload_sha256':manifest['formats']['H1760MJ1']['sha256'],'formula_sources':['cuda/component_susy_gauge_polynomial.cu','cuda/component_susy_euler_polynomial.cu','cuda/component_boson_closure_gauge_homotopy.cu','cuda/component_fermion_closure_euler_homotopy.cu','cuda/component_reducibility_closure_homotopy.cu'],'scope':'Selected exact coefficient reconstruction and cross-payload identities; not a full coefficient replay'},indent=2))
