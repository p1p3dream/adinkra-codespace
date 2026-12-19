import sys,json,collections,itertools,hashlib,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"coupled_vector_320_fk_degree2_36_scalar_kernel_v1.json"
assert not OUT.exists()
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as lower
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as src0
import p06_grade24_h3_type768_highest_gate as spin
b=str(BASE)+'/'
h=json.load(open(b+'coupled_vector_320_even_factor_36_84_highest_v1.json'))['source'][0]['basis']; rad=json.load(open(b+'coupled_vector_320_radical_highest_k2_v1.json'))['irreps'][0]['basis_support']
norm=json.load(open(b+'coupled_vector_320_fk_even_kernel_normalization_v1.json'))
coeffs=norm['blocks'][0]['abstract_highest_kernel_basis'][0]
assert coeffs==[0,0,0,2,-5]
src=collections.defaultdict(int)
for a, coeff in zip(h,coeffs):
 for kind,axes,pk,pax,val in a:src[(kind,tuple(axes),pk,tuple(pax))]+=coeff*val
src={k:v for k,v in src.items() if v}
rv={tuple(indices):val for indices,val in rad}; nv={(0,1):1}
def mv(axes,root,spinor=False):
 for pos,old in enumerate(axes):
  moved=(lower.spinor_lower(old,root),1) if spinor else lower.vector_lower(old,root)
  if moved is None or moved[0] is None:continue
  nxt=axes[:pos]+(moved[0],)+axes[pos+1:]
  sign=src0.sign(nxt)
  if sign:yield tuple(sorted(nxt)),sign*moved[1]
def step_nat(v,root):
 out=collections.defaultdict(int)
 for axes,coeff in v.items():
  for next,fac in mv(axes,root):out[next]+=coeff*fac
 return {k:v for k,v in out.items() if v}
def step_rad(v,root):
 out=collections.defaultdict(int)
 for axes,coeff in v.items():
  for next,fac in mv(axes,root,True):out[next]+=coeff*fac
 return {k:v for k,v in out.items() if v}
def step_src(v,root):
 out=collections.defaultdict(int)
 for (kind,axes,pk,pax),coeff in v.items():
  for next,fac in mv(axes,root):out[(kind,next,pk,pax)]+=coeff*fac
  for next,fac in mv(pax,root):out[(kind,axes,pk,next)]+=coeff*fac
 return {k:v for k,v in out.items() if v}
nb=list(itertools.combinations(range(9),2));ni={v:i for i,v in enumerate(nb)}
ech={}; accepted=[];queue=collections.deque([(nv,src,rv,())]); deps=0;zeros=0; routes=[]
def reduce(v):
 a={ni[k]:F(z) for k,z in v.items()}
 for p,basis in sorted(ech.items()):
  if a.get(p):
   fac=a[p]
   for j,z in basis.items():
    a[j]=a.get(j,F(0))-fac*z
    if not a[j]:a.pop(j,None)
 return a
while queue:
 nat,source,radical,path=queue.popleft()
 if not nat:
  zeros+=1;assert not source and not radical;continue
 red=reduce(nat)
 if not red:
  deps+=1;continue
 p=min(red);fac=red[p];ech[p]={j:z/fac for j,z in red.items()};accepted.append((nat,source,radical,path));routes.append(len(path))
 for root in range(4):queue.append((step_nat(nat,root),step_src(source,root),step_rad(radical,root),path+(root,)))
print('accepted',len(accepted),'deps',deps,'zeros',zeros,'queue',len(queue),'maxpath',max(routes),'src terms',sum(len(x[1]) for x in accepted),'rad terms',sum(len(x[2]) for x in accepted))
print('max support',max(len(x[1]) for x in accepted),max(len(x[2]) for x in accepted));print('nat all indices',len(set(k for v,_,_,_ in accepted for k in v)))
import numpy as np
f=json.load(open(b+'coupled_vector_320_transverse_form_frame_join_v1.json'));n=np.array([[complex(*z) for z in row] for row in f['vector_inverse_numerator']]);p=nb;w=np.array([[n[a,i]*n[b,j]-n[a,j]*n[b,i] for i,j in p] for a,b in p]);g=w@w.T
Nat=np.array([[nat.get(key,0) for key in nb] for nat,_,_,_ in accepted],dtype=np.int64);Gp=Nat@g@Nat.T
print('Gp nz',np.count_nonzero(Gp),'rank',np.linalg.matrix_rank(Gp),'vals',collections.Counter(Gp.flatten()).most_common(8),'max',np.max(np.abs(Gp)))
def invq(a):
 d=len(a); A=[[F(int(a[i,j].real)) for j in range(d)]+[F(int(i==j)) for j in range(d)] for i in range(d)]
 for j in range(d):
  k=next(k for k in range(j,d) if A[k][j]);A[j],A[k]=A[k],A[j];z=A[j][j];A[j]=[x/z for x in A[j]]
  for k in range(d):
   if k!=j and A[k][j]:
    z=A[k][j];A[k]=[A[k][l]-z*A[j][l] for l in range(2*d)]
 return [row[d:] for row in A]
NatInv=invq(Nat);GpInv=invq(Gp)
assert all(sum(F(int(Nat[i,j]))*NatInv[j][k] for j in range(36))==int(i==k) for i in range(36) for k in range(36))
assert all(sum(F(int(Gp[i,j].real))*GpInv[j][k] for j in range(36))==int(i==k) for i in range(36) for k in range(36))
print('inverses verified','GpInv nz',sum(bool(x) for row in GpInv for x in row),'denom',set(x.denominator for row in GpInv for x in row if x))
bad=0;checked=0
for nat,source,radical,path in accepted:
 for root in range(4):
  nn=step_nat(nat,root);ss=step_src(source,root);rr=step_rad(radical,root)
  coeff=[sum(F(nn.get(nb[j],0))*NatInv[j][k] for j in range(36)) for k in range(36)]
  expect_s=collections.defaultdict(F);expect_r=collections.defaultdict(F)
  for k,z in enumerate(coeff):
   if z:
    for key,val in accepted[k][1].items():expect_s[key]+=z*val
    for key,val in accepted[k][2].items():expect_r[key]+=z*val
  if any(expect_s.get(key,0)!=val for key,val in ss.items()) or any(val!=ss.get(key,0) for key,val in expect_s.items()):bad+=1
  if any(expect_r.get(key,0)!=val for key,val in rr.items()) or any(val!=rr.get(key,0) for key,val in expect_r.items()):bad+=1
  checked+=1
print('path consistency',checked,'bad',bad)
path_bad=bad
scalar=collections.defaultdict(F)
for i in range(36):
 for j,z in enumerate(GpInv[i]):
  if not z:continue
  for sk,sv in accepted[i][1].items():
   for rk,rv in accepted[j][2].items():scalar[(*sk,rk)]+=z*sv*rv
scalar={k:v for k,v in scalar.items() if v}
print('scalar support',len(scalar),'denoms',set(z.denominator for z in scalar.values()),'maxnum',max(abs(z.numerator) for z in scalar.values()))
print('scalar wt bad',sum(tuple(src0.weight(axes)[t]+src0.weight(pax)[t]+sum(spin.sw(a)[t] for a in rk) for t in range(4))!=(0,0,0,0) for (kind,axes,pk,pax,rk),z in scalar.items()))
bad=[]
for root in range(4):
 res=collections.defaultdict(F)
 for (kind,axes,pk,pax,rk),z in scalar.items():
  for next,fac in src0.external_roots(kind,axes,root):res[(kind,next,pk,pax,rk)]+=z*fac
  for next,fac in src0.physical_roots(pk,pax,root):res[(kind,axes,pk,next,rk)]+=z*fac
  for pos,a in enumerate(rk):
   moved=spin.spin_raise(a,root)
   if moved is not None:
    rr=rk[:pos]+(moved,)+rk[pos+1:];fac=src0.sign(rr)
    if fac:res[(kind,axes,pk,pax,tuple(sorted(rr)))]+=z*fac
 bad.append(sum(bool(x) for x in res.values()))
print('raising bad',bad)
D=math.lcm(*(z.denominator for z in scalar.values()));vals=[int(z*D) for z in scalar.values()];gg=math.gcd(*vals);print('primitive scale',D,gg,'range',min(vals),max(vals),'primitive unique',collections.Counter(z//gg for z in vals))

assert len(accepted)==36 and deps==21 and zeros==88 and path_bad==0 and bad==[0]*4
assert len(scalar)==4704 and D==8 and gg==1
records=[[kind,list(axes),pk,list(pax),list(rk),int(z*D)]
         for (kind,axes,pk,pax,rk),z in sorted(scalar.items())]
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
inputs=[BASE/'coupled_vector_320_even_factor_36_84_highest_v1.json',
        BASE/'coupled_vector_320_radical_highest_k2_v1.json',
        BASE/'coupled_vector_320_transverse_form_frame_join_v1.json',
        BASE/'coupled_vector_320_fk_even_kernel_normalization_v1.json',
        Path(lower.__file__),Path(src0.__file__),Path(spin.__file__),Path(__file__)]
report={'schema':'coupled-vector-320-fk-degree2-36-scalar-kernel-v1',
        'passed':True,'source_factor_highest_coefficients':coeffs,
        'natural_36_module_dimension':len(accepted),'dependent_lowering_paths':deps,
        'zero_lowering_paths':zeros,'all_144_lowering_path_relations_agree':path_bad==0,
        'natural_metric_inverse_nonzero':sum(bool(x) for row in GpInv for x in row),
        'full_scalar_support':len(records),'primitive_scalar_coefficients':records,
        'weight_zero_failures':0,'raising_residuals':bad,
        'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in inputs},
        'boundary':'Exact full abstract degree-two Spin9 scalar vector obtained by pairing the active-factor 36-kernel with the radical 36. It is killed by the active-factor diagonal arrow by construction, but the radical degree-raising arrow and all regular-DVR lifts remain untested. No physical scalar image or irreducibility follows.'}
OUT.write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'support':len(records),'path_relations':checked}))
