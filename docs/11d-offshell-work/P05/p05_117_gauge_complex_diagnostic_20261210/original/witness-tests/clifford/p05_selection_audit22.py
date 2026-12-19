import ast,struct,sys,gzip,json,hashlib
from pathlib import Path
from itertools import product
from fractions import Fraction as F
W=Path('/private/tmp/p05-selected-ab.ywzh4n3s')
C=[0,1,2,4,8,3,5,6];ORIENT=[x for i in C for x in (i,15-i)]
def parity(a):return (-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])
def h(i):return (-1)**((i&5).bit_count())
def local_matrices(i):
 def action(q):
  out=[0]*4
  for k,z in enumerate(q):
   if not k&1:out[k|1]+=z
   if k&2:out[k^2]+=(-1)**(k&1)*h(i)*z
  return out
 # vacuum killed by q_(15-i), then two locally nonidentical spectator vacua
 v=[1,0,0,-h(i)];w=[0,0,1,0]
 columns=[v,action(v),w,action(w)]
 M=[[F(c)*1 for c in row]+[F(a==b) for b in range(4)] for a,row in enumerate(zip(*columns))]
 for k in range(4):
  j=next(j for j in range(k,4) if M[j][k]); M[k],M[j]=M[j],M[k];z=M[k][k];M[k]=[n/z for n in M[k]]
  for j in set(range(4))-{k}:
   c=M[j][k];M[j]=[u-c*v for u,v in zip(M[j],M[k])]
 return columns,[r[4:] for r in M]
locals=[local_matrices(i) for i in C]
def terms(x,y,m,source):
 # q creators are in fixed pair order, but in the module vector they
 # act after spectator seeds. Cross earlier odd spectators explicitly.
 pre=[sum(y>>j&1 for j in range(k)) for k in range(8)]
 if source:
  for inp in product(*[[(a,c) for a,c in enumerate(locals[k][1][(x>>k&1)+2*(y>>k&1)]) if c] for k in range(8)]):
   o=[ORIENT[2*k+b] for k,(a,_) in enumerate(inp) for b in range(2) if a>>b&1]
   s=parity(o)*(-1)**sum(pre[k] for k in range(8) if x>>k&1)
   for a,c in inp:s*=c
   yield sum(1<<i for i in o),s
 else:
  occ=[i for i in ORIENT if m>>i&1]; native_sign=parity(occ)
  for inp in product(*[[(b,c[(m>>ORIENT[2*k]&1)+2*(m>>ORIENT[2*k+1]&1)]) for b,c in enumerate(locals[k][0]) if c[(m>>ORIENT[2*k]&1)+2*(m>>ORIENT[2*k+1]&1)]] for k in range(8)]):
   yy=sum((b>>1)<<k for k,(b,c) in enumerate(inp)); xx=sum((b&1)<<k for k,(b,c) in enumerate(inp))
   n=sum((yy&((1<<k)-1)).bit_count() for k in range(8) if xx>>k&1)
   d=native_sign*(-1)**n
   for b,c in inp:d*=c
   yield (xx,yy),d
def readbank():
 b=(W/'basis-verified.bin').read_bytes();assert b==(W/'basis.bin').read_bytes()
 n,=struct.unpack_from('<I',b);i=4;K=[]
 for _ in range(n):
  s,=struct.unpack_from('<I',b,i);i+=4;L={}
  for _ in range(s):
   x,y,c=struct.unpack_from('<BBi',b,i);i+=6
   L.setdefault(x,[]).append((y,c))
  K.append(L)
 assert i==len(b)
 return K
def bareiss(a):
 a=[r[:] for r in a];last=1;s=1
 for i in range(len(a)-1):
  j=next(j for j in range(i,len(a)) if a[j][i])
  if i!=j:a[i],a[j]=a[j],a[i];s=-s
  pivot=a[i][i]
  for j in range(i+1,len(a)):
   for k in range(i+1,len(a)):
    a[j][k],r=divmod(a[j][k]*pivot-a[j][i]*a[i][k],last);assert r==0
   a[j][i]=0
  last=pivot
 return s*a[-1][-1]
from functools import lru_cache
@lru_cache(None)
def source_terms(x,y):return tuple(terms(x,y,0,True))
def audit(p,orig=None):
 b=(W/f'seed-{p}.bin').read_bytes();q,n=struct.unpack_from('<II',b);assert q==p and len(b)==8+10*n
 K=readbank();assert len(K)==22
 rows=[]
 for line in (W/f'full-{p}.log').read_text().splitlines()[1:]:
  left,right=line.split('[',1);r,u,m,d=map(int,left.split());rows.append((r,u,m,d,ast.literal_eval('['+right)))
 keys={(r,u) for r,u,m,d,a in rows};G={k:{} for k in keys}
 for r,u,m,c in struct.iter_unpack('<HHHI',b[8:]):
  if (r,u) in keys:assert m not in G[r,u];G[r,u][m]=c
 if orig:
  ob=Path(orig).read_bytes();assert hashlib.sha256(ob).hexdigest()=='8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796'
  Z={k:{} for k in keys}
  for o,r,u,mm,n,d in json.loads(gzip.decompress(ob))['entries']:
   if (r,u) not in keys:continue
   assert 2*o==r+16-len(mm)-5; Z[r,u][sum(1<<i for i in mm)]=n*pow(d,-1,p)%p
  assert Z==G
 def mod(c):return c.numerator*pow(c.denominator,-1,p)%p
 @lru_cache(None)
 def src(r,u,x,y):
  return sum(mod(c)*G[r,u].get(m,0) for m,c in source_terms(x,y))%p
 A=[]
 for r,u,m,d,expected in rows:
  assert d==r+16-m.bit_count() and (d in (1,3) or d==5 and m&32769==0)
  row=[sum(b*c*src(r,u,z,y) for (x,y),b in terms(0,0,m,False) for z,c in k.get(x,[]))%p for k in K]
  assert row==expected,(r,u,m,d,row,expected); A.append(row)
 print('prime',p,'original source checked',bool(orig),'rows',len(A),'words',len(A)*len(K),'bareiss determinant',bareiss(A)%p,'cache',src.cache_info())
for p in (65521,65537):audit(p,sys.argv[1] if len(sys.argv)>1 else None)
