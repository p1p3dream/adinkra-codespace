import hashlib,json,struct,sys,itertools
from collections import defaultdict
from math import lcm,gcd
from fractions import Fraction as QQ
from build_quartic_pure_spinor_raw_n8_m3_gamma_rank import GAMMA,GAMMA_SHA
from build_quartic_pure_spinor_raw_n8_m4 import WEIGHTS,metric_signs
b=GAMMA.read_bytes();assert hashlib.sha256(b).hexdigest()==GAMMA_SHA
g=struct.unpack_from('<11264h',b,72)
C=(0,1,2,4,8,3,5,6)
h=metric_signs()
idx={a:(k,w) for k,i in enumerate(C) for a,w in [(i,1),(15-i,0)]}
def q(a,x):
    j,w=idx[a]; mask=1<<j
    if (x&mask==0)!=bool(w): return 0,0
    s=(-1)**((x&(mask-1)).bit_count())
    return x^mask,s*(1 if w else 2*h[a])
def root(a,b):
    return [[(u,c) for u in range(16) if (c:=sum(g[1024*a+32*u+k]*g[1024*(b+5)+32*k+j] for k in range(32)))] for j in range(16)]
def spin(M,x):
    z=defaultdict(int)
    for j,col in enumerate(M):
        y,d=q(15-j,x)
        if d:
            for u,c in col:
                k,e=q(u,y)
                if e:z[k]+=h[j]*c*d*e
    return {k:c for k,c in z.items() if c}
X=[x for x in range(256) if x.bit_count()%2==0]
w={x:tuple(sum(WEIGHTS[a][j] for k,a in enumerate(C) if x>>k&1) for j in range(4)) for x in X}
P=[(x,y) for x in X for y in X if w[x]==w[y]]
ip={v:i for i,v in enumerate(P)}
matrix={}
n=0
for a,b in [(2,3),(3,4),(4,5),(3,2),(4,3),(5,4)]:
    M=root(a,b)
    Jall={x:spin(M,x) for x in range(256)}
    for x in range(256):
        for t in range(16):
            k,c=q(t,x); z=defaultdict(int)
            for j,v in Jall[k].items():z[j]+=c*v
            for j,v in Jall[x].items():
                l,e=q(t,j);z[l]-=e*v
            rhs=defaultdict(int)
            for j,v in M[t]:
                l,e=q(j,x);rhs[l]+=4*v*e
            assert {k:v for k,v in z.items() if v}=={k:v for k,v in rhs.items() if v}
    J={x:Jall[x] for x in X}
    rows=defaultdict(lambda:defaultdict(int))
    for i,(x,y) in enumerate(P):
        for z,c in J[x].items(): rows[z,y][i]+=c
        for z in X:
            if y in J[z]:rows[x,z][i]-=J[z][y]
    for row in rows.values():
        row={i:QQ(c) for i,c in row.items() if c}
        if row:matrix[n]=row;n+=1
print('unknowns',len(P),'constraints',n,file=sys.stderr)
piv={}
for row in matrix.values():
    while row:
        k=min(row)
        a=row[k]
        if k not in piv:
            piv[k]={j:c/a for j,c in row.items()}
            break
        for j,c in piv[k].items():
            z=row.get(j,0)-a*c
            if z:row[j]=z
            elif j in row:del row[j]
B=[]
for k in sorted(set(range(len(P)))-piv.keys()):
    x=[QQ(int(i==k)) for i in range(len(P))]
    for j,row in sorted(piv.items(),reverse=True):x[j]=-sum(c*x[i] for i,c in row.items() if i!=j)
    assert all(sum(c*x[i] for i,c in row.items())==0 for row in piv.values())
    B.append(x)
assert len(B)==22
output=[]
for r in B:
    den=lcm(*(int(c.denominator) for c in r))
    introw=[int(c*den) for c in r]
    div=gcd(*introw)
    output.append([(x,y,c//div) for (x,y),c in zip(P,introw) if c])
print('supports',[len(b) for b in output],file=sys.stderr)
assert max(abs(c) for b in output for x,y,c in b)<1000000
sys.stdout.buffer.write(struct.pack('<I',len(output)))
for col in output:
    sys.stdout.buffer.write(struct.pack('<I',len(col)))
    for x,y,c in col:sys.stdout.buffer.write(struct.pack('<BBi',x,y,c))
