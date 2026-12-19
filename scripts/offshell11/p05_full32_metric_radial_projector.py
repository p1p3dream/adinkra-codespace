"""Exact 28-sample projector for bi-invariant Spin(11) scalar matrix coefficients."""
from fractions import Fraction as Q
import json
B=[(i,d-i) for d in range(7) for i in range(d+1)]
def cas_col(i,j):
    terms=[((i,j),22*i+18*j+4*i*(i-1)+4*i*j+2*j*(j-1)),
           ((i-1,j),-8*i-4*i*(i-1)-8*i*j),
           ((i-2,j+2),-8*i*(i-1)),((i+1,j-2),-j*(j-1))]
    return {k:v for k,v in terms if v}
C=[cas_col(i,j) for i,j in B]
def apply_row(r):
    return [sum(r[B.index(k)]*v for k,v in c.items()) for c in C]
keep={0,18,22,40}
vals=sorted({c.get(k,0) for c,k in zip(C,B)})
ev=[Q(2**i) for i,j in B]
ell=[Q(0)]*len(B)
for t in sorted(keep):
    row=ev
    for z in vals:
        if z!=t: row=[(a-z*b)/(t-z) for a,b in zip(apply_row(row),row)]
    assert apply_row(row)==[t*b for b in row]
    ell=[a+b for a,b in zip(ell,row)]
# Select 28 exact rational two-plane rotations by independent evaluation rows.
# Modular rank only selects rows. The interpolation and verification are rational.
nodes=[]; data=[]; piv={}; prime=65521
def cos_h(t): return (1-t*t)/(1+t*t)
ts=[Q(0),Q(1),Q(1,2),Q(-1,3),Q(2),Q(1,4),Q(3),Q(2,3),Q(3,4),Q(1,5),Q(5,2)]
for k,t in enumerate(ts):
    for h in ts[:k+1]:
        x,y=cos_h(t),cos_h(h); U,V=x*x+y*y,x*y
        row=[U**i*V**j for i,j in B]
        r=[int(z.numerator)*pow(int(z.denominator),-1,prime)%prime for z in row]
        for l,b in sorted(piv.items()):
            a=r[l]; r=[(c-a*d)%prime for c,d in zip(r,b)]
        idx=next((j for j,a in enumerate(r) if a),None)
        if idx is None:continue
        inv=pow(r[idx],-1,prime);piv[idx]=[a*inv%prime for a in r]
        nodes.append((str(t),str(h)));data.append(row)
        if len(nodes)==len(B):break
    if len(nodes)==len(B):break
assert len(data)==len(B)==28
# Solve transpose interpolation system by exact Gauss-Jordan elimination.
mat=[list(col)+[e] for col,e in zip(zip(*data),ell)]
for i in range(28):
    j=next(j for j in range(i,28) if mat[j][i])
    mat[i],mat[j]=mat[j],mat[i]
    a=mat[i][i]; mat[i]=[x/a for x in mat[i]]
    for j in range(28):
        if j!=i and mat[j][i]:
            a=mat[j][i];mat[j]=[x-a*y for x,y in zip(mat[j],mat[i])]
weights=[row[-1] for row in mat]
assert [sum(w*x for w,x in zip(weights,col)) for col in zip(*data)]==ell
assert ell[B.index((0,0))]==1 and ell[B.index((1,0))]==2
rec={"status":"universal scalar projector only, physical overlaps not computed",
     "variables":["tr(U^t U)","det U"],"degree_bound":6,"eigenvalues":vals,
     "kept":sorted(keep),"nodes_half_angle_tangents":nodes,"weights":[str(w) for w in weights]}
print(json.dumps(rec,indent=2,default=int))
