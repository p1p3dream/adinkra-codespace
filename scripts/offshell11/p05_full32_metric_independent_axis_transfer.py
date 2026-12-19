"""Exact transfer from independent to orthogonal transverse-axis overlaps."""
from fractions import Fraction as Q
from math import comb,prod
from hashlib import sha256
from pathlib import Path
import json
root=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
raw=(root/'p05_full32_metric_radial_switch_progress_n22-20261203.json').read_bytes()
saved=json.loads(raw)
keys=[tuple(s["pair"]) for s in saved['known_terms']+saved['missing']]
basis=[(w-2*j,j) for j in range(4) for w in range(max(4,2*j),7)]
def coef(i,j,a,b):
    k=6-i-2*j
    return 2**i*(-16)**j*sum(comb(i,c)*comb(k,a-j-c)*comb(k,b-j-c)
        for c in range(i+1) if 0<=a-j-c<=k and 0<=b-j-c<=k)
alpha=[Q(prod(8+2*l for l in range(j)),prod(9+2*l for l in range(j))) for j in range(4)]
M=[[Q(coef(i,j,*ab)) for i,j in basis] for ab in keys]
n=len(M)
aug=[row[:]+[Q(t==j) for t in range(n)] for j,row in enumerate(M)]
for k in range(n):
    h=next(h for h in range(k,n) if aug[h][k])
    aug[h],aug[k]=aug[k],aug[h]
    d=aug[k][k];aug[k]=[x/d for x in aug[k]]
    for h in range(n):
        if h!=k:
            d=aug[h][k];aug[h]=[x-d*y for x,y in zip(aug[h],aug[k])]
inv=[row[n:] for row in aug]
transfer=[[sum(v*alpha[j]*w for v,(_,j),w in zip(row,basis,col)) for col in zip(*inv)] for row in M]
for k,row in enumerate(transfer):
    assert all(not x for x in row[k+1:])
    assert row[k]==alpha[keys[k][1]]
    assert [sum(a*b for a,b in zip(row,col)) for col in zip(*M)]==[v*alpha[j] for v,(_,j) in zip(M[k],basis)]
p=saved['prime']
def mod(x):return x.numerator*pow(x.denominator,-1,p)%p
known=[t['value'] for t in saved['known_terms']]
k=keys.index((3,2)); row=transfer[k]
offset=sum(mod(c)*x for c,x in zip(row[:k],known))%p
# Same-axis c²=1 kills all j>0. Check the separately archived all-attached arm.
all_att=Q(3,80)*sum(Q(x)*sum(v*w for v,(_,j),w in zip(M[k],basis,col) if j==0) for x,col in zip(known,zip(*inv)))
assert mod(all_att)==46778
report={'bound_progress_sha256':sha256(raw).hexdigest(),'prime':p,'keys':keys,'basis_p_z':basis,
 'alpha':list(map(str,alpha)),'rows_N_ind_in_terms_of_N_orth':[list(map(str,r)) for r in transfer],
 'N32_ind_offset_mod_p':offset,'N32_ind_multiplier_mod_p':mod(row[k]),
 'inverse_multiplier_mod_p':mod(1/row[k]),'all_attached_recheck_mod_p':mod(all_att),
 'physical_independent_N32':None}
print(json.dumps(report,indent=2))
