#!/usr/bin/env python3
"""Reconstruct the complete 38-channel source behind the h12 A-only projection."""
import hashlib,json,math
from fractions import Fraction as F
from pathlib import Path
from p06_grade10_full38_post_h4_intersection import nullspace,rank
ROOT=Path(__file__).resolve().parents[2];B=ROOT/'docs/11d-offshell-work/P06'
FILES=['actual-image-curvature-fourform-grade10-full38-source-manifest.json','actual-image-curvature-fourform-grade10-full38-stream-rank.json','actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json','actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json','actual-image-curvature-fourform-grade10-h12-source-guided-preflight-v1.json']
OUT=B/'actual-image-curvature-fourform-grade10-h12-full38-source-line-v1.json'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
D=[json.loads((B/n).read_text()) for n in FILES];M,S,H8,H10,P=D
assert all(x['passed'] for x in D)
A=[16,17,18,30,35,37];other=[1,2,3]+list(range(10,16))+[25,26,27,28,29,34]
branches={}
for sign in ('plus','minus'):
 R=[[F(x) for x in v] for v in H8['branches'][sign]['remaining_source_basis']]
 K=nullspace([[v[i] for v in R] for i in [4,5,6,7,22,23,32,0]],17)
 I=[[sum(c[j]*R[j][i] for j in range(17)) for i in range(38)] for c in K]
 T=[[F(x) for x in row] for row in H10['two_by_five_inherited_raw_target_matrix']]
 Q=nullspace([[sum(T[k][j]*v[i] for j,i in enumerate(H10['inherited_g10_source_indices'])) for v in I] for k in range(2)],12)
 J=[[sum(c[j]*I[j][i] for j in range(12)) for i in range(38)] for c in Q]
 L=nullspace([[v[i] for v in J] for i in other],10)
 assert len(L)==1
 v=[sum(L[0][j]*J[j][i] for j in range(10)) for i in range(38)]
 den=math.lcm(*(x.denominator for x in v));z=[int(x*den) for x in v];g=math.gcd(*z);z=[x//g for x in z]
 assert z[17]>0
 assert all(sum(c*w for c,w in zip(z,row))==0 for row in S['branches'][sign]['C_integer_kernel_basis'][:0])
 assert all(sum(z[i]*w['row'][i] for i in range(38))==0 for w in S['branches'][sign]['C_witnesses'])
 fhat=[sum(z[i]*w['row'][i] for i in range(38)) for w in S['branches'][sign]['image_witnesses']]
 assert any(fhat)
 assert [str(v[i]) for i in A]==P['branches'][sign]['A_only_source_line_coordinates']
 assert all(z[i]==0 for i in other)
 branches[sign]={'nonzero_channel_coordinates':[{'index':i,'name':M['ordered_columns'][i]['name'],'coefficient':z[i],'first_height':M['ordered_columns'][i]['first_height']} for i in range(38) if z[i]],'C_witness_values':[sum(z[i]*w['row'][i] for i in range(38)) for w in S['branches'][sign]['C_witnesses']],'nonnull_Fhat_witness_values':fhat,'full_source_support':sum(bool(x) for x in z),'h12_active_support':sum(bool(z[i]) for i in A),'first_h10_dressed_support':sum(bool(z[i]) for i in [8,9,24,33,36])}
assert branches['plus']['full_source_support']==branches['minus']['full_source_support']==9
receipt={'schema':'p06-grade10-h12-full38-source-line-v1','passed':True,'branches':branches,'input_sha256':{str((B/n).relative_to(ROOT)):sha(B/n) for n in FILES},'scope':'Exact primitive 38-channel source line in the full C_sigma kernel and an h10-selected-row survivor. It has nine nonzero channels, not four: five first-h10 dressed sources and four h12-active inherited sources. Full h10 selector quotient and h12 ambient correction remain open.'}
OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(sha(OUT))
