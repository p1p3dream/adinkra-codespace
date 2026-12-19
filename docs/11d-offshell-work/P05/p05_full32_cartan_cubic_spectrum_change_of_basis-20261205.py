"""Exact changes of cubic operator in the pinned nested basis, not rank tests."""
import itertools,json,math
from collections import Counter
from pathlib import Path
bins=(85,117,133,165,189,221,253,285,357)
def newton(t):return [1,t,t*(t-32),t*(t-32)*(t-48)]
result=[]
for triple in itertools.combinations(bins,3):
 a,b,c=[v-85 for v in triple]; h=80-a-b-c
 coeff=[-a*b*c,a*b+a*c+b*c-1536+32*h,h,1]
 # Two cubics which agree at four distinct rational arguments are identical.
 for t in (0,32,48,80,104,136,168,200,272):
  assert sum(u*v for u,v in zip(coeff,newton(t)))==math.prod(t-i for i in (a,b,c))
 if 85 in triple:assert coeff[0]==0 and coeff[1]==(b-32)*(c-32)
 if triple[:2]==(85,117):assert coeff==[0,0,133-triple[2],1]
 result.append({'bins':triple,'coeff_I_T_Q2_Q3':coeff})
assert len(result)==84 and sum(85 in z['bins'] for z in result)==28
assert sum(r['coeff_I_T_Q2_Q3'][:2]==[0,0] for r in result)==7
out={'scope':'formal operator identities on unchanged maps; no additional physical ranks inferred','basis':['I','T=4C2-85','Q2=T(T-32)','Q3=T(T-32)(T-48)'],'triples':result}
print(json.dumps(out,indent=2))
