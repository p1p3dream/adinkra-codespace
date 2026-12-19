"""Adapt the two archived rational stencil producers. No physical dot is taken here."""
import sys,hashlib,json,os
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
src=Path(sys.argv[1]); out=Path(sys.argv[2]); root=Path.cwd()
sys.path[:0]=[str(src),str(root/'scripts/offshell11')]
import test as t
assert Path(t.__file__).resolve()==(src/'test.py').resolve()
out.mkdir(exist_ok=True)
p0=Path(sys.argv[3])
piv=[tuple(map(int,l.split(' [')[0].split()[:3])) for l in p0.read_text().splitlines()[1:]]
# Only the old addresses, not the accepted Clifford coefficients, are reused.
extra=list(dict.fromkeys((r,u,m^(1<<j)^(1<<k)) for r,u,m in piv for j,k in [(1,2),(4,8),(3,5),(11,13)] if (m>>j^m>>k)&1))
coords=piv+extra[:32] if len(sys.argv)==4 else [tuple(map(int,l.split())) for l in Path(sys.argv[4]).read_text().splitlines()]
for r,u,m in coords:
 deg=r+16-m.bit_count()
 if len(sys.argv)<6:assert deg in (1,3) or deg==5 and m&32769==0
 h=t.direct(int(sys.argv[6]),0,(0,r,u,m));st,orb=t.routed(int(sys.argv[6]),0,(0,r,u,m))
 # At delta=1 all delta powers specialize to 1. Where the seed contains
 # several powers retain their sum at each (r,u,m); seed manages signs.
 def collect(a):
  z=Counter()
  for (_,r0,u0,m0),x in a.items():z[r0,u0,m0]+=x
  return {k:v for k,v in z.items() if v}
 z=collect(h);s=Counter(collect(st));s.update(collect(orb))
 for tag,row in [('direct',z),('routed',s)]:
  path=out/('%d-%d-%d.%s.tsv'%(r,u,m,tag))
  path.write_text(''.join('%d\t%d\t%d\t%d\t%d\n'%(*k,x.numerator,x.denominator) for k,x in sorted(row.items()) if x))
print('two independent stencil banks; equality required on the actual compact-invariant seed, not on unrestricted inputs')
