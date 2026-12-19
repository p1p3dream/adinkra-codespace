"""Exact rational multiplicity of the sole possible cubic obstruction."""
from fractions import Fraction
from p05_117_secondjet_deletion_20261208 import base,folded
def add(E,r):
    v={j:Fraction(x) for j,x in r.items() if x}
    while v:
        i=min(v); z=v[i]
        if i not in E:
            E[i]={j:x/z for j,x in v.items()};return
        for j,x in E[i].items():
            y=v.get(j,0)-z*x
            if y:v[j]=y
            else:v.pop(j,None)
if __name__=='__main__':
    base.addrow=add
    a,b=[folded(k,8-k,(2,1,1,1,0)) for k in (7,6)]
    print(a,b,'middle multiplicity', b[-2]-a[-1]-b[-1])
