"""Exact dual top multiplication, vector times 330 to 3003."""
from fractions import Fraction
from p05_117_cubic_tau330_control_20261208 import matrix
from p05_117_cubic_dual_line_20261208 import add

def run():
    src,rd,orbs=matrix(4,2,(1,1,1,1,0))
    E={}
    for j in rd:add(E,{j:1})
    for r in sorted(src.values(),key=len):add(E,r)
    W=[]
    for z in sorted(set(range(len(orbs)))-set(E)):
        v={z:Fraction(1)}
        for i in sorted(E,reverse=True):
            x=-sum(a*v.get(j,0) for j,a in E[i].items() if j!=i)
            if x:v[i]=x
        assert not set(rd).intersection(v)
        assert all(not sum(a*v.get(j,0) for j,a in r.items()) for r in src.values())
        w={}
        for j,x in v.items():
            for m,s in orbs[j].items():
                if not m&(1<<16):
                    w[m|(1<<16)]=s*x*(-1)**((m&0xffff).bit_count())
        W.append(w)
    rows,rd,orbs=matrix(6,2,(2,1,1,1,0))
    read=set(rd); n=len(orbs)
    lifts=[]
    for w in W:
        used=set();vec={}
        for j in rd:
            orb=orbs[j]; m=next(iter(orb))
            x=orb[m]*w.get(m^(1<<31),0)
            if x:vec[j]=x
            for a,s in orb.items():
                assert w.get(a^(1<<31),0)==s*x
                if x:used.add(a^(1<<31))
        assert used==set(w)
        lifts.append(vec)
    E={};F={}
    for row in sorted(rows.values(),key=len):
        short={j:x for j,x in row.items() if j not in read}
        add(E,short)
        for i,v in enumerate(lifts):
            a=sum(x*v.get(j,0) for j,x in row.items())
            if a:short[n+i]=a
        add(F,short)
    print('dual 330 closed cochains',len(W),'support',list(map(len,W)),
          'unread rank',len(E),'augmented',len(F),'gain',len(F)-len(E))

if __name__=='__main__':run()
