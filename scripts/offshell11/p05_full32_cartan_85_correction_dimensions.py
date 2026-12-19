#!/usr/bin/env python3
"""Exact grade-five correction and ideal parameter budgets, not ranks."""
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
import json

with redirect_stdout(StringIO()):
    import p05_full32_cartan_compact_panel as p

def dims(j,n):
    out=[]
    for r in range(j+1):
        if not 0<=n-r<=16:
            out.append([0,0,0])
            continue
        z=p.tensor(p.spin,p.power(p.U,min(n-r,16-n+r),True))
        a=p.sing(p.grav(j,r),z)
        b=sum((-1)**i*p.mult(p.tensor(z,p.symV(min(r,j-r)-i)),
                 tuple(j+2*(k<i) for k in range(4))) for i in range(min(r,j-r)+1))
        out.append([a,b,a-b])
    return list(map(sum,zip(*out)))

if __name__=='__main__':
    T={n:{j:dims(j,n) for j in (2,3)} for n in range(1,20,2)}
    I3=[T[n][3][2] for n in range(5,20,2)]
    I2=[T[n][2][2] for n in range(1,20,2)]
    assert I3==[51,83,106,98,67,34,9,1]
    assert I2==[1,6,10,14,17,14,10,6,1,0]
    print(json.dumps(dict(schema='p05-actual-85-correction-homogeneous-budget-v1',
       grade=5,highest_regular_jet_order=7,dims_by_radical_count_and_ghost=T,
       column_order=['gravitational','Cartan','ideal'],
       regular_pullback_field_slots=sum(I3)+1,relative_scalar_slot=1,
       regular_first_two_pullback_field_jets=sum(I3[:2])+1,
       each_generic_ideal_gauge_slots=sum(I2),generic_gauge_minimum_normal_order=-2,
       simultaneous_input_upper=sum(I3)+1+2*sum(I2),
       describes_domain_before_gauge_or_sector_ranks=True),indent=2,sort_keys=True))
