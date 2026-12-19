"""Rest-frame Ward and little-group obstruction to a vector/two-form action block."""
import json
from itertools import combinations
from p05_six_mixed_duality_equations import wedge as exterior_p, star
from sympy import eye, zeros, Matrix, kronecker_product, I

# Spatial one- and two-forms are exactly the nonzero temporal gauge quotients.
pairs = list(combinations(range(4), 2))
unit = eye(4)
def wedge(a,b):
    return Matrix([a[i]*b[j]-a[j]*b[i] for i,j in pairs])

rows=[]
for i,j in pairs:
    J=zeros(4); J[i,j]=1; J[j,i]=-1
    J2=Matrix.hstack(*(wedge(J*unit[:,a],unit[:,b])+wedge(unit[:,a],J*unit[:,b])
                      for a,b in pairs))
    # Column-by-column vectorization of J2 X - X J, X: spatial vector -> two-form.
    rows.append(kronecker_product(eye(4),J2)-kronecker_product(J.T,eye(6)))
rank=Matrix.vstack(*rows).rank()
assert rank==24
# One screen direction of the measured plane in old (H,A,T) order.
P=Matrix([[0,I],[1,0],[0,1]])
n=Matrix([[I,0,1]])
assert n*P==zeros(1,2)
proj2=Matrix.diag(0,0,1)
assert (n*proj2*P).rank()==1 and P.row_join(proj2*P).rank()==3
multiplier_counts=[]
u=eye(5)
for p, expected in [(u[:,0],0),(u[:,0]+u[:,1],3),(u[:,0]+u[:,2],3)]:
    D=(-star*exterior_p(p,1)).row_join(exterior_p(p,2))
    extra=10-D.T.rank()  # C is expressed in the dual three-form basis
    assert extra==expected
    multiplier_counts.append(extra)
print(json.dumps(dict(schema='p05-vector-twoform-action-block-v1',
    temporal_quotient_dims=[4,6],intertwiner_unknowns=24,rotation_constraint_rank=rank,
    bare_multiplier_extra_modes_time_null1_null2=multiplier_counts,
    measured_plane_rank=P.rank(),rank_after_adjoining_twoform_projection=3),indent=2))
