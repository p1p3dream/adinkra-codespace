#!/usr/bin/env python3
"""Check whether the literal 36 obstruction survives every first-normal vector primitive."""
import json,shutil,subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_enlarged_null_field_rotations as T

S,A,B,N,L,cl=T.S,T.A,T.B,T.N,T.L,T.cl
FIELD='253a9103600670681681f9142b56876184ad24177827d567d6516618ad655a78'
NORMAL='46e1fa354422481f6881a5a584f2d8b6d43ca010dd4db1057ef142e619bf7b77'

def solve(exe):
 normal=A.read('rotation_gauge_second_order',NORMAL)
 field=A.read('enlarged_null_field_rotations',FIELD)
 witness=next(x for x in field['field_screens'] if x['type']==36)
 assert not witness['compatible'] and witness['characteristic_zero_boundary_rank']==102
 assert witness['modular_ranks']==[102,102,103]
 assert T.dims(2,4,9)==[20,25,8]
 X=T.dims(1,4,9);Z=T.dims(0,4,9)
 assert sum(Z)==2 and sum(X)==21
 old=normal['first_order']
 assert (old['basis_dimension'],old['incoming_rank'],old['affine_dimension'])==(53,34,19)
 assert old['all_selected_kernel_vectors_verified_on_full_first_order_system']
 ws,act,_=T.representation(9)
 gs=S.groups(N.gs,act)
 cols=[];profiles=[]
 for r,d in enumerate(X):
  c,profile=S.panel(1,r,4,ws,gs,d,exe)
  cols+=c;profiles.append(profile)
 # Each evaluated boundary is an exact cochain column.
 Y=[T.Gd(c) for c in cols]
 rows=B.matrix(Y)
 rank=B.rank(rows,len(Y))
 assert rank<=19
 picked=S.modpiv(rows)
 assert len(picked)==rank==19,('need to compute residual H2',rank)
 selected={r:rows[r] for r,_,_ in picked}
 aug=B.rank_minor(selected,len(Y),19)
 return {'schema':'p05-full32-cartan-vector-first-normal-robustness-v1',
  'characteristic_zero_field_obstruction_sha256':FIELD,'sealed_first_normal_family_sha256':NORMAL,
  'ghost_zero_one_two_dimensions':[sum(Z),sum(X),53],
  'ghost_one_profiles':profiles,'verified_first_order_family_rank':34,
  'kernel_dimension':19,'exact_d1_rank':rank,'H2_dimension':0,
  'exact_d1_minor':aug,
  'transfer_identity':'K=d0 a, DK=-d0 Da, P36 Nprime DK=-d0 P36 Nprime Da',
  'survives_all_first_normal_vector_primitives':True,
  'scope':'Fixed z, D, rotation and field readout, with the complete 19-dimensional affine first-normal freedom.'}

def main():
 with TemporaryDirectory(prefix='p05-count4-vector-') as tmp:
  exe=str(Path(tmp)/'kernel')
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))
if __name__=='__main__':main()
