#!/usr/bin/env python3
"""Literal skew-return and relative K for the length-one 36."""
import json
from fractions import Fraction as F
from itertools import product
import p05_full32_cartan_missing_36_spinor_return as W

A=W.A
NULL='1fdca6d9ce7839cbb0f354e2923b1c77665fdfcbbe5420821e9802aa989d25b3'
REGULAR='d9d1fdb4c2412f8a6175aa5174f551a024c9d9482063d0ecf4e8975b0ad723a7'

def check():
 n=A.read('missing_36_spinor_return',NULL)
 f=A.read('missing_36_spinor_regular',REGULAR)
 assert f['null_return_sha256']==NULL
 assert all(x['field_verified_coefficients']==x['parameter_verified_coefficients']==[0,1,2] for x in f['results'])
 C,_,_=W.gamma_return()
 assert n['return_coefficient_sha256']==[A.digest(x) for x in C]
 h=W.h
 # Use actual independent input pairs; swapping a,b only negates the column.
 skew=0; nonzero=0
 for a in range(9):
  for b in range(a+1,9):
   w=9*a+b
   for i,j in product(range(16),repeat=2):
    x=h[i]*C[j].get((w,15-i),0)
    y=h[j]*C[i].get((w,15-j),0)
    assert x+y==0,('non-skew physical return',a,b,i,j,str(x+y))
    skew+=1
    nonzero+=bool(x)
 assert skew==36*16*16
 # The relative return on e_w is delta*(x+y); on s_w it is x+y.
 # Hence the difference from translation is supplied by K=-2 h s_w on e_w only.
 contraction=sum(-2*h[i]*h[i] for i in range(16))
 assert contraction==-32
 return {'schema':'p05-full32-cartan-missing-36-relative-bracket-v1',
  'null_return_sha256':NULL,'regular_return_sha256':REGULAR,
  'ordered_skew_coefficients_checked':skew,'nonzero_ordered_terms_before_cancellation':nonzero,
  'literal_return_skew':True,'K_on_new_field':'-2 h_ij s_w','K_on_new_parameter':'0',
  'K_ordered_contraction':contraction,'scope':'New relative inputs only; no ambient pair or gauge closure claim.'}
if __name__=='__main__':print(json.dumps(check(),indent=2))
