#!/usr/bin/env python3
"""Bind the whole H2 and ordinary normal receipts, without replaying ranks."""
import json
from hashlib import sha256
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
SEALS={
 'p05_full32_cartan_artinian_null_exhaustion-20261203.json':'b00814697d62a4d8ca8acc71121b637d29894bca740450dc447ad4f5167c99e0',
 'p05_full32_cartan_null_solution_surplus-20261203.json':'69f3ac79dca79dd8392cabb2ba61dfad0a92f50fc8b40c61167efb22c3564899',
 'p05_full32_ordinary_unramified_smith-20261203.json':'6990913c619d00d0b0c74f7f1c7442bb6a38910addbab9055c39d681253770c0',
 'p05_full32_pure_spinor_full_first_normal_transport-20261203.md':'2a18b2d0dd5771b02d62470e35f278c82b29e764ed1d3318e62aea8943ebf94d'
}

def read(k):
 s=(ROOT/k).read_bytes()
 assert sha256(s).hexdigest()==SEALS[k]
 return json.loads(s) if k.endswith('.json') else s.decode()

def main():
 art,red,old,note=map(read,SEALS)
 vals=set()
 for t in art['checks']:
  assert t['ranks']==[3840,14002]
  vals.add(t['hilbert'][2]*256-sum(t['ranks']))
 assert vals=={78}
 P=red['actual_image_bindings']['P_dimension_with_active_simple']
 assert P==78*256==19968
 assert P<2**16
 assert old['determinant_order_in_delta']==256
 assert old['total_elementary_order_histogram']['1']==256
 assert 'first normal is an isomorphism' in note and 'Betti completeness premise' in note
 print(json.dumps({'schema':'p05-full32-cartan-first-normal-naturality-v1','sealed_inputs':SEALS,
  'non_null_H2_B':{'null_dimension':P,'nondegenerate_32_charge_simple_minimum':65536,
   'argument':'upper semicontinuity gives zero on a nonempty nonnull open; algebraic Spin and simultaneous dilation propagate to every geometric nonnull point',
   'dilation':'F(lambda,theta) -> F(s lambda,s theta) conjugates d_p to d_(s^2 p)',
   'non_null_rank_replayed':False},
  'pinned_J_Bockstein':{'degreewise_split_base_change':True,
   'naturality':'(p_A)_* beta_J = beta_A (p_A)_* via projection of an actual lifted pullback cycle',
   'null_H3_projection_isomorphism_dimension':256,
   'injective_rank':256,'pinned_H4_projection_surjective':True,
   'normal_parameter':'delta_red on p=k-2 delta_red ell; ordinary physical normal differs by a unit'},
  'elementary_divisors':{'H3_over_unramified_trait_zero':True,
   'H4_delta_primary_torsion':{'order_1':256,'higher_orders':0},
   'H4_free_part_not_determined':True,'proof':'UCT connecting map followed by reduction is injective; an element killed by delta from a summand of length>=2 would reduce to zero'},
  'scope':'Polynomial complex on the pinned unramified trait, under the archived ordinary comparison premise; no kinetic, regulated pairing or completed-domain statement.'},indent=2))
if __name__=='__main__':main()
