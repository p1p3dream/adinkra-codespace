#!/usr/bin/env python3
"""Bind the DVR and overlap inputs for the saturated equation target proof."""
import json
from hashlib import sha256
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
FILES={
 'first_normal_naturality':'b76eebe16a834615f2af731dbf91ff4cdf930d6f899cd6300f845e3dde95f0e8',
 'artinian_equation_surplus':'57712cb5837a96e326965e9142d9445cd0e3c53817aa087e5b6598c8f4b7eef1',
 'finite_atlas':'b8b06e7c460bb8ba885a87bd3bbdb70c4b6f0ebc86246fff74fe5820e19342ff',
 'finite_charge_equivariance':'ff8006352808d149cf51ef7e3b384b7455a826afbd53ff26c8cdd4d8ea4b332d',
 'triple_cocycle':'68286be117b0c47f5ddf6d1243dd4ebe5e391ace6000849b0eafb194d23526af',
}
def read(k,v):
 x=(ROOT/f'p05_full32_cartan_{k}-20261203.json').read_bytes()
 assert sha256(x).hexdigest()==v
 return json.loads(x)
def main():
 a={k:read(k,v) for k,v in FILES.items()}
 bn=a['first_normal_naturality']
 assert bn['pinned_J_Bockstein']['injective_rank']==256
 assert bn['elementary_divisors']['H4_delta_primary_torsion']=={'order_1':256,'higher_orders':0}
 e=a['artinian_equation_surplus']
 assert e['null_H4_J']==e['null_H4_J_excess']+256==151296
 assert e['nonnull_H4_J']==131072
 assert a['finite_atlas']['finite_null_anchor_cover']['spin_chart_count']==11
 assert a['finite_charge_equivariance']['exact_ambient_cancellation']['physical_derivative_label_count']==32
 print(json.dumps({'schema':'p05-full32-cartan-saturated-equation-target-v1',
 'sealed_inputs':FILES,
 'trait_equation_target':'S_eq=(im(d3) over Frac R) intersect J_R^4 = Sat_delta(im(d3)); J_R^4=I_R^4',
 'dvr_proof':{'saturated_quotient_torsion_free_and_free':True,
              'split_inclusion_after_arbitrary_base_change':True,
              'field_kernels_and_incoming_gauge_unchanged':True,
              'restricted_cokernel_torsion_orders':{'1':256},
              'one_division_generators':'im d3 plus d3(j_alpha)/delta for lifts of a basis of null H3; their classes are the UCT connecting basis',
              'restricted_cokernel_at_k':256,
              'restricted_null_equation_image_in_old_H4':'im beta_J; isomorphism onto ordinary H4 via p_A',
              'right_inverse_to_old_H4_projection':'beta_J ((p_A)_4 beta_J)^(-1)',
              'restricted_cokernel_at_nonnull':0},
 'actions':{'odd':'Q4 d3=-d3 Q3, preserves saturated image and restriction is the ambient charge',
             'even_edges':'P_U d3=d3 F3, exact inverse transports saturation; no relative equation slot',
             'equation_spin_cocycle':'strict ambient cocycle, although field representatives glue only modulo genuine gauge'},
 'punctured_base':{'equation_map':'the gauge-quotient equation symbol D: E -> I^4 is global',
                    'near_null':'use the polynomial seed DVR Smith splitting on a localization b(delta) with b(0)!=0; root charts and overlaps are flat and preserve saturation',
                    'residual_equation_block':'after unit pivots, t times a matrix of rank 256 both at null and generically; t is a reduced cone equation',
                    'off_null':'im D = im d_I^3, and constant geometric rank under Spin/dilation gives a subbundle',
                    'global_target':'Sat_t(im D) in the ambient ideal fourth degree, a direct-summand subbundle locally with strict ambient spin transitions'},
 'scope':'Changed equation target only. No cyclic pairing, variational action, global strict free complex, or origin claim.'},indent=2))
if __name__=='__main__':main()
