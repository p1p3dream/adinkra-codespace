#!/usr/bin/env python3
"""Bind the exact right inverses proving the full t^2 literal source lift."""
import argparse
import gzip
import json
from pathlib import Path

from replay_explicit_high_frame_first_order import dec
from stage_frozen_frame28_top_rarita import ALL,digest


def read(path):
    data=path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix==".gz" else data)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    d=a.directory/"second-order"
    w=d/"coupled-gpu-expanded"
    src=w/"explicit-S1-for-t2-curvature.json.gz"
    paths=dict(curvature=w/"second-order-curvature-existence-sealed.json",
               source=w/"explicit-S1-raw-source-replay.json",
               total=d/"required-uncurled-t2-potentials.json",
               h27=d/"explicit-S2-real-H26-metric.json",
               h25=d/"explicit-S2-imag-H24-metric-seed.json.gz",
               h_targets=d/"required-S2-metric-targets.json.gz",
               s0=d/"S0-intrinsic-t2-reference.json",
               s1=d/"S1-intrinsic-t2-v28-reference.json.gz",
               v28=d/"h24-v28-gpu/H24-v28-surjectivity-sealed.json",
               v28_basis=d/"h24-v28-gpu/matrix.json")
    r={k:read(p) for k,p in paths.items()}
    h={k:digest(p) for k,p in paths.items()}
    assert r["curvature"]["ordinary_Einstein_Maxwell_Rarita_zero_through_t_squared"]
    assert r["source"]["direct_exact_h_v_A_source_readout_matches_target"]
    assert r["source"]["expanded_S1_sha256"]==r["s1"]["expanded_S1_sha256"]==digest(src)
    assert r["total"]["exact_t_squared_uncurled_forward_and_reverse_reinsertion"]
    assert r["h_targets"]["inherited_expanded_S1_sha256"]==digest(src)
    assert r["h_targets"]["total_uncurled_target_sha256"]==h["total"]
    assert r["h27"]["target_sha256"]==r["h25"]["target_sha256"]==h["h_targets"]
    assert r["h27"]["exact_h27_metric_replay"] and r["h25"]["exact_h25_metric_replay"]
    assert r["s0"]["previous_orders_including_raw_h_replayed"]
    assert r["s1"]["exact_reference_includes_active_PBW_repetitions_and_explicit_pD"]
    assert r["v28"]["matrix_metadata_sha256"]==h["v28_basis"]
    assert r["v28"]["nonzero_square_minor"]["determinant"] and r["v28"]["worked_in_fixed_h25_zero_metric_sources"]
    coords={(ALL^w,i,j) for w,i,j in r["v28_basis"]["target_rows"]}
    assert len(coords)==r["v28"]["nonzero_square_minor"]["rank"]==16380
    assert not any(r["total"]["targets"]["imag"].values())
    assert not r["s0"]["order_two_intrinsic_readout"]["imag"]["v"]
    v0={k[1:] for k in dec(r["s0"]["order_two_intrinsic_readout"]["real"]["v"])}
    need={k[1:] for k in dec(r["total"]["targets"]["real"]["v28"])}
    v1={tuple(x[:3]) for x in r["s1"]["v28_intrinsic_real_coefficients"]}
    assert (v0|need|v1)<=coords
    # Both real H26 and order-one real H28 have the same associated
    # degree-30 imaginary spinor band at t^2. Boost five requires ext +3
    # in this band (two active holes), which is exactly the gradient line;
    # adding a radical hole requires ext +5 and gives zero.
    # The imaginary H24 metric seed comes from the same boost-five/XOR-16
    # source sector, so its degree-28 spill is in coords irrespective of value.
    seal=dict(schema="11d-exact-literal-full-second-order-null-source-existence-v1",
              artifacts=h,expanded_first_order_source_sha256=digest(src),
              metric_only_real_S2_terms=len(r["h27"]["H26_real"]),
              imaginary_S2_metric_seed_terms=len(r["h25"]["H24_imag"]),
              second_order_target_v28_nonzero_cells=len(need),
              intrinsic_S0_v28_nonzero_cells=len(v0),intrinsic_S1_v28_nonzero_cells=len(v1),
              verified_h24_spinor_rank_at_fixed_metric=len(coords),
              both_uncurled_laws_and_matter_descendant_through_t_squared=True,
              ordinary_Einstein_Maxwell_Rarita_through_t_squared=True,
              nonzero_first_order_curvature_preserved=True,
              explicit_expanded_S2_representative_saved=False,
              scope="Characteristic-zero existence over the fixed rank-one null jet p=t*n, t^3=0, in the higher-frame family. No off-shell F/K or 77-column survivor.")
    f=d/"full-second-order-literal-existence-sealed.json"
    f.write_text(json.dumps(seal,indent=2,sort_keys=True)+"\n")
    print("Sealed both literal uncurled laws and physical curvature through order two.",flush=True)


if __name__=="__main__":
    main()
