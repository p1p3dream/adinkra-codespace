#!/usr/bin/env python3
"""Seal the corrected p3 convention gate without altering archived diagnostics."""
import hashlib
import json
from pathlib import Path

from export_primal_p2_rank_rows import PROFILE, collect, load
from seal_vector_hook_fourform_gate import ROOT

BASE=ROOT/"results/fk_eq40_20261031/primal-p3-variance-audit"
HOOK=BASE/"hook-gpu"
CANARY=BASE/"canary"
OUT=BASE/"preflight-receipt.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    t=load(BASE/"translation.json")
    assert t["archived_table_chevalley_residual_entries"]==304
    assert t["corrected_table_chevalley_residual_entries"]==0
    assert t["chevalley_entries_checked_per_table"]==112640
    assert t["archived_cartesian_rows_outside_vector_bilinear_span_by_axis"]==[32]*10+[0]
    assert t["corrected_global_cartesian_CGamma_scale"]==[-2,1,0,1]
    translation=t["corrected_table_rows_w_a_b_real_num_den_imag_num_den"]
    assert len(translation)==192 and all(r[4]==r[6]==1 for r in translation)
    base=(HOOK/"normal.txt").read_bytes()
    for mode in ("replay","memcheck","racecheck","synccheck"):
        assert (HOOK/f"{mode}.txt").read_bytes()==base
        if mode!="replay":
            s=(HOOK/f"{mode}.log").read_text()
            assert ("(0 errors, 0 warnings)" if mode=="racecheck" else "ERROR SUMMARY: 0 errors") in s
    rows=[list(map(int,line.split())) for line in base.decode().splitlines()]
    assert rows[:2]==[[0,2,212960,18880,0,0,352],[0,5,1788864,215040,0,0,352]]
    assert all(not any(r[3:6]) for r in rows[2:]) and len(rows)==6
    assert sha(BASE/"profile.patch")=="aebbd0f9ac876cb677116162e1913ed4cdc79b7adc7eba6b64165e700b1ddad7"

    manifest=load(CANARY/"manifest.json")
    assert manifest["row_schema_version"]==PROFILE
    assert manifest["groups"]==44 and manifest["physical_columns"]==77
    reports=load(CANARY/"reports.json")
    replay=load(CANARY/"replay-reports.json")
    assert len(reports)==len(replay)==3
    c=load(CANARY/"checkpoint.json.gz")
    for a,b in zip(reports,replay,strict=True):
        assert a["artifacts"]==b["artifacts"] and a["passed"]==b["passed"]==True
        assert a["p2_rows_sha256"]==b["p2_rows_sha256"]
        assert a["source_terms_sha256"]==b["source_terms_sha256"]==[
            "8830c206732b508c7f9ac6342a8f39e2fffc50c022151c32b8dfa4e1d151d00b"]
        assert a["raw_terms_per_column"]==[48048]
        b2=collect(manifest,[(c,reports)],a["prime"])
        assert list(b2)==[0] and any(b2[0])

    rk=BASE/"rank-gpu"
    assert (rk/"single.txt").read_text()=="1073741783 25344 1 1\n0 0\n"
    assert (rk/"prefix.txt").read_text()=="1073741783 25344 3 3\n0 0\n1 4224\n2 8448\n"
    assert (rk/"dependent.txt").read_text()=="1073741783 25344 4 2\n0 0\n2 1\n"
    assert load(rk/"prefix-index.json")["columns"]==[0,1,2]
    run=(CANARY/"run.txt").read_text()
    binary="1384b3e69c05bffc3838e4a1755d722e5e1d182e0b1446458c4436f3e6474d18"
    assert binary in run
    assert "A   D   F   X   P   3   P   1" in run
    assert "independent replay matched all three p3 artifacts and all three embedded p2 blocks" in run

    sources = [
        Path(__file__),
        Path(__file__).with_name("export_primal_p2_rank_rows.py"),
        ROOT/"cuda/fk_p2_gaussian_rank_v1.cu",
        ROOT/"cuda/fk_primal_hook_gauge_pbw_v1.cu",
        ROOT/"cuda/fk_vector_gradient_hook_variance_v1.cu",
    ]
    out={
        "schema":"fk-primal-p3-variance-preflight-v1",
        "passed":True,
        "archived_ranks_retained_as_diagnostic_only":True,
        "archived_translation_chevalley_failures":304,
        "corrected_translation_chevalley_failures":0,
        "translation_entries_checked_per_table":112640,
        "hook_gauge_pbw_counts_mode_degree_checked_wedge_momentum_trace_first":rows,
        "independent_Rust_old_hook_witnesses":[
            {"X":2,"coordinate":[[0,1],0],"Xi":1,"D_descending":[17,0],"value":"9/440"},
            {"X":5,"coordinate":[[0,1,2,3,4],0],"Xi":1,"D_descending":[24,0],"value":"3i/154"},
        ],
        "primal_hook_annihilates_vector_gauge_and_gamma_trace":True,
        "hook_scope":"C Gamma_I in the primal stream has the correct raw spinor transport before projection; it is a candidate geometric invariant, not the completed physical F.",
        "profile":{"gpu_binary_sha256":binary,"column_magic":"ADFXP3P1",
                   "manifest_sha256":manifest["manifest_sha256"],"base_commit":"9aba1e8"},
        "canary_columns":[0],
        "canary_p3_and_embedded_p2_all_three_primes_byte_repeat":True,
        "corrected_p2_gpu_rank_first_three_only":3,
        "corrected_full_77_calculation_in_progress_at_capture":True,
        "remaining_group_runner":"stonkbot:~/adynkra-runs/primal-p3-preflight.rvmCoJ",
        "boundary":"The profile repairs identified convention defects and supplies a vector-gauge-invariant hook response. The p3 half is the inner contraction only, not the combined total p3 D12 curvature symbol; at that bidegree the outer derivative contracting the inner wedge also contributes. The embedded p2 half is the leading wedge-wedge response for this fixed homogeneous source block. Neither the prefix rank nor this receipt settles the 77-column kernel or completes F/K.",
        "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in
                        [*sources,*sorted(p for p in BASE.rglob("*") if p.is_file() and p!=OUT)]},
    }
    OUT.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
