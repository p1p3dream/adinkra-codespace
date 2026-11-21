#!/usr/bin/env python3
"""Seal fused resident source-gauge refinement and finite support filtering."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from certify_physical_x5_joint_block_minor import READOUT, require
from verify_physical_x5_transverse_pilot import PRIMES, BANDS, SOURCE_KEYS, read


PROFILES = {
    "first-cartesian-axis": ("quartic",),
    "lowest-scalar-forms": tuple(BANDS),
    "lowest-transverse-Koszul": tuple(BANDS),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def one(root, profile, band):
    (path,) = (root / profile / band).glob("*.json")
    return path


def read_profile(path, profile, band):
    if profile == "first-cartesian-axis":
        report, values = read(path, band, False)
    else:
        report = json.loads(path.read_bytes())
        suffix = "transverse" if profile == "lowest-transverse-Koszul" else "scalar-forms"
        schema = f"11d-primal-physical-x5-lowest-{suffix}-{band}-shard-v1"
        require(report["schema"] == schema, f"{path}: wrong profile schema")
        require(report["physical_x5_readout_sha256"] == READOUT, f"{path}: wrong readout")
        require(tuple(report["primes"]) == PRIMES and report["integer_plan_input_scale"] == 8,
                f"{path}: normalization or field mismatch")
        require(report["row_layout"] == "prime-column-row-gaussian-u32-le"
                and report["next_word"] == report["word_end_exclusive"], f"{path}: wrong or incomplete layout")
        nrows, dressed_rows = BANDS[band]
        active = dressed_rows if suffix == "transverse" else nrows
        require(report["rows_per_column"] == nrows and report["active_rows_per_column"] == active,
                f"{path}: row bounds mismatch")
        data = path.with_suffix(".rows").read_bytes()
        require(sha(data) == report["rows_sha256"], f"{path}: raw digest mismatch")
        values = np.frombuffer(data,dtype="<u4").reshape(3,len(report["ordinals"]),nrows,2)
        require(not values[:,:,active:].any(), f"{path}: output outside active rows")
        if suffix == "scalar-forms":
            per = nrows // 6
            for slot in [0,1,3,4]:
                require(not values[:,:,slot*per:(slot+1)*per].any(), f"{path}: inactive gauge slot {slot}")
        require(int(np.count_nonzero(np.any(values,axis=-1))) == report["nonzero"],
                f"{path}: changed nonzero count")
        for i,p in enumerate(PRIMES):
            require(np.all(values[i]<p), f"{path}: out-of-field residue")
    require(report["source_gauge_profile"] == profile and report["fused_gauge_refinement"],
            f"{path}: not the fused profile")
    require(all(report[k] for k in (
        "resident_leading_hook","resident_cubic_hook","resident_quartic_hook","prepared_pbw_cache")),
        f"{path}: not the resident source traversal")
    require(report["union_batches"] == 0 and report["union_keys_total"] == 0,
            f"{path}: expanded host batches are not authorized")
    return report,values


def match_lane(original, reduced, ordinal):
    i=original["ordinals"].index(ordinal)
    j=reduced["ordinals"].index(ordinal)
    for k in ("source_pbw_plan_sha256","word_count_total"):
        require(original[k] == reduced[k], f"{k}: wrong source plan")
    for k in ("source_sha256_by_lane","raw_terms_by_lane"):
        require(original[k][i] == reduced[k][j], f"{k}: wrong individual source transcript")
    return i,j


def replay(root, original):
    expected = {
        "lowest-scalar-forms": json.loads((root/"cpu-g0-lowest-scalar.json").read_bytes()),
        "lowest-transverse-Koszul": json.loads((root/"cpu-g0-lowest-transverse.json").read_bytes()),
    }
    frozen, bands = None, {}
    checked = 0
    for profile, selected_bands in PROFILES.items():
        bands[profile]={}
        for band in selected_bands:
            h,v=read_profile(one(root/"fused-g0",profile,band),profile,band)
            require(h["group"] == 0 and h["ordinals"] == [0] and h["frozen_group_ordinals"] == [0]
                    and h["word_start"] == 0 and h["word_end_exclusive"] == h["word_count_total"] == 6,
                    "wrong group-zero range")
            if frozen is None:
                frozen={k:h[k] for k in SOURCE_KEYS}
            require(all(h[k]==z for k,z in frozen.items()), "fused profiles used different source transcripts")
            if profile=="first-cartesian-axis":
                path=original/"full"/band/f"{band}-g00-w00000-00006.json"
                old,u=read(path,band,False)
                require(h["plan_sha256"]==old["plan_sha256"] and h["rows_sha256"]==old["rows_sha256"]
                        and np.array_equal(u,v),"archived quartic did not replay exactly")
                require(all(old[k]==z for k,z in frozen.items()),"wrong archived source")
            else:
                cpu=expected[profile]
                require(cpu["source_gauge_profile"]==profile and cpu["global_column_ordinal"]==0
                        and cpu["word_end_exclusive"]==6,"wrong independent CPU profile")
                require(h["source_pbw_plan_sha256"]==cpu["source_pbw_plan_sha256"]
                        and h["source_sha256_by_lane"]==[cpu["raw_source_transcript"]]
                        and h["raw_terms_by_lane"]==[cpu["raw_source_terms"]],"wrong CPU source transcript")
                for i,p in enumerate(PRIMES):
                    (f,)=[f for f in cpu["fields"] if f["prime"]==p]
                    (target,)=[b for b in f["bands"] if b["band"]==band]
                    require(sha(v[i,0].tobytes())==target["residue_sha256"],
                            f"{profile} {band} {p}: independent CPU disagreement")
            wide,w=read_profile(one(root/"fused-g8-control",profile,band),profile,band)
            slim,s=read_profile(one(root/"fused-g8-trim",profile,band),profile,band)
            require(wide["ordinals"] == wide["frozen_group_ordinals"] == slim["frozen_group_ordinals"] == [11,12,13]
                    and slim["ordinals"] == [11],"wrong trimming")
            require(all(m["group"]==8 and m["word_start"]==0 and m["word_end_exclusive"]==1 for m in (wide,slim)),
                    "wrong support test range")
            i,j=match_lane(wide,slim,11)
            require(np.array_equal(w[:,i],s[:,j]),"the retained lane changed under filtering")
            require(h["plan_sha256"]==wide["plan_sha256"]==slim["plan_sha256"],"changed plan across replays")
            require(wide["source_group_sha256"]!=slim["source_group_sha256"],"trim failed to change source group")
            checked+=v.size//2+s.size//2
            bands[profile][band]={
                "plan_sha256":h["plan_sha256"],"group0_nonzero":h["nonzero"],
                "group0_report_sha256":sha(one(root/"fused-g0",profile,band).read_bytes()),
                "group8_retained_lane_nonzero":slim["nonzero"],"group8_same_retained_lane":True,
            }
    return {
        "schema":"11d-physical-x5-lowest-gauge-fused-refinement-pilot-v1","readout_sha256":READOUT,
        "plans":bands,"gaussian_residues_checked":checked,
        "scope":"Group zero all words, independent old/CPU controls, and selected group 8 lane over one word. No 77-column rank claim.",
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("pilot",type=Path); p.add_argument("original",type=Path)
    a=p.parse_args()
    result=replay(a.pilot,a.original)
    with (a.pilot/"verified.json").open("x") as out:
        json.dump(result,out,sort_keys=True,indent=2)
        out.write("\n")
    print(json.dumps({"gaussian_residues_checked":result["gaussian_residues_checked"]}))
