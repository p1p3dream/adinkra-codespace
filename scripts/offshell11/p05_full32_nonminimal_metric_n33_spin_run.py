#!/usr/bin/env python3
"""One bounded ordinary-terminal continuation from the signed N33 fold."""
from argparse import ArgumentParser
from heapq import merge
from itertools import groupby
from pathlib import Path
import json
import os
import subprocess

import p05_full32_nonminimal_metric_n33_spin_fold as S
import p05_full32_nonminimal_metric_n33_split_cost as Cost

D=S.D
P=D.P


def source_records(src, coeff):
    w=D.V.rp(coeff)
    for k,c in D.T.items(src):
        if D.I.limit_distance(k)==0:
            yield k,c*w


def main():
    ap=ArgumentParser(description=__doc__)
    for arg in ("direct","preflight","table","fold","workdir"):
        ap.add_argument("--"+arg,type=Path,required=True)
    ap.add_argument("--cleanup-receipt",type=Path)
    ap.add_argument("--resume-control",type=Path)
    x=ap.parse_args()
    old=x.direct.resolve()
    assert not (old/"exclusive.lock").exists()
    old_manifest=D.T.hfile(old/"A1"/"manifest")
    assert old_manifest=="eec9a0cf187f6ea0fbd4ab6d24e94cc8abb5d0d410d30e5cf33feba8d17ec052"
    rec=json.loads(x.preflight.read_text())
    assert D.T.hfile(x.table)==rec["signed_table_sha256"]
    assert D.T.hfile(x.fold)==rec["folded_B_sha256"]
    assert rec["terminal_control"]["nonzero_literal_value"]
    assert 0<rec["A1_pair_words"]<=D.O.WORK_CAP
    prev=None
    if x.cleanup_receipt or x.resume_control:
        assert x.cleanup_receipt and x.resume_control
        cleanup=json.loads(x.cleanup_receipt.read_text())
        assert cleanup["manifest_sha256"]==old_manifest and cleanup["committed_run_hashes_after_match"]
        assert cleanup["scope"]=="unlinked only the two named uncommitted orphan spills"
        assert not any((old/"A1"/str(f)).exists() for f in cleanup["orphan_files"])
        assert D.T.hfile(x.resume_control)=="997590dfe7c1e2f8fd94d9f000eab3d2df8c689dcbc7f393a912657b3b8be5fa"
        record=json.loads(x.resume_control.read_text())
        assert record["preflight_sha256"]==D.T.hfile(x.preflight) and record["prior_manifest_sha256"]==old_manifest
        assert record["pair_word_cap_per_power"]==D.O.WORK_CAP and record["disk_cap"]==D.O.DISK_CAP
        assert record["cofactor_live_request_cap"]==D.T.CAP
        prev=record["stages"][0]
        assert prev["status"]=="bounded_stop" and prev["stage"]=="A1" and not prev.get("output_sha256")
    root=x.workdir.resolve()
    root.mkdir(parents=True,exist_ok=False)
    lock=root/"exclusive.lock"
    lock.write_text("one signed N33 run\n")
    d={"schema":"p05-n33-spin-ordinary-run-v1",
       "preflight_sha256":D.T.hfile(x.preflight),"prior_manifest_sha256":old_manifest,
       "pair_word_cap_per_power":D.O.WORK_CAP,"disk_cap":D.O.DISK_CAP,
       "cofactor_live_request_cap":D.T.CAP,"prime":P,"stages":[]}
    if prev:
        d.update(bound_cleanup_sha256=D.T.hfile(x.cleanup_receipt),
                 bound_previous_reduced_run_sha256=D.T.hfile(x.resume_control))

    def save():
        (root/"receipt.next").write_text(json.dumps(d,indent=2)+"\n")
        (root/"receipt.next").replace(root/"receipt.json")

    def space(excluded):
        paths=(x.preflight,x.table,x.fold)
        have=sum(p.stat().st_size for p in paths)+D.O.outside_bytes(old,old/"unused")
        have+=D.O.outside_bytes(root,excluded)
        return max(0,D.O.DISK_CAP-have-512*1024)

    def step(dat):
        d["stages"].append(dat);save();D.T.report(str(dat))

    def commit(tmp,dest):
        with tmp.open("rb") as f:
            os.fsync(f.fileno())
        tmp.replace(dest)

    try:
        a=D.A
        folder,fn="h_spinor_1760_physical_join_v1","device_report.json.basis.bin"
        assert D.T.hfile(a.R/folder/fn)==a.BINDS[f"{folder}/{fn}"]
        g=a.load(folder,16392,(11,32,32),"i1",b"H1760MJ1",fn).astype(int)
        C=a.load(folder,16392+11264,(32,32),"i1",b"H1760MJ1",fn).astype(int)
        ph, table=S.pair_table(g,S.lifts(g,C))
        assert ph==rec["verified_pair_table_sha256"]
        stdin=x.table.read_text()+"".join(f"{a} {b} {z} {t} {q}\n" for (a,b,z,t),q in table[0].items())
        exe=root/"spin-power"
        subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_name(
            "p05_full32_nonminimal_metric_n33_spin_power.cpp")),"-o",str(exe)],check=True)
        small=root/"control-input.bin"
        with x.fold.open("rb") as f:
            small.write_bytes(f.read(24))
        ctrl=subprocess.run([str(exe),str(small),str(root/"control-power.bin"),"4","100000","test"],
                            input=stdin,text=True,capture_output=True,check=True)
        assert ctrl.stdout.startswith("done 2 ")
        d["angular_exact_orbit_control"]=ctrl.stdout.strip()
        save()
        parts=[x.fold]
        planned=rec["A1_pair_words"]
        for i,reach in enumerate((4,2,0),1):
            dest=root/f"A{i}.bin"
            temp=dest.with_suffix(".pending")
            assert planned<=D.O.WORK_CAP
            quota=space(temp)
            q=subprocess.run([str(exe),str(parts[-1]),str(temp),str(reach),str(quota),"full"],
                             input=stdin,text=True,capture_output=True,check=True)
            status,*v=q.stdout.split()
            stats=dict(zip(("processed_inputs","processed_pair_words","peak_folded_keys","output_terms",
                            "output_bytes","next_A_pair_words"),map(int,v)))
            stats.update(stage=f"A{i}",status=status,reach=reach,output_byte_allowance=quota,reason=q.stderr.strip())
            if status=="done":
                if i==1 and prev:
                    common=("processed_inputs","processed_pair_words","peak_folded_keys","output_terms",
                            "output_bytes","next_A_pair_words")
                    assert all(stats[k]==prev[k] for k in common)
                    stats["previous_unsaved_A1_counts_all_match"]=True
                assert temp.stat().st_size==stats["output_bytes"]<=quota
                commit(temp,dest)
                stats["output_sha256"]=D.T.hfile(dest)
                assert stats["processed_pair_words"]==planned
            step(stats)
            if status!="done":
                raise D.I.Resource(f"A{i}: {stats['reason']}")
            planned=stats["next_A_pair_words"]
            if planned>D.O.WORK_CAP:
                raise D.I.Resource(f"A{i+1} exact pair-word forecast {planned} exceeds the cap")
            parts.append(dest)
        poly=root/"angular-poly.bin"
        tmp=poly.with_suffix(".pending")
        quota=space(tmp)
        n=0
        with tmp.open("wb") as f:
            for k,group in groupby(merge(*(source_records(p,c) for p,c in zip(parts,D.V.coefficient_poly_order3())),
                                          key=lambda a:a[0]), key=lambda a:a[0]):
                z=sum(v for _,v in group)%P
                if z:
                    if (n+1)*12>quota:
                        raise D.I.Resource("poly angular output byte guard")
                    f.write(D.T.ITEM.pack(k,z));n+=1
        commit(tmp,poly)
        step(dict(stage="angular-poly",terms=n,sha256=D.T.hfile(poly)))
        native=root/"native"
        subprocess.run(["clang++","-O3","-std=c++17",str(D.HERE/"p05_full32_nonminimal_metric_n32_native.cpp"),
                        "-o",str(native)],check=True)
        src=poly
        ntab=D.N.env(C)
        for mode in ("top","requests"):
            stage=root/mode
            quota=space(stage)
            if quota<=0:
                raise D.I.Resource(f"{mode} no byte headroom")
            p,info=D.N.run(native,mode,src,stage,ntab,quota)
            step(dict(info,stage=mode,byte_quota=quota))
            if p is None:
                raise D.I.Resource(f"{mode} disk/request guard")
            src=p
        mat=Path("/tmp/p05_n31_stream_20261203/cofactor-matrices.txt")
        assert D.T.hfile(mat)==D.MATRIX_HASH
        exe=Path("/tmp/p05_n42_reversal_20261203/cofactor")
        meta=dict(sha256=D.T.hfile(src),requests=src.stat().st_size//12)
        d["request_manifest"]=meta
        save()
        checks=D.T.validate_eval(root,exe,mat,src,meta)
        case=root/"cofactor-checkpoints.jsonl"
        done=acc=0
        ranges=0
        with case.open("w") as f,src.open("rb") as reader:
            with subprocess.Popen([str(exe),str(mat),str(src),"100000"],text=True,
                                   stdout=subprocess.PIPE) as proc:
                for line in proc.stdout:
                    tag,*v=line.split()
                    a,b,*v=map(int,v)
                    if tag=="done":
                        assert a==done and b==acc
                        continue
                    assert tag=="range" and a==done
                    lo,hi,s,z=v
                    reader.seek(12*a);assert D.T.ITEM.unpack(reader.read(12))[0]==lo
                    reader.seek(12*(b-1));assert D.T.ITEM.unpack(reader.read(12))[0]==hi
                    assert z==(acc+s)%P
                    if space(root/"unused") <=0:
                        raise D.I.Resource("cofactor checkpoint byte guard")
                    f.write(json.dumps(dict(requests_sha256=meta["sha256"],range=[a,b],
                               first_last_keys=[lo,hi],partial=s,sum=z))+"\n");f.flush()
                    done,acc=b,z
                    ranges+=1
                assert proc.wait()==0
        assert done==meta["requests"]
        key="p05_full32_nonminimal_metric_frame_contraction-20261203.json"
        frame_path=D.R.DIR/key
        assert D.T.hfile(frame_path)==D.FILES[key]
        frame=json.loads(frame_path.read_text())
        ind=(-acc*pow(16*frame["finite_comparison_common_denominator"],-1,P))%P
        d.update(raw_N33=acc,independent_N33=ind,orthogonal_N33=26824*(ind-2715)%P,
                 cofactor_ranges=ranges,cofactor_coverage=[0,done],cofactor_controls=checks,
                 cofactor_files_sha256=D.T.hfile(case))
    except D.I.Resource as e:
        d["blocker"]=str(e)
    except Exception as e:
        d["blocker"]=repr(e)
        raise
    finally:
        assert D.T.hfile(old/"A1"/"manifest")==old_manifest
        save();lock.unlink()
    print(json.dumps(d,indent=2))


if __name__=="__main__":
    main()
