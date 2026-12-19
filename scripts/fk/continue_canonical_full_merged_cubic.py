#!/usr/bin/env python3
"""Continue full merged cubic coverage behind the existing repaired-B5 queue."""

from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess as sp
import time

from continue_canonical_projected_merged_cubic import (BASE, CMD, GIB, MAPS, MIB, SLAB,
                                                       fixed_env, live, log, one)
from seal_canonical_full_merged_cubic import authenticate, inputs, join, read, require


CAP = re.compile(r"persistent sparse workspace exceeds configured hard cap: resident=(\d+) additional=(\d+) cap=(\d+)")


def routed_inputs(anchor, cfg):
    rows, _ = cfg[-1]
    out = {g: anchor / "routed-source-reports" / item["path"] for g,item in rows.items() if 18 <= g <= 43}
    require(set(out) == set(range(18,44)), "missing routed tail references")
    for g, p in out.items():
        r = read(p)
        require(sha256(p.read_bytes()).hexdigest() == rows[g]["report_sha256"] and
                r["group"] == g and r["ordinals"] == cfg[1][g] and
                r["word_start"] == 0 < r["word_end_exclusive"] == r["next_word"] == r["word_count_total"],
                f"unbound or partial routed source for {g}")
    return out


def prefix(anchor, upto):
    return {g: (one(BASE / ("complete-prefix" if g < 5 else f"complete-merged-g{g}"),g),
                anchor / "complete-prefix" / f"terminal-g{g}.json") for g in range(upto+1)}


def recovered_shards(root, reference, cfg):
    """Adopt only already sealed groups, revalidating payload and source."""
    require(root.is_dir() and root.name.startswith("fk-full-merged-cubic-tail."),
            "invalid recovery run")
    collected = {}
    for path in sorted(root.glob("authenticated-full-g??.json")):
        g = int(path.stem[-2:])
        require(g in reference and g not in collected, f"unexpected previous group {g}")
        receipt = read(path)
        options = [p for p in root.glob(f"complete-merged-g{g:02}-r*/cubic-g{g:02}-w*.json")
                   if sha256(p.read_bytes()).hexdigest() == receipt["report_sha256"]]
        require(len(options) == 1, f"missing or duplicate previously approved report for {g}")
        _, check = authenticate(g, options[0], reference[g], cfg)
        require(receipt == check, f"receipt altered for {g}")
        collected[g] = options[0], reference[g]
    return collected


def group_env(env, group):
    out = env.copy()
    if 10 <= group <= 17:
        out["ADYNKRA_FK_B5_10001_CORRECTED"] = "1"
    else:
        out.pop("ADYNKRA_FK_B5_10001_CORRECTED", None)
    return out


def selected_status(anchor):
    verified=set()
    files=sorted(anchor.glob("all-projected-??-groups.json"))
    for path in reversed(files):
        try:
            verified={int(g) for g in read(path)["source_receipts"]}
            break
        except (OSError,json.JSONDecodeError):
            pass
    executing=set()
    for fp in Path("/proc").iterdir():
        if not fp.name.isdecimal():
            continue
        try:
            argv=(fp/"cmdline").read_bytes().split(b"\0")
            if len(argv)>4 and argv[1]==CMD.encode() and argv[2].isdigit() and (fp/"cwd").resolve()==anchor:
                executing.add(int(argv[2]))
        except OSError:
            pass
    return verified,executing


def write(path, value):
    temp = path.with_suffix(".pending")
    with temp.open("x") as handle:
        json.dump(value,handle,indent=2,sort_keys=True)
        handle.write("\n")
    # Hard link is an atomic no-replace publication in the same directory.
    os.link(temp,path)
    temp.unlink()


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("anchor", type=Path)
    p.add_argument("executable_sha256")
    p.add_argument("--wait-b5", nargs=2, metavar=("PID", "START_TICKS"))
    p.add_argument("--preflight", type=int, metavar="LAST_COMPLETE_PREFIX_GROUP")
    p.add_argument("--recover-prefix", type=int, metavar="LAST_COMPLETE_PREFIX_GROUP")
    p.add_argument("--recover-run", type=Path, action="append", default=[],
                   help="replay and adopt already authenticated groups; repeat for multiple runs")
    p.add_argument("--recover-run-check-only", action="store_true")
    a = p.parse_args()
    require(sum(x is not None for x in (a.wait_b5,a.preflight,a.recover_prefix))==1,
            "choose preflight, queued production, or checkpoint-prefix recovery")
    require(not a.recover_run or a.recover_prefix is not None,
            "previous run adoption requires a recovery prefix")
    require(not a.recover_run_check_only or a.recover_run,
            "check-only mode requires a previous run")
    anchor = a.anchor.resolve(strict=True)
    executable = anchor / "target/release/adinkra-codespace"
    require(sha256(executable.read_bytes()).hexdigest() == a.executable_sha256, "binary identity changed")
    cfg = inputs(anchor)
    routed = routed_inputs(anchor,cfg)
    if a.preflight is not None:
        require(0 <= a.preflight < 18, "invalid prefix control")
        proof = join(prefix(anchor,a.preflight),cfg)
        log({"preflight_full_columns":proof["columns"],"sealed_tail_source_groups":len(routed),
             "ranks":{k:v["rank"] for k,v in proof["by_prime"].items()}})
        return
    require(Path.cwd().name.startswith("fk-full-merged-cubic-tail."), "production requires a private root")
    recovery=a.recover_prefix is not None
    if recovery:
        assert a.recover_prefix==6, "this recovery binds the measured group-7 failure"
        assert (BASE/"prefix-controller.exit").read_text().strip()=="1"
        failed=BASE/"complete-merged-g7"
        assert not list(failed.glob("cubic-g07-w*")) and not (BASE/"prefix-through-g7.json").exists()
        failure=Path(f"{failed}.log").read_bytes()
        assert b"resident=3140711047 additional=106470496 cap=3221225472" in failure
        log({"recover_after_failed_full_g7_workspace_limit":True,"failed_log_sha256":sha256(failure).hexdigest()})
        collected=prefix(anchor,a.recover_prefix)
        routed.update({g:anchor/"complete-prefix"/f"terminal-g{g}.json" for g in range(7,18)})
        for prev in a.recover_run:
            seen=recovered_shards(prev.resolve(strict=True),routed,cfg)
            require(not (collected.keys() & seen.keys()), "prefix and recovered groups overlap")
            collected.update(seen)
            log({"adopted_previous_full_groups":sorted(seen)})
    else:
        pid, ticks = a.wait_b5
        log({"waiting_for_repaired_B5_full_prefix":int(pid),"groups_after_prefix":list(routed)})
        while live(int(pid),ticks):
            time.sleep(20)
        require((BASE/"b5-prefix-controller.exit").read_text().strip() == "0" and
                (BASE/"b5-prefix-finished.utc").is_file(), "full repaired B5 prefix did not finish")
        collected = prefix(anchor,17)
    snapshot = join(collected,cfg)
    if a.recover_run_check_only:
        log({"recovered_full_columns":snapshot["columns"],
             "ranks":{p:z["rank"] for p,z in snapshot["by_prime"].items()}})
        return
    write(Path(f"full-merged-through-g{max(collected)}.json"),snapshot)
    require(sha256(executable.read_bytes()).hexdigest() == a.executable_sha256, "binary changed while waiting")
    env = fixed_env()
    for k in ("ADYNKRA_GPU_PRUNE_CANONICAL_WORDS", "ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES"):
        del env[k]
    def raw_count(g,source):
        r=read(source)
        return sum(r["raw_terms_by_lane"] if g>=18 else r["result"][0]["raw_terms_per_column"])
    estimate = {g:raw_count(g,source) for g,source in routed.items()}
    write(Path("tail-work-estimates.json"),estimate)
    pending = set(routed) - set(collected)
    caps = {g:17*SLAB for g in pending}
    if recovery and 7 in pending:
        caps[7]=21*SLAB
    attempt = {g:0 for g in pending}
    defer = {g:0 for g in pending}
    while pending:
        free = int(sp.check_output(["nvidia-smi","--id=0","--query-gpu=memory.free",
                                    "--format=csv,noheader,nounits"],text=True).strip())
        now = time.monotonic()
        verified,executing=selected_status(anchor)
        ready = [g for g in pending if now >= defer[g] and free >= caps[g]//MIB+1084 and g not in executing]
        if not ready:
            time.sleep(15)
            continue
        g = min(ready,key=lambda i:(i not in verified, i>=10, i if i<10 else estimate[i], i))
        attempt[g] += 1
        out = Path.cwd()/f"complete-merged-g{g:02}-r{attempt[g]}"
        log({"start_full_group":g,"attempt":attempt[g],"gpu_free_mib":free,"workspace_cap":caps[g],
             "raw_terms":estimate[g], "source_chart":"corrected-B5-10001" if 10 <= g <= 17 else "default"})
        with out.with_suffix(".log").open("x") as handle:
            rc = sp.run(["/usr/bin/time","-f","%e %U %S","-o",str(out.with_suffix(".time")),
                         str(executable),CMD,str(g),MAPS,str(out),"all","0",str(caps[g])],
                        stdout=handle,stderr=sp.STDOUT,env=group_env(env,g),cwd=anchor).returncode
        if rc:
            msg = out.with_suffix(".log").read_text(errors="replace")
            if matches := list(CAP.finditer(msg)):
                resident, additional, limit = map(int,matches[-1].groups())
                reserve=5*SLAB
                require(limit == caps[g]-reserve and resident + additional > limit, "unbound cap failure")
                caps[g] = max(caps[g]+SLAB,((resident+additional+SLAB-1)//SLAB+6)*SLAB)
                require(caps[g] <= 8*GIB, f"group {g} requires over 8 GiB hard cap")
                log({"full_group_cap_retry":g,"new_workspace_cap":caps[g]})
                continue
            if "insufficient CUDA memory for persistent sparse workspace" in msg and attempt[g] < 6:
                defer[g] = time.monotonic()+120
                log({"full_group_shared_memory_defer":g})
                continue
            raise RuntimeError(f"full group {g} stopped with status {rc}; see {out}.log")
        shard = one(out,g)
        _, receipt = authenticate(g,shard,routed[g],cfg)
        write(Path(f"authenticated-full-g{g:02}.json"),receipt)
        collected[g] = shard, routed[g]
        pending.remove(g)
        log({"authenticated_full_group":g,"covered_columns":sum(len(cfg[1][j]) for j in collected),
             "remaining_groups":len(pending)})
    result = join(collected,cfg)
    require(result["complete_77_full_sketch"], "incomplete full merged report")
    write(Path("complete-77-full-merged-cubic.json"),result)
    log({"complete_full_sketch_columns":len(result["columns"]),
         "ranks":{p:z["rank"] for p,z in result["by_prime"].items()}})


if __name__ == "__main__":
    main()
