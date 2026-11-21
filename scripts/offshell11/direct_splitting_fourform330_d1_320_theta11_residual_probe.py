#!/usr/bin/env python3
"""Bounded exact momentum residual on the sealed degree-ten source."""
import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PREFLIGHT = BASE / 'theta12_lift_preflight.json'
ACTIONS = BASE / 'theta8_leading_projected_actions.bin'
SOURCES = [BASE / f'theta10_19term_physical_{group}.bin' for group in
           ('k0_84p', 'k1_36', 'k1_126', 'k2_84n')]
OUT = BASE / 'theta11_19term_momentum_residual_probe.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(path):
    with path.open('rb') as handle:
        if handle.read(8) != b'TH10PHY1':
            raise AssertionError(('source magic', path))
        count = struct.unpack('<Q', handle.read(8))[0]
        seen = 0
        while seen < count:
            chunk = handle.read(min(count-seen, 1 << 16)*16)
            if not chunk or len(chunk) % 16:
                raise AssertionError('short source payload')
            for row in struct.iter_unpack('<IIii', chunk):
                yield row
                seen += 1
        if handle.read(1):
            raise AssertionError('trailing source payload')


def action_tables():
    with ACTIONS.open('rb') as handle:
        assert handle.read(8) == b'TH8ACT01'
        assert struct.unpack('<III', handle.read(12)) == (330,32,11)
        data = handle.read()
    assert len(data) == 330*32*11*4
    table = {}
    inverse = defaultdict(list)
    rows = iter(struct.iter_unpack('<BBbb', data))
    for form in range(330):
        for beta in range(32):
            entries = [next(rows) for _ in range(11)]
            table[form,beta] = entries
            for a,alpha,re,im in entries:
                assert a < 11 and alpha < 32 and not (re and im)
                if re or im:
                    inverse[a,alpha,beta].append((form,re,im))
    return table,inverse


def main():
    pre = json.loads(PREFLIGHT.read_text())
    assert pre['passed']
    paction = {rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    assert len(paction) == 16 and all(beta >= 16 and rho >= 16 for rho,(beta,_) in paction.items())
    table,inverse = action_tables()
    candidates = set()
    first_record = None
    for path in SOURCES:
        for i,(form,mask,re,im) in enumerate(records(path)):
            if first_record is None:
                first_record = form,mask,re,im
            if i >= 64:
                break
            for rho,(beta,_) in paction.items():
                if mask >> rho & 1:
                    continue
                target = mask | (1 << rho)
                for a,alpha,ar,ai in table[form,beta]:
                    if ar or ai:
                        candidates.add((a,alpha,target))
    assert len(candidates) >= 512
    selected = sorted(candidates,key=lambda row:(hashlib.blake2b(str(row).encode(),digest_size=8).digest(),row))[:512]
    form,mask,_,_ = first_record
    control = None
    for rho,(beta,_) in paction.items():
        if mask >> rho & 1:
            continue
        for a,alpha,ar,ai in table[form,beta]:
            if ar or ai:
                control = (a,alpha,mask | (1 << rho))
                break
        if control:
            break
    assert control
    if control not in selected:
        selected.append(control)
    query = defaultdict(list)
    for rowid,(a,alpha,target) in enumerate(selected):
        for rho,(beta,psign) in paction.items():
            if not (target >> rho & 1):
                continue
            source_mask = target ^ (1 << rho)
            orientation = -1 if (source_mask & ((1 << rho)-1)).bit_count() & 1 else 1
            for source_form,ar,ai in inverse[a,alpha,beta]:
                query[source_form,source_mask].append((rowid,orientation*psign*ar,orientation*psign*ai))
    values = [[0,0] for _ in selected]
    hits = read = 0
    mutation = [0,0]
    control_id = selected.index(control)
    for path in SOURCES:
        for form,mask,re,im in records(path):
            assert form < 330 and mask.bit_count() == 10
            for rowid,ar,ai in query.get((form,mask),()):
                values[rowid][0] += re*ar-im*ai
                values[rowid][1] += re*ai+im*ar
                hits += 1
                if read == 0 and rowid == control_id:
                    mutation[0] += ar
                    mutation[1] += ai
            read += 1
    assert read == 37414272 and any(mutation)
    nonzero = [[*row,*value] for row,value in zip(selected,values) if any(value)]
    report = {
        'schema':'direct-splitting-fourform330-theta11-momentum-residual-probe-v1',
        'passed':True,
        'sampled_target_rows':len(selected),
        'nonzero_sampled_rows':len(nonzero),
        'first_nonzero':nonzero[0] if nonzero else None,
        'control_row':[ *control, *values[control_id] ],
        'first_source_record_plus_one_mutation_delta':mutation,
        'physical_records_read':read,
        'relevant_source_action_hits':hits,
        'source_radical_degrees':[0,1,2],
        'target_radical_degrees':[0,1,2],
        'bindings':{str(p.relative_to(ROOT)):sha(p) for p in [PREFLIGHT,ACTIONS,*SOURCES]},
        'boundary':'Exact fixed-witness momentum residual on deterministic sampled target rows only. Nonzero proves a degree-twelve correction is needed; zero does not prove a lift. No correction image or full first lift is tested.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'rows':len(selected),'nonzero':len(nonzero),'first_nonzero':report['first_nonzero']}))


if __name__ == '__main__':
    main()
