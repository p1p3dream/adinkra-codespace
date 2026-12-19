#!/usr/bin/env python3
"""Check coordinator stage timing against an exact native checkpoint replay."""

import argparse
import json
from math import isfinite
from pathlib import Path

from compare_p3_fast_raw_accounting import read, sha


COORDINATOR_STAGES = (
    'lane_receive_wait_ms', 'lane_reduce_wall_ms', 'exact_union_build_wall_ms',
    'cubic_consumer_wall_ms', 'quadratic_consumer_and_dispatch_wall_ms',
)


def check_timings(commits, cubic_event_total_ms):
    sums = {}
    words = []
    for commit in commits:
        timing = commit['word_stage_timings_v1']
        covered = {k: timing[k] for k in COORDINATOR_STAGES}
        covered['raw_observation_milliseconds'] = commit['raw_observation_milliseconds']
        device_quadratic = timing['quadratic_device_events_ms']
        assert set(device_quadratic) == {'upload', 'contract', 'finalize', 'download', 'total'}
        compute = commit['word_compute_ms']
        checkpoint = commit['checkpoint_ms']
        readback = timing['checkpoint_device_readback_wall_ms']
        row = {
            **covered, 'word_compute_ms': compute, 'checkpoint_ms': checkpoint,
            'checkpoint_device_readback_wall_ms': readback,
            'cubic_device_event_ms': timing['cubic_device_event_ms'],
            **{'quadratic_device_' + k + '_ms': v for k, v in device_quadratic.items()},
        }
        assert all(isfinite(x) and x >= 0 for x in row.values())
        compute_other = compute - sum(covered.values())
        assert compute_other >= -0.01
        assert checkpoint + 0.01 >= readback
        assert row['cubic_device_event_ms'] <= row['cubic_consumer_wall_ms'] + 1.0
        assert device_quadratic['total'] <= row['quadratic_consumer_and_dispatch_wall_ms'] + 1.0
        row['word_compute_other_wall_ms'] = max(compute_other, 0)
        row['checkpoint_other_wall_ms'] = max(checkpoint - readback, 0)
        for k, v in row.items():
            sums[k] = sums.get(k, 0) + v
        words.append({'word': commit['next_word_ordinal'], 'timings_ms': row})
    assert abs(sums['cubic_device_event_ms'] - cubic_event_total_ms) <= 0.01
    return words, sums


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('snapshot', type=Path)
    parser.add_argument('control', type=Path)
    parser.add_argument('instrumented', type=Path)
    parser.add_argument('--group', type=int, required=True)
    parser.add_argument('--words', type=int, default=2)
    args = parser.parse_args()
    job = Path('jobs') / f'p3-g{args.group}-mp012'
    raw = (args.snapshot / job / 'checkpoint.json').read_bytes()
    before = json.loads(raw)
    control = read(args.control, job, before, args.words, False)
    instrumented = read(args.instrumented, job, before, args.words, False)
    for key in ('semantic_lane_state_sha256', 'artifact_hashes', 'durable_batch_cursors',
                'new_raw_terms', 'new_batches', 'cubic_context_resident_bytes'):
        assert control[key] == instrumented[key], key
    events = (args.instrumented / job / 'events.jsonl').read_bytes()
    commits = [r for line in events.splitlines() if
               (r := json.loads(line))['event'] == 'bundle_word_checkpoint']
    cubic_ms = instrumented['kernel_event_seconds'] * 1000
    words, sums = check_timings(commits, cubic_ms)
    # Timing data must reject double-counting a serial coordinator stage.
    original = commits[0]['word_stage_timings_v1']['lane_reduce_wall_ms']
    commits[0]['word_stage_timings_v1']['lane_reduce_wall_ms'] += commits[0]['word_compute_ms']
    try:
        check_timings(commits, cubic_ms)
    except AssertionError:
        pass
    else:
        raise AssertionError('accepted inconsistent coordinator timing')
    commits[0]['word_stage_timings_v1']['lane_reduce_wall_ms'] = original
    print(json.dumps({
        'schema': '11d-p3-word-stage-timings-shadow-v1',
        'group': args.group, 'source_checkpoint_sha256': sha(raw),
        'instrumented_events_sha256': sha(events),
        'exact_checkpoint_and_artifact_parity': True,
        'inconsistent_timing_mutation_rejected': True,
        'control': control, 'instrumented': instrumented, 'words': words, 'totals_ms': sums,
        'scope': 'Exclusive coordinator wall activity plus nested device events on a shared GPU. '
                 'Source lanes run concurrently. None of the residuals measure CPU-only time.',
    }, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
