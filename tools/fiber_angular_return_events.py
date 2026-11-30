#!/usr/bin/env python3
"""Resolve angular activation events between the released-run checkpoints."""
import json
from pathlib import Path

import numpy as np

from fiber_constraint_intersection import angular_rate_drift, clone, single_rate
from fiber_released_activation import prepare


def flat_pairs(state):
    pairs = set()
    for p, fs in enumerate(state.supports):
        a, b, _ = state.word(p)
        if a[0] == b[0] == -1 and a[1] == b[1]:
            pairs.add(tuple(sorted(map(int, fs[:2]))))
    return pairs


def audit(source, trials=32):
    records = []
    for trial in range(trials):
        state = prepare(source)
        clock = np.random.default_rng(915201001+trial)
        t, events = 0., []
        while True:
            t += clock.exponential(1/(len(state.pe)*31))
            if t > 2:
                break
            p, slot = int(clock.integers(len(state.pe))), int(clock.integers(31))
            channel = slot if slot < 15 else 15+(slot-15)//8
            before, local_rates, affected = None, None, None
            if channel >= 15:
                a, b, _ = state.word(p)
                if ((a[0], b[0]) == (-1, 1) and any(b[1])) or ((a[0], b[0]) == (1, -1) and any(a[1])):
                    before = clone(state)
                    affected = [j for j, reads in enumerate(state.oracle.reads) if reads & state.oracle.writes[p]]
                    local_rates = [single_rate(state, j) for j in affected]
            state.step(p, channel, t, None, (), 0)
            if before is not None and before.raw != state.raw:
                delta = sum(single_rate(state, j)-a for j, a in zip(affected, local_rates))
                if delta > 0:
                    prior, later = flat_pairs(before), flat_pairs(state)
                    events.append({'time': t, 'fan': p, 'channel': channel, 'delta_rate': delta,
                                   'A_lambda_before': angular_rate_drift(before)[0],
                                   'flat_pairs_before': len(prior), 'flat_pairs_after': len(later),
                                   'added_pairs': sorted(later-prior), 'removed_pairs': sorted(prior-later)})
        records.append({'trial': trial, 'positive_angular_events': events,
                        'reaction_history': state.events})
        if (trial+1) % 8 == 0:
            print(json.dumps({'birth_distance': source['birth_distance'], 'audited_trials': trial+1}), flush=True)
    return {'side': source['side'], 'birth_distance': source['birth_distance'], 'alpha': 8,
            'duration': 2, 'trials': trials, 'clock_seed': 915201001, 'records': records}


if __name__ == '__main__':
    sources = json.loads(Path('data/fiber-angular-activation.json').read_text())['runs']
    released = json.loads(Path('data/fiber-released-activation.json').read_text())['runs']
    result = {'scope': 'Exact event-resolved replay of the same released alpha=8 trajectories', 'runs': []}
    for birth in (1, 2):
        source = next(row for row in sources if row['side'] == 4 and row['birth_distance'] == birth)
        run = audit(source)
        reference = next(row for row in released if row['side'] == 4 and row['birth_distance'] == birth and row['alpha'] == 8)
        assert [r['reaction_history'] for r in run['records']] == [[tuple(e) for e in h] for h in reference['histories']]
        result['runs'].append(run)
        Path('data/fiber-angular-return-events.json').write_text(json.dumps(result, indent=2)+'\n')
