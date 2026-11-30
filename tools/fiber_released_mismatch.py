#!/usr/bin/env python3
"""Inspect mismatch drift along a released original-rule trajectory."""
import json
from pathlib import Path

import numpy as np

from fiber_mixed_mismatch import drift, exact_inertia, generalized_spectrum, loop_catalog
from fiber_released_activation import prepare


if __name__ == '__main__':
    cases = json.loads(Path('data/fiber-angular-activation.json').read_text())['runs']
    source = next(c for c in cases if c['side'] == 4 and c['birth_distance'] == 1)
    state = prepare(source)
    catalog = loop_catalog(state)
    clock_seed = 951001
    rng = np.random.default_rng(clock_seed)
    rate = 17*len(state.pe)
    t, slots = 0., 0
    next_event = rng.exponential(1/rate)
    result = {'clock_seed': clock_seed, 'alpha': 1, 'source_seed': source['seed'],
              'side': 4, 'birth_distance': 1, 'snapshots': [], 'schedule': []}
    for target in (0., .05, .2, .5, 1.):
        while next_event <= target:
            t = next_event
            fan, channel = int(rng.integers(len(state.pe))), int(rng.integers(17))
            state.step(fan, channel, t, None, (), 0)
            result['schedule'].append([t, fan, channel])
            slots += 1
            next_event += rng.exponential(1/rate)
        Q, P, pieces = drift(state, catalog)
        total = sum((a+b for a, b, count in pieces.values()), np.zeros_like(Q))
        full_inertia = {k: v for k, v in exact_inertia(total).items() if k != 'pivots'}
        row = {'time': target, 'proposal_slots': slots,
               'full_drift_inertia_summary': full_inertia,
               'reaction_events': len(state.events), 'charges': state.charges(),
               'raw_affine': state.raw, 'Q': Q.tolist(), 'P': P.tolist(),
               'drift_U': total.tolist(),
               'homogeneous_inertia': exact_inertia(total[:-1, :-1]),
               'homogeneous_spectrum': generalized_spectrum(Q+P, total),
               'constant': int(total[-1, -1]), 'linear': (2*total[:-1, -1]).tolist()}
        result['snapshots'].append(row)
        Path('data/fiber-released-mismatch.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({'time': target, 'proposal_slots': slots,
                          'reaction_events': len(state.events),
                          'identity_faces': row['charges'].count(0),
                          'homogeneous_inertia': {k: v for k, v in row['homogeneous_inertia'].items() if k != 'pivots'},
                          'min_drift_ratio': row['homogeneous_spectrum']['min'],
                          'constant': row['constant']}), flush=True)
