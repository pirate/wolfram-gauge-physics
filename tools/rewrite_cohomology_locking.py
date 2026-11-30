#!/usr/bin/env python3
"""Observe first full-rank protected cycle form under actual raw evolution.

Runs stop on reaching rank two, an absorbing property proved in the note,
or at the declared population bound. Later graphs are not simulated.
"""
import json
from pathlib import Path

import numpy as np

from rewrite_coupled_topology import matches
from rewrite_protected_cohomology import rank_from_components


def trial(rules, gamma, seed, maximum):
    rng = np.random.default_rng(seed)
    state = [(0, 1, 2), (1, 2, 0)]
    fresh, growths, rotations, time = 3, 0, 0, 0.0
    while len(state) < maximum:
        active = matches(state) if gamma else []
        rate = len(state)+gamma*len(active)
        time += rng.exponential(1/rate)
        if rng.random()*rate < len(state):
            chosen = int(rng.integers(len(state)))
            rule = rules[int(rng.integers(len(rules)))]
            names = list(state[chosen])+[fresh, fresh+1, fresh+2]
            fresh += 3
            new = [tuple(names[v] for v in relation) for relation in rule]
            state[chosen] = new[0]
            state.extend(new[1:])
            growths += 1
            diagnostic = rank_from_components(state)
            assert diagnostic['genus'] == 1 and diagnostic['rank'] in (1, 2)
            if diagnostic['rank'] == 2:
                return {'seed': seed, 'locked': True, 'relationships_at_stop': len(state),
                        'time_at_stop': time, 'growth_events': growths, 'rotation_events': rotations,
                        'diagnostic': diagnostic}, state
        else:
            i, j, direction = active[int(rng.integers(len(active)))]
            outer, inner = state[i], state[j]
            if direction == 1:
                state[i], state[j] = (outer[0], inner[1], fresh), (fresh, inner[2], outer[2])
            else:
                state[i], state[j] = (outer[0], fresh, inner[2]), (fresh, outer[1], inner[1])
            fresh += 1
            rotations += 1
    return {'seed': seed, 'locked': False, 'relationships_at_stop': len(state),
            'time_at_stop': time, 'growth_events': growths, 'rotation_events': rotations,
            'diagnostic': rank_from_components(state)}, state


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [r['rhs'] for r in catalogue['connected_rules'] if r['boundary_transparent']]
    runs_per_condition, maximum = 256, 2048
    result = {'scope': 'Unit rate per relationship for uniform 49-rule transparent growth; '
                       'gamma per actual reassociation match. Stop at first positive-definite '
                       'protected cycle form or at 2048 relationships. No physical energy interpretation.',
              'runs_per_condition': runs_per_condition, 'population_censoring_bound': maximum,
              'ensembles': []}
    for condition, gamma in enumerate((0, 1, 10)):
        rows, first_censored = [], None
        for j in range(runs_per_condition):
            row, state = trial(rules, gamma, 109100001+10000*condition+j, maximum)
            rows.append(row)
            if not row['locked'] and first_censored is None:
                first_censored = state
        aggregates = []
        for n in (4, 8, 32, 128, 512, 2048):
            count = sum(r['locked'] and r['relationships_at_stop'] <= n for r in rows)
            p = count/runs_per_condition
            aggregates.append({'relationships': n, 'locked_count': count, 'locked_fraction': p,
                               'binomial_standard_error': float(np.sqrt(p*(1-p)/runs_per_condition))})
        ensemble = {'gamma': gamma, 'aggregates': aggregates,
                    'actual_growth_events': sum(r['growth_events'] for r in rows),
                    'actual_rotation_events': sum(r['rotation_events'] for r in rows),
                    'first_censored_raw_state': first_censored, 'runs': rows}
        result['ensembles'].append(ensemble)
        Path('data/rewrite-cohomology-locking.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({k: ensemble[k] for k in ('gamma', 'aggregates', 'actual_growth_events',
                                                   'actual_rotation_events')}), flush=True)


if __name__ == '__main__':
    run()
