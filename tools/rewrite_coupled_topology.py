#!/usr/bin/env python3
"""Raw transparent growth plus reassociation, with declared relative clocks."""
import json
from collections import Counter
from pathlib import Path

import numpy as np

from rewrite_growth_topology import measure, mean_se, INTERFACES
from rewrite_boundary_reassociation import outside_return


def matches(state):
    # Every atom has degree two. A twice-parent atom cannot occur as a
    # child, so a child that has a parent identifies that parent uniquely.
    parents = {edge[0]: i for i, edge in enumerate(state)}
    return [(i, parents[edge[slot]], slot)
            for i, edge in enumerate(state) for slot in (1, 2)
            if edge[slot] in parents and parents[edge[slot]] != i]


def run_trial(initial, rules, table, gamma, seed, checkpoints):
    rng = np.random.default_rng(seed)
    state, next_atom = list(initial), 3
    time, growths, rotations, rows = 0.0, 0, 0, []
    for target in checkpoints:
        while len(state) < target:
            active = matches(state) if gamma else []
            rate = len(state)+gamma*len(active)
            time += rng.exponential(1/rate)
            if rng.random()*rate < len(state):
                chosen = int(rng.integers(len(state)))
                rule = rules[int(rng.integers(len(rules)))]
                mapping = list(state[chosen])+[next_atom, next_atom+1, next_atom+2]
                next_atom += 3
                new = [tuple(mapping[v] for v in edge) for edge in rule]
                state[chosen] = new[0]
                state.extend(new[1:])
                growths += 1
            else:
                i, j, direction = active[int(rng.integers(len(active)))]
                outer, inner, fresh = state[i], state[j], next_atom
                next_atom += 1
                x = outer[0]
                if direction == 1:
                    a, b, c = inner[1], inner[2], outer[2]
                    state[i], state[j] = (x, a, fresh), (fresh, b, c)
                else:
                    a, b, c = outer[1], inner[1], inner[2]
                    state[i], state[j] = (x, fresh, c), (fresh, a, b)
                rotations += 1
        row = measure(state, {p: 0 for p in INTERFACES})
        births, deaths = 0, 0
        for i, j, direction in matches(state):
            boundary = ((3*i, 3*j+1, 3*j+2, 3*i+2) if direction == 1
                        else (3*i, 3*i+1, 3*j+1, 3*j+2))
            context = outside_return(state, boundary)
            delta = table[direction, context][3]
            births += delta > 0
            deaths += delta < 0
        K = row['interface_counts'][3]
        assert K <= 2*row['genus']
        row.update({'time': time, 'growth_events': growths, 'reassociation_events': rotations,
                    'local_probe_count': K, 'probe_birth_matches': births, 'probe_death_matches': deaths,
                    'exact_probe_drift': -4*K/49+gamma*(births-deaths)})
        rows.append(row)
    return rows, state


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [r['rhs'] for r in catalogue['connected_rules'] if r['boundary_transparent']]
    channels = json.loads(Path('data/rewrite-boundary-reassociation.json').read_text())['channels']
    table = {(r['direction'], tuple(r['outside_return'])): r['count_increment'] for r in channels}
    result = {'scope': '49-rule boundary-transparent growth at unit rate per relationship, '
                       'plus raw reassociation at gamma per eligible match. Gamma is chosen, not a physical constant.',
              'runs_per_condition': 32, 'ensembles': []}
    for condition, (name, gamma) in enumerate((('toroidal', 0), ('toroidal', 1), ('toroidal', 10), ('planar', 1))):
        initial = ((0, 1, 2), (1, 2, 0)) if name == 'toroidal' else ((0, 1, 2), (1, 0, 2))
        runs, example = [], None
        for j in range(32):
            seed = 103101001+condition*10000+j
            rows, state = run_trial(initial, rules, table, gamma, seed, (32, 128, 512))
            assert all(r['genus'] == (name == 'toroidal') for r in rows)
            runs.append({'seed': seed, 'checkpoints': rows})
            if j == 0:
                example = state
        aggregates = []
        for k in range(3):
            rs = [r['checkpoints'][k] for r in runs]
            aggregates.append({'relationships': rs[0]['relationships'],
                               'local_probe_count': mean_se([r['local_probe_count'] for r in rs]),
                               'no_local_probe_fraction': sum(r['local_probe_count'] == 0 for r in rs)/len(rs),
                               'probe_birth_matches': mean_se([r['probe_birth_matches'] for r in rs]),
                               'probe_death_matches': mean_se([r['probe_death_matches'] for r in rs]),
                               'exact_probe_drift': mean_se([r['exact_probe_drift'] for r in rs]),
                               'interface_fractions': [mean_se([r['interface_counts'][i]/r['relationships'] for r in rs]) for i in range(6)]})
        row = {'initial_topology': name, 'gamma': gamma, 'aggregates': aggregates,
               'growth_events': sum(r['checkpoints'][-1]['growth_events'] for r in runs),
               'reassociation_events': sum(r['checkpoints'][-1]['reassociation_events'] for r in runs),
               'runs': runs, 'first_run_final_relations': example}
        result['ensembles'].append(row)
        Path('data/rewrite-coupled-topology.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({'initial': name, 'gamma': gamma, 'growths': row['growth_events'],
                          'rotations': row['reassociation_events'], 'final': aggregates[-1]}), flush=True)


if __name__ == '__main__':
    run()
