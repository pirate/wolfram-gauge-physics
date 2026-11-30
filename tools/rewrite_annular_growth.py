#!/usr/bin/env python3
"""Compare growing raw graphs with conditional annular equilibrium."""
import json
from collections import Counter
from pathlib import Path

import numpy as np

from rewrite_coupled_topology import matches


def diagnose(state):
    n = len(state)
    parents = {row[0]: v for v, row in enumerate(state)}
    parent_count = Counter(row[0] for row in state)
    union = list(range(n))
    outgoing = {}
    def root(v):
        while union[v] != v:
            union[v] = union[union[v]]
            v = union[v]
        return v
    for v, row in enumerate(state):
        for p in (1, 2):
            if row[p] in parents:
                w = parents[row[p]]
                outgoing[w] = (v, p)
                union[root(v)] = root(w)
    sizes = Counter(root(v) for v in range(n))
    done, cores = set(), []
    for start in range(n):
        walk, positions, v = [], {}, start
        while v in outgoing and v not in done and v not in positions:
            positions[v] = len(walk)
            walk.append(v)
            v = outgoing[v][0]
        if v in positions:
            vertices = walk[positions[v]:]
            word = [outgoing[w][1] for w in vertices]
            cores.append((vertices, word, sizes[root(v)]))
        done.update(walk)
    one_sided = [(vs, word, m) for vs, word, m in cores if len(set(word)) == 1]
    loops = sum(len(vs) == 1 for vs, _, _ in cores)
    two = sum(len(vs) == 2 and len(set(word)) == 1 for vs, word, _ in cores)
    # At a parent self-loop, an external incoming neutral branch is precisely
    # the one expansion match counted by the local generator.
    active = matches(state)
    loop_vertices = {vs[0] for vs, _, _ in cores if len(vs) == 1}
    expandable = sum(i in loop_vertices for i, _, _ in active)
    equilibrium_loops = sum(m/(2*m-1) for _, _, m in one_sided)
    equilibrium_core = sum(2*m/(m+1) for _, _, m in one_sided)
    dimer_count = sum(count == 2 for count in parent_count.values())
    assert len(active) == n-2*dimer_count-loops
    return {'relationships': n, 'activity': len(active), 'mutual_parent_edges': dimer_count,
            'parent_loops': loops, 'conditional_equilibrium_parent_loops': equilibrium_loops,
            'parent_loop_deviation': loops-equilibrium_loops,
            'one_sided_core_total': sum(len(vs) for vs, _, _ in one_sided),
            'conditional_equilibrium_core_total': equilibrium_core,
            'core_total_deviation': sum(len(vs) for vs, _, _ in one_sided)-equilibrium_core,
            'one_sided_component_count': len(one_sided),
            'nontrivial_one_sided_components': sum(m > 1 for _, _, m in one_sided),
            'one_sided_vertex_total': sum(m for _, _, m in one_sided),
            'largest_one_sided_component': max((m for _, _, m in one_sided), default=0),
            'one_sided_size_counts': dict(Counter(m for _, _, m in one_sided)),
            'two_sided_component_count': len(cores)-len(one_sided),
            'reassociation_loop_drift': 2*two-expandable}


def rotate(state, event, fresh):
    i, j, direction = event
    outer, inner = state[i], state[j]
    if direction == 1:
        state[i], state[j] = (outer[0], inner[1], fresh), (fresh, inner[2], outer[2])
    else:
        state[i], state[j] = (outer[0], fresh, inner[2]), (fresh, outer[1], inner[1])


def trial(rules, gamma, seed, checkpoints):
    rng = np.random.default_rng(seed)
    state, fresh, growths, rotations, time = [(0, 1, 2), (1, 2, 0)], 3, 0, 0, 0.0
    rows = []
    for target in checkpoints:
        while len(state) < target:
            active = matches(state) if gamma else []
            total = len(state)+gamma*len(active)
            time += float(rng.exponential(1/total))
            if rng.random()*total < len(state):
                v = int(rng.integers(len(state)))
                rule = rules[int(rng.integers(len(rules)))]
                names = list(state[v])+[fresh, fresh+1, fresh+2]
                fresh += 3
                new = [tuple(names[a] for a in row) for row in rule]
                state[v] = new[0]
                state.extend(new[1:])
                growths += 1
            else:
                rotate(state, active[int(rng.integers(len(active)))], fresh)
                fresh += 1
                rotations += 1
        rows.append({**diagnose(state), 'time': time, 'growth_events': growths, 'reassociation_events': rotations})
    return rows, state, fresh


def mean_se(values):
    a = np.asarray(values, dtype=float)
    return {'mean': float(a.mean()), 'standard_error': float(a.std(ddof=1)/np.sqrt(len(a)))}


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    runs, checkpoints = 48, (32, 128, 256)
    result = {'scope': 'Actual raw growth and reassociation, observed immediately after reaching each growth count. No stationary measure imposed.',
              'growth_rate_per_relationship': 1, 'runs_per_condition': runs,
              'checkpoints': checkpoints, 'ensembles': []}
    for bank_index, (name, rules) in enumerate((('full', [r['rhs'] for r in catalogue]),
                                               ('transparent', [r['rhs'] for r in catalogue if r['boundary_transparent']]))):
        for condition, gamma in enumerate((0, 1, 10, 100)):
            records, example = [], None
            for j in range(runs):
                seed = 109110000+100000*bank_index+1000*condition+j
                snapshots, state, fresh = trial(rules, gamma, seed, checkpoints)
                records.append({'seed': seed, 'snapshots': snapshots})
                if j == 0:
                    example = state
            aggregates = []
            for k, population in enumerate(checkpoints):
                rows = [r['snapshots'][k] for r in records]
                keys = ('parent_loops', 'conditional_equilibrium_parent_loops', 'parent_loop_deviation',
                        'core_total_deviation', 'one_sided_component_count', 'nontrivial_one_sided_components',
                        'one_sided_vertex_total', 'largest_one_sided_component', 'reassociation_loop_drift', 'activity')
                aggregates.append({'relationships': population, **{key: mean_se([r[key] for r in rows]) for key in keys}})
            ensemble = {'rule_bank': name, 'gamma': gamma, 'aggregates': aggregates, 'runs': records,
                        'example_final_state': example,
                        'total_growth_events': sum(r['snapshots'][-1]['growth_events'] for r in records),
                        'total_reassociation_events': sum(r['snapshots'][-1]['reassociation_events'] for r in records)}
            result['ensembles'].append(ensemble)
            Path('data/rewrite-annular-growth.json').write_text(json.dumps(result, indent=2)+'\n')
            print(json.dumps({'bank': name, 'gamma': gamma,
                              'growth_events': ensemble['total_growth_events'],
                              'reassociation_events': ensemble['total_reassociation_events'],
                              'final': {key: aggregates[-1][key] for key in ('parent_loop_deviation', 'core_total_deviation', 'largest_one_sided_component')}}), flush=True)


if __name__ == '__main__':
    run()
