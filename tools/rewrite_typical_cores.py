#!/usr/bin/env python3
"""Locate isolated mixed-turn cores in unselected growth, then probe survival."""
import json
from collections import Counter
from pathlib import Path

import numpy as np

from rewrite_annular_growth import mean_se as multiple_sample_mean_se
from rewrite_cycle_persistence import grow, scan
from rewrite_spine_activation import decompose


def mean_se(values):
    if len(values) == 1:
        return {'mean': float(values[0]), 'standard_error': None}
    return multiple_sample_mean_se(values)


def census(state):
    occurrences = {}
    for v, row in enumerate(state):
        for p, a in enumerate(row):
            occurrences.setdefault(a, []).append((v, p))
    events, cores = scan(state)
    candidates = []
    for core in cores:
        if len(core) != 2:
            continue
        turns, boundary = [], []
        for v in core:
            turns.append(next(p for w, p in occurrences[state[v][0]] if w != v))
            for p in (1, 2):
                atom = state[v][p]
                w, q = next(d for d in occurrences[atom] if d != (v, p))
                if w not in core:
                    boundary.append({'atom': atom, 'core_slot': p, 'outside_vertex': w, 'outside_slot': q})
        if set(turns) != {1, 2} or len(boundary) != 2 or any(b['outside_slot'] == 0 for b in boundary):
            continue
        for b in boundary:
            v, slot, seen, depth = b['outside_vertex'], b['outside_slot'], set(), 0
            while v not in seen:
                seen.add(v)
                parent = state[v][0]
                w, p = next(d for d in occurrences[parent] if d != (v, 0))
                if p != slot or w == v:
                    break
                depth += 1
                v = w
            b['same_turn_ancestor_depth'] = depth
            b['ancestor_cycle_reached'] = v in seen and w == v
        hazard = sum(b['outside_slot'] == b['core_slot'] for b in boundary)
        assert sum(e[0] == 'neutral' and bool(core & set(e[1:3])) for e in events) == 2
        candidates.append({'core': sorted(core), 'boundary': boundary, 'hazard': hazard})
    return {'parent_parent_edges': sum(len(vs) == 2 and all(p == 0 for _, p in vs) for vs in occurrences.values()),
            'neutral_core_count': len(cores), 'isolated_mixed_two_cores': candidates}


def run():
    rules = [r['rhs'] for r in json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
             if r['boundary_transparent']]
    result = {'scope': 'All generated graphs retained. One uniformly selected isolated mixed-turn core per eligible graph; no selection on future survival. Fixed-size follow-up is a diagnostic, not ongoing-growth persistence.',
              'graphs_per_size': 24, 'continuations_per_selected_core': 8, 'horizon': 10,
              'ensembles': []}
    for population in (32, 128, 512):
        contexts = []
        for j in range(24):
            seed = 109500000 + 1000 * population + j
            state, _, counts = grow(rules, population, np.random.default_rng(seed))
            info = census(state)
            context = {'preparation_seed': seed, 'state': state, 'preparation_event_counts': counts, **info}
            candidates = info['isolated_mixed_two_cores']
            if candidates:
                selected = candidates[int(np.random.default_rng(seed + 8000000).integers(len(candidates)))]
                core = selected['core']
                outside = [v for v in range(population) if v not in core]
                order = outside[:2] + core + outside[2:]
                initial = [state[v] for v in order]
                histories = [decompose(initial, seed + 10000000 + 100 * k, horizon=10) for k in range(8)]
                keys = ('time', 'initial_safe_time', 'remaining_time_after_first_exposure',
                        'safe_time_after_first_exposure', 'positive_hazard_time', 'integrated_hazard')
                context.update({'selected_core': selected, 'continuation_vertex_order': order,
                                'continuations': histories,
                                'summary': {key: mean_se([r[key] for r in histories]) for key in keys}})
            contexts.append(context)
        eligible = [c for c in contexts if 'summary' in c]
        summary = {'eligible_graphs': len(eligible),
                   'mean_parent_parent_edges': mean_se([c['parent_parent_edges'] for c in contexts]),
                   'mean_target_count_per_graph': mean_se([len(c['isolated_mixed_two_cores']) for c in contexts]),
                   'all_target_hazard_counts': dict(Counter(v['hazard'] for c in contexts for v in c['isolated_mixed_two_cores'])),
                   'selected_initial_hazard_counts': dict(Counter(c['selected_core']['hazard'] for c in eligible))}
        if eligible:
            summary['graph_level_conditional_means'] = {key: mean_se([c['summary'][key]['mean'] for c in eligible])
                                                      for key in eligible[0]['summary']}
            summary['survival_at_10_graph_mean'] = mean_se([sum(r['censored'] for r in c['continuations']) / 8 for c in eligible])
        result['ensembles'].append({'relationships': population, 'contexts': contexts, 'summary': summary})
        Path('data/rewrite-typical-cores.json').write_text(json.dumps(result, indent=2) + '\n')
        print(json.dumps({'relationships': population, 'summary': summary}), flush=True)


if __name__ == '__main__':
    run()
