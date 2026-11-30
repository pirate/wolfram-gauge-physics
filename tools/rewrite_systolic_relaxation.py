#!/usr/bin/env python3
"""Follow intrinsic full-fiber geometry under fixed-size raw flip evolution."""
import json
from collections import Counter
from pathlib import Path

import numpy as np

from rewrite_annular_growth import mean_se
from rewrite_cycle_persistence import scan, apply
from rewrite_systolic_support import shortest_support
from rewrite_neutral_topological_support import neutral_capped_rank


KEYS = ('systole', 'mod2_second_successive_minimum', 'selected_basis_total_length',
        'selected_basis_vertex_fraction', 'graph_diameter', 'mean_graph_distance',
        'maximum_distance_to_selected_basis')


def basis_atoms(info):
    walks = info['shortest_walk_by_mod2_class']
    return {atom for s in info['selected_basis_signatures']
            for atom, _ in walks[s if s in walks else str(s)]['oriented_atom_walk']}


def evolution(initial, baseline, seed, times=(0, 0.5, 2, 10)):
    state = list(map(tuple, initial))
    rng = np.random.default_rng(seed)
    initial_atoms, initial_rows = basis_atoms(baseline), set(baseline['selected_basis_vertex_support'])
    remaining_atoms = set(initial_atoms)
    row_ids, next_id = list(range(len(state))), len(state)
    initial_d = sum(v == 2 for v in Counter(row[0] for row in state).values())
    fresh, clock = max(a for row in state for a in row) + 1, 0.0
    events, _ = scan(state)
    next_time = float(rng.exponential(1 / len(events))) if events else float('inf')
    event_counts, snapshots = Counter(), []
    for stop in times:
        while next_time <= stop:
            clock = next_time
            event = events[int(rng.integers(len(events)))]
            removed = state[event[1]][event[3]]
            remaining_atoms.discard(removed)
            apply(state, event, fresh)
            fresh += 1
            for v in event[1:3]:
                row_ids[v] = next_id
                next_id += 1
            event_counts[event[0]] += 1
            events, _ = scan(state)
            next_time = clock + float(rng.exponential(1 / len(events))) if events else float('inf')
        assert sum(v == 2 for v in Counter(row[0] for row in state).values()) == initial_d
        info = baseline if stop == 0 else shortest_support(state)
        support = basis_atoms(info)
        snapshots.append({'time': stop, 'state': list(state), 'event_counts': dict(event_counts),
                          **{key: info[key] for key in KEYS},
                          'topological_support': neutral_capped_rank(state),
                          'selected_period_determinant': info['selected_period_determinant'],
                          'integral_basis_optimality_certified': info['integral_basis_optimality_certified'],
                          'selected_basis_vertex_support': info['selected_basis_vertex_support'],
                          'shortest_walk_by_mod2_class': info['shortest_walk_by_mod2_class'],
                          'selected_basis_signatures': info['selected_basis_signatures'],
                          'initial_basis_atoms_remaining_anywhere': len(remaining_atoms) / len(initial_atoms),
                          'initial_basis_atoms_in_current_basis': len(initial_atoms & support) / len(initial_atoms),
                          'unmodified_initial_basis_relationship_fraction': sum(i in initial_rows for i in row_ids) / len(initial_rows)})
    return {'continuation_seed': seed, 'initial_parent_parent_edges': initial_d, 'snapshots': snapshots}


def run():
    source = json.loads(Path('data/rewrite-typical-cores.json').read_text())
    initial = json.loads(Path('data/rewrite-systolic-support.json').read_text())
    baselines = {r['preparation_seed']: r for e in initial['ensembles'] for r in e['records']}
    result = {'scope': 'All 72 previously unselected graphs retained, with one fixed-size unit-rate full-flip continuation each. Intrinsic bases are reoptimized, not identified as persistent particles or fixed transported classes.',
              'times': [0, 0.5, 2, 10], 'ensembles': []}
    for ensemble in source['ensembles']:
        records = []
        for context in ensemble['contexts']:
            seed = context['preparation_seed']
            row = evolution(context['state'], baselines[seed], seed + 20000000)
            row['preparation_seed'] = seed
            records.append(row)
        summaries = []
        keys = KEYS + ('initial_basis_atoms_remaining_anywhere', 'initial_basis_atoms_in_current_basis',
                       'unmodified_initial_basis_relationship_fraction')
        for k, t in enumerate(result['times']):
            summary = {'time': t, **{key: mean_se([r['snapshots'][k][key] for r in records]) for key in keys}}
            summary['paired_change_from_initial'] = {key: mean_se([r['snapshots'][k][key] - r['snapshots'][0][key]
                                                                  for r in records]) for key in KEYS}
            summary['neutral_image_rank_counts'] = dict(Counter(r['snapshots'][k]['topological_support']['neutral_image_rank'] for r in records))
            summary['integer_basis_certificates'] = sum(r['snapshots'][k]['integral_basis_optimality_certified'] for r in records)
            summaries.append(summary)
        result['ensembles'].append({'relationships': ensemble['relationships'], 'records': records, 'summaries': summaries})
        Path('data/rewrite-systolic-relaxation.json').write_text(json.dumps(result, indent=2) + '\n')
        print(json.dumps({'relationships': ensemble['relationships'], 'summaries': summaries}), flush=True)


def late():
    source = json.loads(Path('data/rewrite-typical-cores.json').read_text())
    initial = json.loads(Path('data/rewrite-systolic-support.json').read_text())
    early = json.loads(Path('data/rewrite-systolic-relaxation.json').read_text())
    baselines = {r['preparation_seed']: r for e in initial['ensembles'] for r in e['records']}
    previous = {r['preparation_seed']: r for e in early['ensembles'] for r in e['records']}
    times = (0, 10, 30, 100)
    result = {'scope': 'Exact replay to time ten and extension of all the same 72 fixed-size raw-flip histories. Not an independent replication or a proof of equilibrium.',
              'times': times, 'ensembles': []}
    for ensemble in source['ensembles']:
        records = []
        for context in ensemble['contexts']:
            seed = context['preparation_seed']
            record = evolution(context['state'], baselines[seed], seed + 20000000, times)
            record['preparation_seed'] = seed
            assert record['snapshots'][1]['state'] == list(map(tuple, previous[seed]['snapshots'][-1]['state']))
            assert record['snapshots'][1]['event_counts'] == previous[seed]['snapshots'][-1]['event_counts']
            records.append(record)
        summaries = []
        for k, t in enumerate(times):
            summary = {'time': t, **{key: mean_se([r['snapshots'][k][key] for r in records]) for key in KEYS}}
            summary['paired_change_from_initial'] = {key: mean_se([r['snapshots'][k][key] - r['snapshots'][0][key]
                                                                  for r in records]) for key in KEYS}
            summary['paired_change_from_time_10'] = {key: mean_se([r['snapshots'][k][key] - r['snapshots'][1][key]
                                                                  for r in records]) for key in KEYS}
            summary['neutral_image_rank_counts'] = dict(Counter(r['snapshots'][k]['topological_support']['neutral_image_rank'] for r in records))
            summary['integer_basis_certificates'] = sum(r['snapshots'][k]['integral_basis_optimality_certified'] for r in records)
            summaries.append(summary)
        result['ensembles'].append({'relationships': ensemble['relationships'], 'records': records, 'summaries': summaries})
        Path('data/rewrite-systolic-late-relaxation.json').write_text(json.dumps(result, indent=2) + '\n')
        print(json.dumps({'relationships': ensemble['relationships'], 'time_100': summaries[-1]}), flush=True)


if __name__ == '__main__':
    run()
