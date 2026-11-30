#!/usr/bin/env python3
"""Exact patch-sector factorization of intrinsic port-connection flatness."""
import json
import math
from collections import Counter, deque
from pathlib import Path

from rewrite_growth_classification import substitute


def port_potential(state, internal_only=False):
    occurrences = {}
    for i, row in enumerate(state):
        for p, atom in enumerate(row):
            occurrences.setdefault(atom, []).append((i, p))
    adjacency = [[] for _ in state]
    for atom, darts in occurrences.items():
        if internal_only and atom < 3:
            continue
        assert len(darts) == 2
        (v, p), (w, q) = darts
        adjacency[v].append((w, (q-p) % 3))
        adjacency[w].append((v, (p-q) % 3))
    potentials = {}
    for root in range(len(state)):
        if root in potentials:
            continue
        potentials[root] = 0
        queue = deque([root])
        while queue:
            v = queue.popleft()
            for w, t in adjacency[v]:
                candidate = (potentials[v]+t) % 3
                if w in potentials:
                    if potentials[w] != candidate:
                        return None
                else:
                    potentials[w] = candidate
                    queue.append(w)
    return potentials


def reflect(state, vertex):
    return tuple((row[0], row[2], row[1]) if i == vertex else row for i, row in enumerate(state))


def patch_sector(rule):
    potential = port_potential(rule, internal_only=True)
    if potential is None:
        return 'intrinsically_nonflat', None
    coordinates = {}
    for v, row in enumerate(rule):
        for p, atom in enumerate(row):
            if atom < 3:
                coordinates[atom] = (p-potential[v]) % 3
    beta = tuple((coordinates[i]-coordinates[0]) % 3 for i in range(3))
    assert beta in ((0, 1, 2), (0, 2, 1))
    return ('preserving' if beta == (0, 1, 2) else 'reflecting'), beta


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    records, sectors = [], Counter()
    for i, row in enumerate(catalogue['connected_rules']):
        sector, beta = patch_sector(row['rhs'])
        sectors[row['boundary_transparent'], sector] += 1
        records.append({'catalogue_index': i, 'rhs': row['rhs'], 'sector': sector,
                        'boundary_transparent': row['boundary_transparent'],
                        'normalized_boundary_port_colors': beta})
    previous = json.loads(Path('data/rewrite-growth-path-comparison.json').read_text())
    forest = json.loads(Path('data/rewrite-forest-holonomy.json').read_text())
    states = [tuple(tuple(r) for r in s) for s in previous['states']]
    states += [((0, 1, 2), (1, 2, 0)), ((0, 1, 2), (1, 0, 2))]
    states += [tuple(tuple(r) for r in s['state']) for s in forest['constructed_paired_word_family']]
    statistics, raw_cases, flat_examples, repaired = [], 0, 0, None
    for state in states:
        initial_flat = port_potential(state) is not None
        reflection_flat = [port_potential(reflect(state, v)) is not None for v in range(len(state))]
        if initial_flat:
            assert not any(reflection_flat)
            flat_examples += 1
        flat_counts, transparent_flat = 0, 0
        for v in range(len(state)):
            for row in records:
                target = substitute(state, v, row['rhs'])
                actual = port_potential(target) is not None
                predicted = (initial_flat if row['sector'] == 'preserving' else
                             reflection_flat[v] if row['sector'] == 'reflecting' else False)
                assert actual == predicted
                flat_counts += actual
                transparent_flat += actual and row['boundary_transparent']
                raw_cases += 1
        assert flat_counts == 19*(len(state)*initial_flat+sum(reflection_flat))
        assert transparent_flat == 4*sum(reflection_flat)
        statistics.append({'state': state, 'flat': initial_flat, 'reflect_to_flat_count': sum(reflection_flat),
                           'full_catalogue_flat_successors': flat_counts,
                           'transparent_flat_successors': transparent_flat})
    # Two actual growth events, no virtual reflection executed as a rule.
    seed = ((0, 1, 2), (1, 2, 0))
    for first in records:
        if first['sector'] != 'reflecting':
            continue
        middle = substitute(seed, 0, first['rhs'])
        assert port_potential(middle) is None
        for v in range(len(middle)):
            if port_potential(reflect(middle, v)) is None:
                continue
            second = next(r for r in records if r['sector'] == 'reflecting')
            endpoint = substitute(middle, v, second['rhs'])
            assert port_potential(endpoint) is not None
            repaired = {'seed': seed, 'first_growth': first, 'first_occurrence': 0,
                        'middle': middle, 'second_growth': second, 'second_occurrence': v,
                        'flat_endpoint': endpoint, 'endpoint_parallel_section_potential': port_potential(endpoint)}
            break
        if repaired is not None:
            break
    assert repaired is not None
    same_size_nonclosure = None
    for a in statistics:
        for b in statistics:
            if len(a['state']) == len(b['state']) and not a['flat'] and not b['flat'] and a['reflect_to_flat_count'] != b['reflect_to_flat_count']:
                same_size_nonclosure = [a, b]
                break
        if same_size_nonclosure:
            break
    # Construct larger flat descendants using actual preserving patches, then
    # exhaust all single-vertex perturbations and all candidate repair vertices.
    preserving = [r for r in records if r['sector'] == 'preserving']
    flat_state, history, repair_checks = seed, [], []
    for target_size in (2, 8, 32, 128):
        while len(flat_state) < target_size:
            step = len(history)
            rule = preserving[step % len(preserving)]
            vertex = (7*step) % len(flat_state)
            flat_state = substitute(flat_state, vertex, rule['rhs'])
            history.append({'occurrence': vertex, 'catalogue_index': rule['catalogue_index']})
        assert port_potential(flat_state) is not None
        counts = Counter()
        for v in range(len(flat_state)):
            nonflat = reflect(flat_state, v)
            assert port_potential(nonflat) is None
            repair_count = sum(port_potential(reflect(nonflat, w)) is not None for w in range(len(nonflat)))
            assert 1 <= repair_count <= 2
            counts[repair_count] += 1
        repair_checks.append({'relationships': len(flat_state), 'single_reflection_repair_count_histogram': dict(counts)})
    result = {'scope': 'Flatness factorization from raw patches. Vertex reflection is a classification device, not an added raw event.',
              'patch_sectors': [{'transparent': t, 'sector': s, 'count': n} for (t, s), n in sorted(sectors.items())],
              'patch_records': records, 'source_states_examined': len(states), 'raw_growth_cases': raw_cases,
              'flat_source_count': flat_examples, 'all_flat_sources_have_no_flat_single_vertex_reflection': True,
              'source_statistics': statistics, 'two_growth_repair_witness': repaired,
              'nonclosure_at_same_size_and_flatness': same_size_nonclosure,
              'larger_constructed_flat_state': flat_state, 'larger_flat_growth_history': history,
              'exhaustive_larger_single_reflection_checks': repair_checks,
              'repair_vertex_bound_for_nonflat_connected_states': 2,
              'uniform_full_catalogue_generator': 'L f = (1/8) sum_v f(reflect_v S) - (7/8) R f(S)',
              'uniform_transparent_catalogue_generator': 'L f = (4/49) sum_v f(reflect_v S) - R f(S)',
              'full_catalogue_first_exit_survival': '[8/(1+7 exp(2t))]^(R0/2)',
              'toroidal_seed_mean_first_exit_time': {'exact': '4 log(8/7)', 'decimal': 4*math.log(8/7)},
              'flat_occupancy_limsup_bounds': {'full_catalogue_R_times_probability': '2/7',
                                             'transparent_R_times_probability': '8/49'},
              'clock_convention': 'Rate one per relationship; uniform selection from the indicated patch catalogue.'}
    Path('data/rewrite-port-growth-sectors.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('patch_sectors', 'source_states_examined', 'raw_growth_cases',
                                           'flat_source_count', 'two_growth_repair_witness')}, indent=2))


if __name__ == '__main__':
    run()
