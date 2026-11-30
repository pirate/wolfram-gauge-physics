#!/usr/bin/env python3
"""Controlled growth ensembles from the complete minimal rule catalogue.

Uniform rule choice is an experimental assumption. Genus-preserving rules
are an explicitly selected control, not a claim of spontaneous selection.
"""
import itertools
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np


INTERFACES = tuple(itertools.permutations(range(3)))


def face_cycles(state):
    """Trace the actual dart permutation once, including loops and parallel atoms."""
    E = len(state)
    first = {}
    alpha = [0]*(3*E)
    for i, edge in enumerate(state):
        for j, atom in enumerate(edge):
            dart = 3*i+j
            if atom in first:
                old = first.pop(atom)
                alpha[old], alpha[dart] = dart, old
            else:
                first[atom] = dart
    assert not first
    face = [3*(a//3)+(a%3+1)%3 for a in alpha]
    positions, face_ids = [-1]*(3*E), [-1]*(3*E)
    lengths = []
    for start in range(3*E):
        if positions[start] != -1:
            continue
        cursor, position = start, 0
        while positions[cursor] == -1:
            positions[cursor], face_ids[cursor] = position, len(lengths)
            position += 1
            cursor = face[cursor]
        lengths.append(position)
    return positions, face_ids, lengths


def measure(state, means):
    E = len(state)
    positions, face_ids, lengths = face_cycles(state)
    counts = Counter()
    for i in range(E):
        groups = {}
        for j in range(3):
            groups.setdefault(face_ids[3*i+j], []).append(j)
        phi = list(range(3))
        for group in groups.values():
            order = sorted(group, key=lambda j: positions[3*i+j])
            for a, b in zip(order, order[1:]+order[:1]):
                phi[a] = b
        # First return along old face cycles is tau_source o eta.
        eta = tuple((j-1)%3 for j in phi)
        counts[eta] += 1
    twice_g = 2+E//2-len(lengths)
    assert twice_g >= 0 and twice_g % 2 == 0
    return {'relationships': E, 'boundary_cycles': len(lengths), 'genus': twice_g//2,
            'largest_boundary_fraction_of_darts': max(lengths)/(3*E),
            'interface_counts': [counts[p] for p in INTERFACES],
            'exact_conditional_mean_genus_change_per_next_growth': sum(counts[p]*means[p] for p in INTERFACES)/E}


def trial(rule_bank, means, seed, initial, checkpoints):
    rng = np.random.default_rng(seed)
    state = list(initial)
    next_atom = max(v for edge in state for v in edge)+1
    time, rows = 0.0, []
    for target in checkpoints:
        while len(state) < target:
            time += rng.exponential(1/len(state))
            chosen = int(rng.integers(len(state)))
            rule = rule_bank[int(rng.integers(len(rule_bank)))]
            mapping = list(state[chosen])+[next_atom, next_atom+1, next_atom+2]
            next_atom += 3
            new = [tuple(mapping[v] for v in edge) for edge in rule]
            state[chosen] = new[0]
            state.extend(new[1:])
        row = measure(state, means)
        row['time'] = time
        rows.append(row)
    return rows, state


def mean_se(values):
    array = np.asarray(values, dtype=float)
    return {'mean': float(array.mean()), 'standard_error': float(array.std(ddof=1)/math.sqrt(len(array)))}


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    seeds = {'planar': ((0, 1, 2), (1, 0, 2)), 'toroidal': ((0, 1, 2), (1, 2, 0))}
    checkpoints = (8, 32, 128, 512, 2048)
    result = {'scope': 'Pure growth with rate one per relationship, uniform choice over a declared rule bank. '
                       'No reassociation events or inverse moves in this experiment. Surfaces are ribbon diagnostics.',
              'checkpoint_sizes': checkpoints, 'interface_order': INTERFACES, 'ensembles': []}
    for bank_index, bank_name in enumerate(('all_connected', 'boundary_transparent_control')):
        entries = [r for r in catalogue['connected_rules'] if bank_index == 0 or r['boundary_transparent']]
        rules = [r['rhs'] for r in entries]
        means = {p: sum(r['all_interface_genus_changes'][j] for r in entries)/len(entries)
                 for j, p in enumerate(INTERFACES)}
        runs = 128 if bank_index == 0 else 32
        for initial_index, (initial_name, initial) in enumerate(seeds.items()):
            measurements, example = [], None
            for j in range(runs):
                seed = 92101001+bank_index*100000+initial_index*10000+j
                rows, final = trial(rules, means, seed, initial, checkpoints)
                measurements.append({'seed': seed, 'checkpoints': rows})
                if j == 0:
                    example = final
            aggregates = []
            for k, size in enumerate(checkpoints):
                rows = [r['checkpoints'][k] for r in measurements]
                aggregates.append({'relationships': size,
                                   'genus': mean_se([r['genus'] for r in rows]),
                                   'genus_per_relationship': mean_se([r['genus']/size for r in rows]),
                                   'next_growth_mean_genus_increment': mean_se([r['exact_conditional_mean_genus_change_per_next_growth'] for r in rows]),
                                   'largest_boundary_fraction': mean_se([r['largest_boundary_fraction_of_darts'] for r in rows]),
                                   'interface_fractions': [mean_se([r['interface_counts'][i]/size for r in rows]) for i in range(6)]})
            record = {'rule_bank': bank_name, 'rule_count': len(rules), 'initial_topology': initial_name,
                      'independent_runs': runs, 'growth_events': runs*(checkpoints[-1]-2)//2,
                      'aggregates': aggregates, 'runs': measurements, 'first_run_final_relations': example}
            result['ensembles'].append(record)
            Path('data/rewrite-growth-topology.json').write_text(json.dumps(result, indent=2)+'\n')
            print(json.dumps({'bank': bank_name, 'initial': initial_name, 'runs': runs,
                              'final': aggregates[-1]}), flush=True)


if __name__ == '__main__':
    run()
