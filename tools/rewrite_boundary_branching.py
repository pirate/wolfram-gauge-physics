#!/usr/bin/env python3
"""Derive a six-type branching law from boundary-transparent growth.

No fitted rates: the offspring distributions count the 49 actual rules.
The full growth catalogue is separately checked for failure of this closure.
"""
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import sympy as sp

from rewrite_growth_classification import context_permutation, substitute
from rewrite_growth_topology import measure
from rewrite_shared_incidence import canonical, ribbon


TYPES = tuple(itertools.permutations(range(3)))
INDEX = {p: i for i, p in enumerate(TYPES)}


def children(rule, context):
    atoms = defaultdict(list)
    for i, edge in enumerate(rule):
        for j, atom in enumerate(edge):
            atoms[atom].append(3*i+j)
    effective = {}
    for atom, darts in atoms.items():
        if atom < 3:
            effective[darts[0]] = atoms[context[atom]][0]
        else:
            a, b = darts
            effective[a], effective[b] = b, a
    face = {d: 3*(e//3)+(e%3+1)%3 for d, e in effective.items()}
    result = []
    for child in range(3):
        boundary = {3*child+j: j for j in range(3)}
        phi = []
        for start in boundary:
            cursor = face[start]
            while cursor not in boundary:
                cursor = face[cursor]
            phi.append(boundary[cursor])
        eta = tuple((v-1)%3 for v in phi)
        result.append(INDEX[eta])
    return tuple(result)


def counts(state):
    record = measure(state, {p: 0 for p in TYPES})
    return tuple(record['interface_counts'])


def raw_nonclosure(all_rules):
    seeds = [((0, 1, 2), (1, 0, 2)), ((0, 1, 2), (1, 2, 0))]
    states = sorted({canonical(substitute(seed, i, rule))
                     for seed in seeds for i in range(2) for rule in all_rules})
    groups = defaultdict(list)
    for state in states:
        groups[(counts(state), ribbon(state)['orientable_thickening_genus'])].append(state)
    checked = 0
    for (initial_counts, genus), group in groups.items():
        if len(group) < 2:
            continue
        previous = None
        for state in group:
            distribution = Counter()
            for i in range(len(state)):
                for rule in all_rules:
                    target_counts = counts(substitute(state, i, rule))
                    delta = tuple(a-b for a, b in zip(target_counts, initial_counts))
                    distribution[delta] += 1
            checked += 1
            if previous is not None and distribution != previous[1]:
                delta = next(d for d in sorted(set(distribution) | set(previous[1]))
                             if distribution[d] != previous[1][d])
                return {'complete_one_growth_state_count': len(states), 'generators_compared': checked,
                        'states': [previous[0], state], 'same_interface_counts': initial_counts,
                        'same_genus': genus, 'distinguishing_count_increment': delta,
                        'raw_match_counts_for_increment': [previous[1][delta], distribution[delta]],
                        'rate_denominator': len(all_rules),
                        'scope': 'Different exact projected jump rates, even at the same genus and six-type count vector'}
            if previous is None:
                previous = (state, distribution)
    return {'complete_one_growth_state_count': len(states), 'generators_compared': checked,
            'witness_found': False}


def hidden_genus(rules):
    seeds = [((0, 1, 2), (1, 0, 2)), ((0, 1, 2), (1, 2, 0))]
    layers = [{counts(s): (s, [])} for s in seeds]
    for generation in range(1, 4):
        following = []
        for layer in layers:
            new = {}
            for state, history in layer.values():
                for i in range(len(state)):
                    for r, rule in enumerate(rules):
                        target = substitute(state, i, rule)
                        key = counts(target)
                        if key not in new:
                            new[key] = (target, history+[{'occurrence': i, 'transparent_rule_index': r}])
            following.append(new)
        layers = following
        common = set(layers[0]) & set(layers[1])
        if common:
            key = min(common)
            return {'growth_events_from_each_seed': generation, 'identical_interface_counts': key,
                    'states': [layer[key][0] for layer in layers],
                    'histories': [layer[key][1] for layer in layers],
                    'genera': [ribbon(layer[key][0])['orientable_thickening_genus'] for layer in layers],
                    'scope': 'Same exactly closed coarse state, different preserved global topologies'}
    return {'witness_found': False, 'growth_depth': 3}


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    all_rules = [r['rhs'] for r in catalogue['connected_rules']]
    rules = [r['rhs'] for r in catalogue['connected_rules'] if r['boundary_transparent']]
    offspring = [[children(rule, context) for rule in rules] for context in TYPES]
    distributions, M, noise = [], sp.zeros(6), []
    for i, patterns in enumerate(offspring):
        distribution = Counter(tuple(pattern.count(j) for j in range(6)) for pattern in patterns)
        distributions.append([{'offspring_counts': v, 'rule_count': c} for v, c in sorted(distribution.items())])
        Q = sp.zeros(6)
        for v, c in distribution.items():
            delta = sp.Matrix(v)-sp.eye(6)[:, i]
            M[:, i] += sp.Rational(c, len(rules))*delta
            Q += sp.Rational(c, len(rules))*(delta*delta.T)
        noise.append(Q)
    assert all(sum(M[:, i]) == 2 for i in range(6))
    perron = (M-2*sp.eye(6)).nullspace()[0]
    perron /= sum(perron)
    # Exact first/second moment recurrences at fixed population sizes.
    M_num = np.array(M, dtype=float)
    Q_num = [np.array(Q, dtype=float) for Q in noise]
    earlier = json.loads(Path('data/rewrite-growth-topology.json').read_text())
    comparisons, replayed = [], 0
    for ensemble in earlier['ensembles']:
        if ensemble['rule_bank'] != 'boundary_transparent_control':
            continue
        planar = ensemble['initial_topology'] == 'planar'
        initial = ((0, 1, 2), (1, 0, 2)) if planar else ((0, 1, 2), (1, 2, 0))
        initial_types = [INDEX[context_permutation(initial, i)] for i in range(2)]
        mean = np.bincount(initial_types, minlength=6).astype(float)
        second = np.outer(mean, mean)
        predictions, population = [], 2
        for observed in ensemble['aggregates']:
            target = observed['relationships']
            while population < target:
                next_second = second+(M_num@second+second@M_num.T)/population
                next_second += sum(mean[i]*Q_num[i] for i in range(6))/population
                mean = mean+M_num@mean/population
                second = next_second
                population += 2
            covariance = second-np.outer(mean, mean)
            predictions.append({'relationships': target, 'predicted_interface_fractions': (mean/target).tolist(),
                                'predicted_standard_errors_for_recorded_run_count':
                                    (np.sqrt(np.maximum(0, np.diag(covariance))/ensemble['independent_runs'])/target).tolist(),
                                'observed_interface_fractions': observed['interface_fractions']})
        # Reuse precisely the previous event stream but carry only six types.
        # The same rule ordering and random calls make this a pathwise comparison.
        for record in ensemble['runs']:
            rng = np.random.default_rng(record['seed'])
            types = list(initial_types)
            for checkpoint in record['checkpoints']:
                while len(types) < checkpoint['relationships']:
                    rng.exponential(1/len(types))
                    chosen = int(rng.integers(len(types)))
                    rule_id = int(rng.integers(len(rules)))
                    a, b, c = offspring[types[chosen]][rule_id]
                    types[chosen] = a
                    types.extend((b, c))
                assert np.bincount(types, minlength=6).tolist() == checkpoint['interface_counts']
            replayed += (len(types)-2)//2
        comparisons.append({'initial_topology': ensemble['initial_topology'], 'predictions': predictions,
                            'every_saved_raw_count_matches_six_type_replay': True})
    nonclosure = raw_nonclosure(all_rules)
    death_offspring = Counter(pattern.count(3) for pattern in offspring[3])
    assert death_offspring == {0: 4, 1: 45}
    assert all(pattern.count(3) == 0 for i in range(6) if i != 3 for pattern in offspring[i])
    result = {'scope': 'Exact six-type count process for the selected boundary-transparent growth law; '
                       'no continuum or physical-field closure claimed.',
              'type_order': TYPES, 'rule_count': len(rules), 'offspring_distributions': distributions,
              'mean_generator_columns_are_parent_types': [[str(x) for x in M.row(i)] for i in range(6)],
              'mean_generator_characteristic_polynomial': str(M.charpoly().as_expr().factor()),
              'mean_generator_eigenvalues': {str(k): int(v) for k, v in M.eigenvals().items()},
              'normalized_dominant_eigenvector': [str(x) for x in perron],
              'predictions_and_raw_comparison': comparisons, 'replayed_raw_growth_events': replayed,
              'genus_lowering_probe_type': 3,
              'genus_lowering_probe_death_rate': '4/49',
              'genus_lowering_probe_offspring_counts': dict(death_offspring),
              'transparent_hidden_genus_witness': hidden_genus(rules),
              'full_catalogue_nonclosure': nonclosure}
    Path('data/rewrite-boundary-branching.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('mean_generator_columns_are_parent_types',
                                            'mean_generator_eigenvalues', 'normalized_dominant_eigenvector',
                                            'replayed_raw_growth_events', 'transparent_hidden_genus_witness',
                                            'full_catalogue_nonclosure')}, indent=2))


if __name__ == '__main__':
    run()
