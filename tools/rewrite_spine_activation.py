#!/usr/bin/env python3
"""Resolve prepared-core lifetimes into initial activation and recurrent shielding."""
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

from rewrite_annular_growth import mean_se
from rewrite_cycle_persistence import scan, apply
from rewrite_escape_spines import spine_family
from rewrite_forest_holonomy import canonical_maps
from rewrite_shared_incidence import ribbon


def decompose(initial, seed, horizon=100):
    state, core = list(initial), frozenset((2, 3))
    rng, time = np.random.default_rng(seed), 0.0
    fresh, count = max(a for row in state for a in row) + 1, 0
    occupation = [0.0, 0.0, 0.0]
    first_exposure, activating_event = None, None
    last_event, previous_hazard, exposure_episodes = None, 0, 0
    intervals = []
    interval_start, interval_hazard = 0.0, 0
    while True:
        events, _ = scan(state)
        events = [e for e in events if not (e[0] == 'neutral' and core & set(e[1:3]))]
        hazard = sum(bool(core & set(e[1:3])) for e in events)
        assert hazard in (0, 1, 2)
        if hazard != interval_hazard:
            intervals.append({'start': interval_start, 'end': time, 'hazard': interval_hazard})
            interval_start, interval_hazard = time, hazard
        if hazard and not previous_hazard:
            exposure_episodes += 1
            if first_exposure is None:
                first_exposure, activating_event = time, last_event
        previous_hazard = hazard
        if not events:
            occupation[hazard] += horizon - time
            time, censored = horizon, True
            break
        wait = float(rng.exponential(1 / len(events)))
        occupation[hazard] += min(wait, horizon - time)
        time += wait
        if time >= horizon:
            time, censored = horizon, True
            break
        event = events[int(rng.integers(len(events)))]
        count += 1
        if core & set(event[1:3]):
            assert event[0] == 'child_child'
            censored = False
            break
        apply(state, event, fresh)
        fresh += 1
        last_event = event
    intervals.append({'start': interval_start, 'end': time, 'hazard': interval_hazard})
    sigma = time if first_exposure is None else first_exposure
    return {'seed': seed, 'time': time, 'censored': censored, 'exterior_events': count,
            'first_exposure': first_exposure, 'initial_safe_time': sigma,
            'remaining_time_after_first_exposure': time - sigma,
            'safe_time_after_first_exposure': occupation[0] - sigma,
            'hazard_occupation_times': occupation,
            'positive_hazard_time': occupation[1] + occupation[2],
            'integrated_hazard': occupation[1] + 2 * occupation[2],
            'exposure_episodes': exposure_episodes,
            'activating_event': activating_event, 'hazard_intervals': intervals}


def exact_patch():
    source = json.loads(Path('data/rewrite-escape-spines.json').read_text())['frozen_boundary_patch_control']
    t, h = sp.Matrix(source['killed_generator']), sp.Matrix(source['hazard'])
    q = t + sp.diag(*h)
    safe = [i for i, value in enumerate(h) if not value]
    exposed = [i for i, value in enumerate(h) if value]
    resolvent, safe_resolvent = (-t).inv(), (-q.extract(safe, safe)).inv()
    first_time = (safe_resolvent * sp.ones(len(safe), 1))[safe.index(0)]
    entry = (safe_resolvent * q.extract(safe, exposed)).row(safe.index(0))
    assert sum(entry) == 1
    lifetime = resolvent * sp.ones(len(h), 1)
    return_rate = sp.Matrix([sum(q[i, j] for j in safe) if h[i] else 0 for i in range(len(h))])
    return {'scope': 'Exact frozen-boundary three-row patch control, not unrestricted exterior dynamics.',
            'initial_safe_time': str(first_time),
            'remaining_time_after_first_exposure': str(lifetime[0] - first_time),
            'positive_hazard_time': str((resolvent * h)[0]),
            'safe_time_after_first_exposure': str(lifetime[0] - first_time - (resolvent * h)[0]),
            'exposure_episodes': str(1 + (resolvent * return_rate)[0]),
            'entry_catalogue_distribution': {source['catalogue_indices'][i]: str(entry[j])
                                            for j, i in enumerate(exposed) if entry[j]},
            'exposed_residual_means': {source['catalogue_indices'][i]: str(lifetime[i]) for i in exposed},
            'maximum_return_rate_over_killing_rate': str(max(return_rate[i] / h[i] for i in exposed))}


def locked_example():
    state = [(0, 1, 2), (2, 0, 3), (4, 4, 1), (5, 3, 5)]
    base = canonical_maps(tuple(state))[0]
    events, cores = scan(state)
    successors = []
    for event in events:
        target = list(state)
        apply(target, event, 6)
        assert canonical_maps(tuple(target))[0] == base
        successors.append({'event': event, 'target': target})
    assert len(events) == 2 and all(e[0] == 'neutral' and set(e[1:3]) == {0, 1} for e in events)
    return {'scope': 'Genus-zero isolated counterexample; not reachable from the genus-one prepared family through its topology-preserving rules.',
            'state': state, 'cores': [sorted(c) for c in cores], 'ribbon': ribbon(state),
            'all_successors': successors, 'canonical_orbit_size': 1}


def size_contrast(records):
    small, large = records[0]['continuations'], records[-1]['continuations']
    lifetime_difference = np.mean([r['time'] for r in large]) - np.mean([r['time'] for r in small])
    activation_difference = np.mean([r['initial_safe_time'] for r in large]) - np.mean([r['initial_safe_time'] for r in small])
    fraction = activation_difference / lifetime_difference
    def difference(key):
        a, b = mean_se([r[key] for r in small]), mean_se([r[key] for r in large])
        return {'mean': b['mean'] - a['mean'],
                'standard_error': float(np.hypot(a['standard_error'], b['standard_error']))}
    residual_errors = [mean_se([r['initial_safe_time'] - fraction * r['time'] for r in group])['standard_error']
                       for group in (small, large)]
    return {'scope': 'Largest minus smallest prepared member, using independent groups and within-history covariance for the ratio.',
            'lifetime_difference': difference('time'),
            'initial_activation_difference': difference('initial_safe_time'),
            'remaining_lifetime_difference': difference('remaining_time_after_first_exposure'),
            'postactivation_safe_time_difference': difference('safe_time_after_first_exposure'),
            'fraction_explained_by_first_activation': float(fraction),
            'fraction_delta_method_standard_error': float(np.hypot(*residual_errors) / abs(lifetime_difference))}


def growth_sector_probabilities():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    increments = {}
    for i, rule in enumerate(catalogue):
        if rule['boundary_transparent']:
            parents = Counter(row[0] for row in rule['rhs'])
            increments[i] = sum(count == 2 for atom, count in parents.items() if atom >= 3)
    assert Counter(increments.values()) == {0: 39, 1: 10}
    rows = []
    for relationships in (20, 68, 260, 516):
        growths = (relationships - 2) // 2
        seed_probability = Fraction(growths * 10 * 39 ** (growths - 1), 49 ** growths)
        protected_probability = Fraction(39, 49) ** ((relationships - 4) // 2)
        rows.append({'relationships': relationships, 'growth_count_from_seed': growths,
                     'exact_probability_D1_from_D0_seed': str(seed_probability),
                     'probability_D1_from_D0_seed': float(seed_probability),
                     'probability_remain_D1_from_protected_four_row_state': float(protected_probability)})
    return {'scope': 'Uniform transparent-growth catalogue, at fixed growth count, with arbitrary intervening compatible flips. Bounds the whole D=1 family, not all protective local motifs.',
            'growth_rule_D_increments': increments, 'increment_counts': dict(Counter(increments.values())),
            'records': rows}


def run():
    previous = json.loads(Path('data/rewrite-escape-spine-longtime.json').read_text())
    records = []
    keys = ('time', 'initial_safe_time', 'remaining_time_after_first_exposure',
            'safe_time_after_first_exposure', 'positive_hazard_time',
            'integrated_hazard', 'exposure_episodes')
    for old in previous['records']:
        depth = old['depth']
        state, _ = spine_family(depth, depth)
        histories = []
        for old_history in old['continuations']:
            row = decompose(state, old_history['seed'], previous['horizon'])
            assert row['time'] == old_history['time']
            assert row['censored'] == old_history['censored']
            assert row['exterior_events'] == old_history['exterior_events']
            assert abs(sum(row['hazard_occupation_times']) - row['time']) < 1e-9
            histories.append(row)
        summary = {key: mean_se([r[key] for r in histories]) for key in keys}
        summary.update({f'time_at_hazard_{h}': mean_se([r['hazard_occupation_times'][h] for r in histories])
                        for h in range(3)})
        summary['returned_to_zero_hazard_after_first_exposure'] = mean_se([
            r['safe_time_after_first_exposure'] > 0 for r in histories])
        record = {'depth': depth, 'relationships': len(state), 'continuations': histories,
                  'summary': summary, 'previous_histories_replayed_exactly': True}
        records.append(record)
        Path('data/rewrite-spine-activation.json').write_text(json.dumps({
            'scope': 'Instrumented replay of the existing 512 exact-exterior-marginal histories, not independent replications. No growth, all compatible flips at unit rates.',
            'horizon': previous['horizon'], 'records': records,
            'exact_patch_control': exact_patch()}, indent=2) + '\n')
        print(json.dumps({'depth': depth, 'summary': summary}), flush=True)
    path = Path('data/rewrite-spine-activation.json')
    result = json.loads(path.read_text())
    result['size_contrast'] = size_contrast(records)
    result['locked_component_counterexample'] = locked_example()
    result['growth_sector_probabilities'] = growth_sector_probabilities()
    path.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    run()
