#!/usr/bin/env python3
"""First-source scale symmetry and intrinsic angular-drift comparison.

Dilation is a symmetry of the word bank, not a gauge transformation of
the cycle graph. All path replays use the unchanged original channels.
"""
import json
import math
import random
from pathlib import Path

import numpy as np

from fiber_prime_stationary import PrimeStationary
from fiber_refinement_limit import primitive, read
from fiber_source_waiting import first_reaction


def dilate(g, c, p):
    return (c*(int(g) % p)) % p+(p if g >= p else 0)


def word_certificate(p):
    comparisons = 0
    for a in range(2*p):
        for b in range(2*p):
            for d in range(2*p):
                word = (a, b, d)
                for channel in range(15):
                    target = primitive(*word, channel, p)
                    for c in range(1, p):
                        actual = primitive(*(dilate(g, c, p) for g in word), channel, p)
                        expected = tuple(dilate(g, c, p) for g in target)
                        assert actual == expected
                        comparisons += 1
    return {'p': p, 'word_channels': 15, 'exact_comparisons': comparisons}


def cost_balance_certificate(p):
    m = (p-1)//2
    def value(g):
        return min(g, p-g)**2 if g < p else 0
    triples = 0
    for a in range(2*p):
        for b in range(2*p):
            for c in range(2*p):
                word = (a, b, c)
                kinds = [0 if g == 0 else 1 if g >= p else 2 for g in word]
                before = sum(map(value, word))
                changes = [sum(map(value, primitive(*word, channel, p)))-before
                           for channel in range(17)]
                assert changes[:3] == [0, 0, 0]
                if kinds == [1, 1, 1] and ((a == b) != (b == c)):
                    z = (a-c) % p
                    reaction = 12*value(z)
                elif sorted(kinds) == [0, 1, 2]:
                    reaction = -4*before
                else:
                    reaction = 0
                assert sum(changes[3:15]) == reaction
                angular = 0
                if sorted(kinds[:2]) == [1, 2]:
                    z = a if kinds[0] == 2 else b
                    distance = min(z, p-z)
                    angular = 2+int(distance == 1)-(2*m+1)*int(distance == m)
                assert sum(changes[15:]) == angular
                triples += 1
    return {'p': p, 'all_input_triples': triples,
            'transport_preserves_rotation_cost': True,
            'reaction_cost_balance_exact': True,
            'finite_geodesic_angular_drift_exact': True}


def path_orbit(p, trial, side=4):
    sampler = PrimeStationary(side, p)
    initial, k, draws = sampler.sample(random.Random(952001+p*100+trial), fixed_k=0)
    clock_seed = 953001+trial
    terminal = initial.copy()
    t, event, attempts, fan = first_reaction(terminal, p, clock_seed, *sampler.args[:4], sampler.F/4)
    assert event
    faces = [int(read(terminal, e, r, p)) for e, r in zip(sampler.args[2], sampler.args[3])]
    rotation_face = next(i for i, g in enumerate(faces) if 0 < g < p)
    mark = faces[rotation_face]
    histogram = [0]*p
    for c in range(1, p):
        raw = np.array([dilate(g, c, p) for g in initial], dtype=np.int64)
        outcome = first_reaction(raw, p, clock_seed, *sampler.args[:4], sampler.F/4)
        assert outcome == (t, event, attempts, fan)
        assert np.array_equal(raw, np.array([dilate(g, c, p) for g in terminal]))
        z = int(read(raw, sampler.args[2][rotation_face], sampler.args[3][rotation_face], p))
        assert z == c*mark % p
        histogram[z] += 1
    assert histogram == [0]+[1]*(p-1)
    return {'p': p, 'side': side, 'trial': trial, 'clock_seed': clock_seed,
            'initial_links': initial.tolist(), 'terminal_links': terminal.tolist(),
            'first_reaction_time': t, 'proposal_slots': attempts,
            'reaction_fan': fan, 'rotation_face': rotation_face,
            'base_mark': mark, 'dilation_orbit_mark_histogram': histogram,
            'all_waits_and_terminal_links_match_under_dilation': True,
            'scope': 'One exact symmetry orbit, not p-1 independent samples'}


def angular_balance(p):
    theta = 2*math.pi/p
    denominator = 1-math.cos(theta)
    cost = [0.]+[(1-math.cos(theta*z))/denominator for z in range(1, p)]
    actual, predicted = [], []
    geodesic_actual, geodesic_predicted = [], []
    for z in range(1, p):
        word = (p, z, p)
        drift = 0.
        distance = min(z, p-z)
        distance_drift = 0
        for channel in (15, 16):
            target = primitive(*word, channel, p)
            target_rotation = next(g for g in target[:2] if 0 < g < p)
            drift += 2*(cost[target_rotation]-cost[z])
            distance_drift += 2*(min(target_rotation, p-target_rotation)**2-distance**2)
        prediction = 4*math.cos(theta*z)+2*int(z in (1, p-1))
        actual.append(drift)
        predicted.append(prediction)
        geodesic_actual.append(distance_drift)
        geodesic_predicted.append(4+2*int(distance == 1)-2*p*int(distance == (p-1)//2))
    maximum_error = max(abs(x-y) for x, y in zip(actual, predicted))
    assert maximum_error < 1.e-8
    assert geodesic_actual == geodesic_predicted and sum(geodesic_actual) == 0
    p0, c = 7, 2
    w = (p0, 1, p0)
    original_then_scaled = tuple(dilate(g, c, p0) for g in primitive(*w, 15, p0))
    scaled_then_original = primitive(*(dilate(g, c, p0) for g in w), 15, p0)
    assert original_then_scaled != scaled_then_original
    return {'p': p, 'normalized_cycle_cost': cost[1:],
            'actual_drift_per_RZ_edge': actual,
            'predicted_drift_per_RZ_edge': predicted,
            'maximum_float_residual': maximum_error,
            'geodesic_squared_drift_per_RZ_edge': geodesic_actual,
            'uniform_mark_mean_cost': p/((p-1)*denominator),
            'uniform_mark_mean_distance': (p+1)/4,
            'uniform_mark_mean_squared_distance': p*(p+1)/12,
            'uniform_mark_probability_unit_step': 2/(p-1),
            'sum_angular_drift_over_nonzero_marks': sum(actual),
            'angular_dilation_failure_witness': {
                'p': p0, 'factor': c, 'input': w, 'channel': 15,
                'original_then_scaled': original_then_scaled,
                'scaled_then_original': scaled_then_original}}


if __name__ == '__main__':
    result = {'word_certificates': [], 'cost_balance_certificates': [],
              'path_orbits': [], 'angular_comparisons': []}
    for p in (3, 5, 7):
        row = word_certificate(p)
        result['word_certificates'].append(row)
        result['cost_balance_certificates'].append(cost_balance_certificate(p))
        print(json.dumps(row), flush=True)
    for p in (17, 31, 257):
        for trial in range(4):
            row = path_orbit(p, trial)
            result['path_orbits'].append(row)
            print(json.dumps({k: row[k] for k in ('p', 'trial', 'first_reaction_time', 'proposal_slots', 'base_mark')}), flush=True)
        result['angular_comparisons'].append(angular_balance(p))
        Path('data/fiber-source-scale.json').write_text(json.dumps(result, indent=2)+'\n')
