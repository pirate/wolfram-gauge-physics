#!/usr/bin/env python3
"""Exact marked-source calculation, using the existing shared-link words.

Formal free coordinates distinguish forced unit shifts from accidental
finite-modulus unit values. No transition is added or preferentially run.
"""
import itertools
import json
from collections import Counter
from pathlib import Path

from fiber_constraint_dynamics import local_rule, path_word
from fiber_released_activation import prepare
from fiber_two_constraint_witness import clone, rates
from fiber_two_constraints import parameterize


def geometry_neighbors(state):
    incident = [[] for _ in state.raw]
    for f, edges in enumerate(state.fe):
        for e in edges:
            incident[e].append(f)
    adjacent = [set() for _ in state.fe]
    for a, b in incident:
        adjacent[a].add(b)
        adjacent[b].add(a)
    return adjacent


def unit_sources(state):
    """All rooted forward sources whose newborn shift is identically +/-1."""
    found = []
    for p in range(len(state.pe)):
        a, b, c = state.word(p)
        if any(h[0] != -1 for h in (a, b, c)) or (a == b) == (b == c):
            continue
        delta = tuple(x-y for x, y in zip(a[1], c[1]))
        if not any(delta[:-1]) and abs(delta[-1]) == 1:
            found.append(p)
    return found


def homogeneous_angular_unit_drift(state, adjacent):
    """A lambda_unit = 48 sum_v n_Z(v) sum_{u:uv flat}(k_u-1)."""
    assert not any(h[1][-1] for h in state.raw)
    q = state.charges()
    flat = [set() for _ in state.fe]
    for p, fs in enumerate(state.supports):
        a, b = map(int, fs[:2])
        if q[a] == q[b] == 1:
            word = state.word(p)
            if word[0] == word[1]:
                flat[a].add(b)
                flat[b].add(a)
    terms = []
    for v in range(state.F):
        if q[v] != 1:
            continue
        nz = sum(q[z] == 2 for z in adjacent[v])
        wedges = sum(len(flat[u])-1 for u in flat[v])
        if nz and wedges:
            terms.append({'reflection_face': v, 'rotation_neighbors': nz,
                          'flat_wedges_ending_here': wedges,
                          'A_lambda_unit': 48*nz*wedges})
    return sum(row['A_lambda_unit'] for row in terms), terms


def forced_rotation_counts(state):
    holonomies = [path_word(state.raw, e, r) for e, r in zip(state.fe, state.fr)]
    constants = [h[1][-1] for h in holonomies if h[0] == 1 and not any(h[1][:-1])]
    return {'identities': constants.count(0),
            'constant_nonzero_rotations': sum(z != 0 for z in constants),
            'unit_rotations': sum(abs(z) == 1 for z in constants)}


def annihilation_unit_response(state):
    """A G0 lambda_unit on a homogeneous rank-two, one-pair state.

    Any unit birth with another pair present would require at least three
    independent constant face-boundary relations. Thus only annihilation
    can expose a unit source after the angular move in this calculation.
    """
    assert state.rank == 2 and state.charges().count(0) == 1
    assert not any(h[1][-1] for h in state.raw)
    weighted_paths = 0
    paths = []
    for p in range(len(state.pe)):
        word = state.word(p)
        for angular in (15, 16):
            if local_rule(word, angular, lambda row: not any(row)) == word:
                continue
            after = clone(state)
            after.step(p, angular, 0., None, (), 0)
            for q in range(len(state.pe)):
                w = after.word(q)
                if all(h[0] == -1 for h in w):
                    continue
                for reaction in range(3, 15):
                    if local_rule(w, reaction, lambda row: not any(row)) == w:
                        continue
                    ended = clone(after)
                    ended.step(q, reaction, 0., None, (), 0)
                    assert ended.charges() == [1]*state.F
                    units = unit_sources(ended)
                    weighted_paths += 12*len(units)
                    if units:
                        reborn = clone(ended)
                        reborn.step(units[0], 3, 0., None, (), 0)
                        paths.append({'angular': [p, angular], 'annihilation': [q, reaction],
                                      'unit_source_fans': units, 'unit_source_rate': 12*len(units),
                                      'representative_rebirth': [units[0], 3],
                                      'after_rebirth': forced_rotation_counts(reborn)})
    return weighted_paths, paths


def calculation(source, keep):
    state = prepare(source)
    rows = [state.initial_rows[0]]+[state.initial_rows[i] for i in keep]
    state.rank, state.initial_rows = len(rows), rows
    state.raw = list(zip(state.initial_signs, parameterize(rows)))
    adjacent = geometry_neighbors(state)
    before_rate = sum(rates(state))
    formula, terms = homogeneous_angular_unit_drift(state, adjacent)
    angular = []
    representative = None
    direct_total = 0
    for p in range(len(state.pe)):
        word = state.word(p)
        for channel in (15, 16):
            if local_rule(word, channel, lambda row: not any(row)) == word:
                continue
            after = clone(state)
            after.step(p, channel, 0., None, (), 0)
            units = unit_sources(after)
            direct_total += 12*len(units)
            if not units:
                continue
            angular.append({'fan': p, 'channel': channel, 'unit_source_fans': units,
                            'unit_source_rate': 12*len(units),
                            'delta_total_rate': sum(rates(after))-before_rate})
            for fan in units:
                for reaction in range(3, 15):
                    target = local_rule(after.word(fan), reaction, lambda row: not any(row))
                    rotations = [h for h in target if h[0] == 1 and any(h[1])]
                    assert len(rotations) == 1
                    assert not any(rotations[0][1][:-1]) and abs(rotations[0][1][-1]) == 1
            if representative is None:
                final = clone(after)
                final.step(units[0], 3, 0., None, (), 0)
                representative = {'angular': [p, channel], 'secondary_birth': [units[0], 3],
                                  'after_secondary_birth': forced_rotation_counts(final),
                                  'total_rotation_count': final.charges().count(2)}
    assert formula == direct_total
    assert not unit_sources(state)
    # Recover a homogeneous all-reflection precursor by an original involution.
    for channel in range(3, 15):
        initial = clone(state)
        initial.step(0, channel, 0., None, (), 0)
        if initial.charges() == [1]*state.F:
            break
    else:
        raise AssertionError('No all-reflection precursor')
    restored = clone(initial)
    restored.step(0, channel, 0., None, (), 0)
    assert restored.raw == state.raw
    histogram = Counter()
    delayed_histogram = Counter()
    delayed_paths = None
    if state.rank == 2 and keep == (1,):
        delayed_response, delayed_paths = annihilation_unit_response(state)
    for p in range(len(initial.pe)):
        word = initial.word(p)
        for reaction in range(3, 15):
            if local_rule(word, reaction, lambda row: not any(row)) == word:
                continue
            middle = clone(initial)
            middle.step(p, reaction, 0., None, (), 0)
            response, _ = homogeneous_angular_unit_drift(middle, adjacent)
            histogram[response] += 1
            if delayed_paths is not None:
                delayed_histogram[annihilation_unit_response(middle)[0]] += 1
    return {'side': source['side'], 'faces': state.F, 'rank': state.rank,
            'birth_distance': source['birth_distance'], 'retained_star_rows': list(keep),
            'initial_signs_postreaction': state.initial_signs, 'constraints_postreaction': rows,
            'before_total_rate': before_rate, 'A_lambda_unit': direct_total,
            'formula_terms': terms, 'angular_unit_sources': angular,
            'first_reaction': [0, channel], 'representative': representative,
            'all_first_reactions_count': sum(histogram.values()),
            'postreaction_A_lambda_unit_histogram': sorted(histogram.items()),
            'G0_A_lambda_unit': sum(a*n for a, n in histogram.items()),
            'rank_two_recycling': None if delayed_paths is None else {
                'A_G0_lambda_unit': delayed_response, 'paths': delayed_paths,
                'first_reaction_response_histogram': sorted(delayed_histogram.items()),
                'G0_A_G0_lambda_unit': sum(a*n for a, n in delayed_histogram.items())}}


if __name__ == '__main__':
    sources = json.loads(Path('data/fiber-angular-activation.json').read_text())['runs']
    result = {'scope': 'Exact generic affine marked-source calculation; prepared correlations, '
                       'supplied geometry and adjacency, not a physical energy or unbiased ensemble',
              'runs': []}
    for source in sources:
        if source['side'] != 4:
            continue
        for count in (1, 2, 3):
            for keep in itertools.combinations((1, 2, 3), count):
                row = calculation(source, keep)
                result['runs'].append(row)
                Path('data/fiber-unit-curvature-source.json').write_text(json.dumps(result, indent=2)+'\n')
                print(json.dumps({k: row[k] for k in ('birth_distance', 'rank', 'retained_star_rows',
                    'A_lambda_unit', 'G0_A_lambda_unit', 'postreaction_A_lambda_unit_histogram')}), flush=True)
