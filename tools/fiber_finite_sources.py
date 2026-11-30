#!/usr/bin/env python3
"""Separate modular recurrence from an additional branch-relevant equality."""
import json
from pathlib import Path

import numpy as np

from fiber_constraint_dynamics import inverse, local_rule, path_word, product
from fiber_constraint_intersection import clone
from fiber_refinement_limit import primitive, read
from fiber_reaction_bursts import write_fan
from fiber_released_activation import prepare
from fiber_two_constraints import AffineProcess


def normalize(h, n):
    return h if n is None else (h[0], tuple(x % n for x in h[1]))


def target(state, p, channel, n=None, parameters=None, extra=None):
    def zero(v):
        if parameters is None:
            return not any(v) if n is None else not any(x % n for x in v)
        value = (sum(x*int(z) for x, z in zip(v[:-1], parameters))+v[-1]) % n
        if value == 0 and any(x % n for x in v[:-1]) and extra is not None:
            extra.append([int(x % n) for x in v])
        return value == 0
    return tuple(normalize(h, n) for h in local_rule(state.word(p), channel, zero))


def write(state, p, desired, n=None):
    _, b, c = desired
    prefix = path_word(state.raw, state.pe[p, 0, :2], state.pr[p, 0, :2])
    rim = state.raw[state.pe[p, 1, 1]]
    if state.pr[p, 1, 1]:
        rim = inverse(rim)
    s2 = product(prefix, inverse(c))
    s3 = product(product(rim, prefix), inverse(product(b, c)))
    for edge, rev, h in ((state.pe[p, 0, 2], state.pr[p, 0, 2], s2),
                         (state.pe[p, 1, 2], state.pr[p, 1, 2], s3)):
        state.raw[edge] = normalize(h if rev else inverse(h), n)


def evaluate(word, parameters, n):
    return tuple((sum(x*int(z) for x, z in zip(h[1][:-1], parameters))+h[1][-1]) % n
                 +(n if h[0] == -1 else 0) for h in word)


def initial_local_match(state, parameters, n):
    for p in range(len(state.pe)):
        word = tuple(normalize(h, n) for h in state.word(p))
        actual = evaluate(word, parameters, n)
        for h, a in zip(word, actual):
            if h[0] == 1 and (not any(h[1])) != (a == 0):
                return False
        for i in (0, 1):
            if word[i][0] == word[i+1][0] == -1:
                if (word[i] == word[i+1]) != (actual[i] == actual[i+1]):
                    return False
    return True


def experiment(source, n, trials=32, duration=2., alpha=1):
    records = []
    for trial in range(trials):
        integral = prepare(source)
        modular = clone(integral)
        modular.raw = [normalize(h, n) for h in modular.raw]
        rng = np.random.default_rng(915801001+trial)
        draws = 0
        while True:
            draws += 1
            parameters = rng.integers(n, size=modular.E-modular.rank)
            if initial_local_match(modular, parameters, n):
                break
            if draws == 100000:
                raise RuntimeError('Initial local conditioning acceptance is too small')
        raw = np.array(evaluate(modular.raw, parameters, n), dtype=np.int64)
        clock = np.random.default_rng(915901001+trial)
        t, attempts, inherited, fresh, reactions = 0., 0, None, None, 0
        while True:
            t += clock.exponential(1/(len(modular.pe)*(15+2*alpha)))
            if t > duration:
                break
            p = int(clock.integers(len(modular.pe)))
            slot = int(clock.integers(15+2*alpha))
            channel = slot if slot < 15 else 15+(slot-15)//alpha
            attempts += 1
            predicted = target(modular, p, channel, n)
            if integral is not None:
                integer_target = target(integral, p, channel)
                if tuple(normalize(h, n) for h in integer_target) != predicted:
                    inherited = {'time': t, 'fan': p, 'channel': channel}
                    integral = None
                else:
                    write(integral, p, integer_target)
            word = tuple(read(raw, modular.pe[p, 2-i], modular.pr[p, 2-i], n) for i in range(3))
            assert word == evaluate(modular.word(p), parameters, n)
            actual = primitive(*word, channel, n)
            if actual != evaluate(predicted, parameters, n):
                extra = []
                conditional = target(modular, p, channel, n, parameters, extra)
                assert evaluate(conditional, parameters, n) == actual and extra
                fresh = {'time': t, 'fan': p, 'channel': channel, 'actual_before': list(word),
                         'actual_after': list(actual), 'predicted_after': list(evaluate(predicted, parameters, n)),
                         'additional_zero_forms_in_free_coordinates': extra}
                break
            reactions += int(3 <= channel < 15 and actual != word)
            write_fan(raw, p, *actual, n, modular.pe, modular.pr)
            write(modular, p, predicted, n)
        records.append({'trial': trial, 'initial_draws': draws, 'proposals': attempts,
                        'reactions_before_stop': reactions, 'first_modular_branch_return': inherited,
                        'first_additional_equality': fresh})
    row = {'n': n, 'side': source['side'], 'faces': 2*source['side']**2, 'birth_distance': source['birth_distance'],
           'alpha': alpha, 'duration': duration, 'trials': trials,
           'initial_condition': 'Exact seeded plane; exclude extra initial identity faces and flat adjacent reflection pairs',
           'records': records}
    return row


def recurrence_witness(n):
    state = AffineProcess('single_left', 4, 914407001)
    initial = clone(state)
    pair = set(map(int, state.supports[0][1:]))
    p = next(p for p, fs in enumerate(state.supports) if set(map(int, fs[:2])) == pair)
    for _ in range(n):
        write(state, p, target(state, p, 1))
    assert [normalize(h, n) for h in state.raw] == [normalize(h, n) for h in initial.raw]
    integer_target = target(state, 0, 3)
    modular_target = target(state, 0, 3, n)
    assert integer_target == state.word(0)
    assert tuple(normalize(h, n) for h in integer_target) != modular_target
    return {'n': n, 'elastic_fan': p, 'elastic_channel': 1, 'elastic_repetitions': n,
            'reaction_fan': 0, 'reaction_channel': 3,
            'finite_affine_plane_returns_exactly': True, 'integer_reaction_idle': True,
            'modular_reaction_active': True, 'rank': 1,
            'initial_signs': initial.initial_signs, 'initial_constraint': initial.initial_rows[0]}


if __name__ == '__main__':
    source = next(row for row in json.loads(Path('data/fiber-angular-activation.json').read_text())['runs']
                  if row['side'] == 4 and row['birth_distance'] == 2)
    result = {'scope': 'First branch departure; not physical production of information or a stationary source model',
              'modular_recurrence_witnesses': [recurrence_witness(n) for n in (5, 17, 67)], 'runs': []}
    for n in (67, 257, 1031, 4099, 1_000_000_007):
        row = experiment(source, n)
        result['runs'].append(row)
        Path('data/fiber-finite-sources.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({'n': n, 'trials': row['trials'],
                          'additional_equalities': sum(r['first_additional_equality'] is not None for r in row['records']),
                          'modular_returns': sum(r['first_modular_branch_return'] is not None for r in row['records'])}), flush=True)
