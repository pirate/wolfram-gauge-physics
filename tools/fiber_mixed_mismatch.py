#!/usr/bin/env python3
"""Quadratic mismatch drift through original mixed-charge update words.

Q counts even two-face loop shifts squared; P counts even one-face loop
shifts squared. Q+cP is an observer, not a potential in the rules.
"""
import json
from pathlib import Path

import numpy as np
from flint import fmpq
from scipy.linalg import eigh

from fiber_constraint_dynamics import path_word, product
from fiber_two_constraints import AffineProcess
from fiber_two_constraint_witness import clone


def loop_catalog(state):
    pairs = {}
    for fan in range(len(state.pe)):
        shared = set(state.pe[fan, 2]) & set(state.pe[fan, 1])
        assert len(shared) == 1
        edge = int(next(iter(shared)))
        pairs.setdefault(edge, fan)
    assert len(pairs) == state.E
    return list(pairs.values())


def mismatch(state, catalog):
    n = len(state.raw[0][1])
    P, Q = np.zeros((n, n), dtype=object), np.zeros((n, n), dtype=object)
    for edges, reverse in zip(state.fe, state.fr):
        sign, row = path_word(state.raw, edges, reverse)
        if sign == 1:
            row = np.asarray(row, dtype=object)
            P += np.outer(row, row)
    for fan in catalog:
        a = path_word(state.raw, state.pe[fan, 2], state.pr[fan, 2])
        b = path_word(state.raw, state.pe[fan, 1], state.pr[fan, 1])
        sign, row = product(a, b)
        if sign == 1:
            row = np.asarray(row, dtype=object)
            Q += np.outer(row, row)
    return Q, P


def drift(state, catalog):
    Q, P = mismatch(state, catalog)
    out = {name: [np.zeros_like(Q), np.zeros_like(P), 0]
           for name in ('identity', 'elastic', 'reaction', 'angular')}
    for fan in range(len(state.pe)):
        for channel in range(17):
            after = clone(state)
            after.step(fan, channel, 0., None, (), 0)
            if after.raw == state.raw:
                continue
            name = ('identity' if channel == 0 else 'elastic' if channel < 3
                    else 'reaction' if channel < 15 else 'angular')
            QQ, PP = mismatch(after, catalog)
            out[name][0] += QQ-Q
            out[name][1] += PP-P
            out[name][2] += 1
    return Q, P, out


def generalized_spectrum(base, matrix):
    # The homogeneous preparations have zero final (constant) coordinate.
    base, matrix = base[:-1, :-1].astype(float), matrix[:-1, :-1].astype(float)
    values, vectors = eigh(base)
    positive = values > 1.e-8
    U = vectors[:, positive]/np.sqrt(values[positive])
    residual = float(np.max(np.abs(matrix@vectors[:, ~positive])))
    vals = eigh(U.T@matrix@U, eigvals_only=True)
    return {'quotient_dimension': int(positive.sum()),
            'min': float(vals[0]), 'max': float(vals[-1]),
            'mean': float(vals.mean()), 'eigenvalues': vals.tolist(),
            'gauge_kernel_residual': residual}


def exact_inertia(matrix):
    """Rational symmetric elimination, including indefinite 2-by-2 pivots."""
    A = [[fmpq(int(x)) for x in row] for row in matrix]
    positive = negative = 0
    pivots = []
    while A:
        n = len(A)
        diagonal = next((i for i in range(n) if A[i][i]), None)
        if diagonal is not None:
            order = [diagonal]+[i for i in range(n) if i != diagonal]
            A = [[A[i][j] for j in order] for i in order]
            p = A[0][0]
            pivots.append(str(p))
            positive += int(p > 0)
            negative += int(p < 0)
            A = [[A[i][j]-A[i][0]*A[0][j]/p for j in range(1, n)]
                 for i in range(1, n)]
            continue
        pair = next(((i, j) for i in range(n) for j in range(i) if A[i][j]), None)
        if pair is None:
            return {'positive': positive, 'negative': negative, 'zero': n, 'pivots': pivots}
        i, j = pair
        order = [i, j]+[k for k in range(n) if k not in pair]
        A = [[A[i][j] for j in order] for i in order]
        b = A[0][1]
        pivots.append(['0', str(b), '0'])
        positive += 1
        negative += 1
        A = [[A[i][j]-(A[i][0]*A[1][j]+A[i][1]*A[0][j])/b
              for j in range(2, n)] for i in range(2, n)]
    return {'positive': positive, 'negative': negative, 'zero': 0, 'pivots': pivots}


def experiment(condition, seed=950001, side=4):
    state = AffineProcess(condition, side, seed)
    catalog = loop_catalog(state)
    Q, P, pieces = drift(state, catalog)
    assert not np.any(P)
    assert np.array_equal(pieces['elastic'][0], 16*Q)
    spectra = {}
    for coefficient in (0, 1, 4):
        reaction = pieces['reaction'][0]+coefficient*pieces['reaction'][1]
        total = sum((a+coefficient*b for a, b, count in pieces.values()), np.zeros_like(Q))
        spectra[str(coefficient)] = {'reaction': generalized_spectrum(Q, reaction),
                                     'total': generalized_spectrum(Q, total)}
    bound = {'single_left': 8, 'contact': 3, 'near_disjoint': 4, 'separated': 8}[condition]
    total_one = sum((a+b for a, b, count in pieces.values()), np.zeros_like(Q))
    certificate = exact_inertia(total_one-bound*Q)
    assert certificate['negative'] == 0
    return {'condition': condition, 'side': side, 'seed': seed,
            'observer': 'Q+cP; all-R initial P=0; homogeneous parameter-plane quadratic forms',
            'Q': Q.tolist(), 'P': P.tolist(),
            'drift': {name: {'Q': a.tolist(), 'P': b.tolist(), 'changing_channels': n}
                      for name, (a, b, n) in pieces.items()},
            'spectra': spectra, 'unweighted_lower_bound': bound,
            'unweighted_lower_bound_inertia': certificate}


def mixed_experiment(source, precursor=False):
    from fiber_released_activation import prepare
    state = prepare(source)
    if precursor:
        state.step(*source['reaction_then_angular_sequence'][0], 0., None, (), 0)
        assert state.charges() == [1]*state.F
    Q, P, pieces = drift(state, loop_catalog(state))
    base = Q+P
    total = sum((a+b for a, b, count in pieces.values()), np.zeros_like(Q))
    angular = pieces['angular'][0]+pieces['angular'][1]
    assert not np.any(angular[:-1, :]) and not np.any(angular[:, :-1])
    assert int(angular[-1, -1]) == (0 if precursor else 32)
    bound = (1 if source['birth_distance'] == 1 else 4) if precursor else 6
    certificate = exact_inertia((total-bound*base)[:-1, :-1])
    assert certificate['negative'] == 0
    record = {'side': source['side'], 'birth_distance': source['birth_distance'],
              'phase': 'all_reflection_precursor' if precursor else 'post_reaction',
              'Q': Q.tolist(), 'P': P.tolist(),
              'drift': {name: {'Q': a.tolist(), 'P': b.tolist(), 'changing_channels': n}
                        for name, (a, b, n) in pieces.items()},
              'total_homogeneous_inertia': exact_inertia(total[:-1, :-1]),
              'total_constant': int(total[-1, -1]),
              'total_linear': (2*total[:-1, -1]).tolist(),
              'unweighted_lower_bound': bound,
              'unweighted_lower_bound_inertia': certificate,
              'angular_constant_only': int(angular[-1, -1]),
              'spectrum': generalized_spectrum(base, total)}
    return record


if __name__ == '__main__':
    result = {'runs': [], 'activation_runs': []}
    for condition in ('single_left', 'contact', 'near_disjoint', 'separated'):
        row = experiment(condition)
        result['runs'].append(row)
        Path('data/fiber-mixed-mismatch.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({'condition': condition, 'spectra': {
            c: {name: {k: v for k, v in spectrum.items() if k != 'eigenvalues'}
                for name, spectrum in values.items()} for c, values in row['spectra'].items()}}), flush=True)
    source = json.loads(Path('data/fiber-angular-activation.json').read_text())
    for case in source['runs']:
        if case['side'] != 4:
            continue
        for precursor in (True, False):
            row = mixed_experiment(case, precursor)
            result['activation_runs'].append(row)
            Path('data/fiber-mixed-mismatch.json').write_text(json.dumps(result, indent=2)+'\n')
            print(json.dumps({k: v for k, v in row.items() if k not in ('Q', 'P', 'drift')}), flush=True)
