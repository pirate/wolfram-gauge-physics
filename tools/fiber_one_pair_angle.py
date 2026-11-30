#!/usr/bin/env python3
"""Exact angular hitting probabilities in the isolated-pair comparator.

The generic position/killing generator and the finite-cycle angular path
are combined as a benchmark, not substituted for full finite-link runs.
"""
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix, diags, eye, kron
from scipy.sparse.linalg import spsolve

from fiber_refinement_limit import geometry


def position_operator(side):
    oracle, args = geometry(side)
    F = len(oracle.faces)
    incident = [[] for _ in oracle.edges]
    for f, path in enumerate(oracle.face_paths):
        for e, reverse in path:
            incident[e].append(f)
    adjacent = [[] for _ in range(F)]
    for a, b in incident:
        adjacent[a].append(b); adjacent[b].append(a)
    fans = Counter()
    for faces in args[-1]:
        for a in faces:
            for b in faces:
                if a != b:
                    fans[int(a), int(b)] += 1
    def relative(a, b):
        ax, ay = a//2 % side, a//2//side
        bx, by = b//2 % side, b//2//side
        return a % 2, 2*(((by-ay) % side)*side+(bx-ax) % side)+b % 2
    states = [(a, b) for a in (0, 1) for b in range(F) if a != b]
    ids = {state: i for i, state in enumerate(states)}
    K = np.zeros((len(states), len(states)), dtype=np.int64)
    n, kappa = [], []
    for i, (a, b) in enumerate(states):
        moves = Counter()
        for other in adjacent[a]:
            if other != b:
                moves[ids[relative(other, b)]] += 6
        for other in adjacent[b]:
            if other != a:
                moves[ids[relative(a, other)]] += 4
        if b in adjacent[a]:
            moves[ids[relative(b, a)]] += 6
        killing = 4*fans[a, b]
        K[i, i] += sum(moves.values())+killing
        for j, rate in moves.items():
            K[i, j] -= rate
        n.append(3-int(b in adjacent[a])); kappa.append(killing)
    n, kappa = np.array(n), np.array(kappa)
    assert np.array_equal(K, K.T) and np.array_equal(K.sum(axis=1), kappa)
    assert kappa.sum() == 144 and n.sum() == 6*(F-2)
    return K, n, kappa


def exponential_clock_hit(rate, m, window):
    N = m-window
    if not N:
        return np.ones_like(rate)
    eta = np.arccosh(1+rate/2)
    # Stable version of sinh(N eta)/(2 sinh(eta/2) cosh((N+1/2) eta)).
    contribution = np.exp(-eta)*(-np.expm1(-2*N*eta)) / (
        (-np.expm1(-eta))*(1+np.exp(-(2*N+1)*eta)))
    return (window+contribution)/m


def direct_hit(K, n, kappa, p, alpha, window):
    m, q = (p-1)//2, len(K)
    N = m-window
    L = diags([-np.ones(N-1), np.r_[np.full(N-1, 2), 1], -np.ones(N-1)], [-1, 0, 1])
    operator = kron(csr_matrix(K), eye(N))+2*alpha*kron(diags(n), L)
    rhs = np.zeros((q, N)); rhs[:, 0] = 2*alpha*n
    u = spsolve(operator.tocsr(), rhs.ravel()).reshape(q, N)
    return window/m+float((kappa/144)@u.sum(axis=1))/m


def experiment(side, p):
    K, n, kappa = position_operator(side)
    F, m = 2*side*side, (p-1)//2
    B = K/np.sqrt(n[:, None]*n[None, :])
    beta, vectors = eigh(B)
    amplitudes = (vectors.T@(kappa/np.sqrt(n)))**2/144
    weights = amplitudes/beta
    assert beta.min() > 0 and abs(weights.sum()-1) < 1.e-10
    mean_clock_per_alpha = float(2*np.sum(weights/beta))
    exact_clock = Fraction(F-2, 12)
    assert abs(mean_clock_per_alpha-float(exact_clock)) < 1.e-8
    outputs = []
    for alpha in (0, 1, 16):
        for window in sorted({1, max(1, m//10)}):
            hit = window/m if not alpha else float(weights@exponential_clock_hit(beta/(2*alpha), m, window))
            row = {'alpha': alpha, 'window_steps': window,
                   'birth_probability_in_window': window/m,
                   'probability_ever_in_window_before_annihilation': hit}
            if side == 4 and p == 31 and alpha:
                row['direct_joint_solve'] = direct_hit(K, n, kappa, p, alpha, window)
                assert abs(row['direct_joint_solve']-hit) < 1.e-11
            outputs.append(row)
    return {'side': side, 'faces': F, 'p': p, 'angle_classes': m,
            'position_states': len(K), 'joint_position_angle_states': len(K)*m,
            'clock_eigenvalues': beta.tolist(), 'clock_mixture_weights': weights.tolist(),
            'clock_weight_sum': float(weights.sum()),
            'mean_angular_clock_per_alpha': mean_clock_per_alpha,
            'exact_mean_angular_clock_per_alpha': str(exact_clock),
            'net_squared_class_change_bound_per_alpha': str(Fraction((F-2)*(m-1), 6*m)),
            'maximal_tenth_fiber_change_probability_bound_per_alpha': float(Fraction(100*(F-2), 6*m*m)),
            'hitting_probabilities': outputs,
            'scope': 'Isolated one-pair position/angular comparator with uniform parent-fan birth and uniform angle; not a closed full finite-fiber process'}


if __name__ == '__main__':
    result = {'runs': []}
    for side, p in ((4, 31), (4, 257), (8, 4099), (16, 65537)):
        row = experiment(side, p)
        result['runs'].append(row)
        Path('data/fiber-one-pair-angle.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({k: row[k] for k in ('faces', 'p', 'position_states', 'joint_position_angle_states',
              'mean_angular_clock_per_alpha', 'hitting_probabilities')}), flush=True)
