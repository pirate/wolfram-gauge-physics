#!/usr/bin/env python3
"""Collective shape memory under actual rate-one tree reassociation.

Exact Catalan moment/Dirichlet formulas, small full-state dynamics, and
stationary raw-tree trajectories with original-node turnover recorded.
No persistent marker, potential, or reduced dynamics drives the process.
"""
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from numba import njit
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import LinearOperator, cg, eigsh

from rewrite_derived_tree_fibers import rotations, show


def exact_moments(n):
    count = math.comb(2*n-2, n-1)//n
    b = Fraction(4**(n-1), count)
    mean = b-n
    second = Fraction(10*n**3-n, 3)-Fraction(5*n+1, 2)*b
    variance = second-mean*mean
    energy = ((n+3)*b-6*n*n+2*n)/4
    return count, mean, variance, energy


def shape(t):
    if not isinstance(t, tuple):
        return 1, 0
    a, x = shape(t[0])
    b, y = shape(t[1])
    return a+b, x+y+a+b


def finite_chain(n):
    seed = 0
    for i in range(1, n):
        seed = seed, i
    trees, index, rows, cols = [seed], {seed: 0}, [], []
    for t in trees:
        for target, _, _ in rotations(t):
            if target not in index:
                index[target] = len(trees)
                trees.append(target)
            rows.append(index[t])
            cols.append(index[target])
    N = len(trees)
    count, mean, variance, energy = exact_moments(n)
    assert N == count
    values = np.array([shape(t)[1] for t in trees], dtype=np.int64)
    assert Fraction(sum(int(v) for v in values), N) == mean
    assert Fraction(sum(int(v)**2 for v in values), N)-mean*mean == variance
    assert Fraction(sum((int(values[i])-int(values[j]))**2 for i, j in zip(rows, cols)), 2*N) == energy
    adjacency = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N)).tocsr()
    L = (n-2)*eye(N, format='csr')-adjacency
    f = values.astype(float)-float(mean)
    operator = LinearOperator((N, N), matvec=lambda x: L@x+np.mean(x), dtype=float)
    solution, info = cg(operator, f, rtol=1e-12, atol=0, maxiter=10000)
    assert info == 0
    residual = np.linalg.norm(operator@solution-f)/np.linalg.norm(f)
    eigenvalues, eigenvectors = eigsh(L, k=2, which='SM', tol=1e-10,
                                    v0=np.random.default_rng(661+n).normal(size=N))
    order = np.argsort(eigenvalues)
    gap = float(eigenvalues[order[1]])
    gap_residual = float(np.linalg.norm(L@eigenvectors[:, order[1]]-gap*eigenvectors[:, order[1]]))
    tau = float(np.dot(f, solution)/np.dot(f, f))
    drift = -(L@values.astype(float))
    buckets, witness = {}, None
    for i, value in enumerate(values):
        key = int(value)
        if key in buckets and drift[buckets[key]] != drift[i]:
            j = buckets[key]
            witness = [{'tree': show(trees[k]), 'path_length_sum': key,
                        'instantaneous_drift': float(drift[k])} for k in (j, i)]
            break
        buckets[key] = i
    return {'leaves': n, 'states': N, 'shape_mean': str(mean), 'shape_variance': str(variance),
            'shape_dirichlet_form': str(energy), 'integrated_correlation_lower_bound': float(variance/energy),
            'integrated_correlation_time': tau, 'spectral_gap_rate_one': gap,
            'relaxation_time_rate_one': 1/gap, 'poisson_relative_residual': float(residual),
            'gap_absolute_residual': gap_residual, 'shape_projection_nonclosure': witness}


@njit
def remy(n):
    left = np.full(2*n-1, -1, dtype=np.int64)
    right = np.full(2*n-1, -1, dtype=np.int64)
    parent = np.full(2*n-1, -1, dtype=np.int64)
    root = 0
    for k in range(1, n):
        old = np.random.randint(2*k-1)
        new_parent, new_leaf = 2*k-1, 2*k
        ancestor = parent[old]
        parent[new_parent] = ancestor
        if ancestor == -1:
            root = new_parent
        elif left[ancestor] == old:
            left[ancestor] = new_parent
        else:
            right[ancestor] = new_parent
        if np.random.randint(2):
            left[new_parent], right[new_parent] = old, new_leaf
        else:
            left[new_parent], right[new_parent] = new_leaf, old
        parent[old] = parent[new_leaf] = new_parent
    order = np.empty(2*n-1, dtype=np.int64)
    order[0], used = root, 1
    for pos in range(2*n-1):
        node = order[pos]
        if left[node] != -1:
            order[used], order[used+1] = left[node], right[node]
            used += 2
    sizes = np.ones(2*n-1, dtype=np.int64)
    for pos in range(2*n-2, -1, -1):
        node = order[pos]
        if left[node] != -1:
            sizes[node] = sizes[left[node]]+sizes[right[node]]
    proper = np.empty(n-2, dtype=np.int64)
    at = 0
    for node in range(1, 2*n-1, 2):
        if node != root:
            proper[at] = node
            at += 1
    S = np.sum(sizes[1::2])
    return left, right, parent, sizes, proper, S


@njit
def raw_trial(n, time, seed):
    np.random.seed(seed)
    left, right, parent, sizes, proper, S = remy(n)
    before = S
    original_alive = np.ones(n-2, dtype=np.int8)
    events = np.random.poisson((n-2)*time)
    for _ in range(events):
        selected = np.random.randint(n-2)
        y = proper[selected]
        x = parent[y]
        original_alive[selected] = 0
        # The y storage slot now represents a fresh replacement node.
        # Its original-node identity was lost, even if the shape returns.
        if left[x] == y:
            a, b, c = left[y], right[y], right[x]
            S += sizes[c]-sizes[a]
            left[x], right[x] = a, y
            left[y], right[y] = b, c
            parent[a], parent[b], parent[c], parent[y] = x, y, y, x
            sizes[y] = sizes[b]+sizes[c]
        else:
            a, b, c = left[x], left[y], right[y]
            S += sizes[a]-sizes[c]
            left[x], right[x] = y, c
            left[y], right[y] = a, b
            parent[a], parent[b], parent[c], parent[y] = y, y, x, x
            sizes[y] = sizes[a]+sizes[b]
    assert np.sum(sizes[1::2]) == S
    return before, S, np.sum(original_alive), events


def mean_se(values):
    return {'mean': float(np.mean(values)), 'standard_error': float(np.std(values, ddof=1)/math.sqrt(len(values)))}


def stationary_run(n, trials):
    time = 2*math.log(n)
    _, mean, variance, energy = exact_moments(n)
    mu, var, r = float(mean), float(variance), float(energy/variance)
    rows = np.array([raw_trial(n, time, 61901001+n*103+trial) for trial in range(trials)], dtype=np.int64)
    initial, final, alive = rows[:, 0].astype(float), rows[:, 1].astype(float), rows[:, 2]
    correlation = (initial-mu)*(final-mu)/var
    squared_change = (final-initial)**2/var
    return {'leaves': n, 'trials': trials, 'time': time,
            'per_valid_event_rate': 1, 'initial_ensemble': 'Exact uniform Catalan shape via Remy growth',
            'shape_mean': mu, 'shape_variance': var,
            'normalized_shape_correlation': mean_se(correlation),
            'normalized_shape_mean_square_change': mean_se(squared_change),
            'initial_mean_z_score': float((np.mean(initial)-mu)/math.sqrt(var/trials)),
            'final_mean_z_score': float((np.mean(final)-mu)/math.sqrt(var/trials)),
            'original_proper_nodes_all_replaced_fraction': float(np.mean(alive == 0)),
            'expected_all_replaced_probability': math.exp((n-2)*math.log1p(-math.exp(-time))),
            'correlation_lower_bound': math.exp(-r*time),
            'normalized_mean_square_change_upper_bound': 2*(1-math.exp(-r*time)),
            'total_rewrite_events': int(np.sum(rows[:, 3])),
            'seed_formula': '61901001 + 103*n + trial; trial starts at zero',
            'trial_rows_columns': ['initial_shape_sum', 'final_shape_sum', 'original_proper_nodes_remaining', 'events'],
            'trial_rows': rows.tolist()}


if __name__ == '__main__':
    result = {'scope': 'Actual tree reassociation with all per-event clocks one; '
                       'collective geometric memory, not a particle or a quantum limit',
              'finite_spectrum': [], 'stationary_runs': [], 'exact_bound_scaling': []}
    for n in range(4, 10):
        row = finite_chain(n)
        result['finite_spectrum'].append(row)
        print(json.dumps(row), flush=True)
    for n in (16, 64, 256, 1024, 4096, 16384):
        _, mean, variance, energy = exact_moments(n)
        result['exact_bound_scaling'].append({'leaves': n, 'variance_over_n_cubed': float(variance/n**3),
                                             'dirichlet_over_n_power_five_halves': float(energy)/n**2.5,
                                             'correlation_time_bound_over_sqrt_n': float(variance/energy)/math.sqrt(n)})
    for n, trials in ((128, 1024), (512, 1024), (2048, 1024), (8192, 512), (32768, 256)):
        row = stationary_run(n, trials)
        result['stationary_runs'].append(row)
        Path('data/rewrite-collective-memory.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({k: row[k] for k in ('leaves', 'trials', 'time', 'normalized_shape_correlation',
                                             'normalized_shape_mean_square_change',
                                             'original_proper_nodes_all_replaced_fraction',
                                             'correlation_lower_bound', 'total_rewrite_events')}), flush=True)
