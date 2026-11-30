#!/usr/bin/env python3
"""Boundary metric persistence after microscopic turnover.

Distances are read from actual trees. Independent-tree controls retain
the same ordered boundary addresses. Probe sampling never changes the
random stream driving raw reassociation.
"""
import json
import math
from fractions import Fraction
from pathlib import Path

import networkx as nx
import numpy as np
from numba import njit

from rewrite_collective_memory import mean_se, remy
from rewrite_derived_tree_fibers import explore, raw_encode


def exact_metric(n):
    C = math.comb(2*n-2, n-1)//n
    b = Fraction(4**(n-1), C)
    return {'count': C, 'b': b,
            'mean_pair_distance': b/n,
            'mean_pair_squared_distance': 4*n-2-b/n,
            'matrix_dirichlet': (n-1)*(b-2*n)/2}


def finite_census(n):
    trees, _, _, graph, _ = explore(n)
    metrics = []
    for tree in trees:
        _, triples, _ = raw_encode(tree)
        raw = nx.Graph()
        for parent, a, b in triples:
            raw.add_edges_from(((parent, a), (parent, b)))
        distances = [nx.single_source_shortest_path_length(raw, 'l'+str(i)) for i in range(n)]
        metrics.append(np.array([[distances[i]['l'+str(j)] for j in range(n)] for i in range(n)], dtype=np.int64))
    sums = sum(int(D.sum()) for D in metrics)
    squares = sum(int(np.sum(D*D)) for D in metrics)
    energy = sum(int(np.sum((metrics[i]-metrics[j])**2)) for i, j in graph.edges())
    N = len(trees)
    exact = exact_metric(n)
    assert Fraction(sums, N*n*(n-1)) == exact['mean_pair_distance']
    assert Fraction(squares, N*n*(n-1)) == exact['mean_pair_squared_distance']
    assert Fraction(energy, N) == exact['matrix_dirichlet']
    total_matrix = sum(metrics)
    fresh = Fraction(2*(N*squares-int(np.sum(total_matrix*total_matrix))), N*N*n*n*(n-1))
    return {'leaves': n, 'states': N, 'mean_pair_distance': str(exact['mean_pair_distance']),
            'mean_pair_squared_distance': str(exact['mean_pair_squared_distance']),
            'matrix_dirichlet': str(exact['matrix_dirichlet']),
            'independent_aligned_metric_distortion': str(fresh)}


@njit
def boundary_nodes(left, right, parent):
    n = (len(left)+1)//2
    root = 0
    for i in range(len(parent)):
        if parent[i] == -1:
            root = i
            break
    stack = np.empty(len(left), dtype=np.int64)
    depths = np.zeros(len(left), dtype=np.int64)
    ordered = np.empty(n, dtype=np.int64)
    stack[0], used, at = root, 1, 0
    while used:
        used -= 1
        node = stack[used]
        if left[node] == -1:
            ordered[at] = node
            at += 1
        else:
            a, b = left[node], right[node]
            depths[a] = depths[b] = depths[node]+1
            stack[used], stack[used+1] = b, a
            used += 2
    return ordered, depths


@njit
def probe_distances(parent, depths, nodes, positions):
    result = np.empty(len(positions), dtype=np.int64)
    for j in range(len(positions)):
        a, b = nodes[positions[j, 0]], nodes[positions[j, 1]]
        total = depths[a]+depths[b]
        while depths[a] > depths[b]:
            a = parent[a]
        while depths[b] > depths[a]:
            b = parent[b]
        while a != b:
            a, b = parent[a], parent[b]
        result[j] = total-2*depths[a]
    return result


@njit
def metric_trial(n, time, seed, pairs):
    np.random.seed(seed)
    left, right, parent, sizes, proper, S = remy(n)
    before = S
    boundary, depths = boundary_nodes(left, right, parent)
    d0 = probe_distances(parent, depths, boundary, pairs)
    original_alive = np.ones(n-2, dtype=np.int8)
    events = np.random.poisson((n-2)*time)
    for _ in range(events):
        chosen = np.random.randint(n-2)
        y, x = proper[chosen], parent[proper[chosen]]
        original_alive[chosen] = 0
        if left[x] == y:
            a, b, c = left[y], right[y], right[x]
            S += sizes[c]-sizes[a]
            left[x], right[x], left[y], right[y] = a, y, b, c
            parent[a], parent[b], parent[c], parent[y] = x, y, y, x
            sizes[y] = sizes[b]+sizes[c]
        else:
            a, b, c = left[x], left[y], right[y]
            S += sizes[a]-sizes[c]
            left[x], right[x], left[y], right[y] = y, c, a, b
            parent[a], parent[b], parent[c], parent[y] = y, y, x, x
            sizes[y] = sizes[a]+sizes[b]
    after_boundary, depths = boundary_nodes(left, right, parent)
    assert np.all(after_boundary == boundary)
    assert S == np.sum(sizes[1::2])
    dt = probe_distances(parent, depths, boundary, pairs)
    # Independent tree, with the same ordered boundary addresses, not
    # the same birth labels or an optimized boundary permutation.
    np.random.seed(seed+400000000)
    l2, r2, p2, _, _, _ = remy(n)
    aligned_boundary, fresh_depths = boundary_nodes(l2, r2, p2)
    fresh = probe_distances(p2, fresh_depths, aligned_boundary, pairs)
    totals = np.array([np.sum(d0), np.sum(d0*d0), np.sum(dt), np.sum(dt*dt),
                       np.sum((dt-d0)**2), np.sum((fresh-d0)**2),
                       np.sum(np.abs(dt-d0)), np.sum(np.abs(fresh-d0))], dtype=np.int64)
    return np.array([before, S, np.sum(original_alive), events]), totals


def run(n, trials, reference, pair_count=256):
    time = 2*math.log(n)
    raw_rows, moments = [], []
    for trial in range(trials):
        rng = np.random.default_rng(78101001+109*n+trial)
        i = rng.integers(n, size=pair_count)
        j = rng.integers(n-1, size=pair_count)
        j += j >= i
        pairs = np.column_stack((i, j))
        raw, totals = metric_trial(n, time, 61901001+103*n+trial, pairs)
        assert raw.tolist() == reference['trial_rows'][trial]
        raw_rows.append(raw.tolist())
        moments.append(totals.tolist())
    array = np.array(moments, dtype=float)
    dynamic = array[:, 4]/(pair_count*n)
    independent = array[:, 5]/(pair_count*n)
    ratio = float(np.mean(dynamic)/np.mean(independent))
    ratio_se = float(np.std(dynamic-ratio*independent, ddof=1)/(math.sqrt(trials)*np.mean(independent)))
    exact = exact_metric(n)
    return {'leaves': n, 'trials': trials, 'pairs_per_run': pair_count, 'time': time,
            'metric_distortion_definition': 'mean squared distance change over distinct ordered boundary pairs, divided by n',
            'dynamic_metric_distortion': mean_se(dynamic),
            'independent_aligned_metric_distortion': mean_se(independent),
            'dynamic_to_independent_ratio': ratio, 'ratio_paired_delta_method_standard_error': ratio_se,
            'exact_dynamic_metric_distortion_upper_bound': float(time*(exact['b']-2*n)/n**2),
            'exact_stationary_squared_distance_over_n': float(exact['mean_pair_squared_distance']/n),
            'observed_initial_squared_distance_over_n': mean_se(array[:, 1]/(pair_count*n)),
            'observed_final_squared_distance_over_n': mean_se(array[:, 3]/(pair_count*n)),
            'rms_change_over_stationary_rms_distance': math.sqrt(float(np.mean(dynamic))/(float(exact['mean_pair_squared_distance'])/n)),
            'all_original_proper_nodes_replaced_fraction': float(np.mean(np.array(raw_rows)[:, 2] == 0)),
            'replayed_events': int(np.sum(np.array(raw_rows)[:, 3])),
            'raw_run_endpoints_match_previous_experiment': True,
            'probe_seed_formula': '78101001 + 109*n + trial; PCG64; distinct ordered pairs sampled with replacement',
            'control_seed_formula': 'raw NumPy/Numba seed plus 400000000',
            'raw_endpoint_columns': reference['trial_rows_columns'], 'raw_endpoints': raw_rows,
            'probe_sum_columns': ['initial_d', 'initial_d_squared', 'final_d', 'final_d_squared',
                                  'dynamic_change_squared', 'independent_change_squared',
                                  'dynamic_absolute_change', 'independent_absolute_change'],
            'probe_sums_per_trial': moments}


if __name__ == '__main__':
    previous = json.loads(Path('data/rewrite-collective-memory.json').read_text())
    refs = {row['leaves']: row for row in previous['stationary_runs']}
    result = {'scope': 'Actual boundary distances with fixed ordered leaf addresses; '
                       'stationary raw reassociation, not a spatial embedding or particle model',
              'finite_census': [finite_census(n) for n in range(3, 8)], 'runs': []}
    for n in (128, 512, 2048, 8192, 32768):
        row = run(n, 256, refs[n])
        result['runs'].append(row)
        Path('data/rewrite-metric-memory.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({k: row[k] for k in ('leaves', 'trials', 'dynamic_metric_distortion',
                                             'independent_aligned_metric_distortion',
                                             'dynamic_to_independent_ratio',
                                             'all_original_proper_nodes_replaced_fraction',
                                             'rms_change_over_stationary_rms_distance')}), flush=True)
