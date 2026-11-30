#!/usr/bin/env python3
"""Read spatial locality from actual pentagon holonomies and raw slow modes.

The loop defect is a diagnostic, not an added evolution law. The spectral
calculation separately uses the unchanged rate-one marked rewrite cover.
"""
import json
import math
from pathlib import Path

import networkx as nx
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from rewrite_derived_tree_fibers import compose, explore, leaves, show
from rewrite_lineage_holonomy import features, short_cycles, transport


def feature_neighbors(tree):
    marks = features(tree)
    internal = marks + (leaves(tree),)
    edges = []
    for c in marks:
        parent = min((d for d in internal if set(c) < set(d)), key=len)
        edges.append(frozenset((c, parent)))
    graph = nx.Graph()
    graph.add_nodes_from(range(len(marks)))
    graph.add_edges_from((i, j) for i in graph for j in graph if i < j and edges[i] & edges[j])
    return graph


def permutation_matrix(p):
    result = np.zeros((len(p), len(p)), dtype=np.int64)
    result[p, np.arange(len(p))] = 1
    return result


def zero_sum_basis(m):
    result = np.zeros((m, m-1))
    for k in range(1, m):
        result[:k, k-1] = 1/math.sqrt(k*(k+1))
        result[k, k-1] = -k/math.sqrt(k*(k+1))
    return result


def resistance_comparison(tree, graph, laplacian):
    marks = features(tree)
    internal = marks + (leaves(tree),)
    skeleton = nx.Graph()
    for c in marks:
        parent = min((d for d in internal if set(c) < set(d)), key=len)
        skeleton.add_edge(c, parent)
    expanded = nx.Graph()
    for i, c in enumerate(marks):
        parent = min((d for d in internal if set(c) < set(d)), key=len)
        for vertex in (c, parent):
            expanded.add_edge(('edge', i), ('vertex', vertex),
                              resistance=1/skeleton.degree(vertex))
    inverse = np.linalg.pinv(laplacian.astype(float), hermitian=True)
    maximum_error, ratios = 0.0, []
    for i in graph:
        for j in graph:
            if i >= j:
                continue
            actual = inverse[i, i]+inverse[j, j]-2*inverse[i, j]
            derived = nx.shortest_path_length(expanded, ('edge', i), ('edge', j), weight='resistance')
            maximum_error = max(maximum_error, abs(actual-derived))
            ratios.append(derived/nx.shortest_path_length(graph, i, j))
    return maximum_error, min(ratios), max(ratios)


def lowest(matrix, count=3):
    if matrix.shape[0] <= 16:
        values, vectors = np.linalg.eigh(matrix.toarray())
        return values[:count], vectors[:, :count]
    # A deterministic generic vector; it does not define the operator.
    start = np.random.default_rng(91123).normal(size=matrix.shape[0])
    values, vectors = eigsh(matrix, k=count, which='SA', tol=1e-11, v0=start)
    order = np.argsort(values)
    return values[order], vectors[:, order]


def census(n):
    trees, _, _, base, _ = explore(n)
    N, m = len(trees), n-2
    identity = tuple(range(m))
    maps = {(i, j): transport(trees[i], trees[j]) for i in base for j in base[i]}
    local_graphs = [feature_neighbors(tree) for tree in trees]
    local_laps = [nx.laplacian_matrix(g, nodelist=range(m)).toarray().astype(np.int64)
                  for g in local_graphs]
    loop_sums = [np.zeros((m, m), dtype=np.int64) for _ in trees]
    edge_faces = {tuple(sorted(edge)): 0 for edge in base.edges()}
    faces = list(short_cycles(base, 5))
    witness = None
    for cycle in faces:
        for a, b in zip(cycle, cycle[1:]+cycle[:1]):
            edge_faces[tuple(sorted((a, b)))] += 1
        for shift in range(5):
            path = cycle[shift:]+cycle[:shift]
            path.append(path[0])
            h = identity
            for i, j in zip(path, path[1:]):
                h = compose(maps[i, j], h)
            P = permutation_matrix(h)
            defect = np.eye(m, dtype=np.int64)-P
            loop_sums[path[0]] += defect.T@defect
            if witness is None:
                witness = {'initial_tree': show(trees[path[0]]),
                           'initial_features': features(trees[path[0]]),
                           'raw_loop_states': [show(trees[i]) for i in path],
                           'event_maps': [maps[i, j] for i, j in zip(path, path[1:])],
                           'holonomy': h, 'squared_defect_matrix': (defect.T@defect).tolist()}
    assert all(np.array_equal(K, 2*A) for K, A in zip(loop_sums, local_laps))
    assert max(edge_faces.values()) <= 4
    resistance = [resistance_comparison(tree, graph, lap)
                  for tree, graph, lap in zip(trees, local_graphs, local_laps)]

    # Exact invariant split: fiber-constant fields give the base chain;
    # zero-sum fields retain all nonconstant one-mark information.
    Q = zero_sum_basis(m)
    rows, cols, vals = [], [], []
    for i in base:
        for a in range(m-1):
            rows.append(i*(m-1)+a)
            cols.append(i*(m-1)+a)
            vals.append(m)
        for j in base[i]:
            block = -Q.T@permutation_matrix(maps[j, i])@Q
            for a in range(m-1):
                for b in range(m-1):
                    if abs(block[a, b]) > 1e-15:
                        rows.append(i*(m-1)+a)
                        cols.append(j*(m-1)+b)
                        vals.append(float(block[a, b]))
    vertical = sparse.csr_matrix((vals, (rows, cols)), shape=(N*(m-1),)*2)
    values, vectors = lowest(vertical)
    v = vectors[:, 0]
    fields = v.reshape(N, m-1)@Q.T
    geometry_form = sum(float(f@A@f) for f, A in zip(fields, local_laps))
    raw_form = float(v@(vertical@v))
    residual = float(np.linalg.norm(vertical@v-values[0]*v))
    # An exact least-squares decomposition on the full finite state space:
    # how much of the slow field is q(current clade), minus its per-tree
    # feature mean? This is a readout, not a closed evolution equation.
    intervals = sorted(set(c for tree in trees for c in features(tree)))
    interval_ids = {c: i for i, c in enumerate(intervals)}
    design = np.zeros((N*(m-1), len(intervals)))
    for i, tree in enumerate(trees):
        for j, c in enumerate(features(tree)):
            design[i*(m-1):(i+1)*(m-1), interval_ids[c]] = Q[j]
    coefficients = np.linalg.lstsq(design, vectors[:, :2], rcond=None)[0]
    residual_fields = vectors[:, :2]-design@coefficients
    interval_explained = 1-np.sum(residual_fields**2, axis=0)
    base_lap = nx.laplacian_matrix(base, nodelist=range(N)).astype(float)
    base_values, _ = lowest(base_lap)
    min_local_gap = min(float(np.linalg.eigvalsh(A)[1]) for A in local_laps)
    degrees = [d for g in local_graphs for _, d in g.degree()]
    return {'leaves': n, 'base_states': N, 'feature_count': m,
            'pentagon_faces': len(faces), 'all_loop_sums_equal_twice_spatial_laplacian': True,
            'max_pentagons_per_raw_edge': max(edge_faces.values()),
            'feature_graph_degree_range': [min(degrees), max(degrees)],
            'spatial_gap_range': [min_local_gap, max(float(np.linalg.eigvalsh(A)[1]) for A in local_laps)],
            'max_resistance_formula_error': max(r[0] for r in resistance),
            'resistance_over_feature_graph_distance_range': [min(r[1] for r in resistance), max(r[2] for r in resistance)],
            'base_rewrite_gap': float(base_values[1]),
            'raw_zero_sum_sector_lowest_eigenvalues': values.tolist(),
            'lowest_zero_sum_mode_raw_form': raw_form,
            'lowest_zero_sum_mode_spatial_form': geometry_form,
            'spatial_to_raw_form_ratio': geometry_form/raw_form,
            'universal_spatial_to_raw_form_upper_bound': 4*(3+math.sqrt(5)),
            'size_specific_spatial_to_raw_form_upper_bound': max(edge_faces.values())*(3+math.sqrt(5)),
            'zero_sum_gap_lower_bound_from_loops': min_local_gap/(max(edge_faces.values())*(3+math.sqrt(5))),
            'slow_pair_variance_explained_by_centered_clade_readout': interval_explained.tolist(),
            'clade_readout_intervals': intervals,
            'clade_readout_coefficients_for_slow_pair': coefficients.tolist(),
            'lowest_mode_eigen_residual': residual,
            'raw_loop_witness': witness}


if __name__ == '__main__':
    result = {'scope': 'Pentagon holonomy defect equals spatial line-graph Dirichlet form; '
                       'raw rate-one marked-cover modes calculated separately. No new dynamics.',
              'census': []}
    for n in range(4, 9):
        row = census(n)
        result['census'].append(row)
        Path('data/rewrite-holonomy-locality.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({k: row[k] for k in ('leaves', 'base_states', 'pentagon_faces',
                                             'base_rewrite_gap', 'raw_zero_sum_sector_lowest_eigenvalues',
                                             'spatial_to_raw_form_ratio',
                                             'slow_pair_variance_explained_by_centered_clade_readout')}), flush=True)
