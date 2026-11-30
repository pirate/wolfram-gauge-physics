#!/usr/bin/env python3
"""Exact geometric response to raw reassociation events.

Unweighted graph Laplacians and harmonic boundary responses are observers,
not replacement laws, energies, or physical electromagnetic fields.
All changes below are obtained from the existing relational rewrite.
"""
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import networkx as nx
import numpy as np

from rewrite_derived_tree_fibers import clades, explore, leaves, rotations, show
from rewrite_lineage_holonomy import short_cycles


def inverse(matrix):
    n = len(matrix)
    rows = [[Fraction(value) for value in row]+[Fraction(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    for k in range(n):
        pivot = next(i for i in range(k, n) if rows[i][k])
        rows[k], rows[pivot] = rows[pivot], rows[k]
        scale = rows[k][k]
        rows[k] = [x/scale for x in rows[k]]
        for i in range(n):
            if i != k:
                scale = rows[i][k]
                rows[i] = [x-scale*y for x, y in zip(rows[i], rows[k])]
    return np.array([row[n:] for row in rows], dtype=object)


def encode(tree):
    n = len(leaves(tree))
    nodes = tuple((i,) for i in range(n))+tuple(sorted(clades(tree)))
    index = {node: i for i, node in enumerate(nodes)}
    graph = nx.Graph()
    graph.add_nodes_from(range(len(nodes)))
    children = {}
    def visit(t):
        if not isinstance(t, tuple):
            return
        parent = leaves(t)
        children[parent] = (leaves(t[0]), leaves(t[1]))
        for child in t:
            graph.add_edge(index[parent], index[leaves(child)])
            visit(child)
    visit(tree)
    adjacency = nx.to_numpy_array(graph, nodelist=range(len(nodes)), dtype=np.int64)
    laplacian = np.diag(adjacency.sum(axis=1))-adjacency
    internal = adjacency[n:, n:]
    internal_laplacian = np.diag(internal.sum(axis=1))-internal
    inv_internal = inverse(laplacian[n:, n:].tolist())
    harmonic = np.zeros((len(nodes), n), dtype=object)
    harmonic[:n] = np.eye(n, dtype=np.int64)
    harmonic[n:] = -inv_internal@laplacian[n:, :n]
    response = laplacian[:n, :n]+laplacian[:n, n:]@harmonic[n:]
    distances = dict(nx.all_pairs_shortest_path_length(graph))
    boundary_distances = np.array([[distances[i][j] for j in range(n)] for i in range(n)])
    return {'nodes': nodes, 'index': index, 'children': children,
            'laplacian': laplacian, 'internal_laplacian': internal_laplacian,
            'inverse_internal': inv_internal, 'harmonic': harmonic,
            'response': response, 'boundary_distances': boundary_distances}


def mapping(before, after):
    removed = set(before['nodes'])-set(after['nodes'])
    created = set(after['nodes'])-set(before['nodes'])
    assert len(removed) == len(created) == 1
    old, new = next(iter(removed)), next(iter(created))
    return np.array([after['index'][new if node == old else node] for node in before['nodes']])


def event_data(tree, address, direction, encoded):
    patch = tree
    for port in address:
        patch = patch[port]
    if direction == 'left':
        (a, b), c = patch
        removed = leaves(patch[0])
        sign = -1
    else:
        a, (b, c) = patch
        removed = leaves(patch[1])
        sign = 1
    x, y = encoded['index'][leaves(patch)], encoded['index'][removed]
    aa, cc = encoded['index'][leaves(a)], encoded['index'][leaves(c)]
    v, w = np.zeros(len(encoded['nodes']), dtype=np.int64), np.zeros(len(encoded['nodes']), dtype=np.int64)
    v[x], v[y], w[aa], w[cc] = 1, -1, 1, -1
    n = len(leaves(tree))
    f, g = np.zeros(n, dtype=np.int64), np.zeros(n, dtype=np.int64)
    for leaf in leaves(a):
        f[leaf] = 1
    for leaf in leaves(c):
        f[leaf] = -1
    for leaf in leaves(b):
        g[leaf] = 1
    outside = set(leaves(tree))-set(leaves(patch))
    for leaf in outside:
        g[leaf] = -1
    return {'v': v, 'w': w, 'sign': sign, 'f': f, 'g': g,
            'branch_leaf_counts': [len(leaves(a)), len(leaves(b)), len(leaves(c)), len(outside)],
            'internal_branch_count': int(isinstance(a, tuple))+int(isinstance(c, tuple))}


def rational_rows(matrix):
    return [[str(x) for x in row] for row in matrix]


def census(n):
    trees, index, _, graph, _ = explore(n)
    data = [encode(t) for t in trees]
    full_norms, inside_norms, changed_pairs = Counter(), Counter(), Counter()
    event_maps, event_defects = {}, {}
    witnesses, response_signatures = {}, set()
    for item in data:
        response_signatures.add(tuple(item['response'].flat))
    for i, tree in enumerate(trees):
        source = data[i]
        for target, address, direction in rotations(tree):
            j = index[target]
            dest = data[j]
            p = mapping(source, dest)
            event_maps[i, j] = p
            defect = dest['laplacian'][np.ix_(p, p)]-source['laplacian']
            event_defects[i, j] = defect
            e = event_data(tree, address, direction, source)
            v, w, sign = e['v'], e['w'], e['sign']
            predicted = sign*(np.outer(v, w)+np.outer(w, v))
            assert np.array_equal(defect, predicted)
            assert np.array_equal(defect@defect@defect, 4*defect)
            norm = int(np.sum(defect*defect))
            assert norm == 8
            full_norms[norm] += 1
            internal_map = p[n:]-n
            inside_defect = dest['internal_laplacian'][np.ix_(internal_map, internal_map)]-source['internal_laplacian']
            inside_norm = int(np.sum(inside_defect*inside_defect))
            assert inside_norm == (0, 6, 8)[e['internal_branch_count']]
            inside_norms[inside_norm] += 1
            distance_change = dest['boundary_distances']-source['boundary_distances']
            expected_distance = -sign*(np.outer(e['f'], e['g'])+np.outer(e['g'], e['f']))
            assert np.array_equal(distance_change, expected_distance)
            count = int(np.count_nonzero(distance_change)//2)
            a, b, c, d = e['branch_leaf_counts']
            assert count == (a+c)*(b+d)
            changed_pairs[count] += 1
            # Exact two-channel Schur update, in the source lineage coordinates.
            U = np.column_stack((v, w))
            C = np.array([[0, sign], [sign, 0]], dtype=object)
            middle = inverse((C+U[n:].T@source['inverse_internal']@U[n:]).tolist())
            R = U.T@source['harmonic']
            predicted_response = R.T@middle@R
            actual_response = dest['response']-source['response']
            assert np.array_equal(actual_response, predicted_response)
            assert any(actual_response[r, r]*actual_response[s, s]-actual_response[r, s]**2
                       for r, s in itertools.combinations(range(n), 2))
            assert all(sum(row) == 0 for row in actual_response)
            if not witnesses or count > witnesses['largest_boundary_change']['changed_leaf_pairs']:
                witnesses['largest_boundary_change'] = {
                    'source': show(tree), 'target': show(target), 'address': address, 'direction': direction,
                    'branch_leaf_counts': e['branch_leaf_counts'], 'changed_leaf_pairs': count,
                    'source_nodes': source['nodes'], 'event_transport': p.tolist(),
                    'laplacian_defect': defect.tolist(),
                    'boundary_distance_change': distance_change.tolist(),
                    'boundary_response_before': rational_rows(source['response']),
                    'boundary_response_after': rational_rows(dest['response']),
                    'boundary_response_change': rational_rows(actual_response),
                    'two_channel_boundary_map': rational_rows(R), 'two_channel_middle': rational_rows(middle)}
    loop_witnesses = {}
    for length in (4, 5):
        first = next(short_cycles(graph, length), None)
        if first is None:
            continue
        path = first+[first[0]]
        current = np.arange(2*n-1)
        accumulated = np.zeros((2*n-1, 2*n-1), dtype=np.int64)
        boundary_sum = np.zeros((n, n), dtype=object)
        for i, j in zip(path, path[1:]):
            accumulated += event_defects[i, j][np.ix_(current, current)]
            boundary_sum += data[j]['response']-data[i]['response']
            current = event_maps[i, j][current]
        start = data[path[0]]
        assert np.array_equal(accumulated, start['laplacian'][np.ix_(current, current)]-start['laplacian'])
        assert np.all(boundary_sum == 0)
        loop_witnesses[length] = {'states': [show(trees[i]) for i in path],
                                  'transported_bulk_defect_squared_norm': int(np.sum(accumulated*accumulated)),
                                  'boundary_response_sum_zero': True,
                                  'total_raw_node_transport': current.tolist()}
    assert max(changed_pairs) == n*n//4
    return {'leaves': n, 'states': len(trees), 'directed_events': sum(full_norms.values()),
            'full_laplacian_defect_squared_norm_counts': dict(full_norms),
            'internal_only_defect_squared_norm_counts': dict(inside_norms),
            'changed_boundary_pair_counts': dict(sorted(changed_pairs.items())),
            'distinct_exact_boundary_responses': len(response_signatures),
            'every_boundary_response_change_has_rank_two': True,
            'witnesses': witnesses, 'loop_witnesses': loop_witnesses}


if __name__ == '__main__':
    result = {'scope': 'Unweighted raw tree geometry and a static harmonic diagnostic; '
                       'no physical probe dynamics or gauge energy added',
              'census': []}
    for n in range(3, 8):
        row = census(n)
        result['census'].append(row)
        print(json.dumps({k: row[k] for k in ('leaves', 'states', 'directed_events',
                                             'internal_only_defect_squared_norm_counts',
                                             'distinct_exact_boundary_responses', 'loop_witnesses')}), flush=True)
    Path('data/rewrite-geometry-response.json').write_text(json.dumps(result, indent=2)+'\n')
