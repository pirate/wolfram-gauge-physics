#!/usr/bin/env python3
"""Count sections and decorated lifts on actual finite total bundle graphs.

These are geometric observables. Neither count is installed as a
probability law or a replacement for the existing gauge dynamics.
"""
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np


def coefficient_power(kernel, length):
    values = Counter({0: 1})
    for _ in range(length):
        following = Counter()
        for x, count in values.items():
            for dx, ways in kernel.items():
                following[x+dx] += count*ways
        values = following
    return values


def kernels(radius):
    # A segment has exactly one horizontal crossing and j vertical steps.
    # The crossing has j+1 possible positions in the microscopic walk.
    walks = Counter()
    for j in range(radius+1):
        for d, ways in coefficient_power({-1: 1, 1: 1}, j).items():
            walks[d] += (j+1)*ways
    return {'endpoint_sections': dict.fromkeys(walks, 1), 'decorated_lifts': dict(walks)}


def theta_graph(p, lengths, delta):
    paths, transports, next_vertex = [], {}, 2
    for length, transport in zip(lengths, ((1, 0), (-1, 0), (-1, delta))):
        path = [0]+list(range(next_vertex, next_vertex+length-1))+[1]
        next_vertex += length-1
        for i, (u, v) in enumerate(zip(path, path[1:])):
            transports[u, v] = transport if i == length-1 else (1, 0)
        paths.append(path)
    adjacency = {(v, i): set() for v in range(next_vertex) for i in range(p)}
    def join(a, b):
        adjacency[a].add(b)
        adjacency[b].add(a)
    for v in range(next_vertex):
        for i in range(p):
            join((v, i), (v, (i+1) % p))
    for (u, v), (s, a) in transports.items():
        for i in range(p):
            join((u, i), (v, (s*i+a) % p))
    return paths, transports, adjacency


def edge_walk_matrix(adjacency, u, v, p, radius):
    """Read actual graph edges; retain all paths, not just endpoint images."""
    matrix = np.zeros((p, p), dtype=object)
    for i in range(p):
        paths = Counter({(u, i, 0): 1})
        for length in range(1, radius+2):
            following = Counter()
            for (base, fiber, crossings), count in paths.items():
                for b, j in adjacency[base, fiber]:
                    crossed = int(b != base)
                    if b in (u, v) and crossings+crossed <= 1:
                        following[b, j, crossings+crossed] += count
            paths = following
            for (b, j, crossings), count in paths.items():
                if b == v and crossings == 1:
                    matrix[i, j] += count
    return matrix


def direct_theta(p, lengths, delta, radius):
    paths, transports, adjacency = theta_graph(p, lengths, delta)
    arms = {kind: [] for kind in kernels(radius)}
    for path in paths:
        products = {kind: np.eye(p, dtype=object) for kind in arms}
        for u, v in zip(path, path[1:]):
            walk = edge_walk_matrix(adjacency, u, v, p, radius)
            endpoint = (walk != 0).astype(object)
            for kind, matrix in (('decorated_lifts', walk), ('endpoint_sections', endpoint)):
                products[kind] = products[kind]@matrix
                # A separate convolution expression must give this graph-read matrix.
                expected = np.zeros((p, p), dtype=object)
                s, a = transports[u, v]
                for x in range(p):
                    for dx, ways in kernels(radius)[kind].items():
                        expected[x, (s*x+a+dx) % p] += ways
                assert np.array_equal(matrix, expected)
        for kind in arms:
            arms[kind].append(products[kind])
    counts = {kind: int(np.sum(a*b*c)) for kind, (a, b, c) in arms.items()}
    for kind, kernel in kernels(radius).items():
        coefficient = coefficient_power(kernel, lengths[1]+lengths[2])
        residue = sum(value for shift, value in coefficient.items() if (shift-delta) % p == 0)
        assert counts[kind] == sum(kernel.values())**lengths[0]*residue
    return {'p': p, 'arm_lengths': list(lengths), 'relative_reflection_shift': delta, 'radius': radius,
            'total_vertices': len(adjacency),
            'total_edges': sum(map(len, adjacency.values()))//2,
            'counts_from_graph_paths': counts,
            'individual_reflection_loop_counts': {
                kind: [sum(kernel.values())**(lengths[0]+lengths[i]) for i in (1, 2)]
                for kind, kernel in kernels(radius).items()}}


def distribution(kind, radius, M, p):
    kernel = kernels(radius)[kind]
    coefficient = coefficient_power(kernel, M)
    by_residue = Counter()
    for x, count in coefficient.items():
        by_residue[x % p] += count
    nonzero = sum(by_residue.values())-by_residue[0]
    if not nonzero:
        return {'kind': kind, 'radius': radius, 'M': M, 'p': p,
                'nonzero_rotation_count': 0, 'conditional_distribution_defined': False}
    second_moment = sum(min(a, p-a)**2*n for a, n in by_residue.items())
    unit = Fraction(by_residue[1]+by_residue[p-1], nonzero)
    variance = Fraction(sum(a*a*n for a, n in kernel.items()), sum(kernel.values()))
    return {'kind': kind, 'radius': radius, 'M': M, 'p': p,
            'kernel': sorted(kernel.items()), 'one_edge_variance': str(variance),
            'nonzero_rotation_count': nonzero,
            'conditional_distribution_defined': True,
            'count_weighted_unit_fraction': str(unit),
            'count_weighted_unit_probability': float(unit),
            'uniform_class_unit_probability': 2/(p-1),
            'conditional_distance_second_moment': float(Fraction(second_moment, nonzero)),
            'positive_distance_counts': [[d, int(by_residue[d]+by_residue[p-d])]
                                        for d in range(1, min((p-1)//2, radius*M)+1)],
            'log_count_ratios': [
                {'shift': d, 'negative_log_ratio_to_zero': -math.log(coefficient[d]/coefficient[0]),
                 'quadratic_approximation': d*d/(2*float(variance)*M)}
                for d in sorted({1, max(1, round(math.sqrt(float(variance)*M)))})
                if coefficient[d] > 0]}


if __name__ == '__main__':
    result = {
        'scope': 'Geometric section and path counts on a supplied bundle; '
                 'count-weighted probabilities are an explicitly hypothetical enlarged ensemble, '
                 'not a result of the existing stochastic evolution',
        'upstream_sections': 'https://github.com/WolframInstitute/InfraGaugeTheory/blob/'
                             'edd9bdca46b7838d6b3e940e8ae8cde90b60ef2c/InfraGaugeTheory/Kernel/Sections.wl',
        'direct_graph_counts': [], 'conditional_count_laws': []}
    for radius in (0, 1, 2):
        for delta in (1, 2, 6, 7):
            row = direct_theta(17, (3, 3, 3), delta, radius)
            result['direct_graph_counts'].append(row)
            print(json.dumps(row), flush=True)
    for delta in (1, 2):
        result['direct_graph_counts'].append(direct_theta(17, (2, 3, 4), delta, 1))
    for radius, M, p in ((1, 6, 17), (1, 6, 65537), (1, 20, 65537),
                         (1, 100, 65537), (2, 6, 65537)):
        for kind in kernels(radius):
            row = distribution(kind, radius, M, p)
            result['conditional_count_laws'].append(row)
            print(json.dumps({k: row[k] for k in ('kind', 'radius', 'M', 'p',
                             'count_weighted_unit_fraction', 'count_weighted_unit_probability',
                             'uniform_class_unit_probability', 'conditional_distance_second_moment')}), flush=True)
    Path('data/fiber-section-multiplicity.json').write_text(json.dumps(result, indent=2)+'\n')
