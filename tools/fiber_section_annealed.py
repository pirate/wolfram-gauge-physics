#!/usr/bin/env python3
"""Exact annealed connection-section counts and their full-image restriction.

This is an audit of a hypothetical enlarged ensemble, not a new sampler
or a change to the original finite-gauge dynamics.
"""
import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

from fiber_section_multiplicity import coefficient_power, kernels


def mul(g, h):
    return g[0]*h[0], g[1]+g[0]*h[1]


def inv(g):
    return g[0], -g[0]*g[1]


def based_generators(vertices, edges, links):
    adjacency = [[] for _ in range(vertices)]
    for i, (u, v) in enumerate(edges):
        adjacency[u].append((v, i, False))
        adjacency[v].append((u, i, True))
    transport, queue, tree = {0: (1, 0)}, [0], set()
    for u in queue:
        for v, i, reverse in adjacency[u]:
            if v not in transport:
                g = inv(links[i]) if reverse else links[i]
                transport[v] = mul(g, transport[u])
                queue.append(v)
                tree.add(i)
    assert len(transport) == vertices
    return [mul(inv(transport[v]), mul(links[i], transport[u]))
            for i, (u, v) in enumerate(edges) if i not in tree]


def full_image(generators, p):
    reflections = {a % p for s, a in generators if s == -1}
    return bool(reflections) and (len(reflections) > 1 or
                                  any(s == 1 and a % p for s, a in generators))


def zero_probability(kernel, length, p):
    coefficients = coefficient_power(kernel, length)
    return Fraction(sum(n for a, n in coefficients.items() if a % p == 0),
                    sum(kernel.values())**length)


def relative_zero_probability(kernel, loop_lengths, separation, p):
    loops = coefficient_power(kernel, sum(loop_lengths))
    connector = coefficient_power(kernel, separation)
    count = sum(n*m for a, n in loops.items() for b, m in connector.items() if (a+2*b) % p == 0)
    return Fraction(count, sum(kernel.values())**(sum(loop_lengths)+separation))


def enumerate_graph(name, vertices, edges):
    ps = (5, 17, 257)
    counts = {kind: {p: 0 for p in ps} for kind in kernels(1)}
    choices = tuple(itertools.product((-1, 1), (-1, 0, 1)))
    for assignment in itertools.product(choices, repeat=len(edges)):
        links = [(s, -d) for s, d in assignment]
        loops = based_generators(vertices, edges, links)
        path_weight = 2**sum(d != 0 for _, d in assignment)
        for p in ps:
            if full_image(loops, p):
                counts['endpoint_sections'][p] += 1
                counts['decorated_lifts'][p] += path_weight
    rows = []
    for kind, kernel in kernels(1).items():
        S = sum(kernel.values())
        total = (2*S)**len(edges)
        for p in ps:
            if name == 'theta_222':
                prediction = Fraction(3, 4)*(1-zero_probability(kernel, 4, p))
            else:
                prediction = (3-2*zero_probability(kernel, 3, p)
                              -zero_probability(kernel, 6, p))/4
            actual = Fraction(counts[kind][p], total)
            assert actual == prediction
            assert counts[kind][p] % (2**vertices) == 0
            rows.append({'graph': name, 'vertices': vertices, 'edges': edges,
                         'kind': kind, 'p': p, 'row_sum': S,
                         'unitary_gauge_microscopic_count': total,
                         'all_labeled_joint_count': p**vertices*total,
                         'all_local_gauge_orbits': (total+2**len(edges))//(2**vertices),
                         'full_image_unitary_gauge_count': counts[kind][p],
                         'full_image_local_gauge_orbits': counts[kind][p]//(2**vertices),
                         'full_image_fraction': str(actual),
                         'full_image_probability': float(actual)})
    return rows


def loop_census(kind, kernel, length, p):
    choices = tuple(itertools.product((-1, 1), kernel))
    counts = Counter()
    for assignment in itertools.product(choices, repeat=length):
        h, weight = (1, 0), 1
        for s, d in assignment:
            h = mul((s, -d), h)
            weight *= kernel[d]
        counts[h[0], h[1] % p] += weight
    coefficients = coefficient_power(kernel, length)
    expected = Counter()
    for a, n in coefficients.items():
        for sign in (-1, 1):
            expected[sign, a % p] += 2**(length-1)*n
    assert counts == expected
    theta = 2*math.pi/p
    phi = sum(n*math.cos(theta*d) for d, n in kernel.items())/sum(kernel.values())
    measured = sum(n*math.cos(theta*a) for (s, a), n in counts.items() if s == 1)/sum(counts.values())
    return {'kind': kind, 'length': length, 'p': p, 'signed_shift_histogram':
            [[s, a, n] for (s, a), n in sorted(counts.items())],
            'normalized_character_mean_from_histogram': measured,
            'normalized_character_perimeter_formula': .5*phi**length}


def signed_incidence_census():
    """Independent spin contractions versus raw holonomy on a rank-three base.

    The first three K4 edges form a star tree. Set their signs positive;
    the remaining three signs enumerate H^1(B; Z/2). For every nonzero
    sign class the signed incidence map is injective over an odd field.
    Its image is exactly the residual assignments with a parallel point,
    hence with reflection-only rather than full dihedral holonomy.
    """
    vertices = 4
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    ps = (5, 7, 17)
    raw = {kind: {p: 0 for p in ps} for kind in kernels(1)}
    choices = tuple(itertools.product((-1, 1), (-1, 0, 1)))
    for assignment in itertools.product(choices, repeat=len(edges)):
        loops = based_generators(vertices, edges, [(s, -d) for s, d in assignment])
        for p in ps:
            if full_image(loops, p):
                raw['endpoint_sections'][p] += 1
                raw['decorated_lifts'][p] += 2**sum(d != 0 for _, d in assignment)
    rows = []
    for p in ps:
        coordinates = np.indices((p,)*vertices, dtype=np.int64)
        for kind, kernel in kernels(1).items():
            lookup = np.zeros(p, dtype=np.int64)
            for displacement, weight in kernel.items():
                lookup[displacement % p] += weight
            S = sum(kernel.values())
            sectors = []
            for chord_signs in itertools.product((-1, 1), repeat=3):
                if chord_signs == (1, 1, 1):
                    continue
                signs = (1, 1, 1) + chord_signs
                weights = np.ones((p,)*vertices, dtype=np.int64)
                for (u, v), sign in zip(edges, signs):
                    weights *= lookup[(coordinates[v]-sign*coordinates[u]) % p]
                Z = int(weights.sum())
                sectors.append({'chord_signs': chord_signs,
                                'signed_incidence_image_weight': Z,
                                'full_image_residual_weight': S**len(edges)-Z})
            prediction = Fraction(sum(row['full_image_residual_weight'] for row in sectors),
                                  8*S**len(edges))
            observed = Fraction(raw[kind][p], (2*S)**len(edges))
            assert prediction == observed
            rows.append({'graph': 'K4', 'vertices': vertices, 'edges': edges,
                         'cycle_rank': 3, 'signed_incidence_cokernel_dimension': 2,
                         'kind': kind, 'p': p, 'sign_sectors': sectors,
                         'full_image_fraction': str(prediction),
                         'full_image_unitary_gauge_count': raw[kind][p],
                         'full_image_local_gauge_orbits': raw[kind][p]//2**vertices})
    return rows


if __name__ == '__main__':
    graphs = [('theta_222', 5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
              ('two_triangles_shared_vertex', 5, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)])]
    result = {'scope': 'All-connections joint section/lift ensemble on fixed labeled bases; '
                       'full-image conditioning shown separately; original charge sector not imposed',
              'graph_counts': [], 'loop_counts': [], 'separated_reflection_loops': [],
              'signed_incidence_counts': signed_incidence_census()}
    for args in graphs:
        result['graph_counts'].extend(enumerate_graph(*args))
    for kind, kernel in kernels(1).items():
        result['loop_counts'].append(loop_census(kind, kernel, 4, 17))
        for R in (0, 1, 2, 4, 8):
            zero = relative_zero_probability(kernel, (3, 3), R, 257)
            full = (3-2*zero_probability(kernel, 3, 257)-zero)/4
            result['separated_reflection_loops'].append({
                'kind': kind, 'loop_lengths': [3, 3], 'connector_length': R, 'p': 257,
                'relative_zero_fraction_conditioned_on_reflections': str(zero),
                'full_image_fraction': str(full), 'full_image_probability': float(full)})
    Path('data/fiber-section-annealed.json').write_text(json.dumps(result, indent=2)+'\n')
    for row in result['graph_counts']:
        if row['p'] == 17:
            print(json.dumps({k: row[k] for k in ('graph', 'kind', 'all_local_gauge_orbits',
                                                 'full_image_local_gauge_orbits', 'full_image_fraction')}), flush=True)
    for row in result['signed_incidence_counts']:
        if row['p'] == 17:
            print(json.dumps({k: row[k] for k in ('graph', 'kind', 'cycle_rank',
                                                 'full_image_local_gauge_orbits', 'full_image_fraction')}), flush=True)
