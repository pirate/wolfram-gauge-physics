#!/usr/bin/env python3
"""Canonical feature transport, history holonomy, and marked-clade statistics.

The marker is an observer annotation, not a new input to the rewrite rule.
Every event keeps common clades and maps its unique removed clade to its
unique produced clade. Statistics below use declared rate-one clocks.
"""
import itertools
import json
import math
from collections import Counter, deque
from fractions import Fraction
from pathlib import Path

import networkx as nx

from rewrite_derived_tree_fibers import clades, compose, explore, leaves, show


def catalan(j):
    return math.comb(2*j, j)//(j+1)


def features(tree):
    return tuple(sorted(clades(tree)-{leaves(tree)}))


def transport(source, target):
    before, after = features(source), features(target)
    removed, created = set(before)-set(after), set(after)-set(before)
    assert len(removed) == len(created) == 1
    old, new = next(iter(removed)), next(iter(created))
    return tuple(after.index(new if c == old else c) for c in before)


def inverse(permutation):
    return tuple(permutation.index(i) for i in range(len(permutation)))


def group_closure(generators, m):
    identity = tuple(range(m))
    group, todo = {identity}, deque([identity])
    while todo:
        a = todo.popleft()
        for g in generators:
            b = compose(g, a)
            if b not in group:
                group.add(b)
                todo.append(b)
    return group


def short_cycles(graph, length):
    for start in graph:
        def extend(path):
            if len(path) == length:
                if graph.has_edge(path[-1], start) and path[1] < path[-1]:
                    yield path
                return
            for neighbor in graph[path[-1]]:
                if neighbor > start and neighbor not in path:
                    yield from extend(path+[neighbor])
        yield from extend([start])


def size_counts(n):
    return {k: (n-k+1)*catalan(k-1)*catalan(n-k) for k in range(2, n)}


def replacement_count(n, k, ell):
    # ((A B) C) <-> (A (B C)); old size i+j=k, new size j+c=ell.
    result = 0
    for j in range(1, min(k, ell)):
        i, c = k-j, ell-j
        total = i+j+c
        if total <= n:
            result += 2*(n-total+1)*catalan(n-total)*catalan(i-1)*catalan(j-1)*catalan(c-1)
    return result


def limiting_replacement_rate(k, ell):
    return sum((Fraction(2*catalan(k-j-1)*catalan(j-1)*catalan(ell-j-1),
                         catalan(k-1)*4**(ell-j))
                for j in range(1, min(k, ell))), Fraction())


def graph_census(n):
    trees, _, _, graph, _ = explore(n)
    m = n-2
    identity = tuple(range(m))
    maps = {(i, j): transport(trees[i], trees[j]) for i in graph for j in graph[i]}
    frames, parents, queue = {0: identity}, {0: None}, [0]
    for i in queue:
        for j in graph[i]:
            if j not in frames:
                frames[j], parents[j] = compose(maps[i, j], frames[i]), i
                queue.append(j)
    holonomies = {compose(inverse(frames[j]), compose(maps[i, j], frames[i]))
                  for i, j in graph.edges()}
    group = group_closure(holonomies, m)
    assert len(group) == math.factorial(m)
    local_cycles = {}
    for length in (4, 5):
        counts, witness = Counter(), None
        for cycle in short_cycles(graph, length):
            h, path = identity, cycle+[cycle[0]]
            for i, j in zip(path, path[1:]):
                h = compose(maps[i, j], h)
            moved = sum(i != j for i, j in enumerate(h))
            counts[moved] += 1
            assert moved == (0 if length == 4 else 2)
            if witness is None:
                witness = {'state_ids': path, 'states': [show(trees[i]) for i in path],
                           'initial_features': features(trees[path[0]]), 'holonomy': h,
                           'feature_lists': [features(trees[i]) for i in path],
                           'event_transport_permutations': [maps[i, j] for i, j in zip(path, path[1:])]}
        local_cycles[length] = {'count_by_moved_features': dict(counts), 'first_witness': witness}
    marked = nx.Graph()
    marked.add_nodes_from((i, k) for i in graph for k in range(m))
    raw_size_counts, flux, drift_witnesses = Counter(), Counter(), {}
    for i, tree in enumerate(trees):
        f = features(tree)
        for k, interval in enumerate(f):
            raw_size_counts[len(interval)] += 1
            changed, target_size = 0, None
            for j in graph[i]:
                ell = maps[i, j][k]
                marked.add_edge((i, k), (j, ell))
                after = features(trees[j])[ell]
                if after != interval:
                    changed += 1
                    target_size = len(after)
                    flux[len(interval), target_size] += 1
            assert changed == 1
            drift = target_size-len(interval)
            drift_witnesses.setdefault((len(interval), drift),
                                       {'tree': show(tree), 'marked_interval': interval,
                                        'instantaneous_size_drift': drift})
    expected = size_counts(n)
    assert dict(raw_size_counts) == expected
    assert nx.is_connected(marked)
    assert all(degree == n-2 for _, degree in marked.degree())
    for k in range(2, n):
        for ell in range(2, n):
            assert flux[k, ell] == replacement_count(n, k, ell)
    nonclosure = None
    for a, b in itertools.combinations(drift_witnesses, 2):
        if a[0] == b[0] and a[1] != b[1]:
            nonclosure = [drift_witnesses[a], drift_witnesses[b]]
            break
    return {'leaves': n, 'base_states': len(trees), 'base_edges': graph.number_of_edges(),
            'feature_fiber_size': m, 'holonomy_group_order': len(group),
            'fundamental_loop_generators': sorted(holonomies),
            'local_cycles': local_cycles,
            'marked_cover_states': marked.number_of_nodes(),
            'marked_cover_edges': marked.number_of_edges(), 'marked_cover_connected': True,
            'marked_size_counts': dict(raw_size_counts),
            'size_replacement_flux_counts': [[k, ell, count] for (k, ell), count in sorted(flux.items())],
            'size_projection_nonclosure_witness': nonclosure}


def scaling(n):
    counts = size_counts(n)
    total = (n-2)*catalan(n-1)
    assert sum(counts.values()) == total
    mean = Fraction(sum(k*count for k, count in counts.items()), total)
    formula = (Fraction(4**(n-1), catalan(n-1))-2*n)/(n-2)
    assert mean == formula
    q4 = {ell: Fraction(replacement_count(n, 4, ell), counts[4]) for ell in range(2, n)}
    assert sum(q4.values()) == 1
    return {'leaves': n, 'stationary_size_four_fraction': str(Fraction(counts[4], total)),
            'stationary_size_four_probability': float(Fraction(counts[4], total)),
            'mean_size': float(mean), 'sqrt_n_asymptotic': math.sqrt(math.pi*n)-2,
            'size_four_replacement': {str(ell): str(q4[ell]) for ell in (2, 3, 4)},
            'size_four_replacement_above_four': str(sum(value for ell, value in q4.items() if ell > 4)),
            'scope': 'Exact stationary conditional snapshot rates; size alone is not a Markov chain'}


if __name__ == '__main__':
    limiting_four = {str(ell): limiting_replacement_rate(4, ell) for ell in (2, 3, 4)}
    limiting_four['above_four'] = 1-sum(limiting_four.values())
    result = {'scope': 'Passive lineage transport over the raw reassociation configuration graph; '
                       'no new gauge dynamics or persistent physical-object claim',
              'finite_census': [graph_census(n) for n in range(4, 8)],
              'stationary_size_scaling': [scaling(n) for n in (8, 16, 64, 256)],
              'infinite_size_four_replacement': {key: str(value) for key, value in limiting_four.items()},
              'infinite_stationary_size_four_probability': str(Fraction(catalan(3), 4**3))}
    Path('data/rewrite-lineage-holonomy.json').write_text(json.dumps(result, indent=2)+'\n')
    for row in result['finite_census']:
        print(json.dumps({k: row[k] for k in ('leaves', 'base_states', 'feature_fiber_size',
                                             'holonomy_group_order', 'marked_cover_states',
                                             'size_projection_nonclosure_witness')}), flush=True)
    for row in result['stationary_size_scaling']:
        print(json.dumps({k: row[k] for k in ('leaves', 'stationary_size_four_probability', 'mean_size')}), flush=True)
