#!/usr/bin/env python3
"""Finite relational reassociation experiment: derive, do not attach, fibers.

States are rooted ordered binary trees modulo internal vertex renaming.
Only the two local reassociation directions generate the state graph.
No connection, group, path weight, or dynamics from the fixed-mesh gauge
model is imported. The boundary observer and optional rate-one clocks
are explicit choices in the accompanying mathematical note.
"""
import itertools
import json
import math
from collections import Counter, deque
from functools import lru_cache
from fractions import Fraction
from pathlib import Path

import networkx as nx


def show(t):
    return str(t) if not isinstance(t, tuple) else '('+show(t[0])+','+show(t[1])+')'


def leaves(t):
    return (t,) if not isinstance(t, tuple) else leaves(t[0])+leaves(t[1])


def rotations(t, path=()):
    if not isinstance(t, tuple):
        return
    left, right = t
    if isinstance(left, tuple):
        a, b = left
        yield (a, (b, right)), path, 'left'
    if isinstance(right, tuple):
        b, c = right
        yield ((left, b), c), path, 'right'
    for target, address, direction in rotations(left, path+(0,)):
        yield (target, right), address, direction
    for target, address, direction in rotations(right, path+(1,)):
        yield (left, target), address, direction


@lru_cache(None)
def explore(n):
    seed = 0
    for leaf in range(1, n):
        seed = (seed, leaf)
    states, index, events = [seed], {seed: 0}, []
    for t in states:
        for target, address, direction in rotations(t):
            if target not in index:
                index[target] = len(states)
                states.append(target)
            events.append((index[t], index[target], address, direction))
    graph = nx.Graph()
    graph.add_nodes_from(range(len(states)))
    graph.add_edges_from((i, j) for i, j, _, _ in events)
    expected = math.comb(2*n-2, n-1)//n
    assert len(states) == expected
    assert all(degree == n-2 for _, degree in graph.degree())
    assert len(events) == 2*graph.number_of_edges()
    automorphisms = [tuple(mapping[i] for i in range(len(states)))
                     for mapping in nx.algorithms.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter()]
    return states, index, events, graph, automorphisms


def clades(t):
    if not isinstance(t, tuple):
        return frozenset()
    return clades(t[0]) | clades(t[1]) | {leaves(t)}


def collapse(t, interval):
    if leaves(t) == interval:
        return '*'
    if not isinstance(t, tuple):
        return t
    return collapse(t[0], interval), collapse(t[1], interval)


def refine(t, i):
    if not isinstance(t, tuple):
        return (i, i+1) if t == i else t+(t > i)
    return refine(t[0], i), refine(t[1], i)


def compose(a, b):
    return tuple(a[j] for j in b)


def permutation_order(a):
    visited, order = set(), 1
    for start in range(len(a)):
        if start in visited:
            continue
        cursor, count = start, 0
        while cursor not in visited:
            visited.add(cursor)
            cursor, count = a[cursor], count+1
        order = math.lcm(order, count)
    return order


def census(n):
    states, index, events, graph, automorphisms = explore(n)
    cherry_sets = [{i for i, t in enumerate(states) if (j, j+1) in clades(t)}
                   for j in range(n-1)]
    subgroup = [a for a in automorphisms if all({a[i] for i in subset} == subset for subset in cherry_sets)]
    dihedral = None
    if n >= 4:
        identity = tuple(range(len(states)))
        for r in automorphisms:
            if permutation_order(r) != n+1:
                continue
            inverse = tuple(r.index(i) for i in range(len(r)))
            for s in automorphisms:
                if permutation_order(s) == 2 and compose(s, compose(r, s)) == inverse:
                    generated, todo = {identity}, deque([identity])
                    while todo:
                        a = todo.popleft()
                        for generator in (r, s):
                            b = compose(generator, a)
                            if b not in generated:
                                generated.add(b)
                                todo.append(b)
                    if len(generated) == len(automorphisms) == 2*(n+1):
                        dihedral = {'rotation': r, 'reflection': s,
                                    'rotation_order': n+1, 'group_order': len(generated)}
                        break
            if dihedral:
                break
        assert dihedral is not None
    remaining, orbits = set(range(len(states))), []
    while remaining:
        i = min(remaining)
        orbit = sorted({a[i] for a in automorphisms})
        orbits.append(orbit)
        remaining.difference_update(orbit)
    representation = None
    if n in (4, 6):
        p, N = n+1, len(states)
        r, s = dihedral['rotation'], dihedral['reflection']
        power, traces = tuple(range(N)), []
        for _ in range(p):
            traces.append(sum(i == j for i, j in enumerate(power)))
            power = compose(r, power)
        reflection_fixed = sum(i == j for i, j in enumerate(s))
        assert all(trace == 0 for trace in traces[1:])
        representation = {'prime_rotation_order': p, 'rotation_fixed_counts': traces,
                          'reflection_fixed_count': reflection_fixed,
                          'trivial_multiplicity': (N+p*reflection_fixed)//(2*p),
                          'sign_multiplicity': (N-p*reflection_fixed)//(2*p),
                          'each_two_dimensional_irrep_multiplicity': N//p,
                          'number_of_two_dimensional_irreps': (p-1)//2}
    return {'leaves': n, 'state_count': len(states), 'edge_count': graph.number_of_edges(),
            'degree': n-2, 'automorphism_count': len(automorphisms),
            'boundary_cherry_predicate_preserving_automorphisms': len(subgroup),
            'dihedral_generators': dihedral,
            'automorphism_orbits': orbits, 'permutation_representation': representation,
            'states': [show(t) for t in states],
            'directed_events': [{'source': i, 'target': j, 'address': address, 'direction': direction}
                                for i, j, address, direction in events]}


def refinement_census(n):
    previous, _, _, _, previous_aut = explore(n-1)
    _, index, _, _, current_aut = explore(n)
    maps = [[index[refine(t, i)] for t in previous] for i in range(n-1)]
    pairs = [(a, b) for a in previous_aut for b in current_aut
             if all(b[mapping[j]] == mapping[a[j]] for mapping in maps for j in range(len(previous)))]
    return {'source_leaf_count': n-1, 'target_leaf_count': n,
            'boundary_indexed_refinement_maps': maps,
            'compatible_automorphism_pairs': len(pairs)}


def protected_patch(n):
    interval = (0, 1, 2, 3)
    states, _, _, graph, _ = explore(n)
    domain = {i for i, t in enumerate(states) if interval in clades(t)}
    fibers = {}
    for i in sorted(domain):
        fibers.setdefault(show(collapse(states[i], interval)), []).append(i)
    cross, exits = [], []
    for i in sorted(domain):
        for j in graph[i]:
            if j not in domain:
                exits.append((i, j))
            elif show(collapse(states[i], interval)) != show(collapse(states[j], interval)) and i < j:
                cross.append((i, j))
    assert len(fibers) == math.comb(2*n-8, n-4)//(n-3)
    assert all(len(f) == 5 for f in fibers.values())
    assert all(nx.is_isomorphic(graph.subgraph(f), nx.cycle_graph(5)) for f in fibers.values())
    assert len(cross) == 5*len(fibers)*(n-5)//2
    assert Counter(i for i, _ in exits) == Counter({i: 1 for i in domain})
    base = nx.Graph()
    base.add_nodes_from(fibers)
    base.add_edges_from((show(collapse(states[i], interval)), show(collapse(states[j], interval)))
                        for i, j in cross)
    def inside(t):
        if leaves(t) == interval:
            return t
        return next(inside(child) for child in t if interval in clades(child))
    loops = []
    for cycle in nx.cycle_basis(base):
        paths = []
        for start in fibers[cycle[0]]:
            path = [start]
            for context in cycle[1:]+[cycle[0]]:
                candidates = [j for j in graph[path[-1]] if j in fibers[context]
                              and inside(states[j]) == inside(states[start])]
                assert len(candidates) == 1
                path.append(candidates[0])
            assert path[-1] == start
            paths.append(path)
        loops.append({'coarse_cycle': cycle, 'all_fiber_lifts': paths})
    a, b = Fraction(1), Fraction(3, 2)
    for _ in range(1, 5):
        a, b = b, 3*b-a
    return {'leaves': n, 'observed_interval': interval, 'raw_state_count': len(states),
            'raw_states': [show(t) for t in states],
            'domain_state_count': len(domain), 'coarse_fibers': fibers,
            'coarse_event_lifts': cross, 'domain_exit_events': exits,
            'domain_edges': sorted(tuple(sorted(edge)) for edge in graph.subgraph(domain).edges()),
            'induced_domain_edges': graph.subgraph(domain).number_of_edges(),
            'coarse_loop_transport': loops,
            'exit_rate_per_state_under_rate_one_matches': 1,
            'expected_internal_rewrites_before_first_exit': 2,
            'full_internal_winding_before_first_exit_probability': str(1/b)}


def crossing_observer():
    inside, _, _, graph, automorphisms = explore(4)
    output = []
    for subtree in inside:
        a, b = subtree
        source, target = (subtree, 4), (a, (b, 4))
        old_interval, new_interval = (0, 1, 2, 3), leaves((b, 4))
        output.append({'source': show(source), 'target': show(target),
                       'old_observer': show(collapse(source, old_interval)),
                       'new_observer': show(collapse(target, new_interval)),
                       'new_interval': new_interval, 'new_patch_size': len(new_interval)})
    bins = Counter((tuple(row['new_interval']), row['new_observer']) for row in output)
    targets = [{'interval': interval, 'coarse_tree': context, 'reached_states': count,
                'whole_target_fiber_size': math.comb(2*len(interval)-2, len(interval)-1)//len(interval)}
               for (interval, context), count in bins.items()]
    assert len(bins) == 4
    labels = [(tuple(row['new_interval']), row['new_observer']) for row in output]
    context_symmetries = [a for a in automorphisms if all(labels[a[i]] == labels[i] for i in range(5))]
    partitions = [[list(range(5))]]
    while True:
        current, groups = partitions[-1], {}
        for i in range(5):
            signature = (labels[i], tuple(sum(j in block for j in graph[i]) for block in current))
            groups.setdefault(signature, []).append(i)
        refined = list(groups.values())
        if {tuple(block) for block in refined} == {tuple(block) for block in current}:
            break
        partitions.append(refined)
    # Exact inverse of I+L: integrated unit-rate killed rotation dynamics.
    augmented = [[Fraction((3 if i == j else -1 if graph.has_edge(i, j) else 0))
                  for j in range(5)] + [Fraction(i == j) for j in range(5)]
                 for i in range(5)]
    for i in range(5):
        pivot = augmented[i][i]
        augmented[i] = [x/pivot for x in augmented[i]]
        for j in range(5):
            if j != i:
                scale = augmented[j][i]
                augmented[j] = [x-scale*y for x, y in zip(augmented[j], augmented[i])]
    green = [row[5:] for row in augmented]
    outcome_labels = list(bins)
    exit_law = [[sum(green[i][j] for j in range(5) if labels[j] == outcome)
                 for outcome in outcome_labels] for i in range(5)]
    assert all(sum(row) == 1 for row in exit_law)
    assert len({tuple(row) for row in exit_law}) == 5
    max_tv = max(sum(abs(a-b) for a, b in zip(x, y))/2
                 for x, y in itertools.combinations(exit_law, 2))
    return {'source_fiber_size': 5, 'coarse_target_count': len(bins),
            'events': output, 'target_fibers': targets,
            'context_preserving_automorphism_count': len(context_symmetries),
            'predictive_partition_refinement': partitions,
            'first_exit_outcome_probabilities': [[str(x) for x in row] for row in exit_law],
            'first_exit_green_matrix': [[str(x) for x in row] for row in green],
            'max_first_exit_total_variation': str(max_tv)}


def raw_encode(t):
    edges, serial = [], [0]
    def visit(subtree):
        if not isinstance(subtree, tuple):
            return 'l'+str(subtree)
        name = 'v'+str(serial[0])
        serial[0] += 1
        left, right = visit(subtree[0]), visit(subtree[1])
        edges.append((name, left, right))
        return name
    return visit(t), edges, serial[0]


def raw_decode(root, edges):
    children = {u: (a, b) for u, a, b in edges}
    def visit(node):
        if node not in children:
            return int(node[1:])
        a, b = children[node]
        return visit(a), visit(b)
    return visit(root)


def raw_history(path):
    root, edges, serial = raw_encode(path[0])
    live = {i: edge for i, edge in enumerate(edges)}
    producer = {i: None for i in live}
    next_edge = len(live)
    recorded, causal = [], []
    for step, desired in enumerate(path[1:]):
        match = None
        for outer_id, (u, left, right) in list(live.items()):
            for inner_id, (v, a, b) in list(live.items()):
                fresh = 'v'+str(serial)
                if v == left:
                    produced = [(u, a, fresh), (fresh, b, right)]
                    direction = 'left'
                elif v == right:
                    produced = [(u, fresh, b), (fresh, left, a)]
                    direction = 'right'
                else:
                    continue
                remaining = [edge for i, edge in live.items() if i not in (outer_id, inner_id)]
                if raw_decode(root, remaining+produced) == desired:
                    assert match is None
                    match = outer_id, inner_id, produced, direction
        assert match is not None
        outer_id, inner_id, produced, direction = match
        consumed = [(i, live.pop(i)) for i in (outer_id, inner_id)]
        for i, _ in consumed:
            if producer[i] is not None:
                causal.append((producer[i], step))
        created = []
        for edge in produced:
            live[next_edge], producer[next_edge] = edge, step
            created.append((next_edge, edge))
            next_edge += 1
        recorded.append({'step': step, 'direction': direction, 'consumed': consumed,
                         'produced': created, 'canonical_target': show(desired)})
        serial += 1
    return {'root': root, 'initial_relationships': list(enumerate(edges)),
            'final_relationships': sorted(live.items()),
            'initial': show(path[0]), 'final': show(path[-1]), 'event_count': len(recorded),
            'events': recorded, 'producer_consumer_causal_edges': sorted(set(causal))}


def pentagon_histories():
    a, b, c, d = range(4)
    start, end = (((a, b), c), d), (a, (b, (c, d)))
    short = [start, ((a, b), (c, d)), end]
    long = [start, ((a, (b, c)), d), (a, ((b, c), d)), end]
    return {'two_event_history': raw_history(short), 'three_event_history': raw_history(long)}


if __name__ == '__main__':
    result = {'scope': 'Chosen ternary-relation tree reassociation, boundary observer explicit; '
                       'no supplied fiber graph or gauge group and no change to original gauge dynamics',
              'fiber_census': [census(n) for n in range(3, 7)],
              'refinement_naturality': [refinement_census(n) for n in range(3, 7)],
              'protected_patches': [protected_patch(n) for n in (6, 7)],
              'crossing_observer': crossing_observer(),
              'pentagon_histories': pentagon_histories()}
    Path('data/rewrite-derived-tree-fibers.json').write_text(json.dumps(result, indent=2)+'\n')
    for row in result['fiber_census']:
        print(json.dumps({k: row[k] for k in ('leaves', 'state_count', 'edge_count',
                                            'automorphism_count', 'boundary_cherry_predicate_preserving_automorphisms')}))
    print(json.dumps({'refinement_compatible_pair_counts': [r['compatible_automorphism_pairs']
                                                          for r in result['refinement_naturality']],
                      'boundary_crossing_target_fibers': result['crossing_observer']['target_fibers'],
                      'protected_patch_exit_counts': [len(row['domain_exit_events'])
                                                       for row in result['protected_patches']]}))
