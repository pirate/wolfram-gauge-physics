#!/usr/bin/env python3
"""Exact local reconfiguration of the graph-defined section sets.

This studies a candidate graph of microscopic alternatives, not the
existing gauge evolution and not an assumed probability on histories.
"""
import json
from collections import Counter, defaultdict
from pathlib import Path

from fiber_section_multiplicity import coefficient_power, edge_walk_matrix, theta_graph


def predicted_components(p, lengths, delta, radius):
    """Closed theta-graph classification from integer lifts and tight cycles."""
    L0, L1, L2 = lengths
    M = L1+L2
    kernel = dict.fromkeys(range(-radius, radius+1), 1)
    k0, k1, k2 = [coefficient_power(kernel, L) for L in lengths]
    output = []
    for w in range((delta-radius*M+p-1)//p, (delta+radius*M)//p+1):
        curvature = delta-p*w
        for parity in (0, 1):
            total = sum(a*b*k2[v-curvature]
                        for u, a in k0.items() for v, b in k1.items()
                        if (u-v+p*parity) % 2 == 0)
            if not total:
                continue
            if abs(curvature) < radius*M:
                sizes = [total]
            else:
                sign = 1 if curvature > 0 else -1
                sizes = [count for u, count in k0.items()
                         if (u-sign*radius*L1+p*parity) % 2 == 0]
            assert sum(sizes) == total
            output.append({'label': [w, parity], 'total_sections': total,
                           'component_sizes': sorted(sizes)})
    return output


def sections(p, lengths, delta, radius=1):
    paths, transports, graph = theta_graph(p, lengths, delta)
    matrices = {edge: edge_walk_matrix(graph, *edge, p, radius) != 0 for edge in transports}
    count = 2+sum(length-1 for length in lengths)
    order = paths[0]+[v for path in paths[1:] for v in path[1:-1]]
    assert len(order) == len(set(order)) == count
    adjacent = [[] for _ in range(count)]
    for u, v in transports:
        adjacent[u].append((v, matrices[u, v]))
        adjacent[v].append((u, matrices[u, v].T))
    partial = [-1]*count
    found = []
    def extend(position):
        if position == count:
            found.append(tuple(partial))
            return
        v = order[position]
        constraints = [(u, matrix) for u, matrix in adjacent[v] if partial[u] >= 0]
        choices = range(p)
        if constraints:
            u, matrix = constraints[0]
            choices = [x for x in choices if matrix[x, partial[u]]]
        for x in choices:
            if all(matrix[x, partial[u]] for u, matrix in constraints[1:]):
                partial[v] = x
                extend(position+1)
        partial[v] = -1
    extend(0)
    return paths, transports, found


def cohomology_label(section, paths, transports, p, radius):
    winding = {}
    for (u, v), (s, a) in transports.items():
        mismatch = section[v]-s*section[u]-a
        residual = (mismatch+p//2) % p-p//2
        assert abs(residual) <= radius and (residual-mismatch) % p == 0
        winding[u, v] = (residual-mismatch)//p
    # All tree signs in this theta gauge are positive. Eliminate the
    # cochain on a spanning tree by an integer vertex coboundary.
    h = {0: 0}
    for path in paths:
        tree_path = path if path == paths[0] else path[:-1]
        for u, v in zip(tree_path, tree_path[1:]):
            assert transports[u, v][0] == 1
            h[v] = h[u]+winding[u, v]
    chord = []
    for path in paths[1:]:
        u, v = path[-2:]
        assert transports[u, v][0] == -1
        chord.append(winding[u, v]-h[u]-h[v])
    # The residual integer root coboundary shifts both chords by 2t.
    return chord[1]-chord[0], chord[0] % 2


def analyze(p, lengths, delta, radius=1):
    assert p > 2*radius+1
    paths, transports, configurations = sections(p, lengths, delta, radius)
    states = set(configurations)
    labels = {s: cohomology_label(s, paths, transports, p, radius) for s in states}
    unvisited = states.copy()
    components, edge_count, state_component = [], 0, {}
    degrees = Counter()
    while unvisited:
        initial = min(unvisited)
        unvisited.remove(initial)
        queue = [initial]
        twice_edges = 0
        for state in queue:
            degree = 0
            state_component[state] = len(components)
            for v in range(len(state)):
                for dx in (-1, 1):
                    target = state[:v]+((state[v]+dx) % p,)+state[v+1:]
                    if target not in states:
                        continue
                    assert labels[target] == labels[state]
                    twice_edges += 1
                    degree += 1
                    if target in unvisited:
                        unvisited.remove(target)
                        queue.append(target)
            degrees[degree] += 1
        varying = [len({s[v] for s in queue}) for v in range(len(initial))]
        components.append({'size': len(queue), 'cohomology_label': list(labels[initial]),
                           'edges': twice_edges//2,
                           'fixed_base_vertices': [v for v, n in enumerate(varying) if n == 1],
                           'representative_section': list(initial)})
        edge_count += twice_edges//2
    grouped = defaultdict(list)
    for component in components:
        grouped[tuple(component['cohomology_label'])].append(component['size'])
    row = {'p': p, 'arm_lengths': list(lengths), 'relative_reflection_shift': delta,
           'radius': radius, 'section_count': len(states), 'reconfiguration_edges': edge_count,
           'component_count': len(components),
           'components_by_cohomology': [
               {'label': list(label), 'total_sections': sum(sizes), 'component_sizes': sorted(sizes)}
               for label, sizes in sorted(grouped.items())],
           'components': components, 'degree_histogram': sorted(degrees.items()),
           'changing_histories_from_all_sections': {
               'length_zero': len(states), 'length_one': 2*edge_count,
               'length_two': sum(d*d*n for d, n in degrees.items())}}
    prediction = predicted_components(p, lengths, delta, radius)
    assert prediction == row['components_by_cohomology']
    row['closed_formula_components'] = prediction
    # Quotient components by connection-preserving symmetries of this
    # unlabelled theta base, not by an arbitrary identification of sectors.
    def reverse_endpoints(state):
        out = list(state)
        out[0], out[1] = state[1], state[0]
        for path, (s, a) in zip(paths, ((1, 0), (-1, 0), (-1, delta))):
            for j, v in enumerate(path[1:-1], 1):
                out[v] = (s*state[path[-1-j]]+a) % p
        return tuple(out)
    maps = [('reverse_endpoints', reverse_endpoints)]
    if lengths[1] == lengths[2]:
        permutation = list(range(len(paths[0])+sum(len(q)-2 for q in paths[1:])))
        for u, v in zip(paths[1][1:-1], paths[2][1:-1]):
            permutation[u], permutation[v] = v, u
        b = delta*pow(2, -1, p) % p
        maps.append(('exchange_reflection_arms',
                     lambda state, perm=tuple(permutation), shift=b:
                     tuple((-state[v]+shift) % p for v in perm)))
    component_adj = [set([i]) for i in range(len(components))]
    symmetry_maps = []
    for name, transform in maps:
        mapping = {}
        label_pairs = Counter()
        for state in states:
            target = transform(state)
            assert target in states and transform(target) == state, name
            a, b = state_component[state], state_component[target]
            if a in mapping:
                assert mapping[a] == b
            mapping[a] = b
            component_adj[a].add(b)
            component_adj[b].add(a)
            label_pairs[labels[state], labels[target]] += 1
        symmetry_maps.append({'name': name, 'component_map': sorted(mapping.items()),
                              'label_map_counts': [[list(a), list(b), n]
                                                   for (a, b), n in sorted(label_pairs.items())]})
    seen, quotient_components = set(), []
    for i in range(len(components)):
        if i in seen:
            continue
        orbit, queue = {i}, [i]
        for j in queue:
            for k in component_adj[j]:
                if k not in orbit:
                    orbit.add(k)
                    queue.append(k)
        seen.update(orbit)
        quotient_components.append(sorted(orbit))
    row['base_symmetry_maps'] = symmetry_maps
    row['component_orbits_after_base_symmetry'] = quotient_components
    row['component_orbit_count_after_base_symmetry'] = len(quotient_components)
    fixed = {'identity': len(states)}
    for name, transform in maps:
        fixed[name] = sum(transform(state) == state for state in states)
    if len(maps) == 2:
        left, right = maps[0][1], maps[1][1]
        assert all(left(right(state)) == right(left(state)) for state in states)
        fixed['both'] = sum(left(right(state)) == state for state in states)
    assert sum(fixed.values()) % len(fixed) == 0
    row['symmetry_fixed_sections'] = fixed
    row['section_orbits_after_base_symmetry'] = sum(fixed.values())//len(fixed)
    return row, states


if __name__ == '__main__':
    result = {'scope': 'Fixed-connection endpoint sections with single-fiber-edge '
                       'section moves; supplied graph and radius, no gauge-dynamics modification',
              'runs': [], 'identity_section_overlap': []}
    prior = None
    for p, delta in [(17, d) for d in range(1, 7)]+[(7, 1), (7, 2), (7, 3), (31, 1), (31, 6)]:
        row, states = analyze(p, (3, 3, 3), delta)
        result['runs'].append(row)
        if p == 17 and prior is not None:
            old_delta, old = prior
            result['identity_section_overlap'].append({
                'p': p, 'old_delta': old_delta, 'new_delta': delta,
                'old_section_count': len(old), 'new_section_count': len(states),
                'common_sections': len(old & states)})
        if p == 17:
            prior = delta, states
        print(json.dumps({k: row[k] for k in ('p', 'relative_reflection_shift', 'section_count',
                                             'component_count', 'components_by_cohomology')}), flush=True)
    for lengths, radius, delta in (((2, 3, 4), 1, 2), ((2, 3, 4), 1, 7),
                                  ((2, 2, 2), 2, 3), ((2, 2, 2), 2, 8)):
        row, _ = analyze(19, lengths, delta, radius)
        result['runs'].append(row)
        print(json.dumps({k: row[k] for k in ('p', 'arm_lengths', 'radius',
                                             'relative_reflection_shift', 'section_count',
                                             'component_count', 'components_by_cohomology')}), flush=True)
    Path('data/fiber-section-reconfiguration.json').write_text(json.dumps(result, indent=2)+'\n')
