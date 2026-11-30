#!/usr/bin/env python3
"""Exact short nontrivial cycles in the full capped genus-one ribbon graph."""
import json
from collections import deque, Counter
from pathlib import Path

from rewrite_shared_incidence import ribbon
from rewrite_annular_growth import mean_se
from rewrite_cycle_persistence import scan, apply
from rewrite_escape_growth import growth


def integral_annotations(state):
    surface = ribbon(state)
    assert surface['orientable_thickening_genus'] == 1
    occurrences = {}
    for v, row in enumerate(state):
        for slot, atom in enumerate(row):
            occurrences.setdefault(atom, []).append((v, slot))
    atoms = sorted(occurrences)
    face_of = {dart: i for i, face in enumerate(surface['boundary_dart_cycles']) for dart in face}
    adjacency = [[] for _ in state]
    faces = []
    for e, atom in enumerate(atoms):
        (v, p), (w, q) = occurrences[atom]
        adjacency[v].append((w, e, 1))
        adjacency[w].append((v, e, -1))
        faces.append((face_of[3 * v + p], face_of[3 * w + q]))
    def spanning(edges, size):
        parents = list(range(size))
        def root(v):
            while parents[v] != v:
                parents[v] = parents[parents[v]]
                v = parents[v]
            return v
        chosen = set()
        for e, v, w in edges:
            v, w = root(v), root(w)
            if v != w:
                parents[v] = w
                chosen.add(e)
        assert len(chosen) == size - 1
        return chosen
    tree = spanning(((e, occurrences[a][0][0], occurrences[a][1][0]) for e, a in enumerate(atoms)), len(state))
    cotree = spanning(((e, v, w) for e, (v, w) in enumerate(faces) if e not in tree), surface['boundary_cycles'])
    handles = sorted(set(range(len(atoms))) - tree - cotree)
    assert len(handles) == 2
    dual = [[] for _ in range(surface['boundary_cycles'])]
    for e in cotree:
        a, b = faces[e]
        dual[a].append((b, e, 1))
        dual[b].append((a, e, -1))
    annotations = [[0, 0] for _ in atoms]
    for k, handle in enumerate(handles):
        annotations[handle][k] = 1
        a, b = faces[handle]
        previous = {b: None}
        queue = deque([b])
        while a not in previous:
            v = queue.popleft()
            for w, e, sign in dual[v]:
                if w not in previous:
                    previous[w] = v, e, sign
                    queue.append(w)
        v = a
        while v != b:
            u, e, sign = previous[v]
            annotations[e][k] += sign
            v = u
    # Integral cocycles annihilate every capped face boundary.
    for f in range(surface['boundary_cycles']):
        total = [0, 0]
        for e, (a, b) in enumerate(faces):
            sign = int(a == f) - int(b == f)
            for k in (0, 1):
                total[k] += sign * annotations[e][k]
        assert total == [0, 0]
    return {'atoms': atoms, 'occurrences': occurrences, 'adjacency': adjacency,
            'annotations': annotations, 'tree_edges': sorted(tree), 'cotree_edges': sorted(cotree),
            'handle_edges': handles, 'face_count': surface['boundary_cycles']}


def shortest_support(state):
    info = integral_annotations(state)
    adj, labels = info['adjacency'], [a[0] % 2 + 2 * (a[1] % 2) for a in info['annotations']]
    best, rooted_lengths = {}, []
    diameter, distance_sum = 0, 0
    for root in range(len(state)):
        raw_distance = [-1] * len(state)
        raw_distance[root] = 0
        raw_queue = [root]
        for v in raw_queue:
            for w, _, _ in adj[v]:
                if raw_distance[w] < 0:
                    raw_distance[w] = raw_distance[v] + 1
                    raw_queue.append(w)
        diameter = max(diameter, max(raw_distance))
        distance_sum += sum(raw_distance)
        start, pending = 4 * root, {4 * root + s for s in (1, 2, 3)}
        distances = [-1] * (4 * len(state))
        previous = [None] * len(distances)
        distances[start] = 0
        queue, cursor = [start], 0
        while pending:
            current = queue[cursor]
            cursor += 1
            v, parity = divmod(current, 4)
            for w, edge, sign in adj[v]:
                target = 4 * w + (parity ^ labels[edge])
                if distances[target] >= 0:
                    continue
                distances[target] = distances[current] + 1
                previous[target] = current, edge, sign
                queue.append(target)
                pending.discard(target)
        lengths = [distances[start + s] for s in (1, 2, 3)]
        rooted_lengths.append(lengths)
        for signature, length in enumerate(lengths, 1):
            if signature in best and best[signature]['length'] <= length:
                continue
            current, steps, vertices = start + signature, [], [root]
            while current != start:
                origin, edge, sign = previous[current]
                steps.append((edge, sign))
                vertices.append(origin // 4)
                current = origin
            steps.reverse()
            vertices.reverse()
            period = [sum(sign * info['annotations'][e][k] for e, sign in steps) for k in (0, 1)]
            assert (period[0] % 2 + 2 * (period[1] % 2)) == signature
            best[signature] = {'length': length, 'vertices': vertices,
                               'oriented_atom_walk': [(info['atoms'][e], sign) for e, sign in steps],
                               'integral_period': period,
                               'protected_edge_traversals': sum((info['occurrences'][info['atoms'][e]][0][1] == 0) ==
                                                                (info['occurrences'][info['atoms'][e]][1][1] == 0)
                                                                for e, _ in steps)}
    ordered = sorted(best, key=lambda s: (best[s]['length'], s))
    first, second = best[ordered[0]], best[ordered[1]]
    assert len(set(first['vertices'][:-1])) == first['length']
    assert len(set(second['vertices'][:-1])) == second['length']
    a, b = first['integral_period'], second['integral_period']
    determinant = a[0] * b[1] - a[1] * b[0]
    support = sorted(set(first['vertices'] + second['vertices']))
    support_distances = [-1] * len(state)
    queue = list(support)
    for v in queue:
        support_distances[v] = 0
    for v in queue:
        for w, _, _ in adj[v]:
            if support_distances[w] < 0:
                support_distances[w] = support_distances[v] + 1
                queue.append(w)
    return {'atom_order': info['atoms'], 'integral_edge_annotations': info['annotations'],
            'tree_edges': info['tree_edges'], 'cotree_edges': info['cotree_edges'], 'handle_edges': info['handle_edges'],
            'shortest_walk_by_mod2_class': best, 'rooted_class_lengths': rooted_lengths,
            'systole': first['length'], 'mod2_second_successive_minimum': second['length'],
            'selected_basis_signatures': ordered[:2], 'selected_period_determinant': determinant,
            'integral_basis_optimality_certified': abs(determinant) == 1,
            'selected_basis_total_length': first['length'] + second['length'],
            'selected_basis_vertex_support': support, 'selected_basis_vertex_fraction': len(support) / len(state),
            'graph_diameter': diameter, 'mean_graph_distance': distance_sum / (len(state) * (len(state) - 1)),
            'maximum_distance_to_selected_basis': max(support_distances),
            'mean_distance_to_selected_basis': sum(support_distances) / len(state)}


def growth_response(state):
    base = shortest_support(state)
    first = base['shortest_walk_by_mod2_class'][base['selected_basis_signatures'][0]]
    witness_vertices = set(first['vertices'])
    rules = [(i, r['rhs']) for i, r in enumerate(json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules'])
             if r['boundary_transparent']]
    records, changes = [], Counter()
    for v in sorted(witness_vertices):
        for index, rule in rules:
            target = growth(state, v, rule)
            value = shortest_support(target)['systole']
            difference = value - base['systole']
            assert difference in (0, 1, 2)
            changes[difference] += 1
            records.append({'occurrence': v, 'catalogue_index': index, 'systole_difference': difference})
    outside_cases = (len(state) - len(witness_vertices)) * len(rules)
    changes[0] += outside_cases
    growth_drift = sum(k * v for k, v in changes.items()) / len(rules)
    flip_records = []
    for event in scan(state)[0]:
        target = list(state)
        apply(target, event, max(a for row in state for a in row) + 1)
        difference = shortest_support(target)['systole'] - base['systole']
        flip_records.append({'event': event, 'systole_difference': difference})
    flip_drift = sum(r['systole_difference'] for r in flip_records)
    return {'source_state': state, 'systole': base['systole'], 'systolic_witness_vertices': sorted(witness_vertices),
            'computed_growth_cases': records, 'outside_cases_zero_by_collapse_and_unchanged_witness': outside_cases,
            'all_growth_difference_counts': dict(changes), 'growth_generator_systole': growth_drift,
            'growth_generator_systole_fraction': (growth_drift - 2 * base['systole']) / (len(state) + 2),
            'all_flip_cases': flip_records, 'flip_generator_systole': flip_drift,
            'full_generator_systole_fraction': (growth_drift - 2 * base['systole']) / (len(state) + 2) + flip_drift / len(state)}


def small_integral_comparisons():
    import sympy as sp
    from rewrite_protected_cohomology import capped_data
    from rewrite_growth_classification import substitute
    seed = ((0, 1, 2), (1, 2, 0))
    rules = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    counts = Counter()
    for rule in rules:
        if not rule['boundary_transparent']:
            continue
        for v in (0, 1):
            state = substitute(seed, v, rule['rhs'])
            annotations = integral_annotations(state)
            d = capped_data(state)
            coordinates = sp.Matrix(annotations['annotations']).T * d['cap_representatives']
            assert abs(coordinates.det()) == 1
            counts[int(coordinates.det())] += 1
    return {'exact_seed_growth_cases': sum(counts.values()), 'unimodular_coordinate_change_determinants': dict(counts)}


def triangle_family(rounds=5):
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    rule = catalogue[100]
    assert rule['boundary_transparent'] and rule['rhs'] == [[0, 3, 4], [3, 1, 5], [4, 5, 2]]
    state = [(0, 1, 2), (1, 2, 0)]
    records = []
    for k in range(rounds + 1):
        info = shortest_support(state)
        assert len(state) == 2 * 3 ** k
        assert info['systole'] == info['mod2_second_successive_minimum'] == 2 ** (k + 1)
        record = {'round': k, 'relationships': len(state), 'state': state,
                  **{key: info[key] for key in ('systole', 'mod2_second_successive_minimum',
                     'selected_basis_total_length', 'selected_basis_vertex_fraction',
                     'selected_period_determinant', 'integral_basis_optimality_certified',
                     'selected_basis_vertex_support', 'shortest_walk_by_mod2_class')}}
        records.append(record)
        print(json.dumps({key: record[key] for key in ('round', 'relationships', 'systole', 'selected_basis_vertex_fraction')}), flush=True)
        if k < rounds:
            old_size = len(state)
            for v in range(old_size):
                state = growth(state, v, rule['rhs'])
    return {'scope': 'Constructed reachable histories using existing rule 100 once at each old vertex per round; not unselected uniform growth or a new physical evolution law.',
            'catalogue_index': 100, 'rule': rule['rhs'], 'records': records}


def run():
    source = json.loads(Path('data/rewrite-typical-cores.json').read_text())
    result = {'scope': 'Exact shortest closed walks by mod-two homology class on full genus-one graphs, with integral periods and integer-basis certificates. Unit edge counts are a diagnostic, not physical lengths.',
              'method_reference': 'https://jeffe.cs.illinois.edu/pubs/pdf/homcover.pdf', 'ensembles': []}
    for ensemble in source['ensembles']:
        records = []
        for context in ensemble['contexts']:
            record = {'preparation_seed': context['preparation_seed'], **shortest_support(context['state'])}
            records.append(record)
        keys = ('systole', 'mod2_second_successive_minimum', 'selected_basis_total_length',
                'selected_basis_vertex_fraction', 'graph_diameter', 'mean_graph_distance',
                'maximum_distance_to_selected_basis')
        summary = {key: mean_se([r[key] for r in records]) for key in keys}
        summary['integral_basis_certificates'] = sum(r['integral_basis_optimality_certified'] for r in records)
        result['ensembles'].append({'relationships': ensemble['relationships'], 'records': records, 'summary': summary})
        Path('data/rewrite-systolic-support.json').write_text(json.dumps(result, indent=2) + '\n')
        print(json.dumps({'relationships': ensemble['relationships'], 'summary': summary}), flush=True)
    result['small_integral_comparisons'] = small_integral_comparisons()
    result['exact_growth_and_flip_response'] = growth_response(source['ensembles'][0]['contexts'][0]['state'])
    result['triangle_growth_counterexample'] = triangle_family()
    Path('data/rewrite-systolic-support.json').write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    run()
