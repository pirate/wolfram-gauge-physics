#!/usr/bin/env python3
"""Collective port-orientation obstructions and an actual three-growth repair."""
import itertools
import json
from collections import deque, Counter
from pathlib import Path

import sympy as sp

from rewrite_boundary_reassociation import raw_rotations
from rewrite_forest_holonomy import canonical_maps, row_isomorphisms
from rewrite_growth_classification import substitute
from rewrite_homology_transport import cycle_data, integer_rows
from rewrite_port_growth_sectors import port_potential


def obstruction_matrix(state):
    d = cycle_data(state)
    endpoint = sp.zeros(len(d['atoms']), len(state))
    for atom, ((v, p), (w, q)) in d['occurrences'].items():
        endpoint[d['index'][atom], v] -= p
        endpoint[d['index'][atom], w] += q
    return d['basis'].T*endpoint


def profile_certificate(state):
    matrix = obstruction_matrix(state)
    d = cycle_data(state)
    face_coordinates, params = d['basis'].gauss_jordan_solve(d['face_matrix'])
    assert not params.rows
    face_obstruction = face_coordinates.T*matrix
    profiles, weights, collisions = [], Counter(), {}
    face_flat_count, face_only_example = 0, None
    for bits in itertools.product((0, 1), repeat=len(state)):
        sign = sp.Matrix([1 if not b else -1 for b in bits])
        syndrome = tuple(int(x) % 3 for x in matrix*sign)
        actual = tuple((r[0], r[2], r[1]) if b else r for r, b in zip(state, bits))
        assert (not any(syndrome)) == (port_potential(actual) is not None)
        support = [i for i, b in enumerate(bits) if b]
        collisions.setdefault(syndrome, []).append(support)
        if not any(syndrome):
            profiles.append(support)
            weights[len(support)] += 1
        reference_face_flat = not any(int(x) % 3 for x in face_obstruction*sign)
        face_flat_count += reference_face_flat
        if reference_face_flat and any(syndrome) and face_only_example is None:
            face_only_example = {'reflection_support': support, 'full_cycle_syndrome': list(syndrome)}
    # Independent proper-edge-color enumeration, not an inference from profiles.
    colorings = 0
    vertex_edges = [[d['index'][a] for a in row] for row in state]
    for colors in itertools.product(range(3), repeat=len(d['atoms'])):
        if all(len({colors[e] for e in row}) == 3 for row in vertex_edges):
            colorings += 1
    assert colorings == 3*len(profiles)
    return {'state': state, 'obstruction_matrix_mod_3': [[int(x) % 3 for x in row] for row in matrix.tolist()],
            'flat_reflection_supports': profiles, 'flat_support_size_counts': dict(weights),
            'orientation_profiles_examined': 2**len(state), 'distinct_syndromes': len(collisions),
            'proper_three_edge_colorings_enumerated': colorings,
            'reference_face_obstruction_matrix_mod_3': [[int(x) % 3 for x in row] for row in face_obstruction.tolist()],
            'reference_face_flat_profile_count': face_flat_count,
            'reference_face_flat_but_not_globally_flat_example': face_only_example,
            'face_scope': 'The facial cycles of the unreflected reference ribbon graph, not the changed faces after virtual reflections.'}


def reachability_witness(target, rules):
    seed = ((0, 1, 2), (1, 2, 0))
    first = {}
    for v in range(2):
        for index, row in enumerate(rules):
            raw = substitute(seed, v, row['rhs'])
            canonical, maps = canonical_maps(raw)
            first.setdefault(canonical, {'source': seed, 'occurrence': v,
                'catalogue_index': index, 'rhs': row['rhs'], 'raw_target': raw,
                'initial_canonical_target': canonical, 'initial_identification': maps[0],
                'reassociations_before_second_growth': [], 'endpoint_before_identification': canonical})
    first_queue = deque(first)
    while first_queue:
        source = first_queue.popleft()
        for event in raw_rotations(source):
            canonical, maps = canonical_maps(event[-1])
            if canonical in first:
                continue
            entry = dict(first[source])
            entry['reassociations_before_second_growth'] = entry['reassociations_before_second_growth']+[
                {'source': source, 'outer': event[0], 'inner': event[1], 'direction': event[2],
                 'raw_target': event[-1], 'canonical_target': canonical, 'identification': maps[0]}]
            entry['endpoint_before_identification'] = canonical
            first[canonical] = entry
            first_queue.append(canonical)
    base = canonical_maps(target)[0]
    queue, seen = deque([(base, [])]), {base}
    while queue:
        state, outward_path = queue.popleft()
        for selected in itertools.combinations(range(len(state)), 3):
            positions = {}
            for v in selected:
                for p, a in enumerate(state[v]):
                    positions.setdefault(a, []).append(p)
            internal = sorted(a for a, ps in positions.items() if len(ps) == 2)
            boundary = [a for a, ps in positions.items() if len(ps) == 1]
            if len(internal) != 3 or len(boundary) != 3:
                continue
            parents = [a for a in boundary if positions[a] == [0]]
            children = [a for a in boundary if positions[a][0] != 0]
            if len(parents) != 1 or len(children) != 2:
                continue
            for a, b in itertools.permutations(children):
                boundary_row = (parents[0], a, b)
                collapsed = tuple(r for v, r in enumerate(state) if v not in selected)+(boundary_row,)
                key = canonical_maps(collapsed)[0]
                if key not in first:
                    continue
                names = {x: i for i, x in enumerate(boundary_row)}
                names.update({x: i+3 for i, x in enumerate(internal)})
                patch = tuple(tuple(names[x] for x in state[v]) for v in selected)
                raw_target = substitute(collapsed, 3, patch)
                if canonical_maps(raw_target)[0] != state:
                    continue
                # The patch must be one of the declared catalogue classes.
                from rewrite_growth_classification import boundary_canonical
                catalogue_index = next((i for i, r in enumerate(rules)
                                        if boundary_canonical(tuple(tuple(v) for v in r['rhs'])) == boundary_canonical(patch)), None)
                if catalogue_index is None:
                    continue
                first_move = dict(first[key])
                first_move['identification_to_second_source'] = next(row_isomorphisms(first_move['endpoint_before_identification'], collapsed))
                reverse_moves, current = [], state
                for desired in reversed(outward_path):
                    for event in raw_rotations(current):
                        canon, maps = canonical_maps(event[-1])
                        if canon == desired:
                            reverse_moves.append({'source': current, 'outer': event[0], 'inner': event[1],
                                'direction': event[2], 'raw_target': event[-1], 'canonical_target': canon,
                                'identification': maps[0]})
                            current = canon
                            break
                    else:
                        raise AssertionError('Missing inverse raw reassociation')
                assert current == base
                return {'first_growth': first_move, 'second_growth': {'source': collapsed,
                    'occurrence': 3, 'rhs': patch, 'catalogue_index': catalogue_index, 'raw_target': raw_target,
                    'canonical_target': state, 'identification': canonical_maps(raw_target)[1][0]},
                    'subsequent_reassociations': reverse_moves, 'target_canonical_state': base,
                    'final_identification_to_named_target': next(row_isomorphisms(base, target)),
                    'search_states_visited': len(seen), 'first_growth_reassociation_closure_states': len(first)}
        for event in raw_rotations(state):
            next_state = canonical_maps(event[-1])[0]
            if next_state not in seen:
                seen.add(next_state)
                queue.append((next_state, outward_path+[state]))
    return {'reached': False, 'complete_reassociation_component_states': len(seen)}


def run():
    state = tuple(tuple(3*i+j for j in range(3)) for i in range(3))+tuple(
        tuple(3*i+j for i in range(3)) for j in range(3))
    # This parent-port assignment, unlike the unrotated first trial, has an
    # explicit two-growth history from the toroidal seed below.
    state = (state[0][1:]+state[0][:1],)+state[1:]
    cert = profile_certificate(state)
    assert cert['flat_reflection_supports'] == [[], [3, 4, 5], [0, 1, 2], list(range(6))]
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    reachability = reachability_witness(state, catalogue)
    assert 'first_growth' in reachability
    sectors = json.loads(Path('data/rewrite-port-growth-sectors.json').read_text())
    patch = next(r for r in sectors['patch_records'] if r['sector'] == 'reflecting')
    # Actual growth at each original vertex of the first bipartition, not a virtual flip.
    current, moves = state, []
    for original in state[:3]:
        v = current.index(original)
        target = substitute(current, v, patch['rhs'])
        moves.append({'source': current, 'occurrence': v, 'rhs': patch['rhs'],
                      'target': target, 'flat_after_growth': port_potential(target) is not None})
        current = target
    assert [r['flat_after_growth'] for r in moves] == [False, False, True]
    actual_flat_subsets = []
    for bits in itertools.product((0, 1), repeat=len(state)):
        current = state
        for original, chosen in zip(state, bits):
            if chosen:
                current = substitute(current, current.index(original), patch['rhs'])
        if port_potential(current) is not None:
            actual_flat_subsets.append([v for v, b in enumerate(bits) if b])
    assert actual_flat_subsets == cert['flat_reflection_supports']
    result = {'scope': 'Collective cancellation of a raw port-connection obstruction; no physical interaction energy or propagation inferred.',
              'K33_certificate': cert, 'reachability_from_toroidal_seed': reachability,
              'three_actual_growth_events': moves,
              'all_actual_growth_subsets_examined': 64, 'flat_actual_growth_subsets': actual_flat_subsets,
              'cohomology_formula': 'h(s) = Q s mod 3, with s_v in {+1,-1}; a virtual reflection adds s_v Q_v',
              'flat_base_subset_formula': 'h(reflect_D S) = sum_{v in D} Q_v mod 3 if Q 1 = 0',
              'flat_orientation_profile_count': 4,
              'proper_three_edge_coloring_count_implied': 12,
              'counting_scope': 'Three global cyclic color shifts per flat orientation profile; no probabilities assigned.'}
    Path('data/rewrite-port-collective.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'flat_supports': cert['flat_reflection_supports'], 'obstruction_matrix': cert['obstruction_matrix_mod_3'],
                      'reachability': reachability, 'three_growth_flatness': [r['flat_after_growth'] for r in moves]}, indent=2))


if __name__ == '__main__':
    run()
