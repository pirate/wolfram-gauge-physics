#!/usr/bin/env python3
"""Compare one-growth forward histories after arbitrary reassociation.

An inverse transport used for comparison is not an inverse raw growth.
"""
import json
from collections import Counter, deque
from pathlib import Path

import sympy as sp

from rewrite_boundary_reassociation import raw_rotations
from rewrite_forest_holonomy import canonical_maps, event_matrix
from rewrite_homology_transport import growth_projection, identify_cycles, integer_rows
from rewrite_protected_cohomology import capped_data
from rewrite_topology_changing_transport import collective_protected_form, intersection


def canonical_transport(raw, target, identification):
    d = capped_data(target)
    moved = identify_cycles(raw, target, capped_data(raw)['cap_representatives'], identification)
    coordinates, params = d['basis'].gauss_jordan_solve(moved)
    assert not params.rows
    return d['cap_projection'] * coordinates


def minimal_certificate(seed, witness, seed_shear):
    """Replay both short histories without renaming their surviving atoms."""
    endpoint = tuple(tuple(r) for r in witness['endpoint'])
    histories = []
    for occurrence, rhs, rotation in (
        (1, ((0, 1, 3), (4, 3, 2), (4, 5, 5)), None),
        (0, ((0, 3, 2), (4, 1, 3), (4, 5, 5)), (2, 0, 1)),
    ):
        growth = growth_projection(seed, occurrence, rhs)
        state = growth['target']
        frame = (capped_data(seed)['cap_projection'] * sp.Matrix(growth['homology_projection'])
                 * capped_data(state)['cap_section']).inv()
        moves = [{'kind': 'growth', 'occurrence': occurrence, 'rhs': rhs, 'target': state}]
        if rotation is not None:
            event = next(e for e in raw_rotations(state) if e[:3] == rotation)
            target = event[-1]
            identity = ({a: a for row in target for a in row}, tuple(range(len(target))))
            frame = event_matrix(state, event, target, identity) * frame
            state = target
            moves.append({'kind': 'reassociation', 'outer': event[0], 'inner': event[1],
                          'direction': event[2], 'target': state})
        canonical, maps = canonical_maps(state)
        assert canonical == endpoint and len(maps) == 1
        frame = canonical_transport(state, endpoint, maps[0]) * frame
        histories.append({'moves_without_intermediate_renaming': moves,
                          'final_atom_map': maps[0][0], 'final_occurrence_map': maps[0][1],
                          'original_protected_atom_at_endpoint': maps[0][0][2],
                          'forward_transport': integer_rows(frame)})
    a, b = [sp.Matrix(p['forward_transport']) for p in histories]
    h = a.inv()*b
    assert a == sp.eye(2) and h == sp.Matrix(witness['relative_transport'])
    u = seed_shear
    s = sp.Matrix([[0, -1], [1, 0]])
    assert u*h == s.inv() and h**3 == -sp.eye(2) and h**6 == sp.eye(2)
    q = sp.Matrix(collective_protected_form(endpoint)['collective_form'])
    assert a.T*q*a == q and b.T*q*b == sp.eye(2)
    # This is an executable seed reassociation, not an inverse growth.
    reference = json.loads(Path('data/rewrite-homology-transport.json').read_text())
    inverse_move = next(e for e in reference['actual_raw_events']
                        if sp.Matrix(e['homology_action']) == u.inv())
    raw_event = next(e for e in raw_rotations(seed)
                     if e[:3] == (inverse_move['outer_occurrence'],
                                  inverse_move['inner_occurrence'], inverse_move['direction']))
    identification = ({int(k): v for k, v in inverse_move['unique_return_atom_map'].items()},
                      inverse_move['unique_return_occurrence_map'])
    assert event_matrix(seed, raw_event, seed, identification) == u.inv()
    hyperbolic = h*u**-2
    assert hyperbolic == sp.Matrix([[1, -1], [-1, 2]])
    assert histories[0]['original_protected_atom_at_endpoint'] != histories[1]['original_protected_atom_at_endpoint']
    return {'raw_histories': histories, 'seed_shear': integer_rows(u),
            'relative_comparison': integer_rows(h), 'standard_S': integer_rows(s),
            'U_times_H': integer_rows(u*h), 'H_cubed': integer_rows(h**3),
            'group_generated_by_comparisons': 'SL(2,Z)',
            'group_scope': 'Generated comparison group; no claim that every group word is an executable forward history.',
            'endpoint_collective_form': [[str(x) for x in row] for row in q.tolist()],
            'history_pullback_forms': [integer_rows(f.T*q*f) for f in (a, b)],
            'ancestral_seed_covector': [[0, 1]],
            'ancestral_covector_times_H': integer_rows(sp.Matrix([[0, 1]])*h),
            'hyperbolic_comparison': {
                'construction': 'Prefix history B by two copies of the recorded legal seed return event; compare to history A.',
                'seed_return_event': inverse_move, 'prefix_repetitions': 2,
                'matrix': integer_rows(hyperbolic), 'trace': int(hyperbolic.trace()),
                'eigenvalues': [str(x) for x in hyperbolic.eigenvals()],
                'scope': 'Relative cycle transport, not a repeated physical time-evolution map.'}}


def exact_endpoint_sector(endpoint, growth_records, u):
    """Complete flat target component and all its one-growth entrances."""
    frames, queue = {endpoint: sp.eye(2)}, deque([endpoint])
    raw_count = 0
    while queue:
        state = queue.popleft()
        for event in raw_rotations(state):
            raw_count += 1
            target, maps = canonical_maps(event[-1])
            assert len(maps) == 1
            frame = event_matrix(state, event, target, maps[0])*frames[state]
            if target not in frames:
                frames[target] = frame
                queue.append(target)
            else:
                assert frame == frames[target]  # Every fundamental loop is identity.
    arrivals = []
    for index, row in enumerate(growth_records):
        raw = tuple(tuple(r) for r in row['target'])
        target, maps = canonical_maps(raw)
        if target not in frames:
            continue
        for identification in maps:
            frame = (frames[target].inv()*canonical_transport(raw, target, identification)
                     * sp.Matrix(row['forward_capped_transport']))
            arrivals.append({'growth_record': index, 'forward_transport_to_endpoint': integer_rows(frame)})
    h = sp.Matrix([[1, 1], [-1, 0]])
    actual = {tuple(sp.Matrix(a['forward_transport_to_endpoint'])) for a in arrivals}
    assert actual == {tuple(f) for f in (sp.eye(2), u.inv(), h, h*u)}
    return {'states': list(frames), 'state_count': len(frames),
            'directed_raw_event_count': raw_count, 'all_loop_transports_identity': True,
            'growth_entrances': arrivals,
            'all_forward_transports_allowing_seed_reassociation': '{U^n, H U^n : n in Z}',
            'all_pairwise_comparisons': '{U^n} union {U^m H U^n} union {U^m H^-1 U^n}, m,n in Z',
            'equivalent_matrix_condition': 'Integral determinant-one matrices with c=+1 or c=-1, or a=d=1 and c=0.',
            'not_closed_under_multiplication': {'H_cubed': integer_rows(h**3),
                                               'reason': '-I is not a single comparison in this one-growth endpoint sector.'}}


def run():
    data = json.loads(Path('data/rewrite-protected-cohomology.json').read_text())
    seed = tuple(tuple(r) for r in data['seed'])
    reference = json.loads(Path('data/rewrite-homology-transport.json').read_text())
    seed_shear = sp.Matrix(reference['actual_raw_events'][0]['homology_action'])
    frames, paths, indices, queue = {}, {}, {}, deque()
    comparisons, edges, noncommuting = {}, [], None

    def consider(target, frame, path, edge):
        nonlocal noncommuting
        if target not in frames:
            frames[target], paths[target] = frame, path
            indices[target] = len(indices)
            queue.append(target)
        relative = frames[target].inv() * frame
        assert relative.T * intersection(seed) * relative == intersection(seed)
        key = tuple(int(v) for v in relative)
        comparisons[key] = comparisons.get(key, 0)+1
        endpoint_automorphisms = len(canonical_maps(target)[1])
        if relative*seed_shear != seed_shear*relative and endpoint_automorphisms == 1 and noncommuting is None:
            noncommuting = {'endpoint': target, 'endpoint_automorphism_order': endpoint_automorphisms,
                            'reference_path': paths[target], 'other_path': path,
                            'reference_transport': integer_rows(frames[target]),
                            'other_transport': integer_rows(frame),
                            'relative_transport': integer_rows(relative)}
        edge.update({'target': indices[target], 'relative_transport': integer_rows(relative),
                     'endpoint_automorphism_order': endpoint_automorphisms})
        edges.append(edge)

    for i, row in enumerate(data['growth_records']):
        raw = tuple(tuple(r) for r in row['target'])
        target, maps = canonical_maps(raw)
        for identification in maps:
            move = {'kind': 'growth', 'occurrence': row['occurrence'], 'rhs': row['rhs'],
                    'raw_target': raw, 'canonical_target': target,
                    'return_atom_map': identification[0], 'return_occurrence_map': identification[1]}
            frame = canonical_transport(raw, target, identification) * sp.Matrix(row['forward_capped_transport'])
            consider(target, frame, [move], {'source': 'seed', 'kind': 'growth', 'growth_record': i})
    while queue:
        state = queue.popleft()
        for event in raw_rotations(state):
            target, maps = canonical_maps(event[-1])
            for identification in maps:
                matrix = event_matrix(state, event, target, identification)
                move = {'kind': 'reassociation', 'outer': event[0], 'inner': event[1],
                        'direction': event[2], 'raw_target': event[-1], 'canonical_target': target,
                        'return_atom_map': identification[0], 'return_occurrence_map': identification[1]}
                frame = matrix * frames[state]
                consider(target, frame, paths[state]+[move],
                         {'source': indices[state], 'kind': 'reassociation',
                          'outer': event[0], 'inner': event[1], 'direction': event[2]})
    result = {'scope': 'All 98 first transparent growth choices from the toroidal seed, '
                       'then complete reassociation closure at four relationships. '
                       'Relative matrices compare forward histories; no reverse growth event is executed.',
              'seed': seed, 'state_count': len(indices), 'states': list(indices),
              'comparison_edges': edges,
              'relative_matrix_counts': [{'matrix': [list(k[:2]), list(k[2:])], 'count': n}
                                         for k, n in sorted(comparisons.items())],
              'noncommuting_unique_endpoint_witness': noncommuting,
              'all_edge_comparisons_commute_with_seed_shear': all(
                  sp.Matrix(2, 2, k)*seed_shear == seed_shear*sp.Matrix(2, 2, k) for k in comparisons),
              'reference_paths': [paths[s] for s in indices]}
    result['comparison_edge_counts'] = dict(Counter(e['kind'] for e in edges))
    result['raw_reassociation_event_count'] = sum(len(list(raw_rotations(s))) for s in indices)
    result['state_automorphism_order_counts'] = dict(Counter(len(canonical_maps(s)[1]) for s in indices))
    result['minimal_certificate'] = minimal_certificate(seed, noncommuting, seed_shear)
    result['exact_witness_endpoint_sector'] = exact_endpoint_sector(
        tuple(tuple(r) for r in noncommuting['endpoint']), data['growth_records'], seed_shear)
    Path('data/rewrite-growth-path-comparison.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'states': len(indices), 'comparison_edges': result['comparison_edge_counts'],
                      'relative_matrix_count': len(comparisons),
                      'witness_comparison': noncommuting['relative_transport'],
                      'endpoint_component_states': result['exact_witness_endpoint_sector']['state_count'],
                      'endpoint_growth_entrances': len(result['exact_witness_endpoint_sector']['growth_entrances'])}, indent=2))


if __name__ == '__main__':
    run()
