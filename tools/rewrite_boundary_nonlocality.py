#!/usr/bin/env python3
"""Exact remote boundary-response family from allowed raw growth patches."""
import json
from collections import Counter, deque
from pathlib import Path

from rewrite_growth_classification import classify, substitute
from rewrite_protected_cohomology import capped_data
from rewrite_topology_changing_transport import graph_collapse

import sympy as sp


SEED = ((0, 1, 1), (2, 3, 0), (4, 3, 5), (5, 4, 2))
PROBE = 3
REMOTE_ROW = (5, 4, 2)
EXTEND = ((0, 3, 2), (3, 1, 4), (4, 5, 5))
SURGERY = ((0, 2, 3), (3, 1, 4), (4, 5, 5))


def describe(state):
    occurrences = {}
    for i, row in enumerate(state):
        for p, atom in enumerate(row):
            occurrences.setdefault(atom, []).append(3*i+p)
    adjacency = [set() for _ in state]
    opposite = [0]*(3*len(state))
    for a, b in occurrences.values():
        opposite[a], opposite[b] = b, a
        adjacency[a//3].add(b//3)
        adjacency[b//3].add(a//3)
    face_ids = [-1]*len(opposite)
    faces = 0
    for start in range(len(opposite)):
        if face_ids[start] != -1:
            continue
        dart = start
        while face_ids[dart] == -1:
            face_ids[dart] = faces
            other = opposite[dart]
            dart = 3*(other//3)+(other%3+1)%3
        faces += 1
    tail, head = occurrences[PROBE]
    flux = [0]*faces
    flux[face_ids[tail]] += 1
    flux[face_ids[head]] -= 1
    distances = {v: 0 for v in (tail//3, head//3)}
    queue = deque(distances)
    while queue:
        v = queue.popleft()
        for w in adjacency[v]:
            if w not in distances:
                distances[w] = distances[v]+1
                queue.append(w)
    assert len(distances) == len(state)
    return {'relationships': len(state), 'edges': len(occurrences), 'faces': faces,
            'genus': (2-len(state)+len(occurrences)-faces)//2,
            'probe_flux_nonzero': [x for x in flux if x],
            'probe_endpoint_rows': [state[tail//3], state[head//3]],
            'distances': distances}


def run():
    assert classify(EXTEND)['boundary_transparent']
    assert classify(SURGERY)['components'] == 1 and not classify(SURGERY)['boundary_transparent']
    state, snapshots = SEED, []
    targets = {0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024}
    for round_index in range(max(targets)+1):
        if round_index in targets:
            before = describe(state)
            occurrence = state.index(REMOTE_ROW)
            after_state = substitute(state, occurrence, SURGERY)
            after = describe(after_state)
            distance = before['distances'][occurrence]
            assert distance == round_index+1
            assert before['genus'] == 1 and after['genus'] == 0
            assert before['probe_flux_nonzero'] == []
            assert sorted(after['probe_flux_nonzero']) == [-1, 1]
            assert before['probe_endpoint_rows'] == after['probe_endpoint_rows']
            assert before['relationships'] == 4+4*round_index
            # Compare actual ordered triples in each graph-distance ball, not a layout.
            radius = max(0, distance-2)
            before_ball = sorted(state[i] for i, d in before['distances'].items() if d <= radius)
            after_ball = sorted(after_state[i] for i, d in after['distances'].items() if d <= radius)
            assert before_ball == after_ball
            row = {'extension_rounds': round_index, 'remote_event_occurrence': occurrence,
                   'incidence_distance_to_probe_endpoints': distance,
                   'identical_ordered_triple_ball_radius': radius,
                   'before': {k: v for k, v in before.items() if k != 'distances'},
                   'after': {k: v for k, v in after.items() if k != 'distances'}}
            if round_index <= 2:
                row.update({'raw_source': state, 'raw_target': after_state})
            snapshots.append(row)
        if round_index < max(targets):
            # Retain the two pre-round rows so each endpoint is extended exactly once.
            endpoints = [row for row in state if row[1] == PROBE]
            assert len(endpoints) == 2
            for endpoint in endpoints:
                state = substitute(state, state.index(endpoint), EXTEND)
    # Independent chain-coordinate calculation on the entire first-growth catalogue.
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    original = ((0, 1, 2), (1, 2, 0))
    original_data = capped_data(original)
    alpha = original_data['basis'][original_data['index'][2], :]
    catalogue_counts = Counter()
    for occurrence in range(2):
        for rule in catalogue['connected_rules']:
            target, collapse = graph_collapse(original, occurrence, rule['rhs'])
            d = capped_data(target)
            inherited = alpha*collapse
            direct_edge = d['basis'][d['index'][2], :]
            assert inherited == direct_edge or inherited == -direct_edge
            kernel = sp.Matrix.hstack(*collapse.nullspace())
            assert kernel.cols == 1 and inherited*kernel == sp.zeros(1, 1)
            face_coordinates, params = d['basis'].gauss_jordan_solve(d['face_matrix'])
            assert not params.rows
            flux = inherited*face_coordinates
            nonzero = sorted(int(x) for x in flux if x)
            assert nonzero in ([], [-1, 1])
            catalogue_counts['flat' if not nonzero else 'unit_boundary_dipole'] += 1
    previous = json.loads(Path('data/rewrite-growth-path-comparison.json').read_text())
    seed_index = [tuple(tuple(r) for r in s) for s in previous['states']].index(SEED)
    result = {'scope': 'Graph-incidence nonlocality of a boundary observer, not physical superluminal propagation.',
              'initial_state': SEED, 'protected_probe_atom': PROBE,
              'initial_state_forward_path_from_toroidal_seed': previous['reference_paths'][seed_index],
              'extension_patch': EXTEND, 'remote_surgery_patch': SURGERY,
              'extension_patch_classification': classify(EXTEND),
              'surgery_patch_classification': classify(SURGERY),
              'family_formula': {'relationships_before': '4+4n', 'distance': 'n+1',
                                 'faces_before': '2+2n', 'faces_after': '5+2n',
                                 'genera_before_after': [1, 0], 'probe_flux_after': [-1, 1]},
              'snapshots': snapshots,
              'full_first_growth_catalogue': {'raw_events': 304, 'boundary_probe_outcomes': dict(catalogue_counts),
                  'all_inherited_probes_equal_signed_original_edge_cochain': True,
                  'all_fresh_internal_cycle_evaluations_zero': True}}
    Path('data/rewrite-boundary-nonlocality.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'snapshot_count': len(snapshots), 'largest_snapshot': snapshots[-1]}, indent=2))


if __name__ == '__main__':
    run()
