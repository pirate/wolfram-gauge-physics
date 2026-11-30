#!/usr/bin/env python3
"""The intrinsic cyclic-port connection and its fresh-cycle holonomy."""
import itertools
import json
from collections import Counter, deque
from pathlib import Path

import sympy as sp

from rewrite_boundary_reassociation import raw_rotations
from rewrite_homology_transport import cycle_data, transport_cycles, integer_rows
from rewrite_growth_classification import substitute
from rewrite_forest_holonomy import canonical_maps


def port_cochain(state):
    d = cycle_data(state)
    return sp.Matrix([[d['occurrences'][a][1][1]-d['occurrences'][a][0][1] for a in d['atoms']]])


def patch_cycle(rule):
    occurrences = {a: [] for a in range(3, 6)}
    for i, row in enumerate(rule):
        for p, a in enumerate(row):
            if a >= 3:
                occurrences[a].append((i, p))
    incidence, connection = sp.zeros(3, 3), []
    for j, ds in enumerate(occurrences.values()):
        (v, p), (w, q) = ds
        incidence[v, j] -= 1
        incidence[w, j] += 1
        connection.append(q-p)
    basis = incidence.nullspace()
    assert len(basis) == 1
    z = basis[0]
    assert all(x in (-1, 0, 1) for x in z)
    phase = int((sp.Matrix([connection])*z)[0]) % 3
    return {'cycle_coefficients_on_fresh_atoms_3_4_5': integer_rows(z.T)[0],
            'cycle_length': sum(x != 0 for x in z), 'oriented_holonomy_mod_3': phase,
            'nontrivial': phase != 0}


def state_certificate(state):
    d, a = cycle_data(state), port_cochain(state)
    phases = [int(x) % 3 for x in a*d['basis']]
    face_phases = [int(x) % 3 for x in a*d['face_matrix']]
    assert face_phases == [(-len(f)) % 3 for f in d['faces']]
    # Compose the actual three-point fiber maps for each fundamental cycle.
    for col, phase in enumerate(phases):
        permutation = list(range(3))
        for row, value in enumerate(a):
            power = int(d['basis'][row, col])
            permutation = [(p+int(value)*power) % 3 for p in permutation]
        assert permutation == [(p+phase) % 3 for p in range(3)]
    # Local frame changes act on edge offsets by the graph coboundary.
    checked = 0
    for frame in itertools.product(range(3), repeat=len(state)):
        shifted = a+sp.Matrix([frame])*d['incidence']
        assert [int(x) % 3 for x in shifted*d['basis']] == phases
        checked += 1
    return {'state': state, 'cycle_basis_holonomies_mod_3': phases,
            'boundary_holonomies_mod_3': face_phases,
            'boundary_lengths': [len(f) for f in d['faces']],
            'cyclic_frame_assignments_checked': checked, 'flat_connection': not any(phases)}


def flat_return(growth_example):
    raw = tuple(tuple(r) for r in growth_example['target']['state'])
    initial, initial_maps = canonical_maps(raw)
    queue, seen = deque([(initial, [])]), {initial}
    while queue:
        state, path = queue.popleft()
        phases = [int(v) % 3 for v in port_cochain(state)*cycle_data(state)['basis']]
        if not any(phases):
            return {'growth': growth_example['growth'], 'raw_growth_target': raw,
                    'initial_canonical_state': initial, 'initial_identification': initial_maps[0],
                    'shortest_reassociation_count': len(path), 'reassociation_path': path,
                    'flat_endpoint': state_certificate(state)}
        for event in raw_rotations(state):
            target, maps = canonical_maps(event[-1])
            if target in seen:
                continue
            seen.add(target)
            queue.append((target, path+[{'source': state, 'outer': event[0], 'inner': event[1],
                                       'direction': event[2], 'raw_target': event[-1],
                                       'canonical_target': target, 'identification': maps[0]}]))
    return {'flat_return_found': False, 'complete_component_states': len(seen)}


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    counts, records = Counter(), []
    for index, row in enumerate(catalogue['connected_rules']):
        cert = patch_cycle(row['rhs'])
        counts[row['boundary_transparent'], cert['cycle_length'], cert['nontrivial']] += 1
        records.append({'catalogue_index': index, 'rhs': row['rhs'],
                        'boundary_transparent': row['boundary_transparent'], **cert})
    seed = ((0, 1, 2), (1, 2, 0))
    examples = [state_certificate(seed)]
    selected = {}
    for row in records:
        key = row['boundary_transparent'], row['nontrivial']
        if key not in selected:
            target = substitute(seed, 0, row['rhs'])
            selected[key] = {'growth': row, 'target': state_certificate(target)}
    # Exact change on each transported graph-cycle basis across actual raw moves.
    changes, witness = Counter(), None
    previous = json.loads(Path('data/rewrite-growth-path-comparison.json').read_text())
    for raw in previous['states']:
        state = tuple(tuple(r) for r in raw)
        d = cycle_data(state)
        old = port_cochain(state)*d['basis']
        for event in raw_rotations(state):
            transported, _ = transport_cycles(state, event, d['basis'])
            new = port_cochain(event[-1])*transported
            delta = [int(x) % 3 for x in new-old]
            outward = []
            for encoded in event[3]:
                dart = (encoded//3, encoded % 3)
                atom = state[dart[0]][dart[1]]
                sign = 1 if dart == d['occurrences'][atom][0] else -1
                outward.append(sign*d['basis'][d['index'][atom], :])
            local_prediction = (1 if event[2] == 1 else -1)*(outward[1]+outward[3])
            assert delta == [int(x) % 3 for x in local_prediction]
            changes[any(delta)] += 1
            if any(delta) and witness is None:
                witness = {'source': state, 'outer': event[0], 'inner': event[1],
                           'direction': event[2], 'target': event[-1],
                           'old_cycle_holonomies_mod_3': [int(x) % 3 for x in old],
                           'new_holonomies_on_transported_cycles_mod_3': [int(x) % 3 for x in new],
                           'change_mod_3': delta,
                           'outward_boundary_currents_xy_labels_x_a_b_c': [integer_rows(v)[0] for v in outward]}
    result = {'scope': 'Connection derived from cyclic port fibers; parent-port mark retained as extra raw structure. No physical gauge redundancy or force law inferred.',
              'fiber_cyclic_automorphisms': [[(p+k) % 3 for p in range(3)] for k in range(3)],
              'parent_mark_preserving_automorphisms': [[0, 1, 2]],
              'patch_counts': [{'transparent': t, 'cycle_length': k, 'nontrivial': h, 'count': n}
                               for (t, k, h), n in sorted(counts.items())],
              'patch_records': records, 'seed': examples[0], 'growth_examples': list(selected.values()),
              'reassociation_counts': {'unchanged': changes[False], 'changed': changes[True]},
              'actual_reassociation_change_witness': witness,
              'local_reassociation_law': 'delta holonomy = +(j_a+j_c) for forward, -(j_a+j_c) for inverse, mod 3',
              'creation_and_flat_return': flat_return(selected[True, True]),
              'boundary_identity': 'holonomy(face) = -boundary_dart_length mod 3'}
    Path('data/rewrite-port-connection.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('patch_counts', 'seed', 'reassociation_counts',
                                           'actual_reassociation_change_witness')}, indent=2))


if __name__ == '__main__':
    run()
