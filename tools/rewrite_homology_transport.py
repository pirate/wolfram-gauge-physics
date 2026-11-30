#!/usr/bin/env python3
"""Exact cycle transport for the actual resolved reassociation rule.

The matrices are obtained from surviving darts and the cycle equation.
No gauge group, norm, or wavefunction is supplied to the rewrites.
"""
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import sympy as sp

from rewrite_boundary_reassociation import raw_rotations
from rewrite_growth_classification import substitute


def cycle_data(state):
    occurrences = defaultdict(list)
    for i, relation in enumerate(state):
        for p, atom in enumerate(relation):
            occurrences[atom].append((i, p))
    assert all(len(ds) == 2 for ds in occurrences.values())
    atoms = sorted(occurrences)
    index = {a: k for k, a in enumerate(atoms)}
    incidence = sp.zeros(len(state), len(atoms))
    alpha = {}
    for a, (tail, head) in occurrences.items():
        incidence[tail[0], index[a]] -= 1
        incidence[head[0], index[a]] += 1
        alpha[tail], alpha[head] = head, tail
    basis = sp.Matrix.hstack(*incidence.nullspace())
    assert all(v.q == 1 for v in basis)
    faces, face_columns = [], []
    unseen = set(alpha)
    while unseen:
        start = min(unseen)
        dart = start
        face, column = [], sp.zeros(len(atoms), 1)
        while True:
            unseen.remove(dart)
            face.append(dart)
            a = state[dart[0]][dart[1]]
            column[index[a]] += 1 if dart == occurrences[a][0] else -1
            other = alpha[dart]
            dart = (other[0], (other[1]+1) % 3)
            if dart == start:
                break
        faces.append(face)
        face_columns.append(column)
    face_matrix = sp.Matrix.hstack(*face_columns)
    assert incidence * face_matrix == sp.zeros(len(state), len(faces))
    return {'atoms': atoms, 'index': index, 'occurrences': occurrences,
            'incidence': incidence, 'basis': basis, 'faces': faces,
            'face_matrix': face_matrix}


def transport_cycles(state, event, cycles):
    i, j, direction, _, target = event
    source, dest = cycle_data(state), cycle_data(target)
    remaining = [k for k in range(len(state)) if k not in (i, j)]
    dart_map = {(k, p): (r, p) for r, k in enumerate(remaining) for p in range(3)}
    outer, inner = len(remaining), len(remaining)+1
    if direction == 1:
        dart_map.update({(i, 0): (outer, 0), (j, 1): (outer, 1),
                         (j, 2): (inner, 1), (i, 2): (inner, 2)})
    else:
        dart_map.update({(i, 0): (outer, 0), (i, 1): (inner, 1),
                         (j, 1): (inner, 2), (j, 2): (outer, 2)})
    removed = state[i][direction]
    fresh, = set(dest['atoms'])-set(source['atoms'])
    result = sp.zeros(len(dest['atoms']), cycles.cols)
    signs = {}
    for a in source['atoms']:
        if a == removed:
            continue
        mapped_tail = dart_map[source['occurrences'][a][0]]
        sign = 1 if mapped_tail == dest['occurrences'][a][0] else -1
        signs[a] = sign
        result[dest['index'][a], :] = sign * cycles[source['index'][a], :]
    head = dest['occurrences'][fresh][1][0]
    assert dest['occurrences'][fresh][0][0] != head
    result[dest['index'][fresh], :] = -(dest['incidence'] * result)[head, :]
    assert dest['incidence'] * result == sp.zeros(len(target), cycles.cols)
    return result, {'removed_atom': removed, 'fresh_atom': fresh,
                    'surviving_orientation_signs': signs}


def return_isomorphisms(target, base):
    """Small exact occurrence-aware isomorphisms, including multiplicities."""
    old_atoms = sorted({a for r in target for a in r})
    new_atoms = sorted({a for r in base for a in r})
    for images in itertools.permutations(new_atoms):
        mapping = dict(zip(old_atoms, images))
        mapped = [tuple(mapping[a] for a in r) for r in target]
        if Counter(mapped) != Counter(base):
            continue
        for rows in itertools.permutations(range(len(base))):
            if all(mapped[k] == base[rows[k]] for k in range(len(base))):
                yield mapping, rows


def identify_cycles(target, base, cycles, isomorphism):
    source, dest = cycle_data(target), cycle_data(base)
    mapping, rows = isomorphism
    result = sp.zeros(len(dest['atoms']), cycles.cols)
    for a, b in mapping.items():
        tail = source['occurrences'][a][0]
        mapped_tail = (rows[tail[0]], tail[1])
        sign = 1 if mapped_tail == dest['occurrences'][b][0] else -1
        result[dest['index'][b], :] = sign * cycles[source['index'][a], :]
    return result


def integer_rows(matrix):
    assert all(v.q == 1 for v in matrix)
    return [[int(v) for v in row] for row in matrix.tolist()]


def protected_quotient(state):
    """Contract every component of the zero-port-imbalance subgraph.

    Vertex signatures list incident protected atom labels, with loop
    ends repeated. This identifies the marked quotient without choosing
    names for its vertices. It is not a ribbon contraction of cycles.
    """
    d = cycle_data(state)
    parent = list(range(len(state)))

    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v

    neutral, protected = [], []
    for atom, darts in d['occurrences'].items():
        imbalance = sum(1 if p == 0 else -1 for _, p in darts)
        if imbalance:
            protected.append((atom, imbalance))
        else:
            neutral.append(atom)
            parent[root(darts[0][0])] = root(darts[1][0])
    components = {root(v): [] for v in range(len(state))}
    for atom, _ in protected:
        for v, _ in d['occurrences'][atom]:
            components[root(v)].append(atom)
    neutral_rank = len(neutral)-len(state)+len(components)
    return {'protected_atoms_and_imbalances': sorted(protected),
            'quotient_vertex_incidence_signatures': sorted(sorted(s) for s in components.values()),
            'neutral_cycle_rank': neutral_rank,
            'quotient_cycle_rank': d['basis'].cols-neutral_rank}


def describe(state):
    d = cycle_data(state)
    return {'state': state, 'atom_order': d['atoms'],
            'incidence_matrix': integer_rows(d['incidence']),
            'cycle_basis_columns': integer_rows(d['basis']),
            'boundary_dart_cycles': d['faces'],
            'boundary_chain_columns': integer_rows(d['face_matrix']),
            'graph_homology_rank': d['basis'].cols,
            'boundary_subspace_rank': d['face_matrix'].rank(),
            'capped_homology_rank': d['basis'].cols-d['face_matrix'].rank()}


def growth_projection(state, occurrence, rule):
    """Collapse the connected new three-vertex patch to the old vertex."""
    target = substitute(state, occurrence, rule)
    source, dest = cycle_data(state), cycle_data(target)
    remaining = [i for i in range(len(state)) if i != occurrence]
    dart_map = {(k, p): (i, p) for k, i in enumerate(remaining) for p in range(3)}
    for j, relation in enumerate(rule):
        for p, atom in enumerate(relation):
            if atom < 3:
                dart_map[len(remaining)+j, p] = (occurrence, atom)
    projection = sp.zeros(len(source['atoms']), len(dest['atoms']))
    for atom in source['atoms']:
        mapped_tail = dart_map[dest['occurrences'][atom][0]]
        sign = 1 if mapped_tail == source['occurrences'][atom][0] else -1
        projection[source['index'][atom], dest['index'][atom]] = sign
    projected_cycles = projection * dest['basis']
    projected_boundaries = projection * dest['face_matrix']
    assert source['incidence'] * projected_cycles == sp.zeros(len(state), dest['basis'].cols)
    assert projected_cycles.rank() == source['basis'].cols
    assert dest['basis'].cols == source['basis'].cols+1
    assert dest['face_matrix'].rank() == source['face_matrix'].rank()+1
    assert projected_boundaries.rank() == source['face_matrix'].rank()
    assert projected_boundaries.row_join(source['face_matrix']).rank() == source['face_matrix'].rank()
    coordinates, params = source['basis'].gauss_jordan_solve(projected_cycles)
    assert not params.rows
    return {'state': state, 'occurrence': occurrence, 'rhs': rule,
            'target': target, 'target_atom_order': dest['atoms'],
            'chain_projection': integer_rows(projection),
            'target_cycle_basis_columns': integer_rows(dest['basis']),
            'homology_projection': integer_rows(coordinates),
            'new_boundary_chain_columns': integer_rows(dest['face_matrix']),
            'capped_ranks_before_after': [source['basis'].cols-source['face_matrix'].rank(),
                                         dest['basis'].cols-dest['face_matrix'].rank()]}


def run():
    torus = ((0, 1, 2), (1, 2, 0))
    planar = ((0, 1, 2), (1, 0, 2))
    basis = cycle_data(torus)['basis']
    events, matrices = [], []
    for event in raw_rotations(torus):
        transported, details = transport_cycles(torus, event, basis)
        target = event[-1]
        isomorphisms = list(return_isomorphisms(target, torus))
        assert len(isomorphisms) == 1
        returned = identify_cycles(target, torus, transported, isomorphisms[0])
        matrix, params = basis.gauss_jordan_solve(returned)
        assert not params.rows
        matrices.append(matrix)
        events.append({'outer_occurrence': event[0], 'inner_occurrence': event[1],
                       'direction': event[2], 'target': describe(target), **details,
                       'transported_cycle_columns': integer_rows(transported),
                       'unique_return_atom_map': isomorphisms[0][0],
                       'unique_return_occurrence_map': isomorphisms[0][1],
                       'returned_cycle_columns': integer_rows(returned),
                       'homology_action': integer_rows(matrix)})
    assert len(matrices) == 2
    forward, inverse = matrices
    assert forward * inverse == sp.eye(2)
    nilpotent = forward-sp.eye(2)
    assert nilpotent != sp.zeros(2) and nilpotent**2 == sp.zeros(2)
    intersection = sp.Matrix([[0, 1], [-1, 0]])
    assert all(m.T * intersection * m == intersection for m in matrices)
    a, b, c = sp.symbols('a b c', real=True)
    metric = sp.Matrix([[a, b], [b, c]])
    residual = forward.T * metric * forward-metric
    invariant_metrics = sp.solve(list(residual), [a, b, c], dict=True)
    result = {'scope': 'Integral graph-cycle transport induced by the two actual '
                      'resolved rewrites. No physical amplitude, metric or gauge '
                      'group is added. Capping boundary cycles is a separate readout.',
              'toroidal_seed': describe(torus), 'planar_comparison': describe(planar),
              'toroidal_protected_quotient': protected_quotient(torus),
              'planar_protected_quotient': protected_quotient(planar),
              'toroidal_occurrence_automorphisms': len(list(return_isomorphisms(torus, torus))),
              'actual_raw_events': events,
              'intersection_form': integer_rows(intersection),
              'nilpotent_part': integer_rows(nilpotent),
              'invariant_symmetric_metric_equations': [[str(v) for v in row] for row in residual.tolist()],
              'invariant_symmetric_metric_solutions': [{str(k): str(v) for k, v in s.items()}
                                                       for s in invariant_metrics],
              'conclusions': {'holonomy': 'Exactly {I + k N : k in Z}, N^2=0 and N != 0.',
                              'positive_definite_invariant_metric': False,
                              'physical_state_warning': 'A transported cycle marking is history data. '
                                  'It is not additional state of the unmarked raw rule.'}}
    for seed in (torus, planar):
        for event in raw_rotations(seed):
            assert protected_quotient(seed) == protected_quotient(event[-1])
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    transparent = [r['rhs'] for r in catalogue['connected_rules']
                   if r['boundary_signature'] == [[0, 1, 2]]]
    growth_cases, growth_example = 0, None
    for seed in (torus, planar):
        for occurrence in range(len(seed)):
            for rule in transparent:
                row = growth_projection(seed, occurrence, rule)
                growth_cases += 1
                if growth_example is None:
                    growth_example = row
    result['transparent_growth'] = {
        'exact_seed_rule_cases': growth_cases,
        'example': growth_example,
        'conclusion': 'Patch collapse has a rank-one graph-homology kernel generated '
                      'by the new empty boundary. It induces an integral isomorphism '
                      'on capped homology for every boundary-transparent rule; '
                      'integrality and arbitrary-context scope follow from the annulus proof.'}
    Path('data/rewrite-homology-transport.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'actions': [integer_rows(m) for m in matrices],
                      'metric_solutions': result['invariant_symmetric_metric_solutions'],
                      'transparent_growth_cases': growth_cases,
                      'ranks': {k: result[k]['capped_homology_rank'] for k in
                                ('toroidal_seed', 'planar_comparison')}}, indent=2))


if __name__ == '__main__':
    run()
