#!/usr/bin/env python3
"""Actual reassociation holonomy of the square and hexagonal examples."""
import itertools
import json
from collections import deque
from functools import lru_cache
from pathlib import Path

import sympy as sp

from rewrite_boundary_reassociation import raw_rotations
from rewrite_homology_transport import identify_cycles, integer_rows, transport_cycles
from rewrite_protected_cohomology import capped_data
from rewrite_topology_changing_transport import collective_protected_form, intersection


@lru_cache(None)
def canonical_maps(state):
    best, maps = None, []
    for order in itertools.permutations(range(len(state))):
        names = {}
        target = tuple(tuple(names.setdefault(a, len(names)) for a in state[i]) for i in order)
        if best is None or target < best:
            best, maps = target, []
        if target == best:
            rows = [0]*len(state)
            for new, old in enumerate(order):
                rows[old] = new
            maps.append((names, tuple(rows)))
    return best, maps


@lru_cache(None)
def metric(state):
    return sp.Matrix(collective_protected_form(state)['collective_form'])


def event_matrix(state, event, target, identification):
    old, new = capped_data(state), capped_data(target)
    transported, _ = transport_cycles(state, event, old['cap_representatives'])
    returned = identify_cycles(event[-1], target, transported, identification)
    coords, params = new['basis'].gauss_jordan_solve(returned)
    assert not params.rows
    matrix = new['cap_projection'] * coords
    assert matrix.T * metric(target) * matrix == metric(state)
    assert matrix.T * intersection(target) * matrix == intersection(state)
    return matrix


def rooted_leaf_words(state):
    d = capped_data(state)
    imbalance = {a: sum(1 if p == 0 else -1 for _, p in darts)
                 for a, darts in d['occurrences'].items()}
    parents = {r[0]: i for i, r in enumerate(state) if imbalance[r[0]] == 0}
    visited = set()

    def leaves(i):
        assert i not in visited
        visited.add(i)
        word = []
        for atom in state[i][1:]:
            if imbalance[atom] == 0:
                word.extend(leaves(parents[atom]))
            else:
                assert imbalance[atom] == -2
                word.append(atom)
        return word

    result = []
    for i, relation in enumerate(state):
        if imbalance[relation[0]] == 2:
            result.append({'root_edge': relation[0], 'leaf_word': leaves(i)})
    assert len(visited) == len(state)
    return result


def explore(initial):
    base, initial_maps = canonical_maps(initial)
    assert len(initial_maps) == 1
    frames, indices, queue = {base: sp.eye(2)}, {base: 0}, deque([base])
    edges, holonomies = [], set()
    while queue:
        state = queue.popleft()
        assert len(canonical_maps(state)[1]) == 1
        for event in raw_rotations(state):
            target, maps = canonical_maps(event[-1])
            assert len(maps) == 1
            matrix = event_matrix(state, event, target, maps[0])
            if target not in frames:
                indices[target] = len(indices)
                frames[target] = matrix * frames[state]
                queue.append(target)
            loop = frames[target].inv() * matrix * frames[state]
            holonomies.add(tuple(int(v) for v in loop))
            edges.append({'source': indices[state], 'target': indices[target],
                          'outer': event[0], 'inner': event[1], 'direction': event[2],
                          'raw_target': event[-1], 'return_atom_map': maps[0][0],
                          'return_occurrence_map': maps[0][1],
                          'capped_transport': integer_rows(matrix),
                          'fundamental_loop_transport': integer_rows(loop)})
    return {'initial': initial, 'base': base, 'states': list(indices),
            'initial_rooted_leaf_words': rooted_leaf_words(initial),
            'state_count': len(indices), 'directed_raw_event_count': len(edges),
            'all_state_automorphism_orders': [1]*len(indices),
            'fundamental_loop_matrices': [[[x[0], x[1]], [x[2], x[3]]] for x in sorted(holonomies)],
            'base_collective_metric': [[str(v) for v in row] for row in metric(base).tolist()],
            'base_to_state_frames': [integer_rows(frames[s]) for s in indices], 'events': edges}


def paired_word_family(m):
    root, bubble = m, m+1
    next_atom = m+2
    state = []
    word = list(range(m))*2
    parent = root
    for atom in word[:-2]:
        state.append((parent, atom, next_atom))
        parent, next_atom = next_atom, next_atom+1
    state.append((parent, *word[-2:]))
    state.append((root, bubble, bubble))
    state = tuple(state)
    d = capped_data(state)
    form = collective_protected_form(state)
    main = d['face_matrix'].extract([d['index'][a] for a in range(m)], range(d['face_matrix'].cols)).T
    q = sp.Matrix(form['collective_form'])
    assert d['cap_projection'].rows == 2*(m//2)
    assert main.rank() == m%2
    assert q.det() == (sp.Rational(1, m) if m%2 else 1)
    return {'main_chords': m, 'state': state, 'rooted_leaf_words': rooted_leaf_words(state),
            'handle_rank': d['cap_projection'].rows,
            'main_boundary_constraints': integer_rows(main),
            'cycle_metric': form['collective_form'], 'cycle_metric_determinant': str(q.det()),
            'lattice_identification': f'A_{m-1} dual weight lattice' if m%2 else f'Z^{m}',
            'predicted_reassociation_orbit_size': int(sp.catalan(2*m-1))}


def row_isomorphisms(target, source, fixed_atoms=()):
    for rows in itertools.permutations(range(len(source))):
        names, inverse, valid = {}, {}, True
        for i, j in enumerate(rows):
            for a, b in zip(target[i], source[j]):
                if ((a in names and names[a] != b) or (b in inverse and inverse[b] != a)
                        or (a in fixed_atoms and a != b)):
                    valid = False
                    break
                names[a], inverse[b] = b, a
            if not valid:
                break
        if valid:
            yield names, rows


def two_handle_annuli():
    state = ((0, 1, 2), (1, 3, 0), (8, 2, 3),
             (4, 5, 6), (5, 7, 4), (8, 6, 7))
    d = capped_data(state)
    protected = {a for a, ds in d['occurrences'].items()
                 if sum(1 if p == 0 else -1 for _, p in ds) != 0}
    assert d['cap_projection'].rows == 4
    records, matrices = [], []
    for event in raw_rotations(state):
        returns = list(row_isomorphisms(event[-1], state, protected))
        assert len(returns) == 1
        matrix = event_matrix(state, event, state, returns[0])
        matrices.append(matrix)
        records.append({'outer': event[0], 'inner': event[1], 'direction': event[2],
                        'raw_target': event[-1], 'return_atom_map': returns[0][0],
                        'return_occurrence_map': returns[0][1],
                        'homology_action': integer_rows(matrix)})
    parts = [m-sp.eye(4) for m in matrices]
    assert all(n.rank() == 1 and n*n == sp.zeros(4) for n in parts)
    assert all(a*b == sp.zeros(4) for a in parts for b in parts)
    assert sp.Matrix.hstack(*(n.reshape(16, 1) for n in parts)).rank() == 2
    return {'state': state, 'protected_atoms_fixed_by_return': sorted(protected),
            'unmarked_automorphism_order': len(list(row_isomorphisms(state, state))),
            'protected_fixed_automorphism_order': len(list(row_isomorphisms(state, state, protected))),
            'collective_form': collective_protected_form(state),
            'intersection_form': integer_rows(intersection(state)),
            'actual_events': records, 'nilpotent_generator_span_rank': 2,
            'all_pairwise_nilpotent_products_zero': True}


def run():
    previous = json.loads(Path('data/rewrite-topology-changing-transport.json').read_text())
    witness = previous['same_genus_positive_form_loss_example']
    examples = []
    for name, key in (('square', 'source'), ('hexagonal', 'target')):
        initial = tuple(tuple(r) for r in witness[key])
        result = explore(initial)
        result['name'] = name
        examples.append(result)
        print(json.dumps({k: result[k] for k in ('name', 'state_count', 'directed_raw_event_count',
                                                 'fundamental_loop_matrices')}), flush=True)
    family = [paired_word_family(m) for m in range(2, 8)]
    for m, example in zip((2, 3), examples):
        assert canonical_maps(tuple(tuple(r) for r in family[m-2]['state']))[0] in {
            tuple(tuple(r) for r in state) for state in example['states']}
    Path('data/rewrite-forest-holonomy.json').write_text(json.dumps({
        'scope': 'Complete actual reassociation components of two neutral-forest examples. '
                 'No lattice isometry is inserted as an event; every return isomorphism is unique.',
        'examples': examples,
        'constructed_two_handle_annular_example': two_handle_annuli(),
        'constructed_paired_word_family': family,
        'family_scope': 'Explicit constructed raw states; no claim that the larger members '
                        'were reached in a growth experiment. Only m=2 and m=3 orbits enumerated.'}, indent=2)+'\n')


if __name__ == '__main__':
    run()
