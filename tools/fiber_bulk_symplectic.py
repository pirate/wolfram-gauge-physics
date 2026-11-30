#!/usr/bin/env python3
"""Derive the bulk elastic form and the pairing of inherited relations.

All matrices come from oriented faces and original flatness words. No
Hamiltonian, force, or amplitude is supplied to the evolution.
"""
import json
import random
from pathlib import Path

import numpy as np
from flint import fmpz_mat

from fiber_constraint_dynamics import canonical
from fiber_constraint_intersection import intersection_matrix
from fiber_refinement_limit import geometry
from fiber_source_capacity import normals
from fiber_two_constraints import AffineProcess


def form(side, seed=None):
    rows, signs = normals(side, seed)
    R = np.array(rows, dtype=np.int64)
    oracle, _ = geometry(side)
    E, V = len(oracle.edges), side*side
    ids = {tuple(sorted(edge)): e for e, edge in enumerate(oracle.edges)}
    J = np.zeros((E, E), dtype=np.int64)
    D = np.zeros((E, V), dtype=np.int64)
    for e, (u, v) in enumerate(oracle.edges):
        D[e, u], D[e, v] = -signs[e], 1
    for face, path in zip(oracle.faces, oracle.face_paths):
        # Locally frame the three signs to -1. The two possible choices
        # differ by a common sign, which cancels from the face form.
        gamma = {face[0]: 1}
        for u, v in zip(face, face[1:]):
            e = ids[tuple(sorted((u, v)))]
            value = -signs[e]*gamma[u]
            if v in gamma:
                assert gamma[v] == value
            else:
                gamma[v] = value
        edges = [e for e, reverse in path]
        for e, f in zip(edges, edges[1:]+edges[:1]):
            value = gamma[oracle.edges[e][1]]*gamma[oracle.edges[f][1]]
            J[e, f] += value
            J[f, e] -= value
    eps = np.array([int(J[e, np.flatnonzero(R[e])[0]]*R[e, np.flatnonzero(R[e])[0]])
                    for e in range(E)], dtype=np.int64)
    assert set(eps) <= {-1, 1}
    assert np.array_equal(J, eps[:, None]*R)
    assert not np.any(J+J.T) and not np.any(J@D)
    return oracle, R, J, D, eps


def structural_record(side, seed=None):
    oracle, R, J, D, eps = form(side, seed)
    E, V = D.shape
    rank_J = fmpz_mat(J.tolist()).rank()
    rank_D = fmpz_mat(D.tolist()).rank()
    assert rank_D == V and rank_J == E-V
    signs = [int(-D[e, u]) for e, (u, v) in enumerate(oracle.edges)]
    intersection = np.array(intersection_matrix(oracle, signs).tolist(), dtype=np.int64)
    assert np.array_equal(J@intersection@J, 4*J)
    # The two signs of every shear preserve J. Use the exact expanded
    # congruence rather than multiplying dense E-by-E generators.
    for e in range(E):
        assert np.array_equal(J[:, e], -eps[e]*R[e])
        assert R[e, e] == 0
    B = J.T@J
    assert np.all(np.diag(B) == 4)
    drift = 4*R.T@np.diag(np.diag(B))@R
    assert np.array_equal(drift, 16*B)
    incident = [set() for _ in range(E)]
    for f, path in enumerate(oracle.face_paths):
        for e, reverse in path:
            incident[e].add(f)
    nonzero, zero = 0, 0
    for e in range(E):
        for f in range(e):
            paired = int(eps[e]*eps[f]*J[e, f])
            assert bool(paired) == bool(incident[e] & incident[f])
            nonzero += int(bool(paired))
            zero += int(not paired)
    return {'side': side, 'sign_seed': seed, 'vertices': V,
            'edges': E, 'faces': len(oracle.faces), 'rank_form': rank_J,
            'rank_vertex_gauge': rank_D, 'gauge_kernel_exact': True,
            'J_intersection_J_equals_4J': True,
            'raw_shear_form_preservation': True,
            'column_squared_norm': 4,
            'quadratic_generator_eigenvalue': 16,
            'nonzero_visible_pairings': nonzero,
            'zero_visible_pairings': zero,
            'nonzero_pairing_iff_shared_face': True}


def transported_pairs(side, seed, steps=2048):
    oracle, R, J, D, eps = form(side, seed)
    lookup = {tuple(map(int, row)): e for e, row in enumerate(R)}
    sparse = [[(j, int(x)) for j, x in enumerate(row) if x] for row in R]
    records = []
    for condition in ('contact', 'near_disjoint', 'separated'):
        process = AffineProcess(condition, side, seed)
        rows, duals, initial_edges = [], [], []
        for raw in process.initial_rows:
            row = canonical(raw)[0]
            e = lookup[row]
            dual = [0]*len(R)
            dual[e] = int(eps[e])
            rows.append(list(row))
            duals.append(dual)
            initial_edges.append(e)
        pairing = sum(x*y for x, y in zip(rows[0], duals[1]))
        rng = random.Random(949001)
        simultaneous = 0
        for step in range(steps):
            e, sign = rng.randrange(len(R)), rng.choice((-1, 1))
            for row, dual in zip(rows, duals):
                value = sign*row[e]
                for j, x in sparse[e]:
                    row[j] += value*x
                dual[e] += value*int(eps[e])
            actual = sum(x*y for x, y in zip(rows[0], duals[1]))
            assert actual == pairing
            visible = [lookup.get(canonical(row)[0]) for row in rows]
            if all(e is not None for e in visible):
                simultaneous += 1
                assert bool(J[visible[0], visible[1]]) == bool(pairing)
        # Verify the representative relation ell = u^T J at the endpoint.
        for row, dual in zip(rows, duals):
            assert row == [sum(dual[i]*int(J[i, j]) for i in range(len(R)))
                           for j in range(len(R))]
        records.append({'side': side, 'condition': condition,
                        'initial_visible_edges': initial_edges,
                        'initial_pairing': pairing, 'elastic_slots': steps,
                        'pairing_conserved_exactly': True,
                        'simultaneously_visible_samples': simultaneous,
                        'final_support_sizes': [sum(x != 0 for x in row) for row in rows],
                        'final_squared_norms': [str(sum(x*x for x in row)) for row in rows]})
    return records


if __name__ == '__main__':
    result = {'scope': 'All-reflection elastic sector; rational/integer lift. '
              'Reactions and finite-prime wrapping are not governed by the real quadratic growth law.',
              'structures': [], 'pair_transports': []}
    for side in (4, 8, 16):
        for seed in (None, 'twist10', 'twist01', 'twist11', 946001):
            row = structural_record(side, seed)
            result['structures'].append(row)
            print(json.dumps(row), flush=True)
        result['pair_transports'].extend(transported_pairs(side, 946001))
        Path('data/fiber-bulk-symplectic.json').write_text(json.dumps(result, indent=2)+'\n')
