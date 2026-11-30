"""Which choices in a raw rewrite can a face observable distinguish?

Run from the repository root with
uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_curvature_response.py

H counts faces with nonidentity cyclic-port holonomy, and S sums squared
coordination curvature. A face with d darts has holonomy -d mod 3.
T counts targets of the m possible atom proposals. Each column of T^k h
(for vector-valued h) gives the numerator of an expectation after k proposals.
The unit-match generator is G=T-mI, so orders 0 through k contain exactly
the same information as derivatives 0 through k of exp(tG)h at zero.

Swapping the two child slots everywhere is an involution on these components.
Check that each type of raw match commutes with it. An even observable then
has identical laws on a state and its mirror. If the number of distinct
expectation signatures reaches the number of orbits, the signatures distinguish
every other pair. The same depth is sufficient for generic positive rates per
match kind: a separating derivative for each pair is a polynomial in those
rates, nonzero at unit rates. Only a finite union of polynomial zero sets can
spoil separation. This argument concerns known rates and repeated preparations.

For equilibrium relaxation let L=-G and P be conditional expectation given
geometry. In the stationary inner product, the normalized integral of the
centered autocorrelation is <h,L^-1 h>/<h,h>. Its numerator is the supremum
of 2<h,u>-<u,Lu> over centered u. Restricting u to the range of P gives the
integral for the equilibrium-averaged geometric rates. This gives a lower
bound, with the same argument for the Laplace transform after adding sI.
The projection formalism is classical (Chorin, Hald and Kupferman,
https://doi.org/10.1073/pnas.97.7.2968). All numerical times below use
one unit of rate per eligible raw match.
"""
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, diags, eye
from scipy.sparse.linalg import LinearOperator, cg

from rewrite_boundary_response import partition
from rewrite_completed_transport import flips
from rewrite_face_curvature import canonical_order, faces, flip_component, ribbon_key


def reflection_orbits(states, indices):
    reflected = [indices[canonical_order(tuple((a, c, b) for a, b, c in state))]
                 for state in states]
    # Reversing the cyclic order fixes the parent slot. Compare real matches
    # by kind as well as target so changing their relative rates is allowed.
    rates = [Counter((e['kind'], indices[canonical_order(e['target'])]) for e in flips(state))
             for state in states]
    for i, other in enumerate(reflected):
        assert reflected[other] == i
        assert {(kind, reflected[j]): n for (kind, j), n in rates[i].items()} == rates[other]
    return [min(i, j) for i, j in enumerate(reflected)]


def proposal_counts(rows):
    multiplicities = [n for row in rows for n in row.values()]
    destinations = [j for row in rows for j in row]
    offsets = np.cumsum([0] + [len(row) for row in rows])
    return csr_matrix((multiplicities, destinations, offsets), shape=(len(rows), len(rows)))


def response(counts, observable, target_classes, max_order=6):
    # Integer proposal counts remove any threshold for calling two signals
    # different. Include every earlier order because a later order can coincide.
    values = observable[:, None] if observable.ndim == 1 else observable
    labels = partition(values)
    levels = [len(set(labels))]
    attempts = int(counts[0].sum())
    previous = labels
    for _ in range(max_order):
        if levels[-1] == target_classes:
            break
        assert int(np.abs(values).max()) * attempts <= np.iinfo(np.int64).max
        values = counts @ values
        previous = labels
        labels = partition((label, tuple(row)) for label, row in zip(previous, values))
        levels.append(len(set(labels)))
    assert levels[-1] == target_classes
    return levels, previous, values


def last_distinction(states, orbits, previous, values, attempts, depth):
    # Keep one representative per mirror orbit. A pair in the same previous
    # block realizes the worst required order for the expectation of H.
    seen = {}
    for i, orbit in enumerate(orbits):
        if i != orbit:
            continue
        block = previous[i]
        if block in seen:
            j = seen[block]
            difference = int(abs(values[i, 0] - values[j, 0]))
            assert difference
            return {'states': [states[j], states[i]], 'first_distinct_order': depth,
                    'absolute_expectation_difference': str(Fraction(difference, attempts**depth))}
        seen[block] = i
    raise AssertionError('no pair requires the reported depth')


def relaxation(operator, constant, observable):
    mean = constant @ observable
    centered = observable - mean * constant
    rhs = centered / np.linalg.norm(centered)
    # The constant spans the kernel on a connected component. Adding its
    # projector fixes only that null direction and leaves the centered solve intact.
    invertible = LinearOperator(operator.shape,
                                matvec=lambda x: operator @ x + constant * (constant @ x),
                                dtype=float)
    potential, info = cg(invertible, rhs, rtol=2e-13, atol=0)
    assert info == 0 and np.linalg.norm(operator @ potential - rhs) < 1e-11
    return float(rhs @ potential)


def averaged_rates(labels, mass, operator):
    labels = np.asarray(labels)
    group_mass = np.bincount(labels, weights=mass)
    # In stationary square-root coordinates this is an isometric lift of
    # observables constant on each group. Its transpose takes conditional means.
    lift = csr_matrix((np.sqrt(mass/group_mass[labels]), (np.arange(len(mass)), labels)),
                      shape=(len(mass), len(group_mass)))
    return lift, np.sqrt(group_mass), (lift.T @ operator @ lift).tocsr()


def stationary_operator(counts, weights):
    attempts = int(counts[0].sum())
    mass = np.asarray(weights, dtype=float)
    mass /= mass.sum()
    root = np.sqrt(mass)
    operator = attempts*eye(len(mass), format='csr') - diags(root) @ counts @ diags(1/root)
    assert np.linalg.norm((operator-operator.T).data) < 1e-11
    return mass, root, operator


def relaxation_times(counts, weights, geometry, observables):
    attempts = int(counts[0].sum())
    mass, root, operator = stationary_operator(counts, weights)
    lift, geom_root, geom_operator = averaged_rates(geometry, mass, operator)
    times = {}
    for name, values in observables.items():
        signal = root * values
        raw = relaxation(operator, root, signal)
        geometric = relaxation(geom_operator, geom_root, lift.T @ signal)
        # This intermediate observer knows the actual local drift as well as
        # geometry. Its residual time deficit measures information beyond that drift.
        drift = counts @ values - attempts * values
        labels = partition(zip(geometry, drift))
        rich_lift, rich_root, rich_operator = averaged_rates(labels, mass, operator)
        with_drift = relaxation(rich_operator, rich_root, rich_lift.T @ signal)
        assert geometric <= with_drift + 1e-10 and with_drift <= raw + 1e-10
        times[name] = {'raw': round(raw, 10), 'geometry': round(geometric, 10),
                       'geometry_and_observable_drift': round(with_drift, 10),
                       'geometry_and_observable_drift_classes': len(set(labels))}
    return times


def analyze(initial):
    states, indices, rows, square, weights = flip_component(tuple(map(tuple, initial)))
    counts = proposal_counts(rows)
    atom_count = int(counts[0].sum())
    assert np.all(np.asarray(counts.sum(axis=1)) == atom_count)
    geometry = partition(map(ribbon_key, states))
    orbits = reflection_orbits(states, indices)
    orbit_count = len(set(orbits))
    face_count = len(faces(states[0])[1])
    holonomy = []
    for state in states:
        _, q = faces(state)
        assert len(q) == face_count
        holonomy.append(sum(x % 3 != 0 for x in q))
    observables = {'squared_curvature': np.array(square), 'nonzero_face_holonomies': np.array(holonomy)}
    levels = {}
    for name, values in observables.items():
        assert np.array_equal(values, values[orbits])
        signatures, previous, final = response(counts, values, orbit_count)
        levels[name] = signatures
        if name == 'nonzero_face_holonomies':
            witness = last_distinction(states, orbits, previous, final, atom_count, len(signatures)-1)
    # The one-time distribution of oriented geometry can retain handedness.
    # Using all its indicators at once tests whether that extra information
    # suffices, without giving the observer any of the original parent slots.
    indicators = np.eye(max(geometry)+1, dtype=np.int64)[geometry]
    geometry_bound = orbit_count if np.array_equal(indicators, indicators[orbits]) else len(states)
    levels['oriented_ribbon_geometry_probabilities'] = response(counts, indicators, geometry_bound)[0]
    return {'initial': initial, 'states': len(states), 'atoms': atom_count, 'faces': face_count,
            'oriented_ribbon_geometries': len(set(geometry)), 'reflection_orbits': orbit_count,
            'reflection_fixed_states': 2*orbit_count - len(states),
            'distinct_responses_through_proposal_order': levels, 'last_holonomy_distinction': witness,
            'integrated_autocorrelation_time': relaxation_times(counts, weights, geometry, observables)}


def run():
    four = json.loads(Path('data/rewrite-completed-transport.json').read_text())
    six = json.loads(Path('data/rewrite-face-curvature.json').read_text())
    result = {name: analyze(initial) for name, initial in (
        ('four_relationship_component', four['reachable_four_vertex_component']['initial']),
        ('six_relationship_component', six['same_geometry_opposite_drift'][0]['state']))}
    Path('data/rewrite-curvature-response.json').write_text(json.dumps(result, indent=2)+'\n')
    for name, record in result.items():
        print(name, record['distinct_responses_through_proposal_order'],
              record['integrated_autocorrelation_time'])


if __name__ == '__main__':
    run()
