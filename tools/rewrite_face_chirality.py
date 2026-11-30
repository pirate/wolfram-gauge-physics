"""Handedness in correlations of neighboring face holonomies on a closed ribbon.

Along the positively oriented boundary of each face f, read the cyclic word
h_j of the holonomies of the faces across its consecutive edges. Sum
eps(h_{j+l}-h_j) over all f,j, where eps(0,1,2)=(0,1,-1) on residues mod 3.
This sums the imaginary part of conjugate(W_j) W_{j+l}, up to a constant,
for the cyclic-port Wilson loops W_j. Reflecting all cyclic orders preserves
the face lengths (h=-length mod 3 in the inherited orientation) and reverses
each neighbor word. Signed increments telescope modulo three on every cyclic
word, even when stepping by l splits it into shorter cycles. Dividing by three
gives their integer total winding. An orbit visiting just two flux values
has as many forward as backward crossings and contributes zero. Reflection
reverses the sign.

Two cancellations hold on ANY closed trivalent oriented ribbon, for any
antisymmetric function of the two neighboring face values. At separation one,
the pair meets at a corner. The third edge at that vertex separates the two
neighbors; its other endpoint supplies the reversed ordered pair. At separation
two, the pair straddles a middle edge. Traversing the other side of that edge
exchanges its ends and supplies the reversed pair. These pairings are on edge
ends and sides, so repeated faces and loops cause no exceptions. Separation
three is thus the shortest in this family at which handedness could survive.

Transport face identities across a disk flip and hold their flux values fixed.
Surviving darts keep their boundary order and opposite face. The two removed
diagonal darts delete two neighbor letters and the fresh diagonal inserts two.
One insertion at stride three replaces at most three old pairs by up to four
new ones. Its signed sum changes by at most seven and by a multiple of three,
so the winding changes by at most two (also for words shorter than three).
Four single-letter edits cost at most eight winding units. A larger jump in
the raw rule therefore requires an actual change of face holonomy.

Run from the repository root with
uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_face_chirality.py
"""
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

from rewrite_completed_transport import flips
from rewrite_curvature_response import proposal_counts, relaxation, response, stationary_operator
from rewrite_face_curvature import aligned_faces, canonical_order, faces, flip_component, ribbon_key
from rewrite_shared_incidence import ribbon


def face_transport(state):
    cycles = ribbon(state)['boundary_dart_cycles']
    ends = defaultdict(list)
    for v, row in enumerate(state):
        for p, atom in enumerate(row):
            ends[atom].append((v, p))
    twin = {a: b for x, y in ends.values() for a, b in ((x, y), (y, x))}
    # Multiply edge transports by adding their cyclic port offsets. The next
    # boundary dart is one port past the arrival port, giving h=-length mod 3.
    paths = [[divmod(d, 3) for d in cycle] for cycle in cycles]
    owner = {dart: f for f, path in enumerate(paths) for dart in path}
    holonomy = [sum(twin[d][1]-d[1] for d in path) % 3 for path in paths]
    assert all(h == -len(path) % 3 for h, path in zip(holonomy, paths))
    return paths, twin, owner, holonomy


def face_windings(state, transported_holonomy=None):
    paths, twin, owner, holonomy = face_transport(state)
    if transported_holonomy is not None:
        assert len(transported_holonomy) == len(paths)
        holonomy = transported_holonomy
    pairs = [Counter() for _ in range(3)]
    for path in paths:
        neighbors = [owner[twin[d]] for d in path]
        for gap, counts in enumerate(pairs, start=1):
            for j, first in enumerate(neighbors):
                counts[first, neighbors[(j+gap) % len(path)]] += 1
    for counts in pairs[:2]:
        assert all(n == counts[b, a] for (a, b), n in counts.items())
    windings = []
    for counts in pairs:
        turns = sum(n * (0, 1, -1)[(holonomy[b]-holonomy[a]) % 3] for (a, b), n in counts.items())
        assert turns % 3 == 0
        windings.append(turns // 3)
    return windings


def two_state_modes(rows):
    # A zero-mass perturbation supported on i,j is a left eigenvector precisely
    # when both rows agree on every external destination. Nonadjacent pairs
    # can be grouped by exit rows; adjacent candidates already occur in a row.
    by_exits = defaultdict(list)
    pairs = []
    for i, row in enumerate(rows):
        by_exits[tuple(sorted((t, n) for t, n in row.items() if t != i))].append(i)
        for j in row:
            if j > i and all(row[t] == rows[j][t] for t in row.keys() | rows[j].keys()
                             if t != i and t != j):
                pairs.append((i, j))
    for block in by_exits.values():
        pairs.extend(combinations(block, 2))
    return pairs


def equilibrium_winding(rows, counts, weights, observations):
    mass, flux = Counter(), Counter()
    for i, (_, start) in enumerate(observations):
        mass[start] += weights[i]
        for j, n in rows[i].items():
            end = observations[j][1]
            if end != start:
                flux[start, end] += weights[i] * n
    winding = [entry[1] for entry in observations]
    drift = [sum(n*(winding[j]-winding[i]) for j, n in row.items()) for i, row in enumerate(rows)]
    norm = sum(w*x*x for w, x in zip(weights, winding))
    assert set(mass) == {-1, 0, 1} and mass[-1] == mass[1]
    # Reflection makes W an eigenfunction of the three-state averaged rates.
    # The raw normalized autocorrelation is a positive spectral average of
    # exponentials by reversibility. Its mean decay rate equals the initial
    # slope here. Positive spectral variance makes Jensen's bound strictly
    # greater than the three-state exponential at every positive time.
    rate = (flux[1, 0]+2*flux[1, -1])/mass[1]
    assert -sum(w*x*b for w, x, b in zip(weights, winding, drift))/norm == rate
    spectral_variance = sum(w*(b+rate*x)**2 for w, x, b in zip(weights, winding, drift))/norm
    assert spectral_variance > 0
    _, root, operator = stationary_operator(counts, weights)
    raw_time = relaxation(operator, root, root * winding)
    assert raw_time > float(1/rate)
    total = sum(weights)
    assert all(flux[a, b] == flux[b, a] for a, b in flux)
    entries = sum(rate for (a, b), rate in flux.items() if a == 0)
    # In stationarity the fraction of time occupied equals entry frequency
    # times mean duration per excursion. A direct sign change stays occupied.
    return {'probability': {k: str(v/total) for k, v in sorted(mass.items())},
            'transition_flux': [{'from': a, 'to': b, 'rate': str(v/total)}
                                for (a, b), v in sorted(flux.items())],
            'mean_duration_of_nonzero_excursion': str((total-mass[0])/entries),
            'three_state_decay_rate': str(rate), 'raw_spectral_variance': str(spectral_variance),
            'integrated_signed_autocorrelation_time': {'raw': round(raw_time, 10), 'winding': str(1/rate)}}


def analyze(initial):
    states, indices, rows, _, weights = flip_component(tuple(map(tuple, initial)))
    counts = proposal_counts(rows)
    m = int(counts[0].sum())
    # Both probes depend only on oriented geometry. Compute them once per
    # geometry so the parent slot never enters the measurement.
    by_geometry = {}
    observations = []
    for state in states:
        key = ribbon_key(state)
        if key not in by_geometry:
            _, q = faces(state)
            by_geometry[key] = (sum(x % 3 != 0 for x in q), face_windings(state)[2])
        observations.append(by_geometry[key])
    mirror = [indices[canonical_order(tuple((a, c, b) for a, b, c in s))] for s in states]
    assert all(observations[j] == (h, -chi) for (h, chi), j in zip(observations, mirror))
    (i, j), = two_state_modes(rows)
    assert mirror[i] == j and observations[i] == observations[j]
    assert ribbon_key(states[i]) != ribbon_key(states[j])

    # The exit rate comes from matching the raw rule. Equal rows off the pair
    # make their probability difference an autonomous exponential for all t.
    exits = [Counter((event['kind'], indices[canonical_order(event['target'])])
                     for event in flips(states[a])) for a in (i, j)]
    assert exits[0] == exits[1] and all(dest not in (i, j) for _, dest in exits[0])
    rate = sum(exits[0].values())
    impulse = np.zeros(len(states), dtype=np.int64)
    impulse[i], impulse[j] = 1, -1
    assert np.array_equal(counts.T @ impulse, (m-rate)*impulse)

    # This pair stays indistinguishable forever by both probes. Reaching the
    # resulting upper bound proves every other pair has a different response.
    levels, _, _ = response(counts, np.array(observations), len(states)-1, max_order=9)
    return {'initial': initial, 'states': len(states), 'oriented_ribbon_geometries': len(by_geometry),
            'separation_three_winding_by_geometry': dict(sorted(Counter(chi for _, chi in by_geometry.values()).items())),
            'distinct_joint_responses_through_proposal_order': levels,
            'equilibrium_separation_three_winding': equilibrium_winding(rows, counts, weights, observations),
            'two_state_decay_mode': {
                'mirror_pair': [states[i], states[j]], 'face_holonomies_mod_three':
                    [[x % 3 for x in faces(s)[1]] for s in (states[i], states[j])],
                'common_raw_exits': [{'kind': kind, 'target': states[dest], 'matches': n}
                                     for (kind, dest), n in sorted(exits[0].items())],
                'unit_match_decay_rate': rate}}


def growth_winding(ensemble):
    state = tuple(map(tuple, ensemble['example_final_state']))
    winding = face_windings(state)
    # The stored graph is a preparation, so measure its conditional jump rates
    # by taking every actual disk flip once. No equilibrium assumption is needed.
    jumps = Counter()
    largest = None
    for event in flips(state):
        after = face_windings(event['target'])[2]
        jump = after-winding[2]
        jumps[jump] += 1
        if largest is None or abs(jump) > abs(largest[0]):
            largest = jump, after, event
    jump, after, event = largest
    # Pull the measured final holonomies back along surviving darts. Changing
    # the flux values on the old words first separates the two contributions
    # without changing a single transition in the experiment.
    new_on_old = aligned_faces(faces(state)[0], event)
    intermediate = face_windings(state, [q % 3 for q in new_on_old])[2]
    assert abs(after-intermediate) <= 8
    return {'rule_bank': ensemble['rule_bank'], 'gamma': ensemble['gamma'],
            'relationships': len(state), 'windings_at_separations_one_two_three': winding,
            'separation_three_jump_rates': dict(sorted(jumps.items())),
            'largest_absolute_jump_witness': {
                'kind': event['kind'], 'removed_atom': event['removed_atom'],
                'consumed_vertices': event['consumed_vertices'], 'winding_change': jump,
                'holonomy_change_on_old_boundaries': intermediate-winding[2],
                'boundary_change_at_final_holonomy': after-intermediate}}



if __name__ == '__main__':
    source = json.loads(Path('data/rewrite-face-curvature.json').read_text())
    result = analyze(source['same_geometry_opposite_drift'][0]['state'])
    # Take every archived final graph from the earlier growth experiment. These
    # eight examples test occurrence at larger size, without fitting a size law.
    growth = json.loads(Path('data/rewrite-annular-growth.json').read_text())
    result['growth_examples'] = [growth_winding(e) for e in growth['ensembles']]
    Path('data/rewrite-face-chirality.json').write_text(json.dumps(result, indent=2)+'\n')
    print(result['separation_three_winding_by_geometry'], result['distinct_joint_responses_through_proposal_order'],
          result['two_state_decay_mode']['unit_match_decay_rate'])
